# Using Caracal 1.0

Start with a matte, flat print and a well-lit grayscale frame. Select the profile you printed. Use the same physical side for all markers in one call.

## Install and link

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
cmake --install build --prefix /absolute/path/to/caracal
```

Pass the install prefix through `CMAKE_PREFIX_PATH` when configuring another project.

```cmake
find_package(caracal 1 REQUIRED)
target_link_libraries(my_reader PRIVATE caracal::caracal)
```

For pkg-config, add the prefix’s `lib/pkgconfig` or `lib64/pkgconfig` directory to `PKG_CONFIG_PATH`. Run `pkg-config --cflags --libs caracal` and add the printed options to your compiler command, placing the library flags after your sources. Make the shared library available to the runtime loader. The script `tests/consumer.sh build` demonstrates both methods on Linux.

## A complete C99 round trip

The print is 180 mm across. Its extra quiet zone accounts for 20 percent of the final buffer width. Replace the generated image with an 8-bit grayscale frame and the synthetic intrinsics with your calibration.

```c
#include <caracal/caracal.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    enum { side = 275 };
    static uint8_t pixels[side * side];
    caracal_render_options_t print;
    caracal_render_options_init(&print);
    print.profile = CARACAL_GRID;
    print.id = 195;
    print.pixels = side;
    print.side_mm = 180;
    if (caracal_render_gray(&print, pixels, side, sizeof pixels)) return 1;

    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = print.profile;
    cfg.side_m = print.side_mm / 1000;
    cfg.camera.fx = cfg.camera.fy = 600;
    cfg.camera.cx = cfg.camera.cy = 137;
    caracal_detection_t hit;
    caracal_detection_init(&hit);
    size_t bytes = caracal_workspace_size(side, side);
    caracal_workspace_t ws = {malloc(bytes), bytes};
    if (!ws.data) return 1;
    int count = 0;
    caracal_status_t status = caracal_detect(
        &cfg, ws, pixels, side, side, side, &hit, 1, &count);
    free(ws.data);
    if (status) {
        puts(caracal_status_string(status));
        return 1;
    }
    if (count && hit.pose_valid)
        printf("ID %d at %.3f m depth\n", hit.id, hit.translation[2]);
    return count != 1 || hit.id != 195 || !hit.pose_valid;
}
```

Keep the workspace for the entire camera loop. Use a separate workspace and output array for each simultaneous call. Image, workspace and result memory must be disjoint. No special workspace alignment is needed.

Supply width and height between 32 and 16,384, stride in bytes at least as large as width, and a readable buffer through the last pixel of the final row. Stride times height must fit a signed 32-bit integer. A zero workspace size indicates unsupported dimensions.

Initialize every structure and every result slot with the matching initializer. These set `abi_version` and `struct_size`. Keep them unchanged. The 1.0 layouts have fixed sizes because arrays use the C element stride. Rebuild older callers against this header. The former separate multiscale API has been removed.

## Reading the result

A successful call with zero hits is a normal miss. For multiple prints, add `CARACAL_FLAG_MULTIPLE` to `cfg.detect_flags` and pass an initialized array of 1 to 65,536 slots. The detector stops at capacity and sorts the retained hits by ID then first corner. Increasing capacity can expose additional prints.

The corner order follows the printed design clockwise from top left. Integer coordinates denote pixel centers. Camera axes point right, down and forward. Multiply an object point by the row-major rotation and add the translation in meters. Reflect object x first if `mirrored` is set.

Only use pose and `reproj_err_px` when `pose_valid` is set. The latter is the root mean square distance between four fitted and reprojected corners in input pixels. Occluded corners may be extrapolated. A low residual alone cannot validate a focal length or a physical side.

Tier 1 denotes a coarse read and tier 3 a local lattice. Confidence is a profile-specific ranking signal. FAR, GRID and ARRAY16 also populate evidence and margin fields. A zero in an unavailable field carries no quality guarantee.

## Camera and search options

Set both focal lengths and the principal point in pixels at the actual frame resolution. The initializer uses unit focal lengths as placeholders. When resizing, scale the focal lengths and transform pixel centers consistently. Cropping shifts the principal point.

| Camera model | Coefficients and use |
| --- | --- |
| `CARACAL_PINHOLE` | Already rectified imagery, no resampling |
| `CARACAL_BROWN_CONRADY` | Radial `k1`, `k2`, `k3` and tangential `p1`, `p2` |
| `CARACAL_KANNALA_BRANDT` | Fisheye angle polynomial `k1` through `k4` in radians |

Use the model your calibration tool fitted. The calibration must be one-to-one throughout the working view. Restrict queries to that domain. Pure radial point inversion follows the increasing branch from the optical axis. With distortion enabled, the reader samples a pinhole view at the supplied focal lengths. Wide fisheye peripheries can fall outside that view. `caracal_undistort_point` maps one measured pixel back to the pinhole plane and reports failure for a nonconvergent inverse.

The default flags enable pose, refinement and undistortion. Clear `CARACAL_FLAG_POSE` for identification alone. Clear `CARACAL_FLAG_REFINE` to skip optional final fitting. `CARACAL_FLAG_FAST` skips some recovery searches. Add `CARACAL_FLAG_ALLOW_MIRRORED` or `CARACAL_FLAG_ALLOW_INVERTED` only for those capture conditions. Some highly cropped or inverted targets may be missed.

Use `CARACAL_AUTO` for normal dispatch. `caracal_available_backends()` reports scoring kernels by bit position. `caracal_active_backend(cfg.backend)` resolves the requested kernel. An unavailable override produces `CARACAL_UNSUPPORTED_BACKEND`. Baseline pixel processing may still use platform instructions such as SSE2.

## Printing and logos

```sh
build/caracal_gen --profile M3 --id 27 --side-mm 500 --quiet 0.08 pad.svg
build/caracal_gen --profile GRID --id 42 --pixels 1600 --rect 0.16x0.10 label.pgm
build/caracal_gen --profile FAR --id 17 --circle 0.12 badge.svg
```

The side includes the profile’s own guard and rim. Extra quiet space is a fraction of that side on each edge. Resolution includes the extra space. Raster output uses a 4 × 4 sample grid per pixel. Options `black` and `white` control contrast. Keep synthetic white below 246 to avoid the detector’s saturated-pixel rejection.

For SVG, call `caracal_render_svg` with a null buffer and zero bytes. Allocate the reported byte count, then call again. Save all but the trailing NUL. For raster output, supply at least `pixels` writable bytes per row.

Cutouts are centered. Set both dimensions to the diameter for a circle. For FAR and GRID, call `caracal_logo_mask` and copy the returned bit mask to `cfg.erasure_mask`. At most 16 payload cells may be affected and each dimension is capped at 0.32. ARRAY16, M1 and M3 allow a small blank area up to 0.125 per dimension and return a zero mask. They rely on neighboring visible cells. Test the final artwork at the intended scale.

## C++20

```cpp
#include <caracal/caracal.hpp>
#include <array>
int read_frame(std::span<const uint8_t> gray, const caracal_config_t& cfg,
               caracal::detector& reader) {
    std::array<caracal_detection_t, 4> hits;
    int count = reader.detect(cfg, gray, 640, hits);
    return reader.status() == CARACAL_OK ? count : -1;
}
```

Construct `caracal::detector reader(640, 480)` once, check `status()` and pass the move-only object by reference. The wrapper initializes the slots and checks the image span. It works with exceptions disabled.

## Bindings

**Python** uses only the standard library at runtime. Install `bindings/python` or place it on `PYTHONPATH`. Set `CARACAL_LIBRARY` to the absolute shared library path. Writable contiguous byte buffers, including contiguous NumPy uint8 arrays, are borrowed. Read-only inputs are copied.

```python
import caracal
image = caracal.render(caracal.GRID, 195, 275)
reader = caracal.Detector(275, 275, caracal.GRID)
camera = reader.config.camera
camera.fx = camera.fy = 600
camera.cx = camera.cy = 137
print(reader.detect(memoryview(image))[0].id)
```

**Rust** uses the local crate at `bindings/rust`. Set `CARACAL_LIB_DIR` to the library directory and make it visible to the loader. Run `cargo test --offline --manifest-path bindings/rust/Cargo.toml`. Create `Detector::new(width, height, profile)`, fill `config.camera`, and pass a byte slice, stride and mutable slice of initialized `Detection` values to `detect`.

**Go** uses cgo. Set `CGO_LDFLAGS` to `-L/absolute/library/directory` and run `go test ./...` in `bindings/go`. Create a detector with `caracal.New(width, height, caracal.Grid)`. Its `Detect` method takes grayscale bytes, stride, a `Camera`, physical side and capacity.

**WebAssembly** uses Clang and LLVM 20 plus the header packages `libc++-18-dev-wasm32` and `wasi-libc` on Ubuntu. Run `scripts/build_wasm.sh` and `node bindings/wasm/test_node.mjs`. Serve `build/wasm/caracal.wasm` alongside the JavaScript module. Pass the fetched ArrayBuffer to `await createCaracal(binary)` and call `detect(gray, width, height, options)`. Each instance owns its linear memory.

**Swift** projects can import `Caracal` through the package manifest. Call the C initializers before passing structures across the module boundary.
