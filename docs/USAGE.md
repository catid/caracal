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

Only use pose and `reproj_err_px` when `pose_valid` is set. This error is the root mean square distance in sensor pixels between the observations and the pose prediction. The ordinary detector uses the four fitted corners. Row compensation uses visible measured points. Occluded corners may be extrapolated. A low residual alone cannot validate a focal length or a physical side.

Tier 1 denotes a coarse or concentric-ring read, tier 2 the SC2 mid-range micro-torus, and tier 3 a fine local lattice. Confidence is a profile-specific ranking signal. FAR, GRID, ARRAY16 and SC2 also populate evidence and margin fields. A zero in an unavailable field carries no quality guarantee.

## Camera and search options

Set both focal lengths and the principal point in pixels at the actual frame resolution. The initializer uses unit focal lengths as placeholders. When resizing, scale the focal lengths and transform pixel centers consistently. Cropping shifts the principal point.

| Camera model | Coefficients and use |
| --- | --- |
| `CARACAL_PINHOLE` | Already rectified imagery, no resampling |
| `CARACAL_BROWN_CONRADY` | Radial `k1`, `k2`, `k3` and tangential `p1`, `p2` |
| `CARACAL_KANNALA_BRANDT` | Fisheye angle polynomial `k1` through `k4` in radians |

Use the model your calibration tool fitted. The calibration must be one-to-one throughout the working view. Restrict queries to that domain. Pure radial point inversion follows the increasing branch from the optical axis. With distortion enabled, the reader samples a pinhole view at the supplied focal lengths. Wide fisheye peripheries can fall outside that view. Shift the search window using `cfg.offset_x_px` and `cfg.offset_y_px` in virtual pinhole pixels. A positive offset looks right or down. Project a raw target center with `caracal_undistort_point` and subtract the frame center to choose offsets. Results remain in the original sensor frame. `caracal_undistort_point` maps one measured pixel back to the pinhole plane and reports failure for a nonconvergent inverse.

The default flags enable pose, refinement and undistortion. Clear `CARACAL_FLAG_POSE` for identification alone. Clear `CARACAL_FLAG_REFINE` to skip optional final fitting. `CARACAL_FLAG_FAST` skips some recovery searches. Add `CARACAL_FLAG_ALLOW_MIRRORED` or `CARACAL_FLAG_ALLOW_INVERTED` only for those capture conditions. Some highly cropped or inverted targets may be missed.

Add `CARACAL_FLAG_MOTION_BLUR` when shutter smear or platform vibration washes out fine cell edges on FAR, GRID or ARRAY16 targets. Without IMU telemetry or extra workspace allocation, the reader subtracts blurred coarse cell bleed, unmixes perimeter pips through an 8 × 8 linear MMSE soft aperture and refines the pose against the decoded template PSF. Sharp frames exit through the normal path with little or no added latency.

Use `CARACAL_AUTO` for normal dispatch. `caracal_available_backends()` reports scoring kernels by bit position. `caracal_active_backend(cfg.backend)` resolves the requested kernel. An unavailable override produces `CARACAL_UNSUPPORTED_BACKEND`. Baseline pixel processing may still use platform instructions such as SSE2.

## Printing and logos

Choose a [prepared page](printables/README.md) or generate one with `build/caracal_gen --sheet a4 --profile ARRAY16 --id 195 --side-mm 180 board.svg`. The other formats are `letter`, `a3`, `tabloid` and `pad`. Sheet mode leaves blank paper around the marker and reserves room for metrology. It rejects an explicit quiet-zone option. Disable printer scaling and measure the 100 mm bar.

```sh
build/caracal_gen --profile M3 --id 27 --side-mm 500 --quiet 0.08 pad.svg
build/caracal_gen --profile SC2 --id 195 --side-mm 4000 --quiet 0.02 helipad_4m.svg
build/caracal_gen --profile GRID --id 42 --pixels 1600 --rect 0.16x0.10 label.pgm
build/caracal_gen --profile FAR --id 17 --circle 0.12 badge.svg
```

The side includes the profile’s own guard and rim. Extra quiet space is a fraction of that side on each edge. Resolution includes the extra space. Raster output uses a 4 × 4 sample grid per pixel. Options `black` and `white` control contrast. Keep synthetic white below 246 to avoid the detector’s saturated-pixel rejection.

For SVG, call `caracal_render_svg` with a null buffer and zero bytes. Allocate the reported byte count, then call again. Save all but the trailing NUL. For raster output, supply at least `pixels` writable bytes per row.

Cutouts are centered. Set both dimensions to the diameter for a circle. For FAR and GRID, call `caracal_logo_mask` and copy the returned bit mask to `cfg.erasure_mask`. At most 16 payload cells may be affected and each dimension is capped at 0.32. ARRAY16, M1, M3 and SC2 allow a small blank area up to 0.125 per dimension and return a zero mask. They rely on neighboring visible cells. Test the final artwork at the intended scale.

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

The method `reader.points(cfg, gray, stride, hit, points)` writes a span of `caracal_point_t` and returns the count. Check `reader.status()` after either call.

## Bindings

**Python** uses only the standard library at runtime. Install `bindings/python` or place it on `PYTHONPATH`. Set `CARACAL_LIBRARY` to the absolute shared library path. Writable contiguous byte buffers, including contiguous NumPy uint8 arrays, are borrowed. Read-only inputs are copied.

```python
import caracal
image = caracal.render(caracal.GRID, 195, 275)
reader = caracal.Detector(275, 275, caracal.GRID)
camera = reader.config.camera
camera.fx = camera.fy = 600
camera.cx = camera.cy = 137
reader.config.side_m = 0.180
hit = reader.detect(memoryview(image))[0]
points = reader.points(image, hit)
pose = caracal.Geometry().estimate_pose(camera, points)
print(hit.id, pose.reproj_err_px)
```

Keep a `geometry = caracal.Geometry(64)` for up to 64 views. Append each frame’s points to a list called `views`. Run `result, poses = geometry.calibrate(caracal.BROWN_CONRADY, width, height, views)` and assign `reader.config.camera = result.camera`. Use `geometry.calibrate_stereo(left_camera, right_camera, left_views, right_views)` for two synchronized lists. The rig and hand-eye methods use `caracal.Transform` values with flat row-major rotations and translations in meters.

**Rust** uses the local crate at `bindings/rust`. Set `CARACAL_LIB_DIR` to the library directory and make it visible to the loader. Run `cargo test --offline --manifest-path bindings/rust/Cargo.toml`. Create `Detector::new(width, height, profile)`, fill `config.camera`, and pass a byte slice, stride and mutable slice of initialized `Detection` values to `detect`. Use `points` with the same image, stride, a detection and a mutable `Point` slice.

**Go** uses cgo. Set `CGO_LDFLAGS` to `-L/absolute/library/directory` and run `go test ./...` in `bindings/go`. Create a detector with `caracal.New(width, height, caracal.Grid)`. Its `Detect` method takes grayscale bytes, stride, a `Camera`, physical side and capacity. Use `DetectWithOptions` and `caracal.Options{Points:true}` to populate each hit’s `Points`. `Render` makes a square test image.

**WebAssembly** uses Clang and LLVM 20 plus the header packages `libc++-18-dev-wasm32` and `wasi-libc` on Ubuntu. Run `scripts/build_wasm.sh` and `node bindings/wasm/test_node.mjs`. Serve `build/wasm/caracal.wasm` alongside the JavaScript module. Pass the fetched ArrayBuffer to `await createCaracal(binary)` and call `detect(gray, width, height, options)`. Use `points: true` to include measured points in each detection, and `prior` to pass a previous result. Each instance owns its linear memory.

**Swift** projects can import `Caracal` through the package manifest. Call the C initializers before passing structures across the module boundary.

## Collecting calibration points

Keep the original grayscale image, the detection and the exact config used for that image. Pass them to `caracal_extract_points`. Each `caracal_point_t` pairs marker-centered `obj_x, obj_y` in meters with `img_x, img_y` in raw pixels. A mirrored hit already has its object x reflected. No extra undistortion is needed.

Use ARRAY16 for up to 225 interior intersections, or GRID for up to 49. Each point goes through its own subpixel contrast check. Cropped and occluded areas can produce fewer points, including zero. The four reported print corners can lie outside the image. Keep only measured points for calibration. FAR provides black guard corners. M1, M3 and SC2 can also contribute visible ring spots or local lattice anchors when sufficiently resolved. Ready-to-print calibrated SC2 sheets with a 100 mm verification bar live under `targets/`.

This C99 helper can run immediately after detection. The view borrows the array. Give each retained view its own point storage and keep every array intact until calibration finishes. Reusing the same buffer for the next capture would overwrite the previous observations.

```c
caracal_status_t collect(const caracal_config_t *cfg, caracal_workspace_t ws,
                         const uint8_t *gray, int w, int h, int stride,
                         const caracal_detection_t *hit,
                         caracal_point_t points[CARACAL_MAX_POINTS],
                         caracal_view_t *view) {
    int n = 0;
    caracal_status_t rc = caracal_extract_points(
        cfg, ws, gray, w, h, stride, hit, points, CARACAL_MAX_POINTS, &n);
    if (rc != CARACAL_OK) return rc;
    view->points = points;
    view->count = n;
    return n >= 4 ? CARACAL_OK : CARACAL_DEGENERATE;
}
```

With smaller buffers, `CARACAL_BUFFER_TOO_SMALL` and the required count allow a retry when the output array is short. The detector workspace covers extraction and single-view pose. For larger jobs use `caracal_calibration_workspace_size(n)`, where n is the number of simultaneous views, pairs, rig markers or robot poses. It accepts 1 to 1,024 and returns zero outside that range.

## Calibrating a lens

1. Fix focus, resolution and digital crop. Start near the optical axis. For a wide lens, start with an approximate equidistant focal length in pixels, image width divided by horizontal field of view in radians. Set the principal point to the image center and start with zero coefficients if unknown.
2. Capture several distances and inclinations about both axes. Move across the frame and into each corner. Keep a few frames separate for validation. Use at least three distinct views with four or more noncollinear points each. More diverse views help separate focal length from depth.
3. With raw points and the chosen model, call the helper below. It takes one view per capture, with up to 65,536 points per view and a million in total. It estimates the lens without an input camera guess. For a heavily distorted lens, re-extract the raw points with the improved camera and repeat.

```c
caracal_status_t fit_camera(int model, int width, int height,
                            const caracal_view_t *views, int n,
                            caracal_config_t *cfg, caracal_calibration_t *fit,
                            caracal_view_result_t *per_view) {
    size_t size = caracal_calibration_workspace_size(n);
    if (!size) return CARACAL_INVALID_ARGUMENT;
    caracal_workspace_t ws = {malloc(size), size};
    if (!ws.data) return CARACAL_BUFFER_TOO_SMALL;
    caracal_status_t rc = caracal_calibrate(
        model, width, height, views, n, ws, fit, per_view);
    free(ws.data);
    if (rc == CARACAL_OK) cfg->camera = fit->camera;
    return rc;
}
```

Pass an array of n pose records for `per_view` or pass `NULL`. Each pose maps the board into camera coordinates. Inspect inlier counts and per-view pixel RMS, then try the returned camera on withheld frames. The robust fit downweights large errors. RMS and coverage use the observations within three pixels.

The 16-bit `fov_coverage_mask` represents four rows of four columns, bit 0 at upper left. Examine `cell_counts` for underrepresented regions. `CARACAL_WEAK_COVERAGE` means fewer than 12 populated cells. `CARACAL_WEAK_TILT` means a tilt span below 15° or a standard deviation below 5°. The yaw, pitch and roll spreads use wrapped deviations about circular means in Z-Y-X order.

Check `sigma_fx`, `sigma_fy`, `sigma_cx` and `sigma_cy` in pixels. `sigma_dist` follows k1, k2, p1, p2, k3 for Brown and k1 through k4 for fisheye. Standard deviations are local estimates conditional on the model, corner noise and surveyed dimensions. If the solve reports degeneracy or nonconvergence, add independent views and review point associations before retrying. Use results only on success.

## Pose, uncertainty and motion

Call `caracal_estimate_pose(&camera, ws, view, &options, &pose)` to fit a plane from measured points. A null options pointer selects defaults. For detection set `cfg.pose_options` directly. Start with zeroed options.

- `pose_ambiguity` is the second planar RMS divided by the best RMS on common inliers. Near 1, either orientation may explain the image. A large ratio favors one branch. A nonplanar rig uses positive infinity for no planar alternative. This value cannot establish that a rig was associated correctly.
- If `covariance_valid` is set, `pose_cov` is a row-major 6 × 6 matrix for camera-axis rotations in radians and additive translations in meters, ordered rx, ry, rz, tx, ty, tz. Use indices 0, 7, 14, 21, 28 and 35 for variances. The default independent per-axis `sigma_px` is 0.25. Correlated errors in extrapolated corners can make this estimate optimistic.
- To follow a known ID, copy its previous valid rotation and translation into `prior_rotation` and `prior_translation`, then set `has_prior_pose = 1`. Clear the prior after a loss or frame change. It supplies a warm start and can select a continuous branch within half a measurement sigma of the best RMS. The ambiguity ratio remains independent of the prior.
- For a top-to-bottom rolling shutter, supply total `readout_time_s`, camera angular velocity `ang_vel_rad_s` and camera linear velocity `lin_vel_m_s` in midpoint camera axes. Set `image_height` for standalone pose and rig calls. Detection fills it automatically. Row v uses `dt = readout_time_s * (v / image_height - 0.5)`. The solver subtracts camera displacement before rotating by the negative angular displacement. The pose refers to the middle row. Zero readout disables compensation. Use synchronized velocities expressed at the camera center.

## Rigid targets and synchronized cameras

**Several markers on one body.** Associate detections by profile, ID and known placement. Extract points with the physical side of each marker. Fill one `caracal_rig_marker_t` per observed marker with its points, measured side, ID, profile and `marker_to_rig` transform. This maps marker-centered meters into the common rig frame. Both flat boards and angled faces are supported.

Call `caracal_localize_rig(&camera, ws, markers, count, &options, &pose)`. The pose maps rig to camera. Check `matched_markers` and `inliers`. A partly visible face can contribute even a single point when other observations constrain the pose. Use a wide spatial distribution and multiple faces where possible.

**Stereo.** Calibrate both cameras first. Collect three or more synchronized pairs in two arrays of views. Use the same physical board and coordinate frame on each side. Keep separate point counts and orderings. A common point need never appear in both cameras. Each camera still needs a decodable region with at least four noncollinear measurements.

Call `caracal_calibrate_stereo(&left, &right, a, b, count, ws, &stereo, boards)`. The last argument accepts an array of count board poses in camera 1 or `NULL`. The result uses `X_cam2 = R_12 * X_cam1 + t_12`. Check each camera’s RMS and the baseline and its standard deviation in meters. For more cameras, solve each against the reference. Compose transforms in application order, applying the rightmost transform first.

**Hand-eye.** Record synchronized absolute `gripper_to_base` poses from the robot and `board_to_camera` poses from vision. Pass gripper-to-base poses in both modes. The solver handles any inversion internally. Use meters and at least three samples with rotation around different axes. Avoid relying on exact half-turns. Pass both arrays to `caracal_calibrate_hand_eye(mode, robot, board, count, ws, &result)`.

| Mode | What stays fixed | Returned transform |
| --- | --- | --- |
| `CARACAL_EYE_IN_HAND` | Camera on gripper, board fixed in base frame | Camera to gripper |
| `CARACAL_EYE_TO_HAND` | Camera fixed in base frame, board on gripper | Camera to base |

Check `rot_err_rad` and `trans_err_m` independently. The covariance is a local approximation from relative motions. Consecutive observations can share measurement errors. Verify the result on separate robot poses.
