# Using Caracal

Start with a matte, flat print and a well-lit grayscale frame. Select the profile you printed and use the same physical side for all markers in one call.

## Install and link

For Python (`pip install purrfec-caracal`) or Rust (`cargo add purrfec-caracal`), prepackaged distributions bundle the C++20 core directly — jump to [Bindings](#bindings). To install the native C/C++ shared library with CMake:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
cmake --install build --prefix /absolute/path/to/caracal
```

Link from CMake (`CMAKE_PREFIX_PATH=/absolute/path/to/caracal`):

```cmake
find_package(caracal 2 REQUIRED)
target_link_libraries(my_reader PRIVATE caracal::caracal)
```

Or query `pkg-config --cflags --libs caracal` after adding `lib/pkgconfig` (or `lib64/pkgconfig`) to `PKG_CONFIG_PATH`, and ensure the shared library is visible to the runtime loader (`tests/consumer.sh build`).

## A complete C99 round trip

The print below is 180 mm across (`20%` of the buffer width is quiet zone). Replace the synthetic buffer and intrinsics with an 8-bit grayscale camera frame and your lens calibration.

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

Reuse the workspace across frames (`1` workspace and output buffer per concurrent call; image, workspace and output memory must not overlap). Supply width and height in `32..16384` and `stride >= width` such that `stride * height` fits a signed 32-bit integer (`caracal_workspace_size` returns `0` for invalid dimensions).

Initialize `caracal_camera_t`, `caracal_config_t`, `caracal_detection_t` (every output slot) and `caracal_render_options_t` with their `*_init` helpers so `abi_version` and `struct_size` are populated. Auxiliary structs (`caracal_workspace_t`, `caracal_pose_options_t`, `caracal_point_t`, `caracal_view_t`, `caracal_rig_marker_t`) are plain C records without `*_init` functions and can be zero-initialized.

## Reading the result

A `CARACAL_OK` return with `count == 0` is a normal miss. To find multiple markers, pass `2..65536` initialized slots as `max_detections`; hits are sorted by ID then top-left corner.

Corners follow the printed square clockwise from top left, with integer coordinates at pixel centers. Camera axes point right (`+X`), down (`+Y`) and forward (`+Z`), mapping object points by `R * x_obj + t` in meters (reflect object `x` first when `mirrored` is set).

Read `rotation`, `translation` and `reproj_err_px` only when `pose_valid` is non-zero. Standard detection measures RMS pixel residual across the four fitted corners (`readout_time_s != 0` and `SC2` use visible measured points). Because extrapolated corners may lie outside the frame, a small residual alone does not verify focal length or `side_m`.

`tier` reports `1` for outer-frame or concentric-ring reads, `2` for the `SC2` mid-range `64 × 64` bullseye micro-field, and `3` for the close-range `256 × 256` bullseye micro-field. `confidence` ranks candidates within a profile; `FAR`, `GRID`, `ARRAY16` and `SC2` also populate `vtc_bits` and `margin`.

## Camera and search options

Set `fx`, `fy`, `cx` and `cy` in pixels at the active frame resolution (`caracal_camera_init` sets unit placeholders). Scale focal lengths when resizing and shift `(cx, cy)` when cropping.

| Camera model | Coefficients and use |
| --- | --- |
| `CARACAL_PINHOLE` | Rectilinear imagery, no lens resampling |
| `CARACAL_BROWN_CONRADY` | Radial `k1, k2, k3` and tangential `p1, p2` |
| `CARACAL_KANNALA_BRANDT` | Equidistant fisheye polynomial `k1..k4` in radians |

Use a calibration that remains one-to-one across the working field of view; pure radial inversion tracks the increasing branch outward from the optical axis. `caracal_undistort_point` maps one sensor pixel back to undistorted pinhole pixel coordinates `(fx * x + cx, fy * y + cy)` and returns `CARACAL_INVALID_ARGUMENT` if the point lies outside the injective domain or fails to converge.

When `CARACAL_FLAG_UNDISTORT` (`16`, enabled by default) is set with a non-pinhole camera, the detector rectifies a virtual pinhole window at `(fx, fy)`. Wide fisheye peripheries can fall outside the centered window; pan the virtual window in pinhole pixels via `cfg.offset_x_px` (`+` right) and `cfg.offset_y_px` (`+` down), while all returned corners and poses stay in raw sensor coordinates.

Default `detect_flags` enable `CARACAL_FLAG_POSE` (`4`), `CARACAL_FLAG_REFINE` (`8`) and `CARACAL_FLAG_UNDISTORT` (`16`). Clear `POSE` for ID/corners only, clear `REFINE` to skip final template fitting, or add `CARACAL_FLAG_FAST` (`32`) to skip secondary recovery passes. Add `CARACAL_FLAG_ALLOW_MIRRORED` (`1`) or `CARACAL_FLAG_ALLOW_INVERTED` (`2`) only when mirrored optics or inverted contrast actually occur.

Enable `CARACAL_FLAG_MOTION_BLUR` (`64`) for shutter-blurred `FAR`, `GRID` or `ARRAY16` frames. It requires no IMU or extra workspace, adding roughly `15%` overhead on sharp `GRID` frames and extra recovery time on blurred candidates; see the [blur benchmarks](BENCHMARKS.md) and [Chapter 2 algorithm](math/02-cshc16-windows-and-vtc.md).

Leave `cfg.backend = CARACAL_AUTO` for normal SIMD dispatch. `caracal_available_backends()` returns a bitmask of supported kernels. `caracal_active_backend(backend)` reports which kernel a request resolves to, returning `CARACAL_AUTO` if an explicit override is unavailable on the host CPU, whereas `caracal_detect` fails closed with `CARACAL_UNSUPPORTED_BACKEND`.

## Printing and logos

Pick a [standard sheet](printables/README.md), a [calibrated SC2 sheet](../targets/README.md), or render custom artwork:

```sh
build/caracal_gen --sheet a4 --profile ARRAY16 --id 195 --side-mm 180 board.svg
build/caracal_gen --profile SC2 --id 27 --side-mm 500 --quiet 0.08 pad.svg
build/caracal_gen --profile SC2 --id 195 --side-mm 4000 --quiet 0.02 helipad_4m.svg
build/caracal_gen --profile GRID --id 42 --pixels 1600 --rect 0.16x0.10 label.pgm
build/caracal_gen --profile FAR --id 17 --circle 0.12 badge.svg
```

Sheet formats (`letter`, `a4`, `a3`, `tabloid`, `pad`) reserve margins for the 100 mm verification bar and reject `--quiet`. Standalone `side_mm` covers the marker including its built-in guard rim; `--quiet` adds extra white margin as a fraction of `side_mm` per edge. Keep synthetic `white < 246` so pixels do not trip the `>= 246` specular-glare filter. For `caracal_render_svg`, query the required size with `buf = NULL, bytes = 0`, allocate, render again and write `required - 1` bytes (omitting the trailing NUL).

For centered cutouts on `FAR` and `GRID` (each axis `<= 0.32`, affecting `<= 16` payload cells), call `caracal_logo_mask` and assign the result to `cfg.erasure_mask`. `ARRAY16` and `SC2` allow small centered cutouts up to `0.125` per axis and return mask `0`.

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

Construct move-only `caracal::detector reader(640, 480)` once, check `reader.status()` after construction, `detect` or `reader.points(cfg, gray, stride, hit, points)`, and pass by reference (compatible with `-fno-exceptions`).

## Bindings

```python
import caracal
image = caracal.render(caracal.GRID, 195, 275)
reader = caracal.Detector(275, 275, caracal.GRID)
camera = reader.config.camera
camera.fx = camera.fy = 600
camera.cx = camera.cy = 137
reader.config.side_m = 0.180
hits = reader.detect(memoryview(image))
if hits:
    points = reader.points(image, hits[0])
    pose = caracal.Geometry().estimate_pose(camera, points)
    print(hits[0].id, pose.reproj_err_px)
```

| Language | Install / Build | Notes |
| --- | --- | --- |
| [Python](../bindings/python/README.md) | `pip install purrfec-caracal` | Bundles native library (`CARACAL_LIBRARY` overrides); zero-copy on writable buffers; includes `Geometry` calibration solvers |
| [Rust](../bindings/rust/README.md) | `purrfec-caracal = "2.0"` | Compiles bundled C++20 offline (or links `CARACAL_LIB_DIR`); safe slice-borrowing `Detector` |
| [Go](../bindings/go) | `CGO_LDFLAGS=-L/lib/dir` | Cgo wrapper (`caracal.New`, `Detect`, `DetectWithOptions`, `Render`) |
| [WebAssembly](../bindings/wasm) | `scripts/build_wasm.sh` | Freestanding SIMD128 + Scalar `.wasm` (`0` host imports) for Node and browsers |
| [Swift](../Package.swift) | Swift Package Manager | Exports the C99 `Caracal` module; call `*_init` helpers before crossing Swift/C |

## Collecting calibration points

Pass the raw grayscale frame, detection and matching config to `caracal_extract_points`. Each `caracal_point_t` pairs marker-centered `(obj_x, obj_y)` in meters (already `x`-reflected if `mirrored`) with raw sensor `(img_x, img_y)` in pixels.

`ARRAY16` yields up to `225` interior saddle intersections and `GRID` up to `49` (`FAR` yields `4` guard corners; `SC2` emits resolved concentric-ring and bullseye micro-field features up to `CARACAL_MAX_POINTS = 7573`). Always calibrate from measured points rather than extrapolated `hit.corners`, and allocate distinct point arrays for every retained view:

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

If a smaller array overflows, `CARACAL_BUFFER_TOO_SMALL` writes the required capacity to `n`. Multi-view jobs (`1..1024` views, stereo pairs, rig markers or robot poses) size scratch via `caracal_calibration_workspace_size(n)`.

## Calibrating a lens

1. Lock focus, resolution and crop. For initial point extraction on wide lenses, seed `fx = fy = width / hfov_rad` and `(cx, cy)` at the image center (`k = p = 0`).
2. Capture at least three views (`>= 4` noncollinear points each) spanning varied distances, two-axis tilts and all four image corners, holding out validation frames.
3. Run `caracal_calibrate` (which solves intrinsics from raw correspondences without using any prior camera guess); on strong fisheye lenses, re-extract points once with the fitted camera:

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

Inspect `fit->flags` bitmask: `CARACAL_WEAK_COVERAGE` (`1`, `< 12` of the 16 `4 × 4` `fov_coverage_mask` cells populated in `cell_counts`), `CARACAL_WEAK_TILT` (`2`, `tilt_span_deg < 15` or `tilt_std_deg < 5`), and `CARACAL_SINGULAR` (`4`, ill-conditioned Fisher/Schur matrix). Check `sigma_fx`, `sigma_fy`, `sigma_cx`, `sigma_cy` (pixels) and `sigma_dist[5]` (`k1, k2, p1, p2, k3` for Brown–Conrady; `k1..k4` for Kannala–Brandt).

## Pose, uncertainty and motion

Call `caracal_estimate_pose(&camera, ws, view, &options, &pose)` (or configure `cfg.pose_options` for `caracal_detect`). Pass `NULL` or zeroed `caracal_pose_options_t` for defaults.

### Planar ambiguity (`pose_ambiguity`)
Ratio of the runner-up planar branch RMS to the winning RMS on common inliers (`>= 1`; `INFINITY` for nonplanar 3D rigs). Values near `1` indicate planar tilt flip sensitivity.

### Tangent covariance (`pose_cov[36]`)
When `covariance_valid` is set, `pose_cov` holds the row-major `6 × 6` covariance for left camera-frame rotation increments `(rx, ry, rz)` in radians and additive translations `(tx, ty, tz)` in meters (diagonal variances at indices `0, 7, 14, 21, 28, 35`, default `sigma_px = 0.25`).

### Temporal branch tracking (`has_prior_pose`)
Copy the last valid `rotation` and `translation` into `prior_rotation` and `prior_translation` with `has_prior_pose = 1` (reset on track loss). Within `0.5 * sigma_px` of the best RMS, the continuous branch is selected and warm-started while `pose_ambiguity` remains prior-independent.

### Rolling shutter (`readout_time_s`)
Set `readout_time_s`, midpoint camera `ang_vel_rad_s[3]` and `lin_vel_m_s[3]` (plus `image_height` on standalone pose/rig calls). Row `v` uses `dt = readout_time_s * (v / image_height - 0.5)`, subtracting `lin_vel * dt` before rotating by `exp(-[ang_vel]_x * dt)`.

## Rigid targets and synchronized cameras

**Multi-marker rigs (`caracal_localize_rig`).** Populate one `caracal_rig_marker_t` per detected marker (`view`, `side_m`, `id`, `profile`, and `marker_to_rig` mapping marker meters to rig meters) and call `caracal_localize_rig(&camera, ws, markers, count, &options, &pose)`. Non-coplanar faces remove planar flip ambiguity algebraically; inspect `matched_markers` and `inliers`.

**Stereo (`caracal_calibrate_stereo`).** From `>= 3` synchronized view pairs of a shared board (disjoint visible patches on `GRID`/`ARRAY16` are supported so long as each camera sees `>= 4` noncollinear points), `caracal_calibrate_stereo(&left, &right, a, b, count, ws, &stereo, boards)` solves `X_cam2 = R_12 * X_cam1 + t_12` along with `baseline_m` and `sigma_baseline_m`.

**Hand-eye (`caracal_calibrate_hand_eye`).** Pass `>= 3` synchronized `gripper_to_base` robot poses and `board_to_camera` vision poses spanning at least two non-parallel rotation axes:

| Mode | Physical setup | Returned `transform` |
| --- | --- | --- |
| `CARACAL_EYE_IN_HAND` | Camera mounted on gripper, board fixed in base frame | Camera to gripper |
| `CARACAL_EYE_TO_HAND` | Camera fixed in base frame, board mounted on gripper | Camera to base |

Verify `rot_err_rad` and `trans_err_m` on held-out robot poses.
