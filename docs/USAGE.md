# How to use Caracal

Try the [browser marker scanner](https://purrfec.com/demo/) with a synthetic scene or your webcam. The [camera calibrator](https://purrfec.com/calibrate/) fits a lens from several views of a GRID or ARRAY16 print.

Start with a 180 mm GRID marker, ID 195. The program below makes a grayscale image, detects the print and measures the crossings inside it. You can run it before connecting a camera.

[First read](#1-how-do-i-read-a-marker-in-c) · [Camera input](#2-what-changes-with-a-camera) · [Prints](#3-what-size-should-i-print) · [Monochrome XR](#how-do-i-print-and-track-a-monochrome-xr-marker) · [Data tags](#how-do-i-print-and-decode-an-optical-data-tag) · [Pose](#4-which-points-should-i-use-for-pose) · [Calibration](#5-how-do-i-calibrate-a-camera) · [Rigs and robots](#6-how-do-i-combine-coordinate-frames) · [Bindings](#7-which-language-interface-should-i-use) · [Troubleshooting](#8-what-if-i-get-no-result)

## Tracking a camera stream

Use one stream per camera and family. A `caracal_image_t` carries one plane for `GRAY8`, `RGB24`, `BGR24`, `RGBA32` or `BGRA32`, two for `NV12` or `NV21`, and three for `I420`. Set byte strides for all used planes. See [camera integration](INTEGRATION.md) for capture examples.

The stream retains identities and evidence inside a 64-byte-aligned workspace. A call borrows its image until it returns. No destructor is needed in C. The C++ stream resets tracking state on destruction. A moved-from stream releases its reference. Keep the arena at a stable address and give each concurrent reader its own storage.

| Prints in view | C prefix | C++20 wrapper | Result |
| --- | --- | --- | --- |
| FAR, GRID, ARRAY16 or SC2 | `caracal_video_` | `caracal::position_stream` | `caracal_detection_t` |
| XR anchors | `caracal_xr_video_` | `caracal::xr_stream` | `caracal_xr_video_detection_t` |
| Data tags | `caracal_data_video_` | `caracal::data_stream` | `caracal_data_video_detection_t` |

The following C99 example passes camera planes directly to the stream. Supply calibrated intrinsics, an arena sized from the configured limits, and eight output entries. Call `open_stream` once and `next_frame` for each capture.

```c
#include <caracal/caracal.h>

caracal_status_t open_stream(caracal_camera_t camera, void *arena, size_t bytes,
                             caracal_data_video_t **stream) {
    caracal_data_video_config_t cfg;
    caracal_data_video_config_init(&cfg);
    cfg.detector.camera = camera;
    cfg.max_width = 1920;
    cfg.max_height = 1080;
    cfg.max_tracks = 8;
    size_t need = caracal_data_video_workspace_size(&cfg);
    if (!need) return CARACAL_INVALID_ARGUMENT;
    if (bytes < need) return CARACAL_BUFFER_TOO_SMALL;
    return caracal_data_video_init(&cfg, arena, bytes, stream);
}

caracal_status_t next_frame(caracal_data_video_t *stream,
                            const uint8_t *y, size_t pitch_y,
                            const uint8_t *uv, size_t pitch_uv,
                            caracal_data_video_detection_t out[8], int *count) {
    caracal_image_t view = { .format = CARACAL_PIXFMT_NV12,
        .width = 1920, .height = 1080, .data = y, .stride_bytes = pitch_y,
        .uv_data = uv, .uv_stride_bytes = pitch_uv };
    return caracal_data_video_push(stream, &view, out, 8, count);
}
```

For an OpenCV BGR frame set `format` to `CARACAL_PIXFMT_BGR24`, `data` to `mat.data`, `stride_bytes` to `mat.step[0]` and clear unused plane fields. For a browser canvas use `RGBA32`. Packed alternatives include `RGB24`, `BGRA32` and `GRAY8`. The reader ignores alpha and converts packed color to luma in its workspace. [SIMD conversion](../simd_details.md#how-do-packed-camera-pixels-become-luma) supports AVX2, NEON and WASM SIMD128.

NV12 stores UV pairs, NV21 stores VU pairs and I420 stores U and V in `uv_data` and `v_data`. Each 4:2:0 format requires even dimensions and separate plane spans. If the camera provides only a reliable luma plane, use that plane as `GRAY8`.

Set the detector profile or print, physical size and tenant before the size query. The video minimum is 64 × 64. Choose 1–64 tracks. A successful push returns at most the output capacity, in slot order. Zero capacity with a null output advances the stream. Stable IDs start at one. An unseen track expires after more than `max_missed_frames` misses. A new marker can reuse a missed slot sooner. A missed acquisition clears Data combining history immediately. `age_frames` counts elapsed pushes from the first association. A discontinuity or size change clears all tracks.

Each XR result keeps its current measurement in `anchor`. Use `stabilized_pose` and `stabilized_corners` to draw an overlay. The filter follows motion of at least 1.85 pixels RMS directly. It restarts after a missed frame. Calibration and reprojection should use the raw measurement.

Use `caracal_video_push_with_meta`, `caracal_xr_video_push_with_meta` or `caracal_data_video_push_with_meta` with a zero-initialized `caracal_frame_meta_t` to update the camera or motion estimate for one frame. Set `has_camera` or `has_pose_options` with the corresponding value. `timestamp_us` is informational. Set `CARACAL_FRAME_DISCONTINUITY` after seeking or switching cameras, or call `reset`. A Data result always has verified bytes. Check `pose_valid` before reading `pose`. `payload_changed` compares with the last verified bytes on that track, even on a push whose output was truncated. `source` identifies a current frame, fused observations, a prefix before a tear or a stitched display update. `max_verify_calls` bounds the total verification callbacks for that track on one push.

## 1. How do I read a marker in C?

The public interface is [C99](../include/caracal/caracal.h). Building the library from source requires CMake 3.22 or later and a C++20 compiler. Run these commands from the repository root.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
```

Save this as `read.c`. It uses one output entry and enough point storage for GRID. In a camera loop, allocate scratch once and keep it until the last frame has been processed.

```c
#include <caracal/caracal.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    enum { n = 275 };
    static uint8_t gray[n * n];
    caracal_render_options_t art;
    caracal_render_options_init(&art);
    art.profile = CARACAL_GRID;
    art.id = 195;
    art.pixels = n;
    art.side_mm = 180;
    caracal_status_t rc = caracal_render_gray(&art, gray, n, sizeof gray);
    if (rc != CARACAL_OK) {
        fprintf(stderr, "%s\n", caracal_status_string(rc));
        return 1;
    }

    caracal_config_t cfg;
    caracal_config_init(&cfg);
    cfg.profile = art.profile;
    cfg.side_m = art.side_mm / 1000.0;
    cfg.camera.fx = cfg.camera.fy = 600;
    cfg.camera.cx = cfg.camera.cy = (n - 1) / 2.0;

    size_t bytes = caracal_workspace_size(n, n);
    if (!bytes) return 1;
    caracal_image_t image = { .format = CARACAL_PIXFMT_GRAY8, .width = n,
                              .height = n, .data = gray, .stride_bytes = n };
    caracal_workspace_t ws = {malloc(bytes), bytes};
    if (!ws.data) return 1;

    caracal_detection_t hit;
    caracal_detection_init(&hit);
    int count = 0;
    rc = caracal_detect(&cfg, ws, &image, &hit, 1, &count);
    int ok = 0;
    if (rc == CARACAL_OK && count == 1) {
        printf("ID %d\n", hit.id);
        if (hit.pose_valid)
            printf("Depth %.3f m\n", hit.translation[2]);

        caracal_point_t points[49];
        int used = 0;
        rc = caracal_extract_points(&cfg, ws, &image,
                                    &hit, points, 49, &used);
        if (rc == CARACAL_OK) {
            printf("%d measured points\n", used);
            ok = hit.id == 195 && hit.pose_valid && used == 49;
        }
    } else if (rc == CARACAL_OK) {
        puts("No marker found");
    }
    if (rc != CARACAL_OK)
        fprintf(stderr, "%s\n", caracal_status_string(rc));
    free(ws.data);
    return ok ? 0 : 1;
}
```

On Linux, build and run it in the same directory.

```sh
cc -std=c99 -Wall -Wextra -Iinclude read.c -Lbuild -lcaracal -o read
LD_LIBRARY_PATH=build ./read
```

```text
ID 195
Depth 0.491 m
49 measured points
```

The image is 275 px across. The default extra margin is ⅛ of the marker side on each edge, so the marker spans 275 / 1.25 = 220 px. A front-facing print at that scale gives a depth of 600 × 0.180 / 220 ≈ **0.491 m**.

<details>
<summary>How do I install and link from another project?</summary>

Install under a prefix you can write to. Pass that prefix to your application's CMake configure step via `CMAKE_PREFIX_PATH`.

```sh
cmake --install build --prefix /absolute/path/to/caracal
```

After creating your application target, add

```cmake
find_package(caracal REQUIRED)
target_link_libraries(my_reader PRIVATE caracal::caracal)
```

The install also supplies `caracal.pc`. Add the prefix's `lib/pkgconfig` or `lib64/pkgconfig` directory to `PKG_CONFIG_PATH` and run `pkg-config --cflags --libs caracal`. Make the shared library visible to the runtime loader.

The default top-level build is static unless `BUILD_SHARED_LIBS` is enabled. All six marker families ship in one `libcaracal`. The [consumer test](../tests/consumer.sh) checks the installed interface.

```sh
tests/consumer.sh build
```

</details>

## 2. What changes with a camera?

Replace the generated image with a top-down camera view. Supply each row stride in bytes. Set the profile you printed, the measured side in meters and the intrinsics for that exact frame.

For `caracal_detect` the defaults are FAR, 0.100 m and a pinhole camera with unit focal lengths. Supply real focal lengths for pose. For `CARACAL_XR_ANCHOR`, use [`caracal_xr_detect`](#how-do-i-print-and-track-a-monochrome-xr-marker). For 16, 32 or 64-byte printable data tags, use [`caracal_data_detect`](#how-do-i-print-and-decode-an-optical-data-tag).

| Input to `caracal_detect` | Requirement |
| --- | --- |
| `width` and `height` | Each 32–16,384 pixels |
| `stride_bytes` | Row length in bytes, at least the number of active bytes per row, with `stride_bytes * height` at most `INT32_MAX` |
| `data` | Readable through byte `(height - 1) * stride_bytes + active_row_bytes - 1` |
| `side_m` | Positive and at most 1,000,000 m. One size per call. |
| `max_detections` | 1–65,536 initialized output records |
| Workspace | At least `caracal_workspace_size(width, height)` bytes. A zero size means the request can't be used. |

Use disjoint buffers for the image, workspace and outputs. The workspace can be unaligned.

A single reader can reuse it across sequential calls. Give concurrent calls separate workspaces and output storage.

<details>
<summary>How much memory should I reserve?</summary>

These are example workspace queries on 64-bit Linux. Query the library you ship, especially when changing resolution. The count excludes the image and the result array.

| Frame | Scratch in bytes |
| --- | ---: |
| 275 × 275 | 2,656,363 |
| 640 × 480 | 7,209,348 |
| 1920 × 1080 | 19,602,148 |

A `caracal_detection_t` occupies 4,200 bytes on this build. For 64 results that's 268,800 bytes.

Allocate large buffers outside small thread stacks. See the [layout checks](../abi/layout.c) for sizes and offsets.

Use `caracal_config_init` for a config and `caracal_camera_init` for a separate camera. The config initializer already initializes its camera.

Initialize **every** result entry with `caracal_detection_init` and artwork with `caracal_render_options_init`. These functions set the ABI header and defaults.

`caracal_abi_version()` returns `CARACAL_ABI_VERSION` (`1`). The Linux and Android [export map](../src/caracal.map) exposes all 61 functions (27 fiducial and calibration functions, eight monochrome XR functions, eight printable data-tag functions and 18 video functions) under the single unified `CARACAL_1.0` version node.

</details>

### Which lens settings should I use?

Set `fx`, `fy`, `cx` and `cy` in pixels. Pixel centers have integer coordinates.

The center of a 640 × 480 image is (319.5, 239.5). A calibrated principal point can be elsewhere.

| `cfg.camera.model` | Coefficients in normalized coordinates |
| --- | --- |
| `CARACAL_PINHOLE` | None |
| `CARACAL_BROWN_CONRADY` | Radial `k1, k2, k3` and tangential `p1, p2` |
| `CARACAL_KANNALA_BRANDT` | Angle polynomial `k1, k2, k3, k4` with the angle in radians |

Detection and point extraction return `CARACAL_INVALID_ARGUMENT` for inputs outside these limits. Use finite values, including for unused lens coefficients.

| Input | Accepted range |
| --- | --- |
| `fx`, `fy` | 0.001 to 10⁸ px inclusive |
| `cx`, `cy` | Absolute value at most 10⁸ px |
| `k1` through `k4`, `p1`, `p2` | Absolute value at most 100 each |
| `offset_x_px`, `offset_y_px` | Absolute value strictly below 10⁷ px |
| `pose_options.sigma_px` | `0 <= sigma_px < 10000`. Zero selects 0.25 px. |
| `pose_options.readout_time_s` | 0 to 1 s inclusive |
| Velocities when readout is positive | Vector lengths strictly below 10⁴ rad/s for `ang_vel_rad_s` and 10⁵ m/s for `lin_vel_m_s` |

For an image cropped at (x₀, y₀), subtract that offset from the principal point. If you resize with aligned pixel boundaries, multiply each focal length by its axis scale and use `c_new = (c_input + 0.5) * scale - 0.5`. Match the actual resampler's center convention.

With `CARACAL_FLAG_UNDISTORT` enabled, the detector can search a rectified pinhole image. Clearing the flag makes it treat the input as pinhole. If you've already rectified your image, provide the pinhole intrinsics of that image.

<details>
<summary>How can I reach the edge of a fisheye image?</summary>

A pinhole window with the same focal lengths and resolution may miss part of the original field. Set `offset_x_px` and `offset_y_px` on the config to move the search window in **pinhole pixels**. Positive x moves right and positive y moves down.

This changes which rays are sampled. Keep the original sensor intrinsics.

For a single sensor pixel, `caracal_undistort_point` returns a pinhole **pixel** under the same intrinsics. Subtract the principal point and divide by the focal lengths to get a normalized ray. The call can return `CARACAL_INVALID_ARGUMENT` if the lens can't be inverted there.

A Kannala–Brandt model with zero coefficients is equidistant. It still bends straight lines away from the image center. See [lens projection and inversion](math/03-distortion-pose-and-rig.md#what-does-each-lens-model-predict).

</details>

### Which options should I turn on?

The default `detect_flags` combine `CARACAL_FLAG_POSE`, `CARACAL_FLAG_REFINE` and `CARACAL_FLAG_UNDISTORT`. Add options with `|=` to keep those defaults.

| Flag | Effect |
| --- | --- |
| `CARACAL_FLAG_POSE` | Request a metric pose. Clear it for ID and image geometry only. |
| `CARACAL_FLAG_REFINE` | Enable additional alignment fits on FAR, GRID and ARRAY16. SC2 has its own correspondence refinement. |
| `CARACAL_FLAG_UNDISTORT` | Apply the selected lens model when searching a distorted image |
| `CARACAL_FLAG_ALLOW_MIRRORED` | Permit a left-right reflection |
| `CARACAL_FLAG_ALLOW_INVERTED` | Permit reversed light and dark |
| `CARACAL_FLAG_FAST` | Skip some fallback searches, including a brightness correction retry after a miss on FAR, GRID and ARRAY16 |
| `CARACAL_FLAG_MOTION_BLUR` | Try exposure blur recovery for FAR, GRID and ARRAY16 without an IMU |

Enable reflection and inversion when the optics or print require them. Extra hypotheses can change acceptance thresholds. The [motion tests](BENCHMARKS.md#when-does-blur-recovery-help) show how the blur option affects runtime and pose accuracy.

Leave `cfg.backend = CARACAL_AUTO` for normal operation. `caracal_active_backend(CARACAL_AUTO)` resolves the scoring kernel. Use `caracal_backend_name` to log it.

A specific unavailable backend makes detection return `CARACAL_UNSUPPORTED_BACKEND`. [How dispatch works](../simd_details.md#4-which-backend-will-my-program-use)

### How do I read multiple results?

Pass an array of initialized `caracal_detection_t` records. A successful call with `count == 0` is a normal miss. Only the first `count` entries are results.

Use `capacity = 1` for a single result. With `capacity > 1`, ARRAY16 can mask regions it has already found and search again while space remains. The detector sorts retained results by ID, then by the first printed corner's x and y. The first result can differ from a single-result search and needn't have the highest score.

Two separated copies of the same ID can both appear. If the array fills, rerun with a larger capacity when you need more.

| Field | How to use it |
| --- | --- |
| `id`, `profile` | Identify the design. An ID alone doesn't identify a physical copy. |
| `corners[8]` | Four x, y pairs in print order, starting at the print's top left, then top right, bottom right, bottom left |
| `mirrored`, `inverted` | A reflected image, reversed contrast, or both |
| `mesh_count`, `mesh_xy` | Up to 225 image positions retained during detection |
| `board_h[8]` | Decoded warp from centered print coordinates in side units. See [coordinate limits](math/03-distortion-pose-and-rig.md#which-coordinates-belong-together). |
| `pose_valid` | Check before using `rotation`, `translation`, `reproj_err_px` or `pose_ambiguity` |
| `covariance_valid` | Check separately before using `pose_cov` |

**SC2 extreme close-ups.** With lens correction enabled and no angular rolling-shutter prewarp, the detector checks the projected pinhole corners. If any x differs from `cx` or any y differs from `cy` by more than `6 × max(fx, fy)` pixels, all four `corners` stay in pinhole coordinates. The mesh still maps to the sensor. Use `caracal_extract_points` for visible sensor measurements. [Which coordinates belong together?](math/03-distortion-pose-and-rig.md#which-coordinates-belong-together)

A correct ID can survive an unsuccessful pose fit. Clearing the pose flag also leaves the metric pose unavailable. Keep ID and image geometry if they're useful to your application.

<details>
<summary>Can I compare scores or tiers across profiles?</summary>

For FAR, GRID and ARRAY16, `tier` is 3 when the detector retained a mesh and 1 otherwise. `confidence` copies `vtc_bits`. `margin` measures separation on the relevant reader's scale.

SC2 uses tier 1 for frame or ring reads, 2 for medium bullseyes and 3 for fine bullseyes. It puts the same score in `confidence`, `vtc_bits` and `margin`. That score is ten times a ratio for the frame or a score difference for the dots.

These numbers aren't probabilities. Check distributions on your own positives and negatives before choosing a threshold. Keep the profile and type of read with the score.

</details>

## 3. What size should I print?

Pick a [standard sheet](printables/README.md) or an [SC2 target](../targets/README.md). Print at actual size, disable automatic scaling and measure the 100 mm bar. Use a matte, flat backing.

For a custom FAR, GRID, ARRAY16 or SC2 ID, use the [generator](../tools/caracal_gen.cpp). The file extension selects SVG or binary PGM. Put the destination last. For [XR artwork](#how-do-i-print-and-track-a-monochrome-xr-marker) or [printable data tags](#how-do-i-print-and-decode-an-optical-data-tag), use their dedicated render functions.

```sh
build/caracal_gen --sheet a4 --profile ARRAY16 --id 195 --side-mm 180 board.svg
build/caracal_gen --profile GRID --id 42 --pixels 1600 --rect 0.16x0.10 label.pgm
build/caracal_gen --profile FAR --id 17 --circle 0.12 badge.svg
build/caracal_gen --sheet pad --profile SC2 --id 195 --side-mm 450 pad.svg
build/caracal_gen --profile SC2 --id 27 --side-mm 4000 --quiet 0.02 large.svg
```

| Quantity | Meaning |
| --- | --- |
| `--side-mm` or `side_mm` | Whole marker including its built-in rim, 0.001–100,000 mm. Default 100 mm. |
| `--quiet` or `quiet` | Additional light margin per edge as a fraction of the side, 0–1. Default 0.125. |
| `--pixels` or `pixels` | Raster width **including** the extra margin, 16–16,384. The C initializer and CLI default to 1,024 px. Python and JavaScript default to 512 px. |
| `cfg.side_m` | Physical marker side in meters, excluding that extra margin |

A standalone 100 mm print with the default margin makes a **125 mm** SVG. On a sheet, the page supplies the extra space.

`--sheet` accepts `letter`, `a4`, `a3`, `tabloid` and `pad`, requires SVG and rejects an explicit `--quiet`. The marker must fit within the page width minus 10 mm and height minus 44 mm.

For SC2, **generate the SVG at the final print size**. The renderer omits a field whose small address dots would be less than 0.10 mm across. The first whole-millimeter marker sides that include the medium and fine fields are **113 mm** and **1,235 mm**, respectively, excluding the margin. Enlarging a smaller SVG can't restore omitted dots.

The 450 mm marker on the 500 mm pad has the medium field. The 4 m marker has both.

### Can I leave room for a logo?

The generator leaves a light area at the center. Use `--rect WxH` or `--circle diameter` with dimensions in fractions of the whole marker side. At the C interface set both circle dimensions to the diameter.

| Profile | ID range | Maximum cutout per axis | `cfg.erasure_mask` |
| --- | --- | ---: | --- |
| FAR and GRID | 0–3663 | 0.32 | At most 16 affected body cells |
| ARRAY16 and SC2 | 0–4095 | 0.125 | Must be zero |

For a generated FAR or GRID cutout, pass the same render options to `caracal_logo_mask` and copy its result into `cfg.erasure_mask`. The mask tells the reader which body cells to ignore. It doesn't reserve space in a print by itself.

```c
#include <caracal/caracal.h>

caracal_status_t set_cutout(caracal_render_options_t *art, caracal_config_t *cfg) {
    art->logo = CARACAL_LOGO_RECT;
    art->logo_width = 0.16;
    art->logo_height = 0.10;
    uint64_t mask;
    caracal_status_t rc = caracal_logo_mask(art, &mask);
    if (rc == CARACAL_OK) cfg->erasure_mask = mask;
    return rc;
}
```

Use initialized GRID options and config. Check for `CARACAL_OK` before rendering or detecting. For ID 195 this rectangle covers the center four cells, giving `0x0000001818000000`.

Bit `x + 8*y` refers to the original upright print. An asymmetric mask rotates with the print. Glare belongs to the image and moves independently.

**For a GRID crop, leave `erasure_mask` at zero.** A nonzero mask skips the [ordinary interior search](../src/caracal/detect.cpp), so keep the frame visible for a [masked read](math/01-d4-codebook-and-fwht.md#what-if-part-of-the-print-is-missing).

<details>
<summary>How do I generate artwork in memory or score cells directly?</summary>

`caracal_render_gray` writes one byte per pixel, using 4 × 4 subpixel samples. The initialized levels are black 12 and white 235.

The renderer accepts `0 ≤ black < white ≤ 255`. Some detection paths treat values of 246 and above as highlights.

For SVG, call `caracal_render_svg(&art, NULL, 0, &required)`. Check the status, allocate `required` bytes and call again with the buffer and size.

Write `required - 1` bytes to a file. The count includes a trailing NUL.

`caracal_ink(profile, id, 0, u, v)` samples one point in the ideal design. Both axes range from −0.5 through +0.5. It returns 1 for light, 0 for dark or −1 for invalid input.

Width 0 selects the standard design. `caracal_print_width` gives 12 for FAR, 11 for GRID and 16 for ARRAY16 and SC2. SC2's 16 is a convention.

`caracal_score` takes 64 signed bytes for the FAR or GRID body colors. Positive votes favor light. The call returns 0 on success or −1 on error.

A winning word alone doesn't establish a detection. [Try four votes by hand](../codec_details.md)

</details>

### How do I print and track a monochrome XR marker?

Use `CARACAL_XR_ANCHOR` with the `caracal_xr_*` functions. It is the only value of `caracal_xr_profile_t`. Its numeric value also means `CARACAL_GRID` in `caracal_profile_t`, so passing it to `caracal_detect` selects GRID.

Try the same example in [Python](../bindings/python/README.md#how-do-i-print-and-track-a-monochrome-xr-marker), [Rust](../bindings/rust/README.md#how-do-i-print-and-track-a-monochrome-xr-marker), [Go](../bindings/go/README.md#how-do-i-print-and-track-a-monochrome-xr-marker) or [JavaScript](../bindings/wasm/README.md#how-do-i-print-and-track-a-monochrome-xr-marker).

Store the **15-bit ID** (0–32767) little-endian in the first two bytes of `payload[16]`. Leave the high bit of byte 1 and bytes 2–15 zero.

**Measure `side_m` across the 16 × 16 borderless square.** The one-cell white margin on each edge brings the printed grid to 18 × 18 cells. Exclude that margin from `side_m`.

#### Choose a tenant and key

Initialize a standalone `caracal_xr_print_t` with `caracal_xr_print_init(&marker)`. Defaults are Anchor, 0.100 m, tenant 0 and public mode. `caracal_xr_config_init(&cfg)` initializes `cfg.marker` the same way, initializes `cfg.camera` and selects `CARACAL_AUTO`. To reuse a print description, assign `cfg.marker = marker`.

The 40-bit SipHash-2-4 check covers the print type, payload length, 32-bit `tenant` and payload. Use the same `tenant`, `key_mode` and `key` on the printer and reader. Choose a mode from `caracal_xr_key_mode_t`.

- **`CARACAL_XR_PUBLIC`** uses a reproducible check anyone can generate. Leave all 16 bytes of `key` zero.
- **`CARACAL_XR_SECRET`** uses a private tenant key. Set `key_mode` and supply all 16 bytes. The library rejects the all-zero key and its built-in public key. Copying a valid print also copies its check.

#### Render, read and reuse a pose

Save this as `xr.c`. It renders Anchor ID 195 and reads the same image twice so you can compare cold acquisition with tracking.

```c
#include <caracal/caracal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void) {
    enum { n = 18 * 16 };
    static uint8_t gray[n * n];
    const uint8_t payload[16] = {195};
    caracal_xr_config_t cfg;
    caracal_xr_config_init(&cfg);
    cfg.marker.print = CARACAL_XR_ANCHOR;
    cfg.marker.side_m = 0.140;
    cfg.camera.fx = cfg.camera.fy = 1400;
    cfg.camera.cx = cfg.camera.cy = (n - 1) / 2.0;

    caracal_status_t rc = caracal_xr_render_gray(
        &cfg.marker, payload, n, gray, n, sizeof gray);
    if (rc != CARACAL_OK) return 1;
    size_t bytes = caracal_xr_workspace_size(n, n);
    if (!bytes) return 1;
    caracal_image_t image = { .format = CARACAL_PIXFMT_GRAY8, .width = n,
                              .height = n, .data = gray, .stride_bytes = n };
    caracal_workspace_t ws = {malloc(bytes), bytes};
    if (!ws.data) return 1;

    caracal_xr_detection_t hit;
    caracal_xr_detection_init(&hit);
    int count = 0, reads = 0;
    for (; reads < 2; ++reads) {
        rc = caracal_xr_detect(&cfg, ws, &image, &hit, &count);
        if (rc != CARACAL_OK || count != 1) break;
        if (memcmp(hit.payload, payload, sizeof payload)) break;
        printf("%s depth %.3f m\n", reads ? "Tracked" : "Cold",
               hit.pose.pose.translation[2]);
        caracal_pose_options_t *o = &cfg.pose_options;
        memcpy(o->seed_rotation, hit.pose.pose.rotation, sizeof o->seed_rotation);
        memcpy(o->seed_translation, hit.pose.pose.translation, sizeof o->seed_translation);
        o->has_seed_pose = 1;
    }
    free(ws.data);
    return reads == 2 ? 0 : 1;
}
```

With the [shared build](#1-how-do-i-read-a-marker-in-c) on Linux, run

```sh
cc -std=c99 -Wall -Wextra -Iinclude xr.c -Lbuild -lcaracal -o xr
LD_LIBRARY_PATH=build ./xr
```

Both reads should give about **0.766 m**. The image is 288 px across, including the margin. The measured square spans 256 px, so the depth is `1400 × 0.140 / 256` meters.

For a live stream, supply a calibrated [camera](#which-lens-settings-should-i-use) and the next grayscale frame. Set `cfg.pose_options.has_seed_pose = 1` with a valid rotation and translation. The reader tries tracking first and can fall back to cold acquisition while checks remain. Compare the returned payload to associate the marker across frames and clear the seed if you lose it.

For rolling shutter, supply [readout and motion](#4-which-points-should-i-use-for-pose) and leave `image_height` zero or set it to the frame height.

#### How do I export the artwork?

For the calls below, take `caracal_xr_print_t marker = cfg.marker` from the example. Use `int cells` for the grid query and `size_t required` for SVG. Check for `CARACAL_OK` after every call, including size queries.

| Function | Buffer contract |
| --- | --- |
| `caracal_xr_encode_grid(&marker, payload, NULL, 0, &cells)` | Query the padded side. Repeat with a buffer of `cells * cells` bytes. Each row-major byte is 1 for ink or 0 for paper. |
| `caracal_xr_render_gray(&marker, payload, pixels, gray, stride, bytes)` | Use an integer pitch of at least 12 px per padded cell. Set `pixels = cells * pitch`, at most 16,384. Use `stride >= pixels` with `stride * pixels <= INT32_MAX`. Allow at least `(pixels - 1) * stride + pixels` bytes. Ink is 0 and paper is 255. |
| `caracal_xr_render_svg(&marker, payload, NULL, 0, &required)` | Repeat with a buffer of `required` bytes. Write `required - 1` bytes to the SVG file, omitting the trailing NUL. The 140 mm Anchor above makes a 157.5 mm square with its margin. |

#### What does an XR detection contain?

Use one `caracal_xr_detection_t` initialized by `caracal_xr_detection_init` and one reusable, possibly unaligned workspace per concurrent call. Obtain the size from `caracal_xr_workspace_size(width, height)`. Zero means invalid dimensions or size. The [image dimensions and stride rules](#2-what-changes-with-a-camera) apply here too. Keep the config, image, workspace, result and count disjoint.

**Read the output only on `CARACAL_OK` with `count == 1`.** A successful miss sets `count` to zero and leaves the output untouched, so it can still hold a pose from another frame.

| Field | Meaning |
| --- | --- |
| `print`, `tenant`, `payload_bits`, `payload[16]` | `CARACAL_XR_ANCHOR`, the selected tenant, 15 payload bits and the recovered little-endian ID |
| `visible[30]`, `visible_cells` | Bits 0–159 of the mask, low bit first, flag coded cells with nonzero evidence in encoder order. The count excludes the 96 fixed cells and the margin. |
| `hard_errors`, `tests` | Disagreements on visible coded cells and exact 40-bit checks attempted across the call. The [fixed decoder limits](../src/caracal_xr/codec.hpp) are `kMaxErrors = 4` per candidate and `kMaxChecks = 64` per call. |
| `pose` | A `caracal_pose_t`. Read the marker-to-camera transform from `pose.pose`, the reprojection RMS from `pose.reproj_err_px` and the 6 × 6 covariance from `pose.pose_cov` when `pose.covariance_valid` is set. |
| `points[64]`, `point_count` | The first `point_count` entries pair marker meters with raw sensor pixels. The XR reader supplies 6–64 observations directly. |
| `corners[8]`, `extrapolated_mask` | Projected top-left, top-right, bottom-right and bottom-left corners of the measured square. Bit `i` marks a projected corner. All four bits are set, even for a clear print. |

[How XR recovers a covered print](../codec_details.md#7-how-does-monochrome-xr-read-a-covered-marker) · [Camera results and timings](BENCHMARKS.md#monochrome-xr--2d-toroidal-ztcc-32-benchmarks)

### How do I print and decode an optical data tag?

Choose `CARACAL_DATA_16B`, `CARACAL_DATA_32B` or `CARACAL_DATA_64B` to print 16, 32 or 64 bytes on paper. The `caracal_data_*` functions can recover the payload and estimate the marker’s pose. [Bobcat](https://github.com/catid/bobcat) handles error correction, spatial 2 × 2 glare conditioning and the 40-bit SipHash-2-4 check. In public mode anyone can generate that check.

Use the same Bobcat 2.0.0 source for printing and reading. CMake fetches the revision pinned by [`CARACAL_BOBCAT_TAG`](../CMakeLists.txt) by default. For an offline build, set `CARACAL_BOBCAT_DIR` to its absolute path or pass `-DCARACAL_BOBCAT_DIR=/path/to/bobcat`. Use `BOBCAT_MAX_BLOCK=2048`. For SwiftPM, [prepare the local dependency](INTEGRATION.md#swift-package-manager) before resolving the package.

If a parent supplies `bobcat::bobcat`, run the Linux [`data_bobcat` test](../tests/data_bobcat.cpp) to check the printed grids and wire fingerprints. A matching ABI alone cannot establish print compatibility.

Try the same workflow in [Python](../bindings/python/README.md#how-do-i-print-and-decode-an-optical-data-tag), [Rust](../bindings/rust/README.md#how-do-i-print-and-decode-an-optical-data-tag), [Go](../bindings/go/README.md#how-do-i-print-and-decode-an-optical-data-tag) or [JavaScript](../bindings/wasm/README.md#how-do-i-print-and-decode-an-optical-data-tag).

| `marker.size` | Payload | Active grid | Outer frame | Padded print | Bobcat wire fingerprint |
| --- | ---: | ---: | ---: | ---: | --- |
| `CARACAL_DATA_16B` | 16 B | 20 × 20 | 22 × 22 | 26 × 26 | `f878bed6bd043225` |
| `CARACAL_DATA_32B` | 32 B | 26 × 26 | 28 × 28 | 32 × 32 | `b4b01dac9afccd67` |
| `CARACAL_DATA_64B` | 64 B | 34 × 34 | 36 × 36 | 40 × 40 | `51675960b65069ae` |

**Measure `side_m` across the outside of the dark outer frame (`22`, `28` or `36` cells).** The two-cell white quiet zone on each edge brings the padded print to `26`, `32` or `40` cells. Exclude that white quiet zone from `side_m`.

#### Choose a tenant, key mode and effort

Initialize `caracal_data_print_t` with `caracal_data_print_init(&marker)` (defaults: `CARACAL_DATA_16B`, `0.100 m`, tenant `0`, `CARACAL_DATA_PUBLIC`) and `caracal_data_config_t` with `caracal_data_config_init(&cfg)` (defaults: `CARACAL_AUTO`, `CARACAL_DATA_DEEP`, `max_verify_calls = 64`).

- **`CARACAL_DATA_PUBLIC`** uses a deterministic public check key (`key` must be all zeros).
- **`CARACAL_DATA_SECRET`** binds the tag to a private, nonzero 16-byte `key` and 32-bit `tenant`. The library rejects an all-zero key or the public key constant in secret mode.
- **`cfg.effort`** accepts `CARACAL_DATA_ULTRA_FAST`, `CARACAL_DATA_FAST`, `CARACAL_DATA_BALANCED` and `CARACAL_DATA_DEEP`. Caracal forwards the requested effort to Bobcat. The 16 B and 32 B tags use tail-biting convolutional codes. The 64 B tag uses QC-LDPC. All three use at most 32 KiB of decoder scratch within the larger image workspace. Set `max_verify_calls` from 1 through 64 to bound the number of candidate checks. The bound does not limit image processing or erasure completion time.

`caracal_data_detect` returns at most one tag of the configured size. If the full image gives a weak match, the reader can [search regions separated by light gaps](../codec_details.md#how-does-the-reader-find-a-narrow-print-in-a-busy-frame) before decoding one candidate. Use `caracal_data_video_push` to track multiple tags.

#### Render and decode a 32-byte payload in C

Save this as `data_tag.c` and compile against the [shared build](#1-how-do-i-read-a-marker-in-c).

```c
#include <caracal/caracal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void) {
    enum { pitch = 12, padded = 32, n = padded * pitch };
    static uint8_t gray[n * n];
    const uint8_t payload[32] = "Caracal-tag-optical-data-tag-32";

    caracal_data_config_t cfg;
    caracal_data_config_init(&cfg);
    cfg.marker.size = CARACAL_DATA_32B;
    cfg.marker.side_m = 0.140;
    cfg.camera.fx = cfg.camera.fy = 1200;
    cfg.camera.cx = cfg.camera.cy = (n - 1) / 2.0;

    caracal_status_t rc = caracal_data_render_gray(
        &cfg.marker, payload, sizeof payload, n, gray, n, sizeof gray);
    if (rc != CARACAL_OK) return 1;

    size_t bytes = caracal_data_workspace_size(n, n);
    if (!bytes) return 1;
    caracal_image_t image = { .format = CARACAL_PIXFMT_GRAY8, .width = n,
                              .height = n, .data = gray, .stride_bytes = n };
    caracal_workspace_t ws = {malloc(bytes), bytes};
    if (!ws.data) return 1;

    caracal_data_detection_t hit;
    caracal_data_detection_init(&hit);
    int count = 0;
    rc = caracal_data_detect(&cfg, ws, &image, &hit, &count);
    int ok = (rc == CARACAL_OK && count == 1 &&
              hit.payload_bytes == sizeof payload &&
              memcmp(hit.payload, payload, sizeof payload) == 0);
    if (ok) {
        printf("Decoded %u B (mask %u, %u check) at %.3f m depth\n",
               hit.payload_bytes, hit.mask_id, hit.verify_calls,
               hit.pose.pose.translation[2]);
    }
    free(ws.data);
    return ok ? 0 : 1;
}
```

```sh
cc -std=c99 -Wall -Wextra -Iinclude data_tag.c -Lbuild -lcaracal -o data_tag
LD_LIBRARY_PATH=build ./data_tag
```

At 12 pixels per cell, the 28-cell outer frame spans 336 pixels inside the 384-pixel image, giving an expected depth of `1200 × 0.140 / 336 = 0.500 m`.

#### Artwork export and detection fields

| Function or field | Contract |
| --- | --- |
| `caracal_data_encode_grid(&marker, payload, len, NULL, 0, &cells)` | Queries the padded side (`26`, `32` or `40`). Call again with `cells * cells` bytes (`1` = ink, `0` = paper). |
| `caracal_data_render_gray(&marker, payload, len, pixels, gray, stride, bytes)` | Requires an integral cell pitch of at least `8` px per padded cell (`pixels = cells * pitch <= 16384`). Ink is `0`, paper is `255`. |
| `caracal_data_render_svg(&marker, payload, len, NULL, 0, &required)` | Queries the NUL-included SVG byte length; write `required - 1` bytes to disk. SVG physical width includes the 2-cell quiet zone (`side_m * 1000 * P / F` mm). |
| `hit.payload[0..hit.payload_bytes-1]` | Verified payload bytes (`16`, `32` or `64`), written **only** when `rc == CARACAL_OK` and `count == 1`. |
| `hit.verify_calls`, `hit.mask_id` | Number of 40-bit `SipHash-2-4` checks used (`1..max_verify_calls`) and the DC-balancing spatial coset mask (`0..3`). |
| `hit.corners[8]`, `hit.pose` | Outer-frame corners (`TL, TR, BR, BL`) in sensor pixels and 9-point `caracal_pose_t` (including `6 × 6` covariance when `pose.covariance_valid` is nonzero). |

[How printable data tags work](../codec_details.md#8-how-do-printable-optical-data-tags-carry-16-to-64-bytes) · [Data-tag equations](math/06-printable-data-tags.md) · [Data-tag benchmarks](BENCHMARKS.md#printable-optical-data-tag-benchmarks-16--32--64-b)

## 4. Which points should I use for pose?

The origin is the center of the print. In a frontal view x increases right and y down. Camera coordinates use +X right, +Y down, +Z forward.

A row-major rotation and translation map an object point to `R × point + t`. Translation is in meters.

For a mirrored read, reflect the marker's x coordinate before applying the rotation. `caracal_extract_points` already applies this reflection to its object points. Don't reflect them twice.

The **corners** of the whole print can lie outside the image. The **measurements** come from features the reader can find near their expected positions on the original frame. Use measurements for calibration and for an independent fit.

| Profile | Features that can be measured | Point buffer capacity |
| --- | --- | ---: |
| FAR | Corners of the dark guard, at ±5/12 of the side | 4 |
| GRID | 7 × 7 interior crossings | 49 |
| ARRAY16 | 15 × 15 interior crossings | 225 |
| SC2 | Frame transitions, ring dots or bullseye centers | `CARACAL_MAX_POINTS` = 7,573 |

For these four profiles, pass the unchanged config, original grayscale frame, stride and returned detection to `caracal_extract_points` as in the first example. Each `caracal_point_t` has `obj_x, obj_y` in marker meters and `img_x, img_y` in sensor pixels. A read can yield fewer than four points. [XR results](#what-does-an-xr-detection-contain) already contain the measured points.

Pass a non-null point array with capacity at least one. A null array or zero capacity returns `CARACAL_INVALID_ARGUMENT`. With sufficient workspace, a nonempty array that's too short returns `CARACAL_BUFFER_TOO_SMALL` with the required count and no partial list.

Retry with that capacity. For a large SC2 buffer, reserve memory outside the stack.

### Can I fit pose again from those points?

Yes. A `caracal_view_t` borrows a pointer and count.

Keep the point array alive. Use 4–65,536 well-distributed planar points and a camera matching their pixel coordinates.

```c
#include <caracal/caracal.h>

caracal_status_t fit_pose(const caracal_camera_t *camera, caracal_workspace_t ws,
                          const caracal_point_t *points, int count,
                          caracal_pose_t *result) {
    caracal_view_t view = {.points = points, .count = count};
    return caracal_estimate_pose(camera, ws, view, NULL, result);
}
```

Check the status before reading `result->pose`. Scratch sized with `caracal_workspace_size` suffices for extraction and this fit. For a standalone fit, including one using XR points, allocate `caracal_calibration_workspace_size(1)` bytes.

The detection pose and your fit can differ. With zero readout the FAR, GRID and ARRAY16 reader starts from the projected whole-print corners. A poor fit can prompt remeasurement.

With nonzero readout it prefers measured points when available. SC2 uses its own correspondences and the rig solver.

<details>
<summary>What do the ambiguity ratio and covariance tell me?</summary>

On an ordinary planar fit, `pose_ambiguity` compares the larger and smaller RMS errors on common inliers. A value near 1 means the image fits are similar.

A large ratio favors one. The ordinary nonplanar rig result reports infinity.

To use a recent pose, copy a trusted rotation and translation into `seed_rotation` and `seed_translation` in `cfg.pose_options` and set `has_seed_pose = 1`. A seed can favor a fit within half of `sigma_px` of the best image RMS.

The ordinary planar ratio is computed before this choice. Clear the seed when the association is lost.

A zero `sigma_px` selects 0.25 px. With `covariance_valid` set, `pose_cov` is a row-major 6 × 6 matrix for left rotation increments in camera axes, then additive translations in camera axes.

The order is x, y, z in radians, then x, y, z in meters. Indices 0, 7, 14, 21, 28 and 35 hold variances.

The square root of `pose_cov[35]` estimates local depth uncertainty in meters. It can't represent switching to a different pose branch or an error in the printed scale.

</details>

<details>
<summary>How do I use a rolling-shutter camera?</summary>

Give `readout_time_s` in seconds, `ang_vel_rad_s` in radians per second and `lin_vel_m_s` in meters per second. Use camera velocities expressed in camera axes.

For standalone pose or rig calls with positive readout, set `image_height` to a positive value. Detection and point extraction take it from the frame. Check the [timing and velocity limits](#which-lens-settings-should-i-use).

The time for row `v` is `readout_time_s * (v / image_height - 0.5)`. A 12 ms readout on 480 rows puts row 0 at −6 ms and row 240 at zero. Pose refers to the midpoint.

Detection can compensate angular motion before searching. Pose fitting can use both angular and linear velocity. A zeroed options record requests no timed correction and no seed.

With zero readout and positive image height the solver can also try a row-dependent shear fit. That fallback reports `pose_ambiguity = 2` and no valid covariance. [Timing, shear and the ordinary pose fit](math/03-distortion-pose-and-rig.md#what-changes-with-a-rolling-shutter)

</details>

## 5. How do I calibrate a camera?

1. Lock focus, resolution and crop. Use flat GRID or ARRAY16 artwork and measure the side. Start with a reasonable camera estimate for finding the board.
2. Tilt it about different axes and move it through the image corners. Keep some views out of the fit so you can test the result.
3. For each accepted view, extract points from the original image. Keep a **separate point array per view**. Copying a `caracal_view_t` copies the pointer, so reusing one array for every shot loses the earlier observations.
4. Fit a camera, inspect the diagnostics and try the held-out views. On a strongly distorted lens, repeat extraction with the fitted camera to improve the initial predictions.

For a rough starting focal length from a horizontal field of view θ in radians, a centered pinhole image gives approximately `width / (2 × tan(θ/2))`. An equidistant lens gives approximately `width / θ`.

These estimates help detection. The single-camera solver initializes its own camera from the observations.

### How many views do I need?

The API accepts 3–1,024 views with 4–65,536 points apiece and at most 1,000,000 points in total. The single-camera fit accepts dimensions from 32 to 65,536. The detector has the smaller limit above.

Three views are a lower bound. Three four-point views leave only six scalar observations after accounting for board poses.

Brown–Conrady needs nine camera parameters. Take more views and include features near the edges.

<details>
<summary>How do I pass the view arrays and allocate scratch?</summary>

`caracal_calibration_workspace_size(n)` uses the number of views, synchronized pairs, marker groups or robot samples. It returns zero outside 1–1,024. You can reuse the same allocation for sequential jobs up to the selected size.

```c
#include <caracal/caracal.h>
#include <stdlib.h>

caracal_status_t fit_camera(int model, int width, int height,
                            const caracal_view_t *views, int n,
                            caracal_calibration_t *fit,
                            caracal_view_result_t *per_view) {
    size_t bytes = caracal_calibration_workspace_size(n);
    if (n < 3 || !bytes) return CARACAL_INVALID_ARGUMENT;
    caracal_workspace_t ws = {malloc(bytes), bytes};
    if (!ws.data) return CARACAL_BUFFER_TOO_SMALL;
    caracal_status_t rc = caracal_calibrate(model, width, height, views, n,
                                           ws, fit, per_view);
    free(ws.data);
    return rc;
}
```

Supply `n` writable `caracal_view_result_t` records or pass `NULL` for `per_view`. Each result contains board → camera pose, RMS in pixels and inlier count. On success, assign `cfg.camera = fit.camera` after reviewing the fit.

</details>

### What should I look for in the fit?

Check the return status first. On success, compare `rms_px` and `inliers` with the individual views.

The 16 entries in `cell_counts` correspond to the 4 × 4 sensor regions from left to right, top to bottom. Populated regions set the corresponding bits of `fov_coverage_mask`.

| Diagnostic | Meaning | Useful next shot |
| --- | --- | --- |
| `CARACAL_WEAK_COVERAGE` | Fewer than 12 regions have inliers | Put features in the empty regions |
| `CARACAL_WEAK_TILT` | Tilt span below 15° or tilt standard deviation below 5° | Change tilt and rotation axis |

`sigma_fx`, `sigma_fy`, `sigma_cx` and `sigma_cy` are in pixels. `sigma_dist` uses the order **k1, k2, p1, p2, k3** for Brown–Conrady and **k1, k2, k3, k4** for Kannala–Brandt. Unused entries are zero.

[How calibration works](math/04-calibration-handeye-and-lean4.md) · [Measured camera errors](BENCHMARKS.md#how-well-did-the-camera-fits-generalize)

## 6. How do I combine coordinate frames?

Write each transform as **source → destination**. In all three calls below, `ws` is a caller-owned `caracal_workspace_t` sized with `caracal_calibration_workspace_size(n)` for the number of groups or synchronized samples.

### How do I fit one pose to several markers?

Measure each marker's pose in the rig frame. Associate each detection with its physical mount and attach its measured points to a `caracal_rig_marker_t`. Give each group its own `id`, `profile`, `side_m`, `marker_to_rig` and `view`.

Call `caracal_localize_rig(&camera, ws, markers, n, &options, &pose)`. The output maps **rig → camera**. Inspect `pose.matched_markers`, `pose.inliers`, reprojection error and covariance.

A rig can use 1–1,024 groups, with 1–65,536 points in each marker's own coordinates. Use a positive side length below 1,000,000 m and keep the points inside the marker.

There must be at least four observations in total with at least three noncollinear points. Use more when possible, especially if no single marker gives a well-constrained plane.

### Do two cameras need to see the same points?

Calibrate each lens first. Keep both cameras fixed relative to each other.

Build two arrays of `n` views, one per camera, with 3–1,024 synchronized pairs. Each camera needs at least four points per view and follows the same point-count limits as single-camera calibration.

**Both views must use the same physical board coordinates.** The cameras can see disjoint patches. Match the array indices by exposure time and keep a separate list of measured points for each camera.

Call `caracal_calibrate_stereo(&left, &right, a, b, n, ws, &stereo, boards)`. The solver holds both lenses fixed. It returns `stereo.camera1_to_camera2` mapping **left → right**, the baseline length `baseline_m` and its estimated uncertainty `sigma_baseline_m`.

Supply `n` optional `boards` entries for **board → left camera** poses and pair statistics, or pass `NULL`. Compare `rms_left_px` and `rms_right_px`. A large difference can help locate a lens, timing or point-quality problem.

### Which transform do I need for a robot arm?

Record 3–1,024 synchronized **absolute** transforms for `gripper_to_base` and `board_to_camera`. Rotate about at least two nonparallel axes. Call `caracal_calibrate_hand_eye(mode, gripper_to_base, board_to_camera, n, ws, &hand)`.

| Mode | What moves? | `hand.transform` | What should stay fixed? |
| --- | --- | --- | --- |
| `CARACAL_EYE_IN_HAND` | Camera on the gripper | Camera → gripper | Board in base coordinates |
| `CARACAL_EYE_TO_HAND` | Board on the gripper | Camera → base | Board in gripper coordinates |

`rot_err_rad` and `trans_err_m` measure disagreement between the fitted motion equations. For a separate check, transform the board into its expected fixed frame on new poses. Look for drift with arm motion.

[Worked geometry tests in C++](../tests/metrology.cpp) · [Python calibration examples](../bindings/python/tests/test_caracal.py)

## 7. Which language interface should I use?

| Interface | What it provides |
| --- | --- |
| [C99](../include/caracal/caracal.h) | All 61 functions under `CARACAL_1.0`, with caller-owned output and scratch |
| [C++20](../include/caracal/caracal.hpp) | Move-only detector and stream wrappers borrow caller-owned scratch and accept spans |
| [Python](../bindings/python/README.md) | `caracal.video.Video`, `Detector`, `XRDetector`, `DataDetector`, rendering and the `Geometry` solvers, including calibration |
| [Rust](../bindings/rust/README.md) | `Detector`, `xr::Detector` and `data::Detector` with borrowed input, plus [raw bindings](../bindings/rust/caracal-sys/README.md) |
| [Go](../bindings/go/README.md) | Reusable cgo readers via `New`, `NewXR` and `NewData`, point measurements and rendering |
| [WebAssembly](../bindings/wasm/README.md) | JavaScript `createVideo`, `detect`, `xrDetect` and `dataDetect`, [type declarations](../bindings/wasm/caracal.d.ts) and direct access to all 61 compiled C exports |
| [Swift Package Manager](../Package.swift) | The `Caracal` library product with the full C interface |

<details>
<summary>How do I reuse a C++20 detector?</summary>

Reserve `caracal::detector::workspace_size(640, 480)` bytes in a stable byte span named `arena`. Construct `caracal::detector reader(640, 480, arena)` once and check `reader.status()`. Keep one reader per concurrent call. This helper accepts a frame with optional row padding and returns −1 on error.

```cpp
#include <caracal/caracal.hpp>
#include <array>

int read_frame(caracal::detector& reader, const caracal_config_t& cfg,
               std::span<const uint8_t> gray, int stride,
               std::array<caracal_detection_t, 4>& hits) {
    int n = reader.detect(cfg, gray, stride, hits);
    return reader.status() == CARACAL_OK ? n : -1;
}
```

The wrapper initializes the detection records. `reader.points(cfg, gray, stride, hit, points)` writes measured correspondences to a point span.

Both methods can return zero on error, so check `status()`. If the points buffer was too short, read `required_points()` before retrying.

</details>

<details>
<summary>How do I build and test the Go binding?</summary>

The [Go module](../bindings/go/go.mod) uses cgo and links `-lcaracal`. With a shared build at `build/`, run this on Linux from the repository root.

```sh
export CGO_LDFLAGS="-L`pwd`/build"
export LD_LIBRARY_PATH="`pwd`/build"
cd bindings/go
go test -race ./...
GOEXPERIMENT=cgocheck2 go test ./...
```

Save this as `read.go` at the repository root. From `bindings/go` run `go run ../../read.go` so Go uses the local module and cgo can find the repository's headers. This example uses the same print as the C program.

```go
package main

import (
	"fmt"
	"log"

	"github.com/catid/caracal/bindings/go"
)

func main() {
	gray, err := caracal.Render(caracal.Grid, 195, 275)
	if err != nil {
		log.Fatal(err)
	}
	reader, err := caracal.New(275, 275, caracal.Grid)
	if err != nil {
		log.Fatal(err)
	}
	camera := caracal.Camera{Fx: 600, Fy: 600, Cx: 137, Cy: 137}
	hits, err := reader.DetectWithOptions(gray, 275, camera, 0.180, 1,
		caracal.Options{Points: true})
	if err != nil {
		log.Fatal(err)
	}
	for _, hit := range hits {
		fmt.Println(hit.ID, len(hit.Points))
	}
}
```

`Options.Flags` adds to the defaults unless `RawFlags` is true. Set `Points` to include fresh measurements. The detector reuses scratch and allocates result slices.

</details>

<details>
<summary>How do I run the WebAssembly modules?</summary>

The [build script](../scripts/build_wasm.sh) uses Clang, LLVM tools, `wasm-ld` and WASI headers. Set `WASI_SYSROOT` if needed. From the repository root, run

```sh
scripts/build_wasm.sh
node bindings/wasm/test_node.mjs
```

By default the script builds `build/wasm/caracal_simd128.wasm` and `build/wasm/caracal_scalar.wasm`. Run `WASM_RELAXED_SIMD=ON scripts/build_wasm.sh` to add `caracal_relaxed_simd128.wasm`. All three have zero host imports. See the [automatic loader](../bindings/wasm/README.md) for runtime selection.

Save this example as `read.mjs` at the repository root and run `node read.mjs`.

```js
import { readFile } from 'node:fs/promises';
import { createCaracal, Profile } from './bindings/wasm/caracal.mjs';

const binary = await readFile('build/wasm/caracal_scalar.wasm');
const api = await createCaracal(binary);
try {
    const gray = api.render(Profile.GRID, 195, 275);
    const hits = api.detect(gray, 275, 275, {
        profile: Profile.GRID, side_m: 0.180, points: true,
        camera: { fx: 600, fy: 600, cx: 137, cy: 137 }
    });
    for (const hit of hits) console.log(hit.id, hit.points.length);
} finally {
    api.destroy();
}
```

In a browser, `loadCaracalWasm(url)` fetches the selected module. The wrapper copies pixels into its arena. The default detection capacity is one.

`flags` replaces the defaults and `extraFlags` adds to them. For standalone geometry calls through the raw exports, see [the Node geometry examples](../bindings/wasm/test_geometry.mjs).

</details>

## 8. What if I get no result?

Use `caracal_status_string(rc)` on calls that return `caracal_status_t`. A successful call can still report no detections or no measurable features.

| Result | What to check first |
| --- | --- |
| `CARACAL_OK` and no hits | Confirm the profile, grayscale format, stride and actual pixel size of the features. Try a clear front view. |
| Correct ID, wrong depth | Check meters versus millimeters, the added margin, crop and focal lengths |
| `CARACAL_INVALID_ARGUMENT` | Check the [camera and timing limits](#which-lens-settings-should-i-use), dimensions, counts, flags, reserved fields and erasure mask |
| `CARACAL_ABI_MISMATCH` | Match the header to the loaded library and run the initializers on every required record |
| `CARACAL_BUFFER_TOO_SMALL` | Check workspace bytes, point capacity or the SVG size including its NUL |
| `CARACAL_UNSUPPORTED_BACKEND` | Use `CARACAL_AUTO` or query `caracal_available` |
| `CARACAL_DEGENERATE` | Check for collinear points, repeated views or too little rotation |
| `CARACAL_NO_CONVERGENCE` | Recheck board coordinates, lens model, outliers, transform directions and synchronization |

If `caracal_calibrate` fails, discard the fit and per-view outputs. When the joint solve fails after initialization, the call returns `CARACAL_DEGENERATE` or `CARACAL_NO_CONVERGENCE` and sets `CARACAL_SINGULAR` in the result flags. Check units and point geometry, then collect more varied views.

For a difficult frame, compare a fresh print and a generated image with the same ID. If both read correctly in a clear frontal view, introduce one change at a time.

The [worked example](../codec_details.md) explains what the reader can recover from a crop. The [benchmark guide](BENCHMARKS.md) shows how the tests count misses and errors.
