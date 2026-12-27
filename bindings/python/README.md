# Caracal for Python

Render a GRID marker, read its ID and estimate its distance using the crossings inside the print. The Python package is `purrfec-caracal`. The module you import is `caracal`.

```sh
python3 -m pip install purrfec-caracal
```

Use Python 3.9 or later. The wrapper uses `ctypes` from the standard library.

A binary wheel includes the native library. Building from source requires a C++20 compiler.

On x86, Python builds with GCC or Clang check for compiler support before including the AVX2 scorer. On x86-64 they also check for AVX-512BW. The dispatcher checks the CPU at runtime. Windows builds with MSVC use the scalar scorer.

## How do I read my first marker?

```python
import caracal

image = caracal.render(caracal.GRID, marker_id=195, pixels=275)
reader = caracal.Detector(275, 275, caracal.GRID)
reader.config.side_m = 0.180
camera = reader.config.camera
camera.fx = camera.fy = 600.0
camera.cx = camera.cy = 137.0

hits = reader.detect(image)
if len(hits) != 1 or hits[0].id != 195:
    raise RuntimeError("expected one GRID marker with ID 195")

hit = hits[0]
if hit.pose_valid:
    print(f"ID {hit.id}, depth {hit.translation[2]:.3f} m")

points = reader.points(image, hit)
if len(points) < 4:
    raise RuntimeError("too few measured points for pose")
geometry = caracal.Geometry()
fit = geometry.estimate_pose(camera, points)
print(f"{fit.inliers} inliers, depth {fit.pose.translation[2]:.3f} m")
```

The rendered square has 275 pixels per side including the light margin. With the default `quiet=0.125` on each side, the marker spans 275 / 1.25 = **220 px**. If you omit `pixels`, Python and JavaScript use 512 px. The C initializer and CLI use 1,024 px.

The expected depth is 600 × 0.180 / 220 ≈ **0.491 m**. This clean image gives 49 measured crossings.

For a camera, supply calibrated focal lengths and principal point in pixels at the image resolution. Measure the **whole marker** in meters, excluding the extra margin. The initialized unit focal lengths are placeholders.

## What can I pass to `detect`?

Use one unsigned byte per pixel, in row order. `render` returns a `bytearray`. The reader uses the width and height you gave its constructor, both between 32 and 16,384.

| Input | How the wrapper reads it |
| --- | --- |
| Writable contiguous `bytearray` or `memoryview` | Borrows the buffer during the call |
| Read-only buffer such as `bytes` | Copies the buffer |
| C-contiguous NumPy `uint8` array | Borrows it if writable. Use a single grayscale channel. |
| Rows with padding | Pass a contiguous view of the storage to `detect` and `points`. Set `stride` to the row length in bytes for both calls |

The buffer must cover at least `(height - 1) * stride + width` bytes. Detection also requires `stride * height` to fit in a signed 32-bit integer.

A strided slice of a larger array can fail `memoryview.cast("B")`. Make it contiguous first or pass the underlying rows with their actual stride.

`detect` returns a list. An empty list is a normal miss. `capacity` defaults to 64 and accepts 1–65,536.

`max_detections` is an alias. Use `capacity=1` for a single result. With `capacity > 1`, ARRAY16 can mask detected regions and search again while space remains. Hits are sorted by ID, then by the first printed corner's x and y. Taking `hits[0]` from a longer list can give a different result. A full list can mean more markers were present.

The detector reuses native scratch space. The wrapper allocates output records for each call, even with borrowed pixels.

Each object locks its workspace during use. Use separate readers and geometry objects for concurrent work, and keep pixels and configuration unchanged during a call.

## How do I choose the print and lens?

| Profile | IDs | Useful when |
| --- | --- | --- |
| `FAR` | 0–3663 | The full framed square is visible |
| `GRID` | 0–3663 | You also want up to 49 interior measurements |
| `ARRAY16` | 0–4095 | You want a borderless board with up to 225 interior measurements |
| `SC2` | 0–4095 | A landing pad may fill the image during approach |

Use the same profile for rendering and detection. The default camera is `PINHOLE`. Set `camera.model` to `caracal.BROWN_CONRADY` with `k1, k2, k3, p1, p2` or `caracal.KANNALA_BRANDT` with `k1, k2, k3, k4` for an appropriate calibration.

The default flags enable `POSE`, `REFINE` and `UNDISTORT`. Add an option with `reader.config.detect_flags |= caracal.MOTION_BLUR` for exposure blur on FAR, GRID or ARRAY16. Use `caracal.backend_name(caracal.active_backend())` to inspect automatic dispatch.

## Should I use the corners or the points?

`hit.corners` contains the four projected corners of the whole print. Some may be outside the image.

In an extreme SC2 close-up with lens correction and no angular rolling-shutter prewarp, all four corners stay in pinhole coordinates if any x differs from `camera.cx` or any y from `camera.cy` by more than `6 × max(fx, fy)` pixels. [Chapter 3 explains the coordinate systems](../../docs/math/03-distortion-pose-and-rig.md#which-coordinates-belong-together).

`reader.points(image, hit)` looks for visible features on the **original** frame. Keep the same config and stride. Each `Point` pairs `obj_x, obj_y` in meters with `img_x, img_y` in sensor pixels.

Use `hit.pose_valid` before reading a detection pose and `covariance_valid` before reading a covariance. A standalone `Pose` stores its transform under `.pose`. Rotations are row-major and translations are in meters.

<details>
<summary>What does each geometry call return?</summary>

`Geometry(capacity=64)` reserves scratch for 1–1,024 views, pairs or marker groups. Calibration needs at least three samples.

Use different tilts and cover the sensor. A single-camera or stereo view needs at least four points.

| Method on `geometry` | Result |
| --- | --- |
| `estimate_pose(camera, points)` | A `Pose` from a planar set of points |
| `localize_rig(camera, markers)` | A rig-to-camera `Pose`. Each marker is `(id, profile, side_m, marker_to_rig, points)`. |
| `calibrate(model, width, height, views)` | A `Calibration` and an array of per-view results |
| `calibrate_stereo(left, right, views_left, views_right)` | A `Stereo` with `camera1_to_camera2` and results with board poses in the left camera |
| `calibrate_hand_eye(mode, gripper_to_base, board_to_camera)` | A `HandEye` with camera → gripper for `EYE_IN_HAND` or camera → base for `EYE_TO_HAND` |

Pass synchronized observations for stereo and hand-eye. Stereo keeps both calibrated cameras fixed.

Hand-eye takes two sequences of absolute `Transform` values. Use poses with rotations about more than one axis.

Use `reader.config.camera` or the `camera` returned by calibration. A bare `caracal.Camera()` is zero-initialized and lacks the required ABI header.

The pose and rig calls accept an optional `PoseOptions`. For rolling shutter, supply `image_height`, `readout_time_s` and camera velocities in rad/s and m/s.

</details>

<details>
<summary>How do I test a local library?</summary>

From the repository root on Linux, build the shared library and run the wrapper without installing a wheel.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
export PYTHONPATH=bindings/python
export CARACAL_LIBRARY=build/libcaracal.so
python3 -B -m unittest discover -s bindings/python/tests
python3 -B -O -m unittest discover -s bindings/python/tests
```

Set `CARACAL_LIBRARY` before importing to select an exact file. Otherwise the loader checks `CARACAL_LIB_DIR`, the package directory and then the system library search. `CARACAL_SRC_DIR` selects a source tree when building the package.

The wrapper checks ABI 1 and fixed record sizes on import. An incompatible layout raises `ImportError`. A nonzero status from a wrapped detection, render or geometry call raises `ValueError`.

</details>

[Caracal](https://github.com/catid/caracal) · [Prints and usage](https://github.com/catid/caracal/blob/main/docs/USAGE.md) · [Runnable calibration examples](https://github.com/catid/caracal/blob/main/bindings/python/tests/test_caracal.py)
