# PurrFEC Caracal Python Bindings (`purrfec-caracal` 2.0.0)

Self-contained zero-runtime-dependency Python bindings (`caracal`) for **Caracal** (`2.0.0`, `CARACAL_1.0` ABI), providing occlusion-tolerant Walsh–Hadamard and scale-continuous fiducial marker rendering and detection across all four profiles (`FAR`, `GRID`, `ARRAY16`, `SC2`), 6-DoF pose estimation with uncertainty covariance, multi-marker rig localization, and pinhole / Brown–Conrady / Kannala–Brandt fisheye camera calibration.

## Install

```bash
pip install purrfec-caracal
```

## Quick Start

```python
import caracal

image = caracal.render(caracal.GRID, marker_id=195, pixels=275)
reader = caracal.Detector(275, 275, caracal.GRID)
camera = reader.config.camera
camera.fx = camera.fy = 600.0
camera.cx = camera.cy = 137.0
reader.config.side_m = 0.180

hits = reader.detect(memoryview(image))
if len(hits) != 1 or hits[0].id != 195:
    raise RuntimeError("expected ID 195")

points = reader.points(image, hits[0])
pose = caracal.Geometry().estimate_pose(camera, points)
if pose.reproj_err_px >= 0.5:
    raise RuntimeError("unexpected reprojection residual")
```

Writable contiguous byte buffers (including `bytearray`, writable `memoryview`, and contiguous NumPy `uint8` arrays) are borrowed without copying; read-only buffers are copied automatically. Use one `Detector` and `Geometry` workspace per concurrent reader thread. Set `CARACAL_LIBRARY` only when overriding the bundled shared library with a custom local build.

See the [Caracal usage guide](https://github.com/catid/caracal/blob/main/docs/USAGE.md), [Caracal repository](https://github.com/catid/caracal), and [PurrFEC suite overview](https://purrfec.com) for printable marker sheets, lens calibration workflows, and benchmarks.
