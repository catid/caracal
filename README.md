# <img src="docs/logo.svg" alt="Caracal logo" width="64" height="64" align="absmiddle">&nbsp; Caracal

Caracal finds printed fiducial markers in grayscale images and returns each marker's ID and four corners. With a calibrated camera and a measured print, it also estimates position in meters and orientation.

Move a camera toward a GRID print. First you see a square with a dark frame.

Up close, each cell has a tiny contrasting square in its rim. Those squares can tell Caracal **which part of the print you're looking at**, even when all four corners have left the picture.

[Print a marker](docs/printables/README.md) · [Run a C99 example](docs/USAGE.md) · [How the marker works](codec_details.md) · [How SIMD speeds up decoding](simd_details.md)

## Which marker should I use?

| Profile | Start here if… | What the camera needs to see | IDs |
| --- | --- | --- | --- |
| **FAR** | The marker will be small in the image | A framed square with 8 × 8 solid cells | 0–3663 |
| **GRID** | You want a framed marker that also works close up | The frame and body colors, or a resolved patch of patterned cells | 0–3663 |
| **ARRAY16** | You're measuring a work surface or calibrating a lens | Part of a borderless 16 × 16 array with up to 225 interior crossings | 0–4095 |
| **SC2** | You're approaching a landing pad | A coded frame, rings of dots or a patch of small bullseyes | 0–4095 |

One detection call searches one profile. It can return multiple markers, including separate copies of the same ID. A crop needs enough visible detail to distinguish the ID and locate the patch.

![Examples of Caracal prints and camera views](docs/images/00_caracal_showcase_contact_sheet.png)

*Illustrative [Blender scenes](tools/blender_showcase/README.md). Use the table above for supported profiles and the [benchmark results](docs/BENCHMARKS.md) for measurements. The captions embedded in the artwork can differ from both.*

## How do I try it?

For a paper target, download **[GRID on A4](docs/printables/caracal_grid_a4.svg)** or **[GRID on US Letter](docs/printables/caracal_grid_us_letter.svg)**. Print at actual size and check the 100 mm bar with a ruler.

Both sheets carry ID 195 on a 180 mm square. Use `CARACAL_GRID` and `side_m = 0.180`.

For a first read without a camera, install `purrfec-caracal` with `python3 -m pip install purrfec-caracal` and run this example.

```python
import caracal

gray = caracal.render(caracal.GRID, 195, pixels=275)
reader = caracal.Detector(275, 275, caracal.GRID)
reader.config.side_m = 0.180
camera = reader.config.camera
camera.fx = camera.fy = 600
camera.cx = camera.cy = 137

for hit in reader.detect(gray):
    if hit.pose_valid:
        print(f"ID {hit.id} at {hit.translation[2]:.3f} m depth")
```

Expect `ID 195 at 0.491 m depth`. The extra light margin leaves 220 pixels for the marker. For a front-facing square, depth is approximately focal length × physical side / width in pixels, here 600 × 0.180 / 220.

Use your own lens parameters on camera images. Include the built-in rim in the measured side and exclude any extra margin. A 5% error in that measurement gives about a 5% error in distance.

### How do I build the native library?

Use CMake 3.20 or later and a C++20 compiler. These commands build a shared library, run the tests and create an A4 sheet with a different ID.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
build/caracal_gen --sheet a4 --profile GRID --id 42 --side-mm 180 grid-42.svg
```

All four profiles are in `libcaracal`. The [C99 header](include/caracal/caracal.h) defines ABI 1 with 27 functions. Shared builds for Linux and Android export them under [`CARACAL_1.0`](src/caracal.map).

Allocate a workspace once per concurrent reader and supply the output storage. The native detector makes no heap allocations during a read.

| Language | Where to start |
| --- | --- |
| [C99 and C++20](docs/USAGE.md) | Build and link, set the camera, read a frame and measure points |
| [Python](bindings/python/README.md) | Render, detect and run the geometry and calibration solvers |
| [Rust](bindings/rust/README.md) | Borrow frame and result slices in a reusable detector |
| [Go](bindings/go) | Use the cgo wrapper with a native library |
| [WebAssembly](bindings/wasm) | Load the SIMD128 or scalar module in Node or a browser |
| [Swift](Package.swift) | Import the `Caracal` package product for the C interface |

## What can I measure?

**Camera calibration.** Use `caracal_extract_points` to measure visible features directly on the sensor. The four print corners can be extrapolations.

Fit a pinhole, Brown–Conrady or Kannala–Brandt lens from varied views. For stereo, synchronized views can show different parts of the same board.

**Robot pose.** [Combine multiple markers](docs/USAGE.md#how-do-i-fit-one-pose-to-several-markers) on a rigid 3D target, or [calibrate a camera](docs/USAGE.md#which-transform-do-i-need-for-a-robot-arm) mounted on a gripper or fixed in the workspace. A previous pose can help distinguish two plausible tilts.

**Moving cameras.** Use [blur recovery](docs/BENCHMARKS.md#when-does-blur-recovery-help) when motion smears the pattern during exposure. For a rolling shutter, [supply the readout time and camera velocity](docs/USAGE.md#4-which-points-should-i-use-for-pose) to account for motion between rows.

**Landing pads.** The [500 mm SC2 sheet](targets/README.md) carries a **450 mm marker**. The [50 m to 3 cm synthetic descent](docs/DRONE_LANDING_SHOOTOUT.md) uses a much larger 4 m marker.

![Four illustrated camera views showing motion blur, a partly hidden print, grazing tilt and a close approach to an SC2 pad](docs/images/01_caracal_stress_strip.png)

*Selected examples of blur, occlusion, tilt and scale change. The [tests](docs/BENCHMARKS.md) report successes, misses and pose errors for specified inputs.*

## How fast is a read?

On one AMD Ryzen Threadripper PRO 9985WX logical CPU, the [480 × 480 benchmark](tests/bench.cpp) measured these median times for a centered marker, including pose. The build used GCC 13.3 and automatic AVX-512BW dispatch.

| FAR | GRID | ARRAY16 | SC2 |
| ---: | ---: | ---: | ---: |
| 2.983 ms | 4.181 ms | 0.257 ms | 1.571 ms |

An aligned print is a favorable case. A miss, multiple markers, lens correction and blur recovery can change the cost substantially. See [how to repeat the timing and read the error tables](docs/BENCHMARKS.md).

## How does it work?

- [**Marker design and decoding**](codec_details.md) starts with four votes you can add by hand, then follows a crop through decoding, subpixel measurement and pose.
- [**SIMD and hardware**](simd_details.md) shows which loops use vector instructions, which stay scalar and how Caracal chooses a kernel.
- [**Math overview**](math.md) connects soft scores to geometry. The [five chapters](math_details.md) derive the bounds, fits and acceptance tests.
- [**Lean proofs**](proofs/caracal_bounds/README.md) describe 17 checked statements and the assumptions each one needs.

[License](License.md) · [Patent pledge](PATENTS.md)
