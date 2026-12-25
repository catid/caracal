# <img src="docs/logo.svg" alt="Caracal logo" width="64" height="64" align="absmiddle">&nbsp; Caracal — Occlusion-Tolerant Fiducial Markers

**Print a square. Find it in a grayscale image. Tell your robot where it is.** Caracal reads a marker ID, locates its corners and estimates its position and orientation from one calibrated camera. You can also use a printed board to calibrate the camera itself.

Try walking toward a GRID marker. From far away you see a checker of large black and white cells. Up close, the tiny dots and crosses tell the reader which part of the square is still in view.

![Examples of Caracal prints and camera views](docs/images/00_caracal_showcase_contact_sheet.png)

## Choose a print

| Profile | Pick it for | IDs |
| --- | --- | --- |
| FAR | Small targets in a wide view, simple printing | 0–3663 |
| GRID | A framed target that can fill the camera | 0–3663 |
| ARRAY16 | A borderless work surface and close-up crops | 0–4095 |
| M1 | A landing pad with dense 88 × 88 fine detail | 0–3663 |
| M3 | A landing pad with larger 66 × 66 fine cells | 0–3663 |
| SC2 | Outdoor landing pads, tested from 50 m to 3 cm on a 4 m square | 0–3663 |

Print and detect using the same profile. Each detection call searches one profile and can return multiple markers.

![Caracal live detections under 40 px motion blur, 70% occlusion, 80° grazing tilt, and 50 m to 3 cm SC2 zoom](docs/images/01_caracal_stress_strip.png)

## Quick start

Build with CMake 3.20 or newer and a C++20 compiler. These commands produce a library, run its tests and make a 100 mm GRID marker with a 12.5 mm quiet zone on each side.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
build/caracal_gen --profile GRID --id 42 --side-mm 100 grid.svg
build/caracal_gen --profile GRID --id 42 --pixels 800 grid.pgm
```

Print the SVG at actual size. Measure the square excluding the added quiet zone, and use that measurement in meters for `side_m`. A scaling error on paper becomes a distance error in the result.

The [usage guide](docs/USAGE.md) includes a complete C99 example, C++20 ownership, lens calibration, custom cutouts and language bindings. For algorithms and formal verification, see the [five-minute math overview](math.md), [chapter reference](math_details.md) and [17 Lean 4 proofs](proofs/caracal_bounds/README.md).

## Calibrate a camera or land on a pad

Pick from [15 standard sheets](docs/printables/README.md) across US Letter, A4, A3, Tabloid and 500 mm pads, or [4 calibrated SC2 sheets](targets/README.md), and check the 100 mm bar with a ruler.

For calibration, capture varied tilts and move the board into the image corners. GRID and ARRAY16 measure interior points even when the outer border leaves the frame. Caracal fits pinhole, Brown–Conrady and Kannala–Brandt fisheye lenses with coverage and uncertainty checks, and calibrates stereo pairs from disjoint views of one board.

Combine several markers into a rigid 3D target or calibrate a camera mounted on a robot arm. Use pose uncertainty and the previous frame's pose to handle ambiguous planar views.

Caracal also supports rolling-shutter compensation from camera velocity and optional single-frame motion-blur recovery (see the [usage guide](docs/USAGE.md) and [benchmarks](docs/BENCHMARKS.md)).

## One library for six profiles

`libcaracal` exposes the `CARACAL_1.0` C ABI through [caracal.h](include/caracal/caracal.h). Allocate scratch storage once per concurrent reader; detection, pose fitting, calibration and rendering use caller-owned memory with zero hot-path heap allocations. The scorer dispatches to scalar, AVX2, AVX-512BW, NEON or WebAssembly SIMD128 where available, and returned corners and reprojection errors are in input sensor pixels.

## How fast is it?

These single-thread medians were measured on one Threadripper 9980X core (`480 × 480` synthetic grayscale frame with one centered marker, detection + decoding + pose together):

| Profile | Time per frame | Frames per second |
| --- | ---: | ---: |
| FAR | 2.131 ms | 469 |
| GRID | 3.747 ms | 267 |
| ARRAY16 | 0.215 ms | 4,647 |
| M1 | 0.957 ms | 1,045 |
| M3 | 0.873 ms | 1,146 |
| SC2 | 2.785 ms | 359 |

The [benchmark notes](docs/BENCHMARKS.md) record the baseline fixture and accuracy checks. Image content, blur, lens distortion and negative searches change latency; measure on your camera before fixing a frame budget.

## More ways to try it

- [Python](bindings/python) (`purrfec-caracal`) includes the calibration solvers and borrows writable byte buffers without copying.
- [Rust](bindings/rust) (`purrfec-caracal`) builds offline and borrows image and result slices.
- [Go](bindings/go) uses cgo with the C99 header.
- [WebAssembly](bindings/wasm) runs in Node and browsers with no host imports.
- [Swift Package Manager](Package.swift) exposes the C API to Apple applications.

See the [license](License.md) and [patent pledge](PATENTS.md).
