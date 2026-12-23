# Caracal 1.0

![Caracal](docs/logo.svg)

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
| SC2 | A landing pad from 50 m down to 3 cm (1,667:1) | 0–3663 |

Choose the same profile at both ends. A reader searches for one profile per call and can return multiple markers. M1 and M3 switch between a whole-square code and a local lattice on the same print; SC2 layers sixteen golden-angle spot rings over two sparse micro-lattices.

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

The [usage guide](docs/USAGE.md) includes a complete C99 example, C++20 ownership, lens calibration, custom cutouts and language bindings. The [five-minute math guide](math.md), [chapter reference](math_details.md) and [17 Lean 4 formal proofs](proofs/caracal_bounds/README.md) show why a faint cell still gets a vote.

## Calibrate a camera or land on a pad

Pick one of the [15 ready-to-print sheets](docs/printables/README.md) or [calibrated SC2 targets](targets/README.md) across US Letter, A4, A3, Tabloid and 500 mm landing-pad formats, and verify the 100 mm bar with a ruler. For calibration, take pictures at different tilts and move the pattern into the corners of the image. GRID and ARRAY16 can return measured points even when the outside of the square disappears.

Caracal fits pinhole, Brown–Conrady and wide-angle fisheye cameras. Check the coverage grid, per-view errors and parameter uncertainty before trying a new image. Two synchronized cameras can even see different parts of the same board.

For robotics, combine several markers into a rigid 3D target or estimate the transform from a camera to a robot arm. Each pose includes a covariance estimate and a way to spot ambiguous planar views. Feed in the last pose to reduce flips or add camera velocity to compensate for rolling shutter. Add `CARACAL_FLAG_MOTION_BLUR` on high-speed platforms without an IMU to recover FAR, GRID and ARRAY16 targets through up to 40 px of shutter smear and rotor vibration.

## One library for six profiles

`libcaracal` exposes the `CARACAL_1.0` C ABI through [caracal.h](include/caracal/caracal.h). Allocate scratch storage once per concurrent reader. Detection, pose fitting, calibration and rendering use caller-owned memory.

The scorer chooses scalar, AVX2, AVX-512BW, NEON or WebAssembly SIMD128 where supported. The camera can use pinhole, Brown–Conrady or Kannala–Brandt projection. Returned corners and reprojection error are in input pixels.

## How fast is it?

These are single-thread medians on one Threadripper PRO 9985WX core. The benchmark measures detection, decoding and pose together on a repeated synthetic 480 × 480 frame with one centered marker.

| Profile | Time per frame | Frames per second |
| --- | ---: | ---: |
| FAR | 2.580 ms | 388 |
| GRID | 4.352 ms | 230 |
| ARRAY16 | 0.232 ms | 4,305 |
| M1 | 1.111 ms | 900 |
| M3 | 0.995 ms | 1,005 |
| SC2 | 2.931 ms | 341 |

The [benchmark notes](docs/BENCHMARKS.md) describe the inputs and accuracy checks. Image content, motion blur, lens correction and failed searches can change latency substantially. Test on your camera before choosing a frame budget.

## More ways to try it

- [Python](bindings/python) includes the calibration solvers and accepts writable byte buffers without copying.
- [Rust](bindings/rust) builds offline and borrows image and result slices.
- [Go](bindings/go) uses cgo with the C99 header.
- [WebAssembly](bindings/wasm) runs in Node and browsers with no host imports.
- [Swift Package Manager](Package.swift) exposes the C API to Apple applications.

See the [license](License.md) and [patent pledge](PATENTS.md).
