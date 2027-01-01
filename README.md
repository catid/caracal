# <img src="docs/logo.svg" alt="Caracal logo" width="64" height="64" align="absmiddle">&nbsp; Caracal

*Part of the [PurrFEC](https://purrfec.com) collection of public-domain coding theory releases.*

Caracal finds printed fiducial markers and authenticated optical data tags in camera frames, returning each target's ID or verified payload and four corners. With a calibrated camera and a measured print, it also estimates 3D position in meters, 3D orientation and a 6 × 6 pose covariance.

Move a camera toward a GRID print. First you see a square with a dark frame. Up close, each cell has a tiny contrasting square in its rim that tells Caracal **which part of the print you're looking at**, even when all four corners have left the picture.

[Print a marker](docs/printables/README.md) · [Run a C99 example](docs/USAGE.md) · [Track a covered marker](#how-does-monochrome-xr-read-through-an-occlusion) · [Printable data tags](#how-do-printable-data-tags-carry-16-to-64-bytes) · [How the marker works](codec_details.md) · [How SIMD speeds up decoding](simd_details.md)

## Read a camera stream

Use one [video stream](docs/USAGE.md#tracking-a-camera-stream) per camera and marker family. Pass each frame as a `caracal_image_t` with byte strides for up to three planes. The eight formats are `GRAY8`, `RGB24`, `BGR24`, `RGBA32`, `BGRA32`, `NV12`, `NV21` and `I420`.

A stream can follow up to 64 tracks. For data tags, the receiver keeps optical evidence separate for each track and reports only verified payloads. See [camera integration](docs/INTEGRATION.md) for OpenCV, ROS 2, Android, CMake and pkg-config examples.

### Why aim for a patent-free design?

Specific [multi-scale landing markers](https://patents.google.com/patent/EP4273748B1/en) and [short-block error correction methods](https://patents.google.com/patent/EP3955482B1/en) are patented. Caracal targets state-of-the-art accuracy with classic decoding methods (Walsh–Hadamard transforms, Reed–Solomon, Golay and Reed–Muller codes, and tail-biting convolutional and quasi-cyclic LDPC codes via [`Bobcat 1.0`](https://github.com/catid/bobcat) · Zenodo [`10.5281/zenodo.25764168`](https://doi.org/10.5281/zenodo.25764168)) and projective geometry (conic pole debiasing and three-side calibrated square completion). You can ship it without a proprietary SDK under [BSD-3-Clause](License.md), with a [royalty-free patent pledge](PATENTS.md) covering necessary claims the author controls.

## Which marker should I use?

| Profile or family | Start here if… | What the camera needs to see | IDs or payload |
| --- | --- | --- | --- |
| **FAR** | The marker will be small in the image | A framed square with 8 × 8 solid cells | IDs 0–3663 |
| **GRID** | You want a framed marker that also works close up | The frame and body colors, or a resolved patch of patterned cells | IDs 0–3663 |
| **ARRAY16** | You're measuring a work surface or calibrating a lens | Part of a borderless 16 × 16 array with up to 225 interior crossings | IDs 0–4095 |
| **SC2** | You're approaching a landing pad | A coded frame, rings of dots or a patch of small bullseyes | IDs 0–4095 |
| **`CARACAL_XR_ANCHOR`** | A hand may cover much of the marker | Internal checkers and coded cells in a borderless 16 × 16 square | IDs 0–32767 (15 bits) |
| **`CARACAL_DATA_16B` / `32B` / `64B`** | The label itself must carry an authenticated record and 6-DoF pose | At least three sides of the dark outer square (`22×22`, `28×28` or `36×36`) and interior pilots | **16, 32 or 64 bytes** + 40-bit `SipHash-2-4` |

One call searches one family. `caracal_detect` can return multiple FAR, GRID, ARRAY16 or SC2 markers, including copies of the same ID. [`caracal_xr_detect`](docs/USAGE.md#how-do-i-print-and-track-a-monochrome-xr-marker) and [`caracal_data_detect`](docs/USAGE.md#how-do-i-print-and-decode-an-optical-data-tag) each return one verified target and its 6-DoF pose, or leave the output untouched on a miss.

![Examples of Caracal prints and camera views](docs/images/00_caracal_showcase_contact_sheet.png)

*Illustrative [Blender scenes](tools/blender_showcase/README.md). Use the table above for supported profiles and the [benchmark results](docs/BENCHMARKS.md) for measurements. The captions embedded in the artwork can differ from both.*

### How does monochrome XR read through an occlusion?

![Clean CARACAL_XR_ANCHOR print on the left. On the right, libcaracal gets a cold lock on ID 42 with 55% occlusion and 4/4 corners hidden.](docs/images/08_caracal_xr_profiles.png)

With **55% of the print covered**, the opening on the right exposes **72 of 160 coded cells**. The reader finds the grid from the interior checkers, verifies the ID and projects the four hidden corners from the fitted pose. In the [camera tests](docs/BENCHMARKS.md#camera-recall-and-pose), Anchor recovers **66/66** synthetic views both from a cold start and with a pose seed.

Anchor spreads consecutive coded bits across the print with a [2D toroidal walk](codec_details.md#how-does-the-2d-torus-walk-work). In decoder order, a single strip covering the print can leave isolated missing bits and short gaps of **2–3 bits**. The [ZTCC-32 decoder](codec_details.md#how-does-ztcc-32-bridge-a-gap) uses evidence on both sides of a gap to recover the message.

The [timing test](docs/BENCHMARKS.md#single-core-latency) compares a clean `CARACAL_XR_ANCHOR` with a **56% occlusion** covering nine of 16 columns. The table gives medians on one pinned core. **Decode** includes the 40-bit SipHash-2-4 check. **Track** includes decoding and 6-DoF pose refinement on a **640×640** frame with a pose seed.

| Backend | Decode, clean | Decode, 56% | Track, clean | Track, 56% |
| --- | ---: | ---: | ---: | ---: |
| x86-64 AVX-512BW (GCC 13.3) | 0.628 µs | 0.744 µs | 70.7 µs | **49.5 µs** |
| x86-64 AVX2 (GCC 13.3) | 0.698 µs | 0.802 µs | 70.8 µs | **49.5 µs** |
| ARMv8.0-A NEON (GCC 13.3) | 0.883 µs | 0.914 µs | 90.9 µs | 60.7 µs |
| V8 WASM SIMD128 (Node 24) | 0.880 µs | **0.797 µs** | **69.4 µs** | **49.1 µs** |

Anchor records **0 / 1,214** false accepts on natural clutter. ASan+UBSan+LSan report **0 leaks**.

The [five-way SHA-256 comparison](docs/BENCHMARKS.md#detection-records-and-module-sizes) confirms byte-identical detection records across x86-64 GCC and Clang, ARMv8.0-A GCC and the scalar and SIMD128 WASM modules. The scalar, SIMD128 and optional relaxed SIMD128 modules expose all 61 `CARACAL_1.0` functions with **zero host imports**.

### How do printable data tags carry 16 to 64 bytes?

Choose a tag that fits the record. Caracal adds 40 check bits, encodes the result with [Bobcat](https://github.com/catid/bobcat), then distributes the coded bits among pilots and format cells. The outer square helps the reader [locate the grid](codec_details.md#8-how-do-printable-optical-data-tags-carry-16-to-64-bytes) even when one edge is hidden.

| Payload | Wire bits / message bits | Code | Print with margin |
| --- | ---: | --- | --- |
| 16 bytes | 336 / 168 | Tail-biting convolutional | 26 × 26 |
| 32 bytes | 592 / 296 | Tail-biting convolutional | 32 × 32 |
| 64 bytes | 1,024 / 552 | QC-LDPC | 40 × 40 |

Use [matching encoder and decoder sources](docs/USAGE.md#how-do-i-print-and-decode-an-optical-data-tag) at both ends. In the [simulated camera test](docs/BENCHMARKS.md#printable-optical-data-tag-benchmarks-16--32--64-b), the reader recovered 83, 72 and 72 of 100 payloads respectively with tilt, crop, blur and glare together.

![Printable examples and verified recoveries for 16, 32 and 64-byte tags](docs/images/09_caracal_data_tags.png)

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

To encode and read an authenticated 32-byte printable data tag with the same module, use `DataPrint` and `DataDetector`:

```python
import caracal

tag = caracal.DataPrint(caracal.DATA_32B, side_m=0.140)
payload = b"Caracal-1.0-optical-data-tag-32B"
gray = caracal.data_render(tag, payload, pixels=384)

reader = caracal.DataDetector(384, 384, tag)
reader.config.camera.fx = reader.config.camera.fy = 1200
reader.config.camera.cx = reader.config.camera.cy = 191.5
hit = reader.detect(gray)
print(hit.payload_data(), f"{hit.pose.pose.translation[2]:.3f} m")
```

### How do I build the native library?

Use CMake 3.22 or later and a C++20 compiler. The default build produces a static CPU library. These commands select a shared library, run the tests and create an A4 sheet with a different ID.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
build/caracal_gen --sheet a4 --profile GRID --id 42 --side-mm 180 grid-42.svg
```

All six marker families ship in one `libcaracal` (`1.0.0`). The [C99 header](include/caracal/caracal.h) declares [61 exported functions](src/caracal.map) under the single `CARACAL_1.0` symbol version: 27 for fiducials, geometry and calibration, eight for monochrome XR, eight for printable optical data tags and 18 for [video tracking](docs/USAGE.md#tracking-a-camera-stream).

Allocate a workspace once per concurrent reader and supply the output storage. The native detector makes no heap allocations during a read.

| Language | Where to start |
| --- | --- |
| [C99 and C++20](docs/USAGE.md) | Build and link, set the camera, read a frame and measure points |
| [Python](bindings/python/README.md) | Render, detect and run the geometry and calibration solvers |
| [Rust](bindings/rust/README.md) | Borrow frame and result slices in a reusable detector |
| [Go](bindings/go/README.md) | Use the cgo wrapper with a native library |
| [WebAssembly](bindings/wasm/README.md) | Load Relaxed SIMD, SIMD128 or scalar in Node or a browser |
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

On one pinned core (`GCC 13.3` Release builds and Node 24 V8), the [480 × 480 benchmark](tests/bench.cpp) measured these median times for a centered marker, including 6-DoF pose and zero heap allocations:

| Backend | FAR | GRID | ARRAY16 | SC2 |
| --- | ---: | ---: | ---: | ---: |
| **x86-64 AVX-512BW** | **2.888 ms** | **4.035 ms** | **0.231 ms** | **1.495 ms** |
| **ARMv8.0-A NEON** | 3.429 ms | 4.786 ms | 0.462 ms | 1.814 ms |
| **V8 WASM SIMD128** | 3.475 ms | 4.380 ms | 0.543 ms | 2.408 ms |

An aligned print is a favorable case. A miss, multiple markers, lens correction and blur recovery can change the cost substantially. See [how to repeat the timing and read the error tables](docs/BENCHMARKS.md).

## How does it work?

- [**Marker design and decoding**](codec_details.md) opens with a dense architectural overview across all six marker families, then walks through four votes, interior crops, subpixel measurement, monochrome XR and printable data tags step by step.
- [**SIMD and hardware**](simd_details.md) details per-TU vector kernels across SSE2, AVX2, AVX-512BW, ARMv8.0-A NEON and freestanding WebAssembly SIMD128, including how `audit_caracal.py` verifies binary isolation and stack bounds.
- [**Math overview**](math.md) connects soft scores to projective geometry. The [six chapters](math_details.md) derive the codebooks, bounds, three-side square completion, fits and acceptance tests.
- [**Lean proofs**](proofs/caracal_bounds/README.md) describe 17 checked Zero-Mathlib statements and the assumptions each one needs.

[License](License.md) · [Patent pledge](PATENTS.md)
