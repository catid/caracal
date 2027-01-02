# <img src="docs/logo.svg" alt="Caracal logo" width="64" height="64" align="absmiddle">&nbsp; Caracal

Track a printed marker in 3D even when all four corners leave the camera view. Read up to **64 bytes** of settings straight from a label.

**[Try the marker scanner](https://purrfec.com/demo/)** · **[Calibrate your camera](https://purrfec.com/calibrate/)** · [Quick Start](#quick-start)

![A 450 mm SC2 landing pad viewed from the side and the downward camera during a simulated drone descent](docs/images/caracal_drone_landing_showcase.gif)

## Why Caracal?

- **Follow an approach.** A 4 m SC2 pad yielded 96/96 clean near-center reads across 12 simulated depths from 50 m to 3 cm.
- **Read through a gap.** The XR example below recovers ID 42 from 72 of 160 coded cells with every corner hidden.
- **Track up to 64 targets per stream.** The tracker accepts grayscale, packed RGB and RGBA, and 4:2:0 camera frames.
- **Read SC2 on one core.** Median detection time on a 480 × 480 grayscale frame was **1.494 ms on Zen 5** and **1.809 ms on Grace**.

![Caracal examples showing motion blur, occlusion, a tilted marker and a multiscale landing pad](docs/images/01_caracal_stress_strip.png)

![A clean XR Anchor next to a camera view with 55% covered. The reader estimates the four missing corners from visible interior features.](docs/images/08_caracal_xr_profiles.png)

## How Caracal compares

![Caracal compared with AprilTag 3, OpenCV ArUco, OpenCV AprilTag, OpenCV ChArUco and STag on latency, pose error, hard-case recall and landing descent](docs/images/10_caracal_competitor_comparison.png)

All 22,272 timed evaluations across 6 paired suites ran on one AMD Zen 5 core (Threadripper PRO 9985WX, pinned CPU 24, GCC 13.3 `-O3`). The synthetic pinhole scenes used known camera intrinsics and matched poses, blur and occlusion.

| Detector | 640×480 tilted (ms / mm) | 80° tilt | 4/4 corners hidden / 70% covered | 40 px blur (% / mm) | 50 m → 3 cm landing | 288 clutter frames (FP / crashes) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Caracal FAR | 2.165 / 0.290 | 100% | 67.19% / 0% | 100% / 15.672 | — | 0 / 0 |
| Caracal GRID | 2.814 / 0.265 | 100% | 100% / 75% | 100% / 5.625 | — | 0 / 0 |
| Caracal ARRAY16 | 3.519 / 0.014 | 1.56% | 100% / 100% | 70.31% / 2.267 | — | 0 / 0 |
| Caracal SC2 | 2.670 / 0.076 | 53.12% | — | — | 100% / 99.78% | 0 / 0 |
| Caracal XR Anchor | 4.813 / 0.040 | — | 0% / 0% | — | — | — |
| AprilTag 3 (C, dec=1) | 17.370 / 1.099 | 95.31% | 0% / 0% | 0% | — | 0 / 0 |
| AprilTag 3 (C, dec=2) | 3.914 / 1.097 | 98.44% | — | 29.69% / 4.828 | — | 0 / 0 |
| AprilTag 3 (recursive) | — | — | — | — | 72.10% / 57.59% | — |
| OpenCV ArUco 6×6 | 1.483 / 0.652 | 84.38% | 0% / 0% | 95.31% / 71.235 | — | 0 / 0 |
| OpenCV AprilTag 36h11 | 45.586 / 0.908 | 81.25% | 0% / 0% | 0% | — | 0 / 0 |
| OpenCV ChArUco 5×5 | 2.396 / 1.110 | 32.81% | 100% / 0% | 0% | — | 0 / 0 |
| STag HD15 | 4.078 / 1.371 | 0% | 0% / 0% | 0% | — | 0 / 10 |

**OpenCV ArUco was fastest** on clean tilted frames at 1.483 ms with 87.50% recall. STag reached 98.44% recall and all other detectors reached 100%. ARRAY16 had the lowest median position error at 0.014 mm.

Times and position errors are medians. Percentages show recall, with landing measured on-axis / 180 mm off-axis. A dash means no result was reported.

Tilted views use `max_det=1` for FAR, GRID, ARRAY16 and SC2. XR Anchor starts cold and reached 100% recall (0.076 mm) under 50% half-plane occlusion; see the full tables for all nine occlusion masks. The 40 px results for GRID and ARRAY16 include blur recovery.

[Full shootout tables](docs/BENCHMARKS.md#competitor-fiducial-shootout-single-core-same-machine)

## Which print fits the job?

| Print | Use it for | Capacity |
| --- | --- | --- |
| FAR | A small, distant square | IDs 0–3663 |
| GRID | A framed marker that also works close up | IDs 0–3663 |
| ARRAY16 | A borderless measuring surface with 225 interior crossings | IDs 0–4095 |
| SC2 | A landing pad with a frame, rings and nested bullseyes | IDs 0–4095 |
| XR Anchor | A marker that hands or tools may cover | IDs 0–32767 |
| Data | A record stored on the print itself | 16, 32 or 64 bytes |

Bobcat 2.0.0 protects each payload with error correction and a 40-bit check. In 100 simulated views per size with tilt, crop, blur and glare, the reader recovered and verified **82/100** at 16 B, **71/100** at 32 B and **73/100** at 64 B. The 64-byte tag uses a **(1024, 552) QC-LDPC** code.

![Example tags and verified recoveries for all three payload sizes](docs/images/09_caracal_data_tags.png)

## Quick Start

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

For live video, pass each frame as a `caracal_image_t` to a persistent stream. AVX2, NEON and WASM SIMD128 accelerate packed color conversion to luma. The native detector reuses caller-owned scratch memory without heap allocations during a read. Data results carry verified bytes. Check `pose_valid` before using the pose.

### How do I build the native library?

Use CMake 3.22 or later and a C++20 compiler. The default build produces a static CPU library. These commands select a shared library, run the tests and create an A4 sheet with a different ID.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
build/caracal_gen --sheet a4 --profile GRID --id 42 --side-mm 180 grid-42.svg
```

## Integration

One library covers all six marker families, calibration and video. The Linux shared library exports 61 C functions under `CARACAL_1.0`. Use CMake or pkg-config for native apps. The freestanding WebAssembly modules need no host imports.

[API and language bindings](docs/USAGE.md) · [Camera integration](docs/INTEGRATION.md) · [Benchmarks](docs/BENCHMARKS.md) · [Math and proofs](math.md)

## Credits

Christopher A. Taylor created Caracal as part of [PurrFEC](https://purrfec.com/). AI research tools, including Google Gemini and OpenAI models, assisted with algorithm exploration, proof search and benchmarking. All [17 Lean 4 theorems](proofs/caracal_bounds/README.md) were machine-checked, and all implementations were independently tested and verified.

### Foundational papers

- **AprilTag** by Olson (2011) and Wang & Olson (2016).
- **ArUco** by Garrido-Jurado et al. (2014) and **STag** by Benligiray et al. (2019).
- **Infinitesimal plane-based pose estimation (IPPE)** by Collins & Bartoli (2014).
- **Camera calibration** by Zhang (2000) and the **wide-angle camera model** by Kannala & Brandt (2006).
- **Hand-eye calibration** by Tsai & Lenz (1989).

Read PurrFEC’s open technical whitepaper [Scale-Continuous Optical Diodes and Altitude-Continuous Fiducial Markers](https://purrfec.com/papers/05-scale-continuous-optical-diodes-and-fiducials/) · [PDF](https://purrfec.com/papers/05_scale_continuous_optical_diodes_and_fiducials.pdf).

## License

Caracal is released under the [BSD-3-Clause license](License.md) with an irrevocable [patent grant and non-assertion pledge](PATENTS.md).
