# How fast and how accurate is Caracal?

In the [standalone motion test](#when-does-blur-recovery-help), the GRID reader found **64 of 64** markers with 40 px of simulated motion blur, with or without blur recovery. The median position error was **19.1 mm** with recovery disabled and **3.2 mm** with it enabled. If you only count IDs, you miss the difference.

These measurements use generated images and known camera parameters. They describe specific inputs to the [C API](USAGE.md). Time your own frames, including the ones with no marker, before choosing a frame budget.

[Printable data tags](#printable-optical-data-tag-benchmarks-16--32--64-b) · [Monochrome XR](#monochrome-xr--2d-toroidal-ztcc-32-benchmarks) · [One frame](#how-long-does-one-frame-take) · [Exposure blur](#when-does-blur-recovery-help) · [Pose](#how-close-is-the-pose-to-the-known-answer) · [Calibration](#how-well-did-the-camera-fits-generalize) · [SC2](#what-range-did-sc2-cover) · [False detections](#what-happened-in-images-without-a-marker)

## How do I run the same workloads?

Run the standalone tests from the repository root on Linux with GCC, CMake and Python. The `caracal_detect` measurements for FAR, GRID, ARRAY16 and SC2 use GCC 13.3, a Release shared build and an AMD Ryzen Threadripper PRO 9985WX. Automatic dispatch selects AVX-512BW. The [XR Anchor timings](#single-core-latency) use a separate runner.

Pick logical CPUs allowed on your machine.

```sh
CC=gcc CXX=g++ cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_SHARED_LIBS=ON -DBUILD_TESTING=ON -DCARACAL_BUILD_TESTS=ON
cmake --build build --parallel
taskset -c 16 build/bench
taskset -c 17 build/motion_blur --bench
OMP_NUM_THREADS=4 PYTHONOPTIMIZE=1 ctest --test-dir build -j 2 -V
python3 -B tests/printables.py build
```

Run the two timing commands separately so the benchmarks don't compete for resources.

The test suite checks the answers and prints diagnostics. Its elapsed times also cover image generation and other work. The optional `caracal_windows` enumeration requires OpenMP.

## How long does one frame take?

[`bench`](../tests/bench.cpp) reads the same 480 × 480 frame repeatedly on one quiet pinned core (`0` heap allocations). It calls `caracal_detect` with the default flags, a single output entry and reused scratch. Every call must return ID 195 with a valid pose.

| Profile | x86-64 AVX-512BW Median (Range) | x86-64 Rate | ARMv8.0-A NEON Median (Range) | ARMv8.0-A Rate | V8 WASM SIMD128 Median | V8 WASM Scalar Median |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| FAR | **2.888 ms** (2.886–2.908 ms) | 346.20/s | **3.429 ms** (3.426–3.455 ms) | 291.61/s | **3.475 ms** | 3.691 ms |
| GRID | **4.035 ms** (4.032–4.039 ms) | 247.81/s | **4.786 ms** (4.779–4.794 ms) | 208.95/s | **4.380 ms** | 4.752 ms |
| ARRAY16 | **0.231 ms** (0.230–0.246 ms) | 4,330.35/s | **0.462 ms** (0.461–0.482 ms) | 2,166.25/s | **0.543 ms** | 1.603 ms |
| SC2 | **1.495 ms** (1.487–1.511 ms) | 669.11/s | **1.814 ms** (1.805–1.834 ms) | 551.32/s | **2.408 ms** | 2.408 ms |

The benchmark does one warm-up per profile, then nine batches of twelve calls. The middle batch mean is the median and the range spans all nine batch means; individual frames can take longer.

<details>
<summary>What is in the image and the timed region?</summary>

A front-facing 500 mm print is centered at (239.5, 239.5) with focal lengths of 600 px. The side spans 220 px for FAR, GRID and SC2, and 192 px for ARRAY16.

Each pixel inside the print samples `caracal_ink` once. Black, white and background intensities are 12, 235 and 128.

Texture generation, config initialization and workspace allocation happen before timing. The timer covers detection, decoding, refinement, pose and checking the returned status, count, ID and pose flag. The program prints `miss` on a failed warm-up and exits with code 2 on a failed timed read.

A centered, aligned ARRAY16 sheet is particularly favorable. The [blur experiment](#when-does-blur-recovery-help) uses a larger image, random rotations and a textured background. Its ARRAY16 searches take much longer.

For just the codebook search, see the [separate scorer timing](../simd_details.md#5-what-speedup-can-i-measure). A call to `caracal_score` accepts 64 measured votes. It doesn't look for a marker in an image.

</details>

## Printable Optical Data-Tag Benchmarks (16 / 32 / 64 B)

The [native camera test](../tests/test_caracal_data.cpp) renders 384 × 384 images with a 900 px focal length. Each view combines a 25° tilt, 110 hidden columns, blur and glare. The reader uses `CARACAL_DATA_DEEP`. Each hit must return the original bytes and pass the pose checks.

![Three example tags and the fraction of payloads recovered in the combined camera test](images/09_caracal_data_tags.png)

| Payload | Bobcat (N, K) | Active grid | Framed / padded side | Pilots / format cells / data quads | Verified hits |
| --- | --- | --- | --- | --- | ---: |
| 16 B | (336, 168) | 20 × 20 | 22 / 26 | 48 / 16 / 84 | 83 / 100 |
| 32 B | (592, 296) | 26 × 26 | 28 / 32 | 68 / 16 / 148 | 72 / 100 |
| 64 B | (1024, 552) | 34 × 34 | 36 / 40 | 116 / 16 / 256 | 72 / 100 |

The [recorded counts](images/data_recovery.csv) come from a Linux x86-64 Release shared build using the pinned Bobcat dependency. Each size has its own deterministic sequence of payloads and scenes. The single-frame test measures recovery without temporal combining.

Run the full fixture from the repository root. With Matplotlib installed, the [plotter](../scripts/plot_data_tags.py) uses the Python binding to encode the example prints and reads the counts from the CSV.

```sh
CARACAL_DATA_FULL_BENCH=1 build/test_caracal_data
PYTHONPATH=bindings/python CARACAL_LIBRARY=build/libcaracal.so python3 -B -W error::UserWarning scripts/plot_data_tags.py
```

To collect counts and draw the figure in one command, append `--measure build/test_caracal_data` to the Python command. This runs the full fixture and updates the CSV. For a wire check, run `ctest --test-dir build -R data_bobcat --output-on-failure` on Linux.

## Monochrome XR & 2D Toroidal ZTCC-32 Benchmarks

### Camera recall and pose

The [camera test](../tests/test_caracal_xr.cpp) reads each synthetic **640×640** view of `CARACAL_XR_ANCHOR` twice, first from a cold start and then with a nearby pose seed. Anchor recovers **66/66** views cold and **66/66** tracked. Across both reads, the largest errors against the [known camera pose](../tests/xr_camera.hpp) are **0.2990 mm** in position and **0.0731°** in rotation.

The sweep spans tilts from **0° to 75°** and gamma values from **1/2.4 to 2.4**. Half-plane, corner, disk and finger masks cover up to **55%** of the print. Other cases hide all four corners, add specular glare, apply Brown–Conrady or Kannala–Brandt distortion, or simulate rolling shutter. Two masks of equal area can hide different checkers and coded cells, so the recall applies to these specific views.

The reader records **0 / 1,214** false accepts on natural clutter and rejects **80/80** prints with an incorrect check field. The latter test changes each of the 40 bits in turn, testing both the raw field and its [labeled representation](../codec_details.md#what-does-the-40-bit-check-verify).

### Single-core latency

The [native](../tests/bench_xr.cpp) and [Node V8](../tests/bench_xr.mjs) runners each use one pinned core. Each entry is the median of **31 batch means** for `CARACAL_XR_ANCHOR`. The **56% occlusion** in this timing test covers the leftmost nine of 16 columns. The [55% example](../README.md#why-caracal) shows a different mask.

- **Decode** starts with cell evidence for 32 IDs and includes ZTCC-32 error correction and the 40-bit SipHash-2-4 check. Each batch contains 1,024 calls.
- **Track** times 32 calls per batch to `caracal_xr_detect` on a **640×640** frame with a pose seed. Each call includes sampling, decoding and 6-DoF pose refinement. Both timings exclude cold acquisition.

| Backend | Decode, clean | Decode, 56% | Track, clean | Track, 56% |
| --- | ---: | ---: | ---: | ---: |
| x86-64 AVX-512BW (`GCC 13.3`) | **0.628 µs** | **0.744 µs** | **70.7 µs** | **49.5 µs** |
| x86-64 AVX2 (`GCC 13.3`) | 0.698 µs | 0.802 µs | 70.8 µs | **49.5 µs** |
| x86-64 Scalar (`GCC 13.3`) | 0.818 µs | 0.932 µs | 70.8 µs | 49.8 µs |
| ARMv8.0-A NEON (`GCC 13.3`) | **0.883 µs** | **0.914 µs** | 90.9 µs | 60.7 µs |
| ARMv8.0-A Scalar (`GCC 13.3`) | 0.989 µs | 1.019 µs | 91.0 µs | 60.8 µs |
| V8 WASM SIMD128 (`Node 24`) | **0.880 µs** | **0.797 µs** | **69.4 µs** | **49.1 µs** |

These medians describe fixed inputs. Individual frame times can vary with the mask and the pose seed.

### Detection records and module sizes

The **five-way SHA-256 comparison** confirms byte-identical results across x86-64 GCC, x86-64 Clang, ARMv8.0-A GCC, V8 WASM SIMD128 and V8 WASM Scalar. The [parity fixture](../bindings/wasm/test_xr.mjs) checks six 2,616-byte detection records, covering clean, occluded and noisy tilted views, each with and without a pose seed.

ASan+UBSan+LSan report **0 leaks**. The allocation hooks count **0** heap allocations during detection. Each freestanding module exports all 61 `CARACAL_1.0` functions, including the 18 video functions, with **zero host imports**. The following sizes use WASI SDK 25 and Brotli quality 11. Set `WASM_RELAXED_SIMD=ON` when running [the build script](../scripts/build_wasm.sh) to include the third module.

| Module | Raw bytes | Brotli-11 bytes | Brotli-11 KiB |
| --- | ---: | ---: | ---: |
| `caracal_scalar.wasm` | 2,710,758 | 783,886 | 765.5 |
| `caracal_simd128.wasm` | 3,974,491 | 874,598 | 854.1 |
| `caracal_relaxed_simd128.wasm` | 3,974,561 | 874,686 | 854.2 |

<details>
<summary>Run the XR camera, codec and timing fixtures</summary>

Use a Release test build and choose an available CPU. The WebAssembly command also builds a separate benchmark module. The parity command writes native records for the scalar and SIMD128 modules to replay.

```sh
build/test_caracal_xr
build/xr_codec
taskset -c 0 build/bench_xr
CARACAL_WASM_BENCH=1 scripts/build_wasm.sh
taskset -c 0 node tests/bench_xr.mjs
build/test_caracal_xr --parity build/xr-vectors.bin
CARACAL_XR_PARITY=build/xr-vectors.bin node bindings/wasm/test_node.mjs
```

To test natural clutter, run `build/test_caracal_xr --corpus clutter.raw`. Supply consecutive 640×640 grayscale frames in `clutter.raw`, one byte per pixel with no headers or row padding.

</details>

## When does blur recovery help?

[The motion fixture](../tests/motion_blur.cpp) uses **64 images per row and profile** with `--bench`. It runs the same images twice, with `POSE | REFINE` and then with `CARACAL_FLAG_MOTION_BLUR` added. It uses a pinhole camera and no inertial data.

A success means the reader returned the correct ID **and** a valid pose. Position errors are lengths of translation differences. Angle errors are rotation differences.

Errors summarize successes only. The mean elapsed time includes every trial, including misses.

### GRID

Both settings succeeded 64/64 at every smear length. Each pair shows **off → on**.

In the 10 px row, blur recovery increased both median error and runtime. At 40 px it reduced the 90th percentile position error from 61.1 mm to 8.0 mm.

| Smear | Median position (mm) | p90 position (mm) | Median angle (°) | Mean time (ms) |
| ---: | ---: | ---: | ---: | ---: |
| 0 px | 0.0 → 0.0 | 0.1 → 0.1 | 0.02 → 0.02 | 4.19 → 7.40 |
| 10 px | 0.2 → 0.5 | 0.6 → 3.3 | 0.09 → 0.13 | 5.32 → 7.62 |
| 20 px | 4.0 → 2.3 | 7.4 → 3.8 | 0.72 → 0.24 | 5.09 → 6.78 |
| 30 px | 10.5 → 3.1 | 28.1 → 7.4 | 1.26 → 0.42 | 5.70 → 7.86 |
| 40 px | 19.1 → 3.2 | 61.1 → 8.0 | 1.50 → 0.56 | 6.74 → 8.32 |

### ARRAY16

With blur recovery off, the reader had no successes in the four moving sets. The error columns below are for **recovery on**. With no motion the two settings gave the same rounded errors.

| Smear | Successes out of 64, off → on | Median position (mm) | p90 position (mm) | Median angle | Mean ms, off → on |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 px | 64 → 64 | 0.0 | 0.1 | 0.01° | 4.28 → 4.28 |
| 10 px | 0 → 58 | 0.5 | 0.9 | 0.13° | 64.37 → 29.98 |
| 20 px | 0 → 61 | 0.6 | 1.6 | 0.18° | 64.03 → 24.98 |
| 30 px | 0 → 57 | 1.2 | 11.8 | 0.37° | 63.10 → 40.01 |
| 40 px | 0 → 55 | 2.4 | 15.0 | 0.68° | 62.92 → 44.85 |

An unsuccessful search can cost more than a successful one. The cases at 10 and 20 px have different poses and IDs. The three extra successes at 20 px don't establish that more smear helps.

<details>
<summary>How were motion, noise and percentiles defined?</summary>

The 800 × 800 sensor has focal lengths of 700 px and a principal point at (400, 400). A 400 mm print lies at 0.88–1.04 m depth, with x and y offsets up to 45 mm each. GRID IDs come from 0–1199 and ARRAY16 IDs from 0–4095.

The renderer draws x and y angles in ±0.32 radians. For angle pairs of length below 0.18, it sets the x angle to ±0.20.

It draws yaw over a full turn. Each sharp pixel averages four samples.

The exposure averages 48 bilinear samples along a centered linear path. Nonzero smear adds sinusoidal motion of amplitude 2 px on each axis.

The zero-smear row has **no vibration**. All rows add Gaussian noise with standard deviation 3.5 gray levels.

For $`n`$ successful trials the test sorts each error list separately and reports zero-based indices $`\lfloor n/2\rfloor`$ and $`\lfloor0.9n\rfloor`$. A printed 0.0 mm can be a small nonzero error. The timer includes output initialization and recording errors, with rendering finished before timing.

Ordinary CTest uses 16 trials per setting and runs only selected comparisons without the blur flag. Use `--bench` for the full tables.

Fixed seeds make a run repeatable on one toolchain. These are finite samples, with no estimate of field prevalence or worst case.

[How the reader separates the cell bodies from the pips](math/02-cshc16-windows-and-vtc.md#what-changes-during-a-long-exposure)

</details>

## How close is the pose to the known answer?

[The integration test](../tests/integration.cpp) projects a 300 mm square at 20° tilt into a 480 × 480 image. It traces each pixel back to an 880 × 880 texture.

The nominal width before tilt and distortion is 220 px. The focal length is 600 px for pinhole and Brown–Conrady, 180 px for Kannala–Brandt.

Each row gives the **maximum in each column** over FAR, GRID, ARRAY16 and SC2. The three maxima can occur on different images.

| Lens | Translation error | Rotation error | Reported reprojection RMS |
| --- | ---: | ---: | ---: |
| Pinhole | 0.5586 mm | 0.1326° | 0.2147 px |
| Brown–Conrady | 0.8503 mm | 0.4452° | 0.2100 px |
| Kannala–Brandt | 0.1032 mm | 0.0557° | 0.1985 px |

All 12 reads returned ID 195 and a valid pose. Each met the test limits of less than 1.5 mm, 0.75° and 0.4 px.

The first two errors compare to the known pose. The third measures how well the reported pose fits the image observations.

<details>
<summary>What if the board is nearly frontal?</summary>

In [the metrology fixture](../tests/metrology.cpp), the planar ambiguity ratio is 1 on an exact frontal example. On a separate 80-frame sequence, a 135 mm square at 2.8 m has a small tilt that keeps the same sign. The test adds pixel noise with standard deviation 0.075 px.

| Pose choice | Changes of sign of the normal's y component | Total angle traveled |
| --- | ---: | ---: |
| Independent estimates | 35 | 598.875° |
| Last pose as seed, `sigma_px = 0.28` | 0 | 262.973° |

The sequence starts with a close seed. A seed can also favor the wrong branch. The solver reports the same ambiguity ratio with or without that seed.

The fixture also fits a tilted plane 600 times using 25 points and independent Gaussian noise with standard deviation 0.15 px. Summed squared tangent errors divided by summed predicted variances were 0.989, 0.920, 1.007 for rotation x, y, z and 1.013, 0.961, 0.946 for translation x, y, z.

This checks the local covariance for one pose and noise model. It doesn't test errors in the intrinsics or the print scale. [How to interpret the covariance](math/03-distortion-pose-and-rig.md#what-does-pose-covariance-describe)

</details>

### How much did row timing matter?

The metrology renderer uses a 19 ms readout, angular velocity (0, 2.5, 0) rad/s and linear velocity (0.32, 0, 0.10) m/s. Detection and extraction use that motion. The two **standalone pose fits** then use the same 225 ARRAY16 observations.

| Options for `caracal_estimate_pose` | Reprojection RMS | Translation error | Rotation error |
| --- | ---: | ---: | ---: |
| Zero-initialized | 1.5889 px | 13.9930 mm | 7.2482° |
| Exact simulated timing and velocity | 0.1011 px | 0.0031 mm | 0.0169° |

The second fit has noiseless motion input. This comparison doesn't measure robustness to an incorrect clock offset or an IMU bias.

## How well did the camera fits generalize?

[`metrology`](../tests/metrology.cpp) renders 640 × 480 views of GRID and ARRAY16 using four subpixel samples per pixel. Per lens, it combines 16 left and 16 right observations with two more views clipped at the edges. For single-camera fitting, one point in each of the 16 left views is displaced by 28 px.

Both fits filled all 16 coverage cells and returned zero warning flags. The last two columns compare the detector pose on **one additional ARRAY16 image** with its known pose.

| Lens | Calibration RMS | Inliers | Held-out translation error | Held-out rotation error |
| --- | ---: | ---: | ---: | ---: |
| Brown–Conrady | 0.1189 px | 4,208 | 0.1364 mm | 0.0332° |
| Kannala–Brandt | 0.1142 px | 4,537 | 0.0616 mm | 0.0148° |

For a separate tilted SC2 example at 0.51 m, the test extracted 144 points. Their RMS distance to the **known projection** was 0.1565 px. On FAR the same test measured four guard corners at 0.1183 px RMS.

### What if the cameras see opposite halves?

Stereo uses 16 synchronized pairs with known, fixed lenses, before adding the single-camera outliers. The disjoint run keeps only positive board x in the left image and negative board x in the right image. All 16 pairs still have enough observations.

| Lens | Translation error, all points | Translation error, disjoint | Fitted baseline, all points | Estimated baseline σ |
| --- | ---: | ---: | ---: | ---: |
| Brown–Conrady | 0.0061 mm | 0.0586 mm | 74.0385 mm | 0.0122 mm |
| Kannala–Brandt | 0.0189 mm | 0.0403 mm | 74.0163 mm | 0.0096 mm |

The true translation is (−74, 1, 2) mm, so the baseline is $`\sqrt{5481}\approx74.0338`$ mm. The first two columns measure the **length of the vector difference**.

The baseline error compares two lengths. The last column estimates uncertainty without using the true translation.

<details>
<summary>How accurate were the rig and hand-eye solutions?</summary>

Three 150 mm markers supply 16 points each. The test adds 0.08 px Gaussian noise and shifts one x measurement per marker by 25 px. Across planar and bent mounts and all three lenses, the largest translation error was 0.21758 mm and the largest rotation error was 0.14532°.

Each hand-eye mode uses 36 absolute pose pairs with noise on the board-to-camera poses. The errors below compare to the known mount. The API's `rot_err_rad` and `trans_err_m` report residuals of the motion equations instead.

| Setup | Output | Translation error | Rotation error |
| --- | --- | ---: | ---: |
| Eye in hand | Camera → gripper | 0.31806 mm | 0.02622° |
| Eye to hand | Camera → base | 0.16031 mm | 0.03337° |

[Camera, stereo and hand-eye derivations](math/04-calibration-handeye-and-lean4.md)

</details>

## What range did SC2 cover?

For a **4 m** synthetic pad and an 800 px focal length, [the SC2 fixture](../tests/test_caracal_sc2.cpp) passed 96/96 clean near-center trials over twelve depths from 50 m to 3 cm. It also passed 96/96 clean trials with a 180 mm offset from 50 cm to 3 cm.

In 32 sequences with at least 15% simulated dirt, the first frame at 15 cm passed 32 times. The last frame at 3 cm passed **30 times** with an assisted pose prediction. See [the exact measurement point, prediction and failure criteria](DRONE_LANDING_SHOOTOUT.md).

The integration test separately checks a **500 mm** marker with a 900 px focal length at 0.15, 0.3, 0.6, 1, 1.5, 2, 3, 5, 10 and 15 m. It read ID 195 at all ten depths, including a 30 px print at 15 m.

These are discrete front-facing examples. The [500 mm printable sheet](printables/README.md) contains a **450 mm** marker.

## Which difficult images were checked?

These fixtures exercise `caracal_detect` on FAR, GRID, ARRAY16 and SC2. The [Anchor camera sweep](#camera-recall-and-pose) exercises `caracal_xr_detect`.

| Fixture | What passed |
| --- | --- |
| [Integration](../tests/integration.cpp) | Each profile reads ID 195 on nine images, including blur, noise with a gradient, a saturated spot, a covered patch, two cutouts and 33° and 65° tilts |
| [Multiple markers](../tests/integration.cpp) | Each profile returned four distinct IDs in order and retained two separated copies of ID 42 |
| [Exposure and tilt](../tests/track1_upgrades.cpp) | A shadow with a gain of 0.12 on each profile, three tone curves on GRID, a 77° tilt on FAR and GRID, and a 68° tilt with 45° in-plane rotation on ARRAY16 |
| [Window tests](../tests/caracal_tests.cpp) | Given the patch location and scale, `scoreWindow` identified 59/64 noisy 4 × 4 GRID patches with glare over the center 2 × 2 cells. At 4 px per cell it missed five and returned no wrong IDs |
| [Printable sheets](../tests/printables.py) | All 12 files matched fresh SVG output and gave ID 195 with a valid pose after rasterization |

These tests use particular images. Passing one 77° tilt doesn't guarantee detection at every smaller angle, distance, contrast or rotation.

## What happened in images without a marker?

| Test | Profiles | Detections / calls per profile |
| --- | --- | ---: |
| [Small negative images in eight families](../tests/integration.cpp) | FAR, GRID, ARRAY16, SC2 | 0/64 |
| [Structured clutter and noise](../tests/caracal_tests.cpp) | FAR, GRID, ARRAY16, SC2 | 0/288 |
| [Additional generated backgrounds](../tests/track1_upgrades.cpp) | FAR, GRID, ARRAY16, SC2 | 0/48 |
| [Blurred checkerboards, binary patterns and sinusoidal textures](../tests/motion_blur.cpp) | GRID, ARRAY16 | 0/120 |
| [Surfaces, spots, checkerboards and randomized dot lattices](../tests/test_caracal_sc2.cpp) | SC2 | 0/650 |
| [Natural clutter](../tests/test_caracal_xr.cpp) | `CARACAL_XR_ANCHOR` | 0/1,214 |
| [Ten random noise frames and six checkerboards](../tests/test_caracal_data.cpp) | DATA sizes rotate across frames | 0/16 total |

The 288-image set uses eight families of 32 images plus 32 additional saddle patterns. It enables both mirrored and inverted reads.

Those 288 images give **1,152 calls** across four profiles. Reusing an image across profiles doesn't create four independent scenes.

Zero detections in a finite set leaves uncertainty about less common backgrounds. For a deployment, add examples from the actual scene and count wrong IDs separately from empty results.

<details>
<summary>What was checked about memory use?</summary>

The ordinary Linux test build links allocation hooks around selected native calls. [`integration`](../tests/integration.cpp) reported zero calls to the wrapped allocators during its watched rendering and detection sections. Input images and scratch were allocated separately.

The [binary audit](../tests/audit_caracal.py) verifies all 61 exports under the single `CARACAL_1.0` symbol version (27 fiducial and calibration functions, eight monochrome XR functions, eight printable data-tag functions and 18 video functions, with zero leaked internal symbols). Both x86-64 builds have zero BSS in the core objects. The largest reported stack frame is 8,992 bytes with GCC, 10,344 bytes with Clang and 12,048 bytes in freestanding WebAssembly. The limit is 12,288 bytes **per function**. See the [SIMD guide](../simd_details.md) for instruction checks and the [usage guide](USAGE.md) for workspace sizing.

</details>

## Comparing detectors on the same input

Use the same rendered frame, camera intrinsics and measured print size for every detector. Record how much of the print is visible, where the mask lands, and whether the reader has a pose seed. A central patch and a missing corner can obscure the same area while leaving different landmarks.

Count every timed call, including misses. Report correct IDs with valid poses separately from wrong IDs and empty results. For pose error, report the number of successful fits alongside the distribution. State the search limit, since a call looking for several markers can keep searching after the first hit.

The [motion test](../tests/motion_blur.cpp), [tilt and occlusion checks](#which-difficult-images-were-checked) and [SC2 descent](DRONE_LANDING_SHOOTOUT.md) provide reproducible Caracal workloads.
