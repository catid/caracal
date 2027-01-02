# How fast and how accurate is Caracal?

In the [standalone motion test](#when-does-blur-recovery-help), the GRID reader found **64 of 64** markers with 40 px of simulated motion blur, with or without blur recovery. The median position error was **19.1 mm** with recovery disabled and **3.2 mm** with it enabled. If you only count IDs, you miss the difference.

These measurements use generated images and known camera parameters. They describe specific inputs to the [C API](USAGE.md). Time your own frames, including the ones with no marker, before choosing a frame budget.

[Competitor shootout](#competitor-fiducial-shootout-single-core-same-machine) · [Printable data tags](#printable-optical-data-tag-benchmarks-16--32--64-b) · [Monochrome XR](#monochrome-xr--2d-toroidal-ztcc-32-benchmarks) · [One frame](#how-long-does-one-frame-take) · [Exposure blur](#when-does-blur-recovery-help) · [Pose](#how-close-is-the-pose-to-the-known-answer) · [Calibration](#how-well-did-the-camera-fits-generalize) · [SC2](#what-range-did-sc2-cover) · [False detections](#what-happened-in-images-without-a-marker)

## How do I run the same workloads?

Run the standalone tests from the repository root on Linux with GCC, CMake and Python. The native `caracal_detect` runs use GCC 13.3 and a Release shared build. Automatic dispatch selects AVX-512BW on AMD Zen 5 and NEON on NVIDIA Grace. The [XR Anchor timings](#single-core-latency) use a separate runner.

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

[`bench`](../tests/bench.cpp) reads the same 480 × 480 grayscale frame repeatedly on one quiet, pinned core. It calls `caracal_detect` with the default flags, a single output entry and reused scratch. Every call must return ID 195 with a valid pose.

| Profile | x86-64 AVX-512BW Median (Range) | x86-64 Rate | ARMv8.0-A NEON Median (Range) | ARMv8.0-A Rate | V8 WASM SIMD128 Median | V8 WASM Scalar Median |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| FAR | **2.882 ms** (2.881–3.040 ms) | 347.03/s | **3.402 ms** (3.397–3.427 ms) | 293.92/s | **3.475 ms** | 3.691 ms |
| GRID | **4.035 ms** (4.031–4.116 ms) | 247.81/s | **4.745 ms** (4.740–4.758 ms) | 210.75/s | **4.380 ms** | 4.752 ms |
| ARRAY16 | **0.232 ms** (0.231–0.246 ms) | 4,316.25/s | **0.460 ms** (0.460–0.479 ms) | 2,171.57/s | **0.543 ms** | 1.603 ms |
| SC2 | **1.494 ms** (1.479–1.526 ms) | 669.52/s | **1.809 ms** (1.800–1.825 ms) | 552.72/s | **2.408 ms** | 2.408 ms |

The native benchmark warms up once per profile, then times nine batches of twelve calls. The range spans the nine batch means. Rates use the unrounded median. Individual frames can take longer. Grayscale input skips packed RGB conversion.

<details>
<summary>What is in the image and the timed region?</summary>

A front-facing 500 mm print is centered at (239.5, 239.5) with focal lengths of 600 px. The side spans 220 px for FAR, GRID and SC2, and 192 px for ARRAY16.

Each pixel inside the print samples `caracal_ink` once. Black, white and background intensities are 12, 235 and 128.

Texture generation, config initialization and workspace allocation happen before timing. The timer covers detection, decoding, refinement, pose and checking the returned status, count, ID and pose flag. The program prints `miss` on a failed warm-up and exits with code 2 on a failed timed read.

A centered, aligned ARRAY16 sheet is particularly favorable. The [blur experiment](#when-does-blur-recovery-help) uses a larger image, random rotations and a textured background. Its ARRAY16 searches take much longer.

For just the codebook search, see the [separate scorer timing](../simd_details.md#5-what-speedup-can-i-measure). A call to `caracal_score` accepts 64 measured votes. It doesn't look for a marker in an image.

</details>

## Competitor Fiducial Shootout (Single Core, Same Machine)

![Caracal compared with AprilTag 3, OpenCV ArUco, OpenCV AprilTag, OpenCV ChArUco and STag across latency, hard-case recall, landing descent and stress pose error](images/10_caracal_competitor_comparison.png)

### Hardware, upstream versions and fairness protocol

The six paired suites produced **280 rows from 22,272 timed detector evaluations**. All runs used one AMD Ryzen Threadripper PRO 9985WX core (Zen 5, Ubuntu 24.04.2), pinned to CPU 24 with `os.sched_setaffinity(0, {24})`. Native builds used GCC 13.3.0 with `-O3 -DNDEBUG`.

| Implementation | Build or dictionary | License |
| --- | --- | --- |
| Caracal | `catid/caracal` at `12615fa4`, AVX-512BW | BSD-3-Clause |
| AprilTag 3.4.5 | `AprilRobotics/apriltag` at `8948f95`, C, `nthreads=1` | BSD-2-Clause |
| STag HD15 | `bbenligiray/stag` at `53a3667`, C++ | MIT |
| OpenCV 4.13.0 ArUco | `DICT_6X6_1000` | Apache-2.0 |
| OpenCV 4.13.0 AprilTag | `DICT_APRILTAG_36h11` | Apache-2.0 |
| OpenCV 4.13.0 ChArUco | 5×5 board, `DICT_4X4_50` | Apache-2.0 |

OpenCV’s Python binding used `setNumThreads(1)`. For the C AprilTag detector, `dec=1` uses full resolution and `dec=2` halves each image dimension for detection.

The synthetic pinhole renderer used **16 samples per pixel** and known camera intrinsics. Common random numbers paired the 3D poses, optics, masks and motion blur across prints. The results describe these simulated scenes. A different print size, lens or background can change the ranking.

**Recall** counts frames with the correct ID and a valid 3D pose. Timings include misses. Position and rotation errors summarize successful poses only. The median is p50, and p90 and p95 are the 90th and 95th percentiles. A dash indicates that no pose was available to score.

### Suite A — Clean 640×480 tilted views

Each detector saw 128 unoccluded views of a 0.40 m target at 0.85–1.05 m, with 12°–26° tilt and noise σ = 2.5. Caracal can stop at the first detection with `max_det=1` or keep searching for up to eight with `max_det=8`. XR Anchor started cold on each frame.

| Detector and search limit | Recall | p50 / p95 (ms) | FPS at p50 | Position p50 / p90 (mm) | Rotation p50 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Caracal FAR `max_det=1` | 100.00% (128/128) | 2.165 / 3.236 | 461.9 | 0.290 / 0.332 | 0.015° |
| Caracal SC2 `max_det=1` | 100.00% (128/128) | 2.670 / 5.749 | 374.5 | 0.076 / 0.148 | 0.017° |
| Caracal GRID `max_det=1` | 100.00% (128/128) | 2.814 / 4.657 | 355.4 | 0.265 / 0.298 | 0.006° |
| Caracal ARRAY16 `max_det=1` | 100.00% (128/128) | 3.519 / 3.895 | 284.2 | 0.014 / 0.038 | 0.005° |
| Caracal XR Anchor (cold) | 100.00% (128/128) | 4.813 / 4.935 | 207.8 | 0.040 / 0.095 | 0.015° |
| Caracal SC2 `max_det=8` | 100.00% (128/128) | 6.005 / 9.724 | 166.5 | 0.076 / 0.148 | 0.017° |
| Caracal ARRAY16 `max_det=8` | 100.00% (128/128) | 8.511 / 9.266 | 117.5 | 0.014 / 0.038 | 0.005° |
| Caracal FAR `max_det=8` | 100.00% (128/128) | 11.704 / 13.016 | 85.4 | 0.290 / 0.332 | 0.015° |
| Caracal GRID `max_det=8` | 100.00% (128/128) | 14.155 / 16.096 | 70.6 | 0.265 / 0.298 | 0.006° |
| OpenCV ArUco 6×6 | 87.50% (112/128) | 1.483 / 1.530 | 674.3 | 0.652 / 0.882 | 0.088° |
| OpenCV ChArUco 5×5 | 100.00% (128/128) | 2.396 / 2.634 | 417.4 | 1.110 / 1.213 | 0.082° |
| AprilTag 3 (C, dec=2) | 100.00% (128/128) | 3.914 / 4.340 | 255.5 | 1.097 / 1.195 | 0.042° |
| STag HD15 | 98.44% (126/128) | 4.078 / 4.940 | 245.2 | 1.371 / 1.601 | 0.081° |
| AprilTag 3 (C, dec=1) | 100.00% (128/128) | 17.370 / 18.598 | 57.6 | 1.099 / 1.199 | 0.038° |
| OpenCV AprilTag 36h11 | 100.00% (128/128) | 45.586 / 53.328 | 21.9 | 0.908 / 0.991 | 0.059° |

**OpenCV ArUco** had the lowest median latency (1.483 ms) and returned 112/128 poses. **FAR** was fastest among the configurations with 128/128 poses (2.165 ms). **ARRAY16** had the smallest median position error (0.014 mm).

**480×480 highlights.** The pixel-aligned and frontal sets each used 128 frames. With `max_det=1`, ARRAY16 took 0.236 ms on the pixel-aligned set and 3.173 ms on the frontal set. SC2 took 1.475 ms and 1.549 ms respectively. On frontal views, AprilTag 3 at `dec=2` took 0.667 ms with 1.607 mm median position error. Recall was 100% in each of these cases.

### Suite B — Extreme grazing tilt from 0° to 80°

Each angle used 64 frames at 640×480 with a 0.50 m target. The angle columns show recall. At 80°, the results include median and p90 position errors and median rotation error.

| Detector | 0° | 45° | 60° | 70° | 75° | 80° | 80° position p50 / p90 (mm) | 80° rotation p50 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Caracal FAR | 100% | 100% | 100% | 100% | 100% | 100% | 0.319 / 0.413 | 0.005° |
| Caracal GRID | 100% | 100% | 100% | 100% | 100% | 100% | 0.227 / 0.373 | 0.005° |
| Caracal SC2 | 100% | 100% | 100% | 98.44% | 95.31% | 53.12% | 0.117 / 0.307 | 0.013° |
| Caracal ARRAY16 | 100% | 100% | 100% | 84.38% | 25% | 1.56% | 0.578 / 0.578 | 0.056° |
| AprilTag 3 (C, dec=2) | 100% | 100% | 100% | 100% | 100% | 98.44% | 1.057 / 1.114 | 0.069° |
| AprilTag 3 (C, dec=1) | 100% | 100% | 98.44% | 100% | 100% | 95.31% | 1.055 / 1.106 | 0.068° |
| OpenCV ArUco 6×6 | 71.88% | 67.19% | 76.56% | 76.56% | 82.81% | 84.38% | 3.220 / 16.450 | 0.404° |
| OpenCV AprilTag 36h11 | 78.12% | 67.19% | 82.81% | 78.12% | 85.94% | 81.25% | 0.901 / 1.023 | 0.056° |
| OpenCV ChArUco 5×5 | 100% | 100% | 100% | 100% | 65.62% | 32.81% | 3.496 / 14.257 | 0.445° |
| STag HD15 | 100% | 4.69% | 0% | 0% | 0% | 0% | — | — |

FAR and GRID returned a pose on every frame. At 80°, AprilTag 3 at `dec=2` retained 98.44% recall. ARRAY16 returned just one pose at that angle, so its median and p90 describe the same frame.

### Suite C — Occlusion and missing outer corners

Each mask used 64 frames at 640×480 with a 0.45 m target. The first five columns count hidden outer corners. The next three give the area covered by a half-plane mask. The last mask covers an interior patch. All entries are recall.

| Detector | 0 | 1 | 2 | 3 | 4 | 30% | 50% | 70% | Blob 20% |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Caracal ARRAY16 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| Caracal GRID | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 75% | 100% |
| Caracal FAR | 100% | 96.88% | 85.94% | 70.31% | 67.19% | 0% | 0% | 0% | 100% |
| Caracal XR Anchor | 100% | 50% | 0% | 0% | 0% | 48.44% | 100% | 0% | 0% |
| OpenCV ChArUco 5×5 | 100% | 100% | 100% | 100% | 100% | 100% | 54.69% | 0% | 100% |
| STag HD15 | 100% | 85.94% | 0% | 0% | 0% | 23.44% | 0% | 0% | 1.56% |
| AprilTag 3 (C, dec=1) | 100% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| OpenCV AprilTag 36h11 | 98.44% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| OpenCV ArUco 6×6 | 87.50% | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |

- **ARRAY16** kept 100% recall with all four corners hidden (0.222 mm median position error) and with 70% of the print covered (1.893 mm).
- **OpenCV ChArUco** also reached 100% with all four corners hidden. Half-plane recall fell to 54.69% at 50% coverage and 0% at 70%.
- **XR Anchor** reached 100% recall with 0.076 mm median position error at 50% coverage. The 30% mask gave 48.44% recall. Mask placement matters as well as area.

### Suite D — Heavy linear motion blur from 0 to 40 px at 800×800

Each blur length used 64 views of a 0.40 m target. The first four columns give recall. Rows marked “+ recovery” enable `CARACAL_FLAG_MOTION_BLUR`. The [standalone motion test](#when-does-blur-recovery-help) uses a separate set of scenes.

| Detector | 0 px | 10 px | 20 px | 40 px | 40 px position p50 / p90 (mm) | 40 px rotation p50 | 40 px time p50 (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Caracal GRID + recovery | 100% | 100% | 100% | 100% | 5.625 / 7.912 | 0.838° | 12.295 |
| Caracal GRID | 100% | 100% | 100% | 100% | 59.664 / 96.747 | 1.890° | 9.967 |
| Caracal ARRAY16 + recovery | 100% | 98.44% | 98.44% | 70.31% | 2.267 / 12.974 | 1.885° | 58.270 |
| Caracal FAR | 100% | 100% | 100% | 100% | 15.672 / 32.663 | 1.342° | 9.412 |
| AprilTag 3 (C, dec=2) | 100% | 100% | 100% | 29.69% | 4.828 / 7.189 | 1.631° | 9.780 |
| AprilTag 3 (C, dec=1) | 100% | 100% | 1.56% | 0% | — | — | 40.717 |
| OpenCV ArUco 6×6 | 100% | 100% | 100% | 95.31% | 71.235 / 83.740 | 15.802° | 6.692 |
| OpenCV AprilTag 36h11 | 100% | 100% | 10.94% | 0% | — | — | 98.284 |
| OpenCV ChArUco 5×5 | 100% | 98.44% | 0% | 0% | — | — | 6.959 |
| STag HD15 | 98.44% | 57.81% | 3.12% | 0% | — | — | 4.111 |

At **40 px**, GRID kept 100% recall with either setting. Recovery reduced median position error from 59.664 to 5.625 mm (**10.6×**) and p90 from 96.747 to 7.912 mm (**12.2×**). Median latency rose from 9.967 to 12.295 ms.

OpenCV ArUco still returned poses on 95.31% of frames, with median errors of **71.235 mm and 15.802°**. AprilTag 3 at `dec=2` reached 29.69% recall. Full-resolution AprilTag 3, OpenCV AprilTag, ChArUco and STag returned no valid poses.

### Suite E — Precision landing from 50 m to 3 cm (1,667× scale span)

A 640×480 camera viewed a 4.0 m pad at seven heights, with 64 frames per height and offset. AprilTag 3 used a single 36h11 tag, a three-level center-nested layout (4.0, 0.60 and 0.09 m) or a three-level recursive layout (Custom48h12 and 36h11). Each cell gives **recall / median position error in mm**.

#### On-axis descent

| Height | Caracal SC2 | Single AprilTag 3 | Nested AprilTag 3 | Recursive AprilTag 3 |
| --- | ---: | ---: | ---: | ---: |
| 50 m | 100% / 79.361 | 100% / 45.423 | 98.44% / 45.245 | 100% / 55.770 |
| 15 m | 100% / 0.925 | 100% / 13.111 | 100% / 23.549 | 100% / 102.399 |
| 5 m | 100% / 0.350 | 0% / — | 75% / 199.950 | 100% / 151.478 |
| 1.5 m | 100% / 0.070 | 0% / — | 100% / 1.501 | 100% / 1.543 |
| 0.5 m | 100% / 0.009 | 0% / — | 100% / 0.441 | 100% / 0.443 |
| 0.15 m | 100% / 0.012 | 0% / — | 4.69% / 3.255 | 4.69% / 3.268 |
| 0.03 m | 100% / 0.001 | 0% / — | 0% / — | 0% / — |
| **Total recall** | 448/448 (100.00%) | 128/448 (28.57%) | 306/448 (68.30%) | 323/448 (72.10%) |

At **50 m**, the pad spanned just 64 px. The single AprilTag 3 had lower median error than SC2 (45.4 mm versus 79.4 mm). At **15 m**, SC2 had **14.2× lower error** (0.925 mm versus 13.111 mm). Both had 100% recall at both heights.

At the **5 m scale handoff**, the recursive layout kept 100% recall but its median error reached 151.478 mm. The nested layout reached 199.950 mm at 75% recall. SC2 measured 0.350 mm at 100% recall.

#### Descent with a 180 mm lateral wind offset

| Height | Caracal SC2 | Single AprilTag 3 | Nested AprilTag 3 | Recursive AprilTag 3 |
| --- | ---: | ---: | ---: | ---: |
| 50 m | 100% / 96.696 | 100% / 45.686 | 93.75% / 45.162 | 100% / 50.116 |
| 15 m | 100% / 0.803 | 100% / 13.182 | 100% / 24.503 | 100% / 107.085 |
| 5 m | 100% / 0.335 | 0% / — | 70.31% / 183.564 | 100% / 114.118 |
| 1.5 m | 100% / 0.100 | 0% / — | 100% / 2.179 | 100% / 1.869 |
| 0.5 m | 100% / 0.013 | 0% / — | 3.12% / 4.446 | 3.12% / 4.461 |
| 0.15 m | 100% / 0.016 | 0% / — | 0% / — | 0% / — |
| 0.03 m | 98.44% / 0.001 | 0% / — | 0% / — | 0% / — |
| **Total recall** | 447/448 (99.78%) | 128/448 (28.57%) | 235/448 (52.46%) | 258/448 (57.59%) |

SC2 returned **448/448** poses on-axis and **447/448** with the offset. The one miss was at 3 cm. With the offset, both multilevel AprilTag layouts fell to 3.12% recall at 0.5 m and returned no poses at 0.15 m or 0.03 m.

### Suite F — Structured clutter, false positives and memory safety

Each detector saw the same 288 hostile 640×480 frames without markers. FAR, GRID, ARRAY16 and SC2 each searched all four mirror and polarity combinations with `ALLOW_MIRRORED | ALLOW_INVERTED`. The timings include that 4× search.

| Detector | Frames with false positives | Crashes | p50 (ms) | p95 (ms) |
| --- | ---: | ---: | ---: | ---: |
| Caracal FAR | 0/288 | 0/288 | 164.977 | 371.195 |
| Caracal GRID | 0/288 | 0/288 | 438.458 | 791.798 |
| Caracal ARRAY16 | 0/288 | 0/288 | 238.759 | 451.326 |
| Caracal SC2 | 0/288 | 0/288 | 20.705 | 48.631 |
| AprilTag 3 (C, dec=1) | 0/288 | 0/288 | 19.268 | 25.052 |
| AprilTag 3 (C, dec=2) | 0/288 | 0/288 | 4.978 | 6.970 |
| STag HD15 | 0/288 | 10/288 | 4.153 | 9.001 |
| OpenCV ArUco 6×6 | 0/288 | 0/288 | 9.048 | 25.306 |
| OpenCV AprilTag 36h11 | 0/288 | 0/288 | 58.441 | 79.535 |
| OpenCV ChArUco 5×5 | 0/288 | 0/288 | 8.939 | 26.877 |

No detector reported a false positive. The upstream C++ STag HD15 build crashed on **10/288 frames (3.47%)** with `SIGSEGV` or `SIGABRT` and reports of heap corruption. Crashes count separately from false positives. These observations apply to the builds and frames tested. A crash-free run cannot establish memory safety.

### Reproducing the figure

Run the [plotter](../scripts/plot_competitor_comparison.py) from the repository root with Matplotlib installed.

```sh
python3 -B -W error::UserWarning scripts/plot_competitor_comparison.py
```

The command redraws the chart from its embedded verified table. To plot a fresh shootout run, append `--csv` followed by the path to its results.

## Printable Optical Data-Tag Benchmarks (16 / 32 / 64 B)

The [native camera test](../tests/test_caracal_data.cpp) renders 384 × 384 images with a 900 px focal length. Each view combines a 25° tilt, 110 hidden columns, Gaussian blur (σ = 1.6 px) and glare. The reader uses `CARACAL_DATA_DEEP`. Each hit must return the original bytes and pass the pose checks.

![Three example tags and the fraction of payloads recovered in the combined camera test](images/09_caracal_data_tags.png)

| Payload | Bobcat (N, K) | Active grid | Framed / padded side | Pilots / format cells / data quads | Verified hits |
| --- | --- | --- | --- | --- | ---: |
| 16 B | (336, 168) | 20 × 20 | 22 / 26 | 48 / 16 / 84 | 82 / 100 |
| 32 B | (592, 296) | 26 × 26 | 28 / 32 | 68 / 16 / 148 | 71 / 100 |
| 64 B | (1024, 552) | 34 × 34 | 36 / 40 | 116 / 16 / 256 | 73 / 100 |

The [recorded counts](images/data_recovery.csv) come from a Linux x86-64 Release shared build using Bobcat 2.0.0. The 16 B and 32 B tags use tail-biting convolutional codes. The 64 B tag uses QC-LDPC. Each size has its own deterministic sequence of payloads and scenes. The single-frame test measures recovery without temporal combining.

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
| x86-64 AVX-512BW (`GCC 13.3`) | 0.606 µs | 0.726 µs | 70.9 µs | 49.7 µs |
| x86-64 AVX2 (`GCC 13.3`) | 0.669 µs | 0.791 µs | 70.9 µs | 49.8 µs |
| x86-64 Scalar (`GCC 13.3`) | 0.805 µs | 0.924 µs | 71.1 µs | 49.9 µs |
| ARMv8.0-A NEON (`GCC 13.3`) | 0.877 µs | 0.931 µs | 90.8 µs | 60.8 µs |
| ARMv8.0-A Scalar (`GCC 13.3`) | 0.972 µs | 1.025 µs | 91.0 µs | 60.9 µs |
| V8 WASM SIMD128 (`Node 24`) | 0.872 µs | 0.800 µs | 68.5 µs | 47.9 µs |

These medians describe fixed inputs. Individual frame times can vary with the mask and the pose seed.

### Detection records and module sizes

The x86-64 GCC, x86-64 Clang and ARMv8.0-A GCC runs produced identical SHA-256 hashes for their XR test files. The [parity fixture](../bindings/wasm/test_xr.mjs) matches each of six 2,616-byte detection records byte for byte in V8 WASM SIMD128 and Scalar. It covers clean, occluded and noisy tilted views, each with and without a pose seed.

Both freestanding modules export the same 61 C functions as the `CARACAL_1.0` native interface, including 18 video functions, with **zero host imports**. The linked sizes below use Bobcat 2.0.0, WASI SDK 27, `-O3` and Node 24.8.0. The largest reported WebAssembly stack frame is **12,048 bytes**.

| Module | Raw bytes | Brotli-11 bytes | Brotli-11 KiB |
| --- | ---: | ---: | ---: |
| `caracal_scalar.wasm` | 1,630,247 | 530,210 | 517.8 |
| `caracal_simd128.wasm` | 1,939,479 | 574,127 | 560.7 |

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

The sanitizer run reported zero leaks. The ordinary Linux test build links allocation hooks around selected native calls. [`integration`](../tests/integration.cpp) reported zero calls to the wrapped allocators during its watched rendering and detection sections. Input images and scratch were allocated separately.

The [binary check](../tests/audit_caracal.py) verifies all 61 exports under the single `CARACAL_1.0` symbol version (27 fiducial and calibration functions, eight monochrome XR functions, eight printable data-tag functions and 18 video functions, with zero leaked internal symbols). Both x86-64 builds have zero BSS in the core objects. Including the embedded Bobcat objects, the largest reported stack frames were 11,616 bytes with GCC 13 and 11,528 bytes with Clang 20. The limit is 12,288 bytes **per function**. See the [SIMD guide](../simd_details.md) for instruction checks and the [usage guide](USAGE.md) for workspace sizing.

</details>

## Comparing detectors on the same input

Use the same rendered frame, camera intrinsics and measured print size for every detector. Record how much of the print is visible, where the mask lands, and whether the reader has a pose seed. A central patch and a missing corner can obscure the same area while leaving different landmarks.

Count every timed call, including misses. Report correct IDs with valid poses separately from wrong IDs and empty results. For pose error, report the number of successful fits alongside the distribution. State the search limit, since a call looking for several markers can keep searching after the first hit.

The [motion test](../tests/motion_blur.cpp), [tilt and occlusion checks](#which-difficult-images-were-checked) and [SC2 descent](DRONE_LANDING_SHOOTOUT.md) provide reproducible Caracal workloads.
