# How fast and how accurate is Caracal?

In the [standalone motion test](#when-does-blur-recovery-help), the GRID reader found **64 of 64** markers with 40 px of simulated motion blur, with or without blur recovery. The median position error changed from **19.1 mm to 3.2 mm**. If you only count IDs, you miss the difference.

These measurements use generated images and known camera parameters. They describe specific inputs to the [C API](USAGE.md). Time your own frames, including the ones with no marker, before choosing a frame budget.

[Baseline shootout](#baseline-fiducial-shootout-same-machine-single-core) · [Printable data tags](#printable-optical-data-tag-benchmarks-16--32--64-b) · [Monochrome XR](#monochrome-xr--2d-toroidal-ztcc-32-benchmarks) · [One frame](#how-long-does-one-frame-take) · [Exposure blur](#when-does-blur-recovery-help) · [Pose](#how-close-is-the-pose-to-the-known-answer) · [Calibration](#how-well-did-the-camera-fits-generalize) · [SC2](#what-range-did-sc2-cover) · [False detections](#what-happened-in-images-without-a-marker)

## How do I run the same workloads?

Run the standalone tests from the repository root on Linux with GCC, CMake and Python. The `caracal_detect` measurements for FAR, GRID, ARRAY16 and SC2 use GCC 13.3, a Release shared build and an AMD Ryzen Threadripper PRO 9985WX. Automatic dispatch selects AVX-512BW. The [XR Anchor timings](#single-core-latency) and [baseline comparison](#reproducing-the-shootout) use separate runners.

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

![Caracal 1.0 printable optical data tags, 3D projective stress recovery, and 3-ISA single-core latencies](images/09_caracal_data_tags.png)

`CARACAL_DATA_16B`, `CARACAL_DATA_32B` and `CARACAL_DATA_64B` pair 144-ray outer-frame acquisition, calibrated three-side projective square completion, subpixel step-edge homography polish and Lucky 5-tap 2D spatial ISI equalization with privately embedded [`Bobcat 1.0`](https://github.com/catid/bobcat) (`10.5281/zenodo.25764168`, `-DBOBCAT_SLIM_ZT=ON`) `bobcat_glare_filter_quads224_q4` spatial glare conditioning, `BOBCAT_FLAG_LOW_RAM_32K` (`32,768 B` L1) Zero-Tail `v = 11` trellis + projected-syndrome `IDA*` list search, `Sip40` 40-bit `SipHash-2-4` authentication, and 9-point `caracal_estimate_pose` (`6×6` pose covariance).

### Geometry, code parameters and caller-owned workspace footprint

| Size | Payload | Zero-Tail Code `(N, K)` | Active Grid | Outer Frame | Padded Print | Format Ring | `D4` Pilots | `2×2` Data Quads | SVG Bytes | Workspace (`384²` / `640×480` / `1280×720`) |
| --- | ---: | --- | :---: | :---: | :---: | :---: | ---: | ---: | ---: | ---: |
| `CARACAL_DATA_16B` | **16 B** (128 b) | **(336, 168)** (`+40b` Sip40) | `20×20` | `22×22` | `26×26` (676) | 16 `RM(1,4)` | 48 | 84 | 1,987 B | `1,068,799 B` (`1.02 MiB`) / `1.82 MiB` / `4.90 MiB` |
| `CARACAL_DATA_32B` | **32 B** (256 b) | **(592, 296)** (`+40b` Sip40) | `26×26` | `28×28` | `32×32` (1,024) | 16 `RM(1,4)` | 68 | 148 | 3,230 B | `1,068,799 B` (`1.02 MiB`) / `1.82 MiB` / `4.90 MiB` |
| `CARACAL_DATA_64B` | **64 B** (512 b) | **(1024, 552)** (`+40b` Sip40) | `34×34` | `36×36` | `40×40` (1,600) | 16 `RM(1,4)` | 116 | 256 | 5,044 B | `1,068,799 B` (`1.02 MiB`) / `1.82 MiB` / `4.90 MiB` |

### Clean digital encode, render and end-to-end detect + decode + pose latency

Measured on one quiet pinned core (`GCC 13.3` Release and Node 24 V8, `12 px/cell` → `312×312`, `384×384`, `480×480`; `--wrap=malloc/calloc/realloc/aligned_alloc` confirms **`0` heap allocations** across every call):

| Size (`Frame`) | Backend / ISA | `encode_grid` `p50` (`p99`) | `render_gray` `p50` | `render_svg` `p50` | `detect` (`FAST`) `p50` | `detect` (`DEEP`) `p50` (`p99`) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `CARACAL_DATA_16B` (`312×312`) | x86-64 AVX-512BW | **3.34 µs** (3.54 µs) | 52.8 µs | 5.26 µs | 492.9 µs | **495.4 µs** (500.5 µs) |
| `CARACAL_DATA_16B` (`312×312`) | ARMv8.0-A NEON | **5.12 µs** (5.96 µs) | 18.1 µs | 10.3 µs | 1,026.5 µs | **1,025.3 µs** (1,027.5 µs) |
| `CARACAL_DATA_16B` (`312×312`) | V8 WASM SIMD128 | **5.77 µs** | 24.6 µs | — | 907.1 µs | **885.8 µs** (1,362.6 µs) *(5.8× vs Scalar 5.17 ms)* |
| `CARACAL_DATA_32B` (`384×384`) | x86-64 AVX-512BW | **5.66 µs** (5.90 µs) | 94.9 µs | 8.53 µs | 662.4 µs | **662.6 µs** (675.0 µs) |
| `CARACAL_DATA_32B` (`384×384`) | ARMv8.0-A NEON | **8.84 µs** (8.96 µs) | 29.0 µs | 16.8 µs | 1,559.8 µs | **1,557.0 µs** (1,561.0 µs) |
| `CARACAL_DATA_32B` (`384×384`) | V8 WASM SIMD128 | **7.77 µs** | 55.5 µs | — | 1,370.5 µs | **1,342.2 µs** (1,738.5 µs) *(7.5× vs Scalar 10.13 ms)* |
| `CARACAL_DATA_64B` (`480×480`) | x86-64 AVX-512BW | **9.77 µs** (10.12 µs) | 126.3 µs | 14.5 µs | 985.3 µs | **975.6 µs** (987.9 µs) |
| `CARACAL_DATA_64B` (`480×480`) | ARMv8.0-A NEON | **14.95 µs** (15.07 µs) | 47.1 µs | 28.6 µs | 2,707.3 µs | **2,705.1 µs** (2,711.3 µs) |
| `CARACAL_DATA_64B` (`480×480`) | V8 WASM SIMD128 | **12.16 µs** | 58.7 µs | — | 2,327.0 µs | **2,295.6 µs** (2,475.6 µs) *(10.0× vs Scalar 22.89 ms)* |

### 3D projective stress suite (`2,400` scenes + `1,000` adversarial decoys)

Evaluated across `100` randomized 3D projective scenes per condition (`384 × 384`, `fx = fy = 900`, `140 mm` print at `~0.49 m`, `CARACAL_DATA_DEEP`, `-ffp-contract=off` bit-identical recovery and `verify_calls` across x86-64 AVX-512BW and ARMv8.0-A NEON, **`0` wrong deliveries across all `2,400` frames**):

| Condition (`384 × 384`) | Size | Verified Recovery | Wrong Deliveries | Mean `verify_calls` | AVX-512BW `p50` (`p99`) | ARMv8.0-A NEON `p50` (`p99`) | Median Pos / Angle / Reproj Error |
| --- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Clean 3D** (`0°` tilt, $`\sigma_{\mathrm{psf}}=0.45`$ px, $`\sigma_n=1.5`$ DN) | `16 / 32 / 64 B` | **100 / 100 / 100** | `0` | 1.00 / 1.00 / 1.00 | **0.825 / 0.929 / 1.148 ms** | **1.832 / 2.198 / 3.125 ms** | 0.69–3.82 mm / 0.21–1.21° / ≤ 0.13 px |
| **Heavy Defocus** (`5°` tilt, $`\sigma_{\mathrm{psf}}=2.00`$ px) | `16 / 32 / 64 B` | **100 / 100 / 100** | `0` | 1.00 / 1.00 / 1.00 | **0.829 / 0.923 / 1.170 ms** | **1.824 / 2.199 / 3.143 ms** | 0.03–0.30 mm / ≤ 0.09° / ≤ 0.02 px |
| **40° 3D Projective Tilt** ($`\sigma_{\mathrm{psf}}=0.65`$ px) | `16 / 32 / 64 B` | **100 / 100 / 100** | `0` | 1.00 / 1.00 / 1.00 | **0.855 / 0.943 / 1.219 ms** | **1.865 / 2.245 / 3.189 ms** | 0.26–1.79 mm / 0.09–0.62° / ≤ 0.31 px |
| **Heavy Sensor Noise (`6 dB` SNR, $`\sigma_n=40.1`$ DN)** | `16 / 32 / 64 B` | **100 / 100 / 100** | `0` | 1.00 / 1.00 / 1.00 | **0.868 / 0.939 / 1.182 ms** | **1.855 / 2.223 / 3.163 ms** | 0.18–0.35 mm / 0.31–0.58° / ≤ 0.13 px |
| **25% Geometric Occlusion** (`8°` tilt, half-plane/corner/disk) | `16 / 32 / 64 B` | **98 / 100 / 100** | `0` | 1.00 / 1.00 / 1.00 | **0.862 / 0.952 / 1.212 ms** | **1.828 / 2.210 / 3.175 ms** | 0.42–2.94 mm / 0.18–1.30° / ≤ 0.20 px |
| **10% Specular Glare Streak** (`200–260` DN saturation) | `16 / 32 / 64 B` | **99 / 100 / 99** | `0` | 1.00 / 1.00 / 1.00 | **0.877 / 0.959 / 1.224 ms** | **1.830 / 2.205 / 3.144 ms** | 0.34–2.60 mm / 0.13–0.78° / ≤ 0.16 px |
| **25% Dual Specular Glare Streaks** (`200–260` DN) | `16 / 32 / 64 B` | **38 / 57 / 47** | `0` | 1.71 / 1.02 / 1.13 | **1.041 / 1.083 / 1.628 ms** | **2.529 / 2.288 / 5.450 ms** | 0.37–2.37 mm / 0.16–1.39° / ≤ 0.44 px |
| **Combined `25°` Tilt + `28.6%` FOV Crop + Defocus ($`\sigma=1.6`$) + `10%` Glare** | `16 B` | **83 / 100** | `0` | 1.04 | **0.980 ms** (1.344 ms) | **1.962 ms** (3.238 ms) | 0.23 mm / 0.10° / 0.05 px |
| **Combined `25°` Tilt + `28.6%` FOV Crop + Defocus ($`\sigma=1.6`$) + `10%` Glare** | `32 B` | **73 / 100** | `0` | 1.38 | **1.066 ms** (1.752 ms) | **2.343 ms** (4.961 ms) | 0.10 mm / 0.07° / 0.05 px |
| **Combined `25°` Tilt + `28.6%` FOV Crop + Defocus ($`\sigma=1.6`$) + `10%` Glare** | `64 B` | **62 / 100** | `0` | 1.55 | **1.357 ms** (2.596 ms) | **3.323 ms** (8.682 ms) | 0.14 mm / 0.06° / 0.04 px |

On `1,000` marker-free `384 × 384` decoy frames (`500` random white-noise frames and `500` high-contrast multi-pitch `6..24 px` checkerboards), `caracal_data_detect` returned **`0 / 1,000` false accepts** (`0.427 ms` and `0.456 ms` median rejection on AVX-512BW; `0.955 ms` and `0.727 ms` on ARMv8.0-A NEON). Run the native and WASM data-tag suites with:

```sh
CARACAL_DATA_FULL_BENCH=1 build/test_caracal_data
node bindings/wasm/test_data.mjs
```

## Monochrome XR & 2D Toroidal ZTCC-32 Benchmarks

### Camera recall and pose

The [camera test](../tests/test_caracal_xr.cpp) reads each synthetic **640×640** view of `CARACAL_XR_ANCHOR` twice, first from a cold start and then with a nearby pose prior. Anchor recovers **66/66** views cold and **66/66** tracked. Across both reads, the largest errors against the [known camera pose](../tests/xr_camera.hpp) are **0.2990 mm** in position and **0.0731°** in rotation.

The sweep spans tilts from **0° to 75°** and gamma values from **1/2.4 to 2.4**. Half-plane, corner, disk and finger masks cover up to **55%** of the print. Other cases hide all four corners, add specular glare, apply Brown–Conrady or Kannala–Brandt distortion, or simulate rolling shutter. Two masks of equal area can hide different checkers and coded cells, so the recall applies to these specific views.

The reader records **0 / 1,214** false accepts on natural clutter and rejects **80/80** prints with an incorrect check field. The latter test changes each of the 40 bits in turn, both before and after [check-bit labeling](../codec_details.md#what-does-the-40-bit-check-verify).

### Single-core latency

The [native](../tests/bench_xr.cpp) and [Node V8](../tests/bench_xr.mjs) runners each use one pinned core. Each entry is the median of **31 batch means** for `CARACAL_XR_ANCHOR`. The **56% occlusion** in this timing test covers the leftmost nine of 16 columns. The [55% example](../README.md#how-does-monochrome-xr-read-through-an-occlusion) shows a different mask.

- **Decode** starts with cell evidence for 32 IDs and includes ZTCC-32 error correction and the 40-bit SipHash-2-4 check. Each batch contains 1,024 calls.
- **Track** times 32 calls per batch to `caracal_xr_detect` on a **640×640** frame with a pose prior. Each call includes sampling, decoding and 6-DoF pose refinement. Both timings exclude cold acquisition.

| Backend | Decode, clean | Decode, 56% | Track, clean | Track, 56% |
| --- | ---: | ---: | ---: | ---: |
| x86-64 AVX-512BW (`GCC 13.3`) | **0.628 µs** | **0.744 µs** | **70.7 µs** | **49.5 µs** |
| x86-64 AVX2 (`GCC 13.3`) | 0.698 µs | 0.802 µs | 70.8 µs | **49.5 µs** |
| x86-64 Scalar (`GCC 13.3`) | 0.818 µs | 0.932 µs | 70.8 µs | 49.8 µs |
| ARMv8.0-A NEON (`GCC 13.3`) | **0.883 µs** | **0.914 µs** | 90.9 µs | 60.7 µs |
| ARMv8.0-A Scalar (`GCC 13.3`) | 0.989 µs | 1.019 µs | 91.0 µs | 60.8 µs |
| V8 WASM SIMD128 (`Node 24`) | **0.880 µs** | **0.797 µs** | **69.4 µs** | **49.1 µs** |

These medians describe fixed inputs. Individual frame times can vary with the mask and the pose prior.

### Detection records and module sizes

The **five-way SHA-256 comparison** confirms byte-identical results across x86-64 GCC, x86-64 Clang, ARMv8.0-A GCC, V8 WASM SIMD128 and V8 WASM Scalar. The [parity fixture](../bindings/wasm/test_xr.mjs) checks six 2,616-byte detection records, covering clean, occluded and noisy tilted views, each with and without a pose prior.

ASan+UBSan+LSan report **0 leaks**. The allocation hooks count **0** heap allocations during detection. Across all 43 unified `CARACAL_1.0` exports (`27` fiducial/calibration + `8` monochrome XR + `8` printable data tag), the freestanding WASM modules have **0 host imports** (`0 B` `.bss`, `max_stack = 12,048 B <= 12,288 B`): `caracal_simd128.wasm` measures **`1,420,163 B` (`1,386.9 KiB` raw, `441.3 KiB` Brotli-11, `6,225` SIMD128 instructions, `0` relaxed-SIMD)** and `caracal_scalar.wasm` measures **`1,354,482 B` (`1,322.7 KiB` raw, `426.4 KiB` Brotli-11, `0` SIMD opcodes)**.

<details>
<summary>Run the XR camera, codec and timing fixtures</summary>

Use a Release test build and choose an available CPU. The WebAssembly command also builds a separate benchmark module. The parity command writes native records for both WASM modules to replay.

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
| Previous estimate as prior, `sigma_px = 0.28` | 0 | 262.973° |

The sequence starts with a close prior. A prior can also favor the wrong branch. The solver reports the same ambiguity ratio with or without that prior.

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
| [Random white noise and multi-pitch checkerboards](../tests/test_caracal_data.cpp) | `CARACAL_DATA_16B`, `32B`, `64B` | 0/1,000 |

The 288-image set uses eight families of 32 images plus 32 additional saddle patterns. It enables both mirrored and inverted reads.

Those 288 images give **1,152 calls** across four profiles. Reusing an image across profiles doesn't create four independent scenes.

Zero detections in a finite set leaves uncertainty about less common backgrounds. For a deployment, add examples from the actual scene and count wrong IDs separately from empty results.

<details>
<summary>What was checked about memory use?</summary>

The ordinary Linux test build links allocation hooks around selected native calls. [`integration`](../tests/integration.cpp) reported zero calls to the wrapped allocators during its watched rendering and detection sections. Input images and scratch were allocated separately.

The [binary audit](../tests/audit_caracal.py) verifies all 43 exports under the single `CARACAL_1.0` symbol version (27 fiducial and calibration functions, eight monochrome XR functions and eight printable data-tag functions, with zero leaked internal symbols). Both x86-64 builds have zero BSS in the core objects. The largest reported stack frame is 8,992 bytes with GCC, 10,344 bytes with Clang and 12,048 bytes in freestanding WebAssembly. The limit is 12,288 bytes **per function**. See the [SIMD guide](../simd_details.md) for instruction checks and the [usage guide](USAGE.md) for workspace sizing.

</details>

## Baseline Fiducial Shootout (Same Machine, Single Core)

On tilted 640×480 images, **ARRAY16** had the lowest median position error at **0.014 mm**, and **OpenCV ArUco** had the lowest median latency at **1.517 ms**. When the camera looked almost edge-on at 80°, **GRID** and **FAR** were the only detectors to return a pose on every frame.

[A · Latency and pose](#suite-a--latency-and-pose) · [B · Grazing tilt](#suite-b--grazing-tilt) · [C · Occlusion](#suite-c--occlusion) · [D · Motion blur](#suite-d--motion-blur) · [E · Landing descent](#suite-e--landing-descent) · [F · Clutter](#suite-f--clutter) · [Reproduction](#reproducing-the-shootout)

The six suites cover **270 combinations of detector and test condition** and **21,568 evaluations**, including misses and interrupted calls. The renderer projects each pattern with known camera parameters. In the paired tests it holds pose, physical size and focal length constant across detectors. Suites A–D reuse a single ID for each marker type and a fixed ChArUco board. Results can change with the ID, camera or print.

### What was tested?

| Implementation | Source | Detector and pose settings |
| --- | --- | --- |
| Caracal | [catid/caracal](https://github.com/catid/caracal/tree/1c60241) `1c60241`, BSD-3-Clause | `FAR`, `GRID`, `ARRAY16`, `SC2`. Native `caracal_detect` with pose and refinement enabled, caller-owned workspace and no heap allocations during detection |
| AprilTag 3.4.5 | [AprilRobotics/apriltag](https://github.com/AprilRobotics/apriltag/tree/8948f95) `8948f95`, BSD-2-Clause | Native C, `tag36h11`, edge refinement and `estimate_tag_pose`. `dec=1` searches at full resolution. `dec=2` halves each search dimension. The recursive pad also uses `tagCustom48h12` |
| STag HD15 | [bbenligiray/stag](https://github.com/bbenligiray/stag/tree/53a3667) `53a3667`, MIT | Native C++, `EC=7`, ellipse refinement, duplicate removal and OpenCV IPPE on the four corners |
| OpenCV ArUco | [opencv/opencv](https://github.com/opencv/opencv/tree/4.13.0) `4.13.0` | `ArucoDetector`, `DICT_6X6_1000`, `CORNER_REFINE_SUBPIX` and four-corner IPPE |
| OpenCV AprilTag | OpenCV `4.13.0` | `ArucoDetector`, `DICT_APRILTAG_36h11`, `CORNER_REFINE_APRILTAG` and four-corner IPPE |
| OpenCV ChArUco | OpenCV `4.13.0` | `CharucoDetector`, 5×5 board, `DICT_4X4_50` and IPPE on at least four non-collinear chessboard corners |

The OpenCV detectors use the [Apache-2.0 distribution](https://opencv.org/license/) through the Python bindings. The native STag build adapts Gaussian smoothing and other OpenCV calls for Linux, exposes results to the runner and clears detections between frames. Its results apply to that build.

The comparison covers only these open-source implementations. The [patent examples in the README](../README.md#why-aim-for-a-patent-free-design) explain a design goal. The shootout did not test proprietary products or determine which patent claims apply to any detector. Caracal's [royalty-free grant](../PATENTS.md) covers necessary claims the author owns or can license, subject to defensive termination. It gives no warranty about third-party rights.

**How to read the tables**

- **Recall** counts frames with the expected ID and a valid pose, or a solved board pose for ChArUco. Suite E adds a depth check. Suite F has no markers and counts false positives and crashes.
- **Position** is the 3D distance from the known position in millimeters. **Rotation** is the angle between the estimated and known orientations in degrees. Errors use hits only. A dash means no pose qualified. A displayed `0.000` can be a rounded value.
- **Latency** includes misses and excludes rendering. The native timers cover detection and pose. The OpenCV timer also covers Python result handling and error calculation. The median is p50. The p90 and p95 columns show the upper tail of the sample.
- **Search limit** matters even with one marker present. Caracal can stop at the first detection (`max_det=1`) or keep searching for up to eight (`max_det=8`). Only the explicitly marked rows in Suite A use early exit. The baselines scan the frame.

### Suite A — Latency and pose

The general view uses a 0.40 m marker at 0.85–1.05 m, tilted 12°–26° in a 640×480 image with Gaussian noise σ = 2.5. The runner times 128 calls per row by replaying the same 64 views twice after warm-up. The fps column is the reciprocal of median latency.

| Detector | Hits | Recall | p50 ms | p95 ms | fps | p50 mm | p90 mm | p50 ° |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| FAR (`max_det=1`) | 128/128 | 100.00% | 2.269 | 3.475 | 440.7 | 0.290 | 0.332 | 0.015 |
| SC2 (`max_det=1`) | 128/128 | 100.00% | 2.751 | 6.085 | 363.5 | 0.076 | 0.148 | 0.017 |
| GRID (`max_det=1`) | 128/128 | 100.00% | 2.791 | 4.646 | 358.3 | 0.265 | 0.298 | 0.006 |
| ARRAY16 (`max_det=1`) | 128/128 | 100.00% | 3.636 | 4.076 | 275.0 | 0.014 | 0.038 | 0.005 |
| SC2 | 128/128 | 100.00% | 6.340 | 10.116 | 157.7 | 0.076 | 0.148 | 0.017 |
| ARRAY16 | 128/128 | 100.00% | 10.290 | 11.135 | 97.2 | 0.014 | 0.038 | 0.005 |
| FAR | 128/128 | 100.00% | 12.187 | 13.283 | 82.1 | 0.290 | 0.332 | 0.015 |
| GRID | 128/128 | 100.00% | 15.013 | 17.115 | 66.6 | 0.265 | 0.298 | 0.006 |
| OpenCV ArUco | 112/128 | 87.50% | 1.517 | 1.608 | 659.2 | 0.652 | 0.882 | 0.088 |
| OpenCV ChArUco | 128/128 | 100.00% | 2.436 | 2.602 | 410.5 | 1.110 | 1.213 | 0.082 |
| AprilTag 3 (`dec=2`) | 128/128 | 100.00% | 3.999 | 4.531 | 250.1 | 1.097 | 1.195 | 0.042 |
| STag HD15 | 126/128 | 98.44% | 4.307 | 5.333 | 232.2 | 1.371 | 1.601 | 0.081 |
| AprilTag 3 (`dec=1`) | 128/128 | 100.00% | 18.271 | 19.451 | 54.7 | 1.099 | 1.199 | 0.038 |
| OpenCV AprilTag | 128/128 | 100.00% | 50.850 | 55.065 | 19.7 | 0.908 | 0.991 | 0.059 |

At full recall, **FAR** took 2.269 ms for one target and 12.187 ms for a full scan. Native AprilTag took 18.271 ms at `dec=1` and 3.999 ms at `dec=2`. The **8.1×** speedup compares the single-target FAR time with `dec=1`. All four Caracal full scans also finished faster at the median than `dec=1`.

**ARRAY16** measured 14 µm median position error and 0.005° median rotation error. The four-corner baselines had 47×–98× as much median position error. ChArUco had 79× as much at 100.00% recall.

<details>
<summary>480×480 frontal views and the pixel-aligned fast path</summary>

**Supersampled frontal view.** Each detector read a centered, front-facing print repeatedly. Here native AprilTag at `dec=2` was fastest at 0.712 ms with 100.00% recall.

| Detector | Hits | Recall | p50 ms | p95 ms | fps | p50 mm | p90 mm | p50 ° |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SC2 (`max_det=1`) | 128/128 | 100.00% | 1.718 | 1.756 | 582.1 | 0.196 | 0.196 | 0.028 |
| ARRAY16 (`max_det=1`) | 128/128 | 100.00% | 3.361 | 3.385 | 297.5 | 0.007 | 0.007 | 0.000 |
| GRID (`max_det=1`) | 128/128 | 100.00% | 4.391 | 4.427 | 227.7 | 0.523 | 0.523 | 0.062 |
| FAR (`max_det=1`) | 128/128 | 100.00% | 5.048 | 5.084 | 198.1 | 0.096 | 0.096 | 0.047 |
| SC2 | 128/128 | 100.00% | 4.027 | 4.114 | 248.3 | 0.196 | 0.196 | 0.028 |
| ARRAY16 | 128/128 | 100.00% | 6.826 | 7.127 | 146.5 | 0.007 | 0.007 | 0.000 |
| FAR | 128/128 | 100.00% | 13.680 | 13.777 | 73.1 | 0.096 | 0.096 | 0.047 |
| GRID | 128/128 | 100.00% | 14.331 | 14.420 | 69.8 | 0.523 | 0.523 | 0.062 |
| AprilTag 3 (`dec=2`) | 128/128 | 100.00% | 0.712 | 0.733 | 1404.5 | 1.607 | 1.607 | 0.000 |
| OpenCV ArUco | 128/128 | 100.00% | 0.836 | 0.849 | 1196.2 | 0.733 | 0.733 | 0.000 |
| OpenCV AprilTag | 128/128 | 100.00% | 1.203 | 1.228 | 831.3 | 1.609 | 1.609 | 0.003 |
| AprilTag 3 (`dec=1`) | 128/128 | 100.00% | 1.233 | 1.268 | 811.0 | 1.607 | 1.607 | 0.000 |
| OpenCV ChArUco | 128/128 | 100.00% | 1.584 | 1.609 | 631.3 | 1.636 | 1.636 | 0.004 |
| STag HD15 | 128/128 | 100.00% | 2.241 | 2.293 | 446.2 | 6.811 | 6.811 | 0.943 |

**Pixel-aligned view.** This Caracal-only test samples the print directly on the pixel grid, like the [standalone benchmark](#how-long-does-one-frame-take). It times individual calls. The standalone benchmark reports the median of batch means.

| Detector | Hits | Recall | p50 ms | p95 ms | fps | p50 mm | p90 mm | p50 ° |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ARRAY16 (`max_det=1`) | 128/128 | 100.00% | 0.243 | 0.262 | 4115.2 | 0.000 | 0.000 | 0.000 |
| SC2 (`max_det=1`) | 128/128 | 100.00% | 1.511 | 1.628 | 661.8 | 0.995 | 0.995 | 0.276 |
| FAR (`max_det=1`) | 128/128 | 100.00% | 3.133 | 3.175 | 319.2 | 0.057 | 0.057 | 0.209 |
| GRID (`max_det=1`) | 128/128 | 100.00% | 4.371 | 4.412 | 228.8 | 0.026 | 0.026 | 0.032 |

</details>

### Suite B — Grazing tilt

Tilt measures the angle between the print normal and the optical axis. The table shows **recall** over 64 views per angle at 640×480 with randomized azimuth, spin and translation, 0.88–0.96 m depth, 600 px focal lengths and noise σ = 2.5.

| Detector | 0° | 45° | 60° | 70° | 75° | 80° |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| FAR | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% |
| GRID | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% |
| ARRAY16 | 100.00% | 100.00% | 100.00% | 84.38% | 25.00% | 1.56% |
| SC2 | 100.00% | 100.00% | 100.00% | 98.44% | 95.31% | 53.12% |
| AprilTag 3 (`dec=1`) | 100.00% | 100.00% | 98.44% | 100.00% | 100.00% | 95.31% |
| AprilTag 3 (`dec=2`) | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 98.44% |
| STag HD15 | 100.00% | 4.69% | 0.00% | 0.00% | 0.00% | 0.00% |
| OpenCV ArUco | 71.88% | 67.19% | 76.56% | 76.56% | 82.81% | 84.38% |
| OpenCV AprilTag | 78.12% | 67.19% | 82.81% | 78.12% | 85.94% | 81.25% |
| OpenCV ChArUco | 100.00% | 100.00% | 100.00% | 100.00% | 65.62% | 32.81% |

At 80°, **GRID** measured 0.227 mm median position error and **FAR** measured 0.319 mm. Both had 0.005° median rotation error. Native AprilTag at `dec=2` returned 63/64 poses with 1.057 mm median position error. ARRAY16 returned just one pose, so its error at this angle describes a single image.

<details>
<summary>Hits, latency and pose errors by tilt</summary>

| Tilt | Detector | Hits | Recall | p50 ms | p95 ms | p50 mm | p90 mm | p50 ° |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0° | FAR | 64/64 | 100.00% | 12.900 | 13.780 | 0.269 | 0.288 | 0.022 |
| 0° | GRID | 64/64 | 100.00% | 15.117 | 16.497 | 0.257 | 0.273 | 0.009 |
| 0° | ARRAY16 | 64/64 | 100.00% | 10.620 | 11.620 | 0.007 | 0.015 | 0.004 |
| 0° | SC2 | 64/64 | 100.00% | 6.023 | 6.365 | 0.082 | 0.101 | 0.031 |
| 0° | AprilTag 3 (`dec=1`) | 64/64 | 100.00% | 17.022 | 18.352 | 1.079 | 1.120 | 0.006 |
| 0° | AprilTag 3 (`dec=2`) | 64/64 | 100.00% | 3.807 | 4.226 | 1.083 | 1.121 | 0.007 |
| 0° | STag HD15 | 64/64 | 100.00% | 3.581 | 4.876 | 1.084 | 2.401 | 0.765 |
| 0° | OpenCV ArUco | 46/64 | 71.88% | 1.640 | 1.791 | 0.629 | 1.436 | 0.399 |
| 0° | OpenCV AprilTag | 50/64 | 78.12% | 46.877 | 50.908 | 0.864 | 1.065 | 0.118 |
| 0° | OpenCV ChArUco | 64/64 | 100.00% | 2.747 | 3.002 | 1.073 | 1.184 | 0.381 |
| 45° | FAR | 64/64 | 100.00% | 13.110 | 16.064 | 0.307 | 0.349 | 0.006 |
| 45° | GRID | 64/64 | 100.00% | 17.690 | 22.003 | 0.262 | 0.292 | 0.005 |
| 45° | ARRAY16 | 64/64 | 100.00% | 11.119 | 14.088 | 0.015 | 0.038 | 0.002 |
| 45° | SC2 | 64/64 | 100.00% | 6.786 | 16.617 | 0.086 | 0.136 | 0.006 |
| 45° | AprilTag 3 (`dec=1`) | 64/64 | 100.00% | 17.364 | 18.485 | 1.036 | 1.081 | 0.061 |
| 45° | AprilTag 3 (`dec=2`) | 64/64 | 100.00% | 4.247 | 4.719 | 1.039 | 1.086 | 0.061 |
| 45° | STag HD15 | 3/64 | 4.69% | 1.438 | 2.587 | 1.292 | 1.461 | 0.047 |
| 45° | OpenCV ArUco | 43/64 | 67.19% | 1.591 | 1.697 | 0.515 | 0.752 | 0.056 |
| 45° | OpenCV AprilTag | 43/64 | 67.19% | 47.593 | 52.186 | 0.878 | 0.916 | 0.055 |
| 45° | OpenCV ChArUco | 64/64 | 100.00% | 2.420 | 2.644 | 1.078 | 1.114 | 0.067 |
| 60° | FAR | 64/64 | 100.00% | 13.273 | 20.277 | 0.291 | 0.370 | 0.005 |
| 60° | GRID | 64/64 | 100.00% | 21.331 | 24.730 | 0.259 | 0.303 | 0.003 |
| 60° | ARRAY16 | 64/64 | 100.00% | 15.203 | 20.207 | 0.025 | 0.053 | 0.004 |
| 60° | SC2 | 64/64 | 100.00% | 9.164 | 14.659 | 0.082 | 0.126 | 0.005 |
| 60° | AprilTag 3 (`dec=1`) | 63/64 | 98.44% | 17.989 | 19.319 | 1.037 | 1.083 | 0.066 |
| 60° | AprilTag 3 (`dec=2`) | 64/64 | 100.00% | 4.626 | 5.000 | 1.039 | 1.093 | 0.066 |
| 60° | STag HD15 | 0/64 | 0.00% | 1.357 | 1.465 | — | — | — |
| 60° | OpenCV ArUco | 49/64 | 76.56% | 1.557 | 1.660 | 0.639 | 1.210 | 0.052 |
| 60° | OpenCV AprilTag | 53/64 | 82.81% | 47.037 | 52.345 | 0.888 | 0.928 | 0.057 |
| 60° | OpenCV ChArUco | 64/64 | 100.00% | 2.302 | 2.575 | 1.069 | 1.116 | 0.065 |
| 70° | FAR | 64/64 | 100.00% | 11.376 | 15.625 | 0.297 | 0.391 | 0.006 |
| 70° | GRID | 64/64 | 100.00% | 14.761 | 24.966 | 0.238 | 0.307 | 0.005 |
| 70° | ARRAY16 | 54/64 | 84.38% | 15.189 | 34.719 | 0.048 | 0.110 | 0.007 |
| 70° | SC2 | 63/64 | 98.44% | 8.861 | 9.966 | 0.082 | 0.197 | 0.006 |
| 70° | AprilTag 3 (`dec=1`) | 64/64 | 100.00% | 18.895 | 20.196 | 1.045 | 1.095 | 0.067 |
| 70° | AprilTag 3 (`dec=2`) | 64/64 | 100.00% | 4.802 | 5.377 | 1.044 | 1.097 | 0.067 |
| 70° | STag HD15 | 0/64 | 0.00% | 1.383 | 1.485 | — | — | — |
| 70° | OpenCV ArUco | 49/64 | 76.56% | 1.474 | 1.612 | 1.103 | 2.076 | 0.056 |
| 70° | OpenCV AprilTag | 50/64 | 78.12% | 48.948 | 55.314 | 0.902 | 0.947 | 0.057 |
| 70° | OpenCV ChArUco | 64/64 | 100.00% | 2.335 | 2.501 | 1.095 | 1.906 | 0.073 |
| 75° | FAR | 64/64 | 100.00% | 10.020 | 19.951 | 0.296 | 0.441 | 0.006 |
| 75° | GRID | 64/64 | 100.00% | 13.197 | 24.185 | 0.254 | 0.343 | 0.005 |
| 75° | ARRAY16 | 16/64 | 25.00% | 33.226 | 36.636 | 0.201 | 0.406 | 0.023 |
| 75° | SC2 | 61/64 | 95.31% | 7.789 | 9.034 | 0.106 | 0.234 | 0.007 |
| 75° | AprilTag 3 (`dec=1`) | 64/64 | 100.00% | 18.880 | 20.473 | 1.048 | 1.109 | 0.068 |
| 75° | AprilTag 3 (`dec=2`) | 64/64 | 100.00% | 5.184 | 5.610 | 1.047 | 1.112 | 0.068 |
| 75° | STag HD15 | 0/64 | 0.00% | 1.299 | 1.381 | — | — | — |
| 75° | OpenCV ArUco | 53/64 | 82.81% | 1.398 | 1.558 | 1.770 | 2.613 | 0.088 |
| 75° | OpenCV AprilTag | 55/64 | 85.94% | 51.317 | 55.902 | 0.917 | 0.992 | 0.057 |
| 75° | OpenCV ChArUco | 42/64 | 65.62% | 2.122 | 2.473 | 1.358 | 3.625 | 0.103 |
| 80° | FAR | 64/64 | 100.00% | 9.520 | 19.135 | 0.319 | 0.413 | 0.005 |
| 80° | GRID | 64/64 | 100.00% | 12.783 | 22.975 | 0.227 | 0.373 | 0.005 |
| 80° | ARRAY16 | 1/64 | 1.56% | 34.251 | 62.768 | 0.578 | 0.578 | 0.056 |
| 80° | SC2 | 34/64 | 53.12% | 5.872 | 7.568 | 0.117 | 0.307 | 0.013 |
| 80° | AprilTag 3 (`dec=1`) | 61/64 | 95.31% | 19.051 | 21.097 | 1.055 | 1.106 | 0.068 |
| 80° | AprilTag 3 (`dec=2`) | 63/64 | 98.44% | 5.307 | 6.054 | 1.057 | 1.114 | 0.069 |
| 80° | STag HD15 | 0/64 | 0.00% | 1.360 | 1.408 | — | — | — |
| 80° | OpenCV ArUco | 54/64 | 84.38% | 1.388 | 1.528 | 3.220 | 16.450 | 0.404 |
| 80° | OpenCV AprilTag | 52/64 | 81.25% | 52.437 | 56.482 | 0.901 | 1.023 | 0.056 |
| 80° | OpenCV ChArUco | 21/64 | 32.81% | 2.123 | 2.419 | 3.496 | 14.257 | 0.445 |

</details>

### Suite C — Occlusion

Each test uses the same 64 tilted views of a 0.45 m print at 640×480 with noise σ = 2.5. The table shows **recall** for three kinds of obstruction. Columns 0–4 count corners covered by matte discs of radius 0.26 times the side length. Columns 30%–70% give the area hidden behind a straight edge at a random angle. In the last column a disc covers 20% of the print while leaving the border intact.

| Detector | 0 | 1 | 2 | 3 | 4 | 30% | 50% | 70% | Center |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ARRAY16 | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% |
| GRID | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 75.00% | 100.00% |
| FAR | 100.00% | 96.88% | 85.94% | 70.31% | 67.19% | 0.00% | 0.00% | 0.00% | 100.00% |
| AprilTag 3 (`dec=1`) | 100.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% |
| STag HD15 | 100.00% | 85.94% | 0.00% | 0.00% | 0.00% | 23.44% | 0.00% | 0.00% | 1.56% |
| OpenCV ArUco | 87.50% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% |
| OpenCV AprilTag | 98.44% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% | 0.00% |
| OpenCV ChArUco | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 100.00% | 54.69% | 0.00% | 100.00% |

**Hiding corners and hiding area give different results.** With all four corners hidden, ARRAY16, GRID and ChArUco each returned 64/64 poses. Their median position errors were 0.222 mm, 1.220 mm and 1.122 mm. With 70% behind a straight edge, ARRAY16 still returned 64/64 at 1.893 mm median and 3.908 mm p90. GRID returned 48/64. Every non-Caracal detector in this suite missed every frame at that coverage.

<details>
<summary>Hits, latency and pose errors by occlusion</summary>

| Hidden | Detector | Hits | Recall | p50 ms | p95 ms | p50 mm | p90 mm | p50 ° |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 corners | ARRAY16 | 64/64 | 100.00% | 10.653 | 11.704 | 0.011 | 0.023 | 0.004 |
| 0 corners | GRID | 64/64 | 100.00% | 13.927 | 15.900 | 0.250 | 0.280 | 0.006 |
| 0 corners | FAR | 64/64 | 100.00% | 12.206 | 13.436 | 0.272 | 0.318 | 0.016 |
| 0 corners | AprilTag 3 (`dec=1`) | 64/64 | 100.00% | 17.003 | 18.250 | 1.054 | 1.112 | 0.034 |
| 0 corners | STag HD15 | 64/64 | 100.00% | 4.360 | 5.691 | 1.277 | 1.454 | 0.049 |
| 0 corners | OpenCV ArUco | 56/64 | 87.50% | 1.490 | 1.584 | 0.386 | 0.698 | 0.063 |
| 0 corners | OpenCV AprilTag | 63/64 | 98.44% | 46.180 | 51.878 | 0.854 | 0.928 | 0.061 |
| 0 corners | OpenCV ChArUco | 64/64 | 100.00% | 2.688 | 4.182 | 1.059 | 1.125 | 0.073 |
| 1 corner | ARRAY16 | 64/64 | 100.00% | 10.058 | 10.807 | 0.082 | 0.139 | 0.023 |
| 1 corner | GRID | 64/64 | 100.00% | 14.378 | 17.826 | 3.738 | 17.326 | 1.678 |
| 1 corner | FAR | 62/64 | 96.88% | 12.577 | 14.143 | 2.044 | 5.080 | 0.650 |
| 1 corner | AprilTag 3 (`dec=1`) | 0/64 | 0.00% | 16.410 | 17.497 | — | — | — |
| 1 corner | STag HD15 | 55/64 | 85.94% | 2.430 | 3.283 | 1.310 | 1.534 | 0.049 |
| 1 corner | OpenCV ArUco | 0/64 | 0.00% | 1.476 | 1.647 | — | — | — |
| 1 corner | OpenCV AprilTag | 0/64 | 0.00% | 45.267 | 52.664 | — | — | — |
| 1 corner | OpenCV ChArUco | 64/64 | 100.00% | 2.381 | 2.579 | 1.068 | 1.138 | 0.079 |
| 2 corners | ARRAY16 | 64/64 | 100.00% | 9.945 | 10.736 | 0.125 | 0.210 | 0.027 |
| 2 corners | GRID | 64/64 | 100.00% | 15.266 | 17.985 | 1.351 | 34.759 | 0.487 |
| 2 corners | FAR | 55/64 | 85.94% | 13.462 | 75.982 | 3.342 | 7.910 | 1.038 |
| 2 corners | AprilTag 3 (`dec=1`) | 0/64 | 0.00% | 17.042 | 20.451 | — | — | — |
| 2 corners | STag HD15 | 0/64 | 0.00% | 1.457 | 1.569 | — | — | — |
| 2 corners | OpenCV ArUco | 0/64 | 0.00% | 1.498 | 1.711 | — | — | — |
| 2 corners | OpenCV AprilTag | 0/64 | 0.00% | 46.284 | 51.647 | — | — | — |
| 2 corners | OpenCV ChArUco | 64/64 | 100.00% | 2.409 | 2.692 | 1.091 | 1.171 | 0.089 |
| 3 corners | ARRAY16 | 64/64 | 100.00% | 9.927 | 10.618 | 0.161 | 0.251 | 0.022 |
| 3 corners | GRID | 64/64 | 100.00% | 16.106 | 19.011 | 1.079 | 6.049 | 0.498 |
| 3 corners | FAR | 45/64 | 70.31% | 14.356 | 84.487 | 6.641 | 17.098 | 1.736 |
| 3 corners | AprilTag 3 (`dec=1`) | 0/64 | 0.00% | 16.841 | 18.037 | — | — | — |
| 3 corners | STag HD15 | 0/64 | 0.00% | 1.529 | 1.609 | — | — | — |
| 3 corners | OpenCV ArUco | 0/64 | 0.00% | 1.585 | 1.712 | — | — | — |
| 3 corners | OpenCV AprilTag | 0/64 | 0.00% | 46.476 | 53.330 | — | — | — |
| 3 corners | OpenCV ChArUco | 64/64 | 100.00% | 2.532 | 2.797 | 1.069 | 1.181 | 0.109 |
| 4 corners | ARRAY16 | 64/64 | 100.00% | 9.473 | 10.164 | 0.222 | 0.261 | 0.007 |
| 4 corners | GRID | 64/64 | 100.00% | 17.602 | 20.343 | 1.220 | 4.199 | 0.589 |
| 4 corners | FAR | 43/64 | 67.19% | 14.323 | 86.888 | 5.438 | 21.125 | 0.753 |
| 4 corners | AprilTag 3 (`dec=1`) | 0/64 | 0.00% | 17.160 | 18.842 | — | — | — |
| 4 corners | STag HD15 | 0/64 | 0.00% | 1.496 | 1.611 | — | — | — |
| 4 corners | OpenCV ArUco | 0/64 | 0.00% | 1.568 | 1.691 | — | — | — |
| 4 corners | OpenCV AprilTag | 0/64 | 0.00% | 41.284 | 50.116 | — | — | — |
| 4 corners | OpenCV ChArUco | 64/64 | 100.00% | 2.466 | 2.772 | 1.122 | 1.337 | 0.162 |
| 30% area | ARRAY16 | 64/64 | 100.00% | 9.466 | 10.276 | 0.249 | 0.437 | 0.034 |
| 30% area | GRID | 64/64 | 100.00% | 13.064 | 14.280 | 0.824 | 1.794 | 0.166 |
| 30% area | FAR | 0/64 | 0.00% | 82.569 | 91.839 | — | — | — |
| 30% area | AprilTag 3 (`dec=1`) | 0/64 | 0.00% | 17.185 | 18.359 | — | — | — |
| 30% area | STag HD15 | 15/64 | 23.44% | 1.525 | 1.745 | 1.183 | 16.523 | 0.504 |
| 30% area | OpenCV ArUco | 0/64 | 0.00% | 1.467 | 1.633 | — | — | — |
| 30% area | OpenCV AprilTag | 0/64 | 0.00% | 38.553 | 46.769 | — | — | — |
| 30% area | OpenCV ChArUco | 64/64 | 100.00% | 2.116 | 2.281 | 1.083 | 1.265 | 0.111 |
| 50% area | ARRAY16 | 64/64 | 100.00% | 8.286 | 9.058 | 0.700 | 1.265 | 0.084 |
| 50% area | GRID | 64/64 | 100.00% | 10.932 | 11.924 | 0.865 | 3.717 | 0.297 |
| 50% area | FAR | 0/64 | 0.00% | 76.492 | 84.797 | — | — | — |
| 50% area | AprilTag 3 (`dec=1`) | 0/64 | 0.00% | 16.899 | 18.770 | — | — | — |
| 50% area | STag HD15 | 0/64 | 0.00% | 2.271 | 2.601 | — | — | — |
| 50% area | OpenCV ArUco | 0/64 | 0.00% | 1.485 | 1.611 | — | — | — |
| 50% area | OpenCV AprilTag | 0/64 | 0.00% | 40.568 | 70.568 | — | — | — |
| 50% area | OpenCV ChArUco | 35/64 | 54.69% | 1.966 | 2.102 | 1.164 | 1.382 | 0.134 |
| 70% area | ARRAY16 | 64/64 | 100.00% | 7.493 | 8.159 | 1.893 | 3.908 | 0.240 |
| 70% area | GRID | 48/64 | 75.00% | 9.779 | 97.519 | 3.913 | 12.752 | 0.977 |
| 70% area | FAR | 0/64 | 0.00% | 67.098 | 74.517 | — | — | — |
| 70% area | AprilTag 3 (`dec=1`) | 0/64 | 0.00% | 17.974 | 19.876 | — | — | — |
| 70% area | STag HD15 | 0/64 | 0.00% | 1.248 | 1.356 | — | — | — |
| 70% area | OpenCV ArUco | 0/64 | 0.00% | 1.424 | 1.550 | — | — | — |
| 70% area | OpenCV AprilTag | 0/64 | 0.00% | 42.479 | 44.908 | — | — | — |
| 70% area | OpenCV ChArUco | 0/64 | 0.00% | 1.609 | 1.726 | — | — | — |
| 20% center | ARRAY16 | 64/64 | 100.00% | 10.020 | 10.762 | 0.046 | 0.092 | 0.009 |
| 20% center | GRID | 64/64 | 100.00% | 13.417 | 15.578 | 0.278 | 0.315 | 0.008 |
| 20% center | FAR | 64/64 | 100.00% | 11.245 | 12.174 | 0.220 | 0.289 | 0.014 |
| 20% center | AprilTag 3 (`dec=1`) | 0/64 | 0.00% | 16.218 | 17.272 | — | — | — |
| 20% center | STag HD15 | 1/64 | 1.56% | 1.567 | 1.638 | 1.271 | 1.271 | 0.047 |
| 20% center | OpenCV ArUco | 0/64 | 0.00% | 1.634 | 1.730 | — | — | — |
| 20% center | OpenCV AprilTag | 0/64 | 0.00% | 38.825 | 41.497 | — | — | — |
| 20% center | OpenCV ChArUco | 64/64 | 100.00% | 2.289 | 2.442 | 1.057 | 1.132 | 0.081 |

</details>

### Suite D — Motion blur

Each cell uses 64 views at 800×800, a 0.40 m print at 0.88–1.04 m, 12°–22° tilt, 700 px focal lengths and noise σ = 3.5. The renderer integrates linear motion in a random direction. The [standalone motion test](#when-does-blur-recovery-help) uses different poses and adds vibration during motion.

Each entry gives **recall / median position error in mm**. A plus sign marks `CARACAL_FLAG_MOTION_BLUR`.

| Detector | 0 px | 10 px | 20 px | 40 px |
| --- | ---: | ---: | ---: | ---: |
| GRID | 100.00% / 0.266 | 100.00% / 0.839 | 100.00% / 6.840 | 100.00% / 59.664 |
| GRID + blur recovery | 100.00% / 0.266 | 100.00% / 0.839 | 100.00% / 2.558 | 100.00% / 5.625 |
| ARRAY16 + blur recovery | 100.00% / 0.014 | 98.44% / 0.764 | 98.44% / 0.731 | 70.31% / 2.267 |
| FAR | 100.00% / 0.276 | 100.00% / 0.490 | 100.00% / 5.218 | 100.00% / 15.672 |
| AprilTag 3 (`dec=1`) | 100.00% / 0.954 | 100.00% / 0.966 | 1.56% / 2.741 | 0.00% / — |
| AprilTag 3 (`dec=2`) | 100.00% / 0.953 | 100.00% / 1.506 | 100.00% / 1.789 | 29.69% / 4.828 |
| STag HD15 | 98.44% / 1.375 | 57.81% / 3.537 | 3.12% / 11.043 | 0.00% / — |
| OpenCV ArUco | 100.00% / 0.538 | 100.00% / 3.571 | 100.00% / 28.529 | 95.31% / 71.235 |
| OpenCV AprilTag | 100.00% / 0.798 | 100.00% / 0.929 | 10.94% / 1.695 | 0.00% / — |
| OpenCV ChArUco | 100.00% / 0.967 | 98.44% / 0.958 | 0.00% / — | 0.00% / — |

At 40 px, enabling recovery on **GRID** reduced median error **10.6×**, from 59.664 to 5.625 mm, at 100.00% recall. Median time rose from 11.147 to 12.228 ms. ArUco returned 61/64 poses with 71.235 mm median position error and 15.802° median rotation error. AprilTag at `dec=2` had lower median position error than GRID with recovery, but only 19/64 poses qualified.

<details>
<summary>Hits, latency and pose errors by smear length</summary>

| Smear | Detector | Hits | Recall | p50 ms | p95 ms | p50 mm | p90 mm | p50 ° |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 px | GRID | 64/64 | 100.00% | 16.462 | 17.797 | 0.266 | 0.305 | 0.009 |
| 0 px | GRID + blur recovery | 64/64 | 100.00% | 17.189 | 18.948 | 0.266 | 0.305 | 0.009 |
| 0 px | ARRAY16 + blur recovery | 64/64 | 100.00% | 38.542 | 43.313 | 0.014 | 0.029 | 0.005 |
| 0 px | FAR | 64/64 | 100.00% | 13.299 | 14.926 | 0.276 | 0.320 | 0.017 |
| 0 px | AprilTag 3 (`dec=1`) | 64/64 | 100.00% | 42.206 | 44.558 | 0.954 | 1.016 | 0.032 |
| 0 px | AprilTag 3 (`dec=2`) | 64/64 | 100.00% | 10.238 | 11.384 | 0.953 | 1.014 | 0.031 |
| 0 px | STag HD15 | 63/64 | 98.44% | 5.539 | 7.000 | 1.375 | 1.561 | 0.068 |
| 0 px | OpenCV ArUco | 64/64 | 100.00% | 6.351 | 7.012 | 0.538 | 0.730 | 0.072 |
| 0 px | OpenCV AprilTag | 64/64 | 100.00% | 113.333 | 124.873 | 0.798 | 0.856 | 0.052 |
| 0 px | OpenCV ChArUco | 64/64 | 100.00% | 7.382 | 7.762 | 0.967 | 1.033 | 0.069 |
| 10 px | GRID | 64/64 | 100.00% | 14.211 | 15.996 | 0.839 | 1.965 | 0.108 |
| 10 px | GRID + blur recovery | 64/64 | 100.00% | 17.562 | 18.723 | 0.839 | 1.965 | 0.108 |
| 10 px | ARRAY16 + blur recovery | 63/64 | 98.44% | 45.453 | 70.557 | 0.764 | 2.799 | 0.190 |
| 10 px | FAR | 64/64 | 100.00% | 9.485 | 13.181 | 0.490 | 4.930 | 0.129 |
| 10 px | AprilTag 3 (`dec=1`) | 64/64 | 100.00% | 40.541 | 42.673 | 0.966 | 1.052 | 0.057 |
| 10 px | AprilTag 3 (`dec=2`) | 64/64 | 100.00% | 9.878 | 10.509 | 1.506 | 1.823 | 0.079 |
| 10 px | STag HD15 | 37/64 | 57.81% | 3.233 | 6.393 | 3.537 | 7.720 | 1.057 |
| 10 px | OpenCV ArUco | 64/64 | 100.00% | 6.459 | 6.801 | 3.571 | 6.576 | 2.313 |
| 10 px | OpenCV AprilTag | 64/64 | 100.00% | 104.001 | 114.477 | 0.929 | 1.054 | 0.100 |
| 10 px | OpenCV ChArUco | 63/64 | 98.44% | 7.100 | 7.522 | 0.958 | 1.144 | 0.112 |
| 20 px | GRID | 64/64 | 100.00% | 12.101 | 13.240 | 6.840 | 18.998 | 1.072 |
| 20 px | GRID + blur recovery | 64/64 | 100.00% | 12.387 | 13.575 | 2.558 | 7.721 | 0.317 |
| 20 px | ARRAY16 + blur recovery | 63/64 | 98.44% | 46.838 | 72.828 | 0.731 | 2.908 | 0.188 |
| 20 px | FAR | 64/64 | 100.00% | 7.484 | 9.691 | 5.218 | 30.655 | 0.856 |
| 20 px | AprilTag 3 (`dec=1`) | 1/64 | 1.56% | 37.879 | 41.109 | 2.741 | 2.741 | 1.203 |
| 20 px | AprilTag 3 (`dec=2`) | 64/64 | 100.00% | 9.597 | 10.375 | 1.789 | 2.088 | 0.165 |
| 20 px | STag HD15 | 2/64 | 3.12% | 3.294 | 3.655 | 11.043 | 13.536 | 8.549 |
| 20 px | OpenCV ArUco | 64/64 | 100.00% | 6.491 | 6.928 | 28.529 | 40.332 | 8.645 |
| 20 px | OpenCV AprilTag | 7/64 | 10.94% | 106.583 | 115.650 | 1.695 | 2.585 | 0.767 |
| 20 px | OpenCV ChArUco | 0/64 | 0.00% | 6.852 | 7.548 | — | — | — |
| 40 px | GRID | 64/64 | 100.00% | 11.147 | 13.647 | 59.664 | 96.747 | 1.890 |
| 40 px | GRID + blur recovery | 64/64 | 100.00% | 12.228 | 14.019 | 5.625 | 7.912 | 0.838 |
| 40 px | ARRAY16 + blur recovery | 45/64 | 70.31% | 60.584 | 110.453 | 2.267 | 12.974 | 1.885 |
| 40 px | FAR | 64/64 | 100.00% | 9.306 | 13.265 | 15.672 | 32.663 | 1.342 |
| 40 px | AprilTag 3 (`dec=1`) | 0/64 | 0.00% | 38.504 | 41.065 | — | — | — |
| 40 px | AprilTag 3 (`dec=2`) | 19/64 | 29.69% | 9.213 | 10.144 | 4.828 | 7.189 | 1.631 |
| 40 px | STag HD15 | 0/64 | 0.00% | 4.038 | 4.826 | — | — | — |
| 40 px | OpenCV ArUco | 61/64 | 95.31% | 6.774 | 7.193 | 71.235 | 83.740 | 15.802 |
| 40 px | OpenCV AprilTag | 0/64 | 0.00% | 107.286 | 117.047 | — | — | — |
| 40 px | OpenCV ChArUco | 0/64 | 0.00% | 6.988 | 7.507 | — | — | — |

</details>

### Suite E — Landing descent

A downward-looking 640×480 camera with 800 px focal lengths sees a 4.0 m pad at seven heights spanning **50 m → 3 cm** (1,667×). Each height has 64 independent views with 8°–13° tilt, depth-dependent defocus and noise σ = 2.5. The offset run simulates wind by moving the aim point 180 mm from the pad center in a random direction.

| Pad | What the detector can use |
| --- | --- |
| **SC2** | A coded frame, rings and local bullseye patterns on one print. The camera can locate a patch away from the center |
| Single | One 4.0 m AprilTag `tag36h11` |
| Center-nested | Three concentric `tag36h11` tags with white 2×2 centers, measuring 4.0 m, 0.60 m and 0.09 m |
| Recursive | Hollow `tagCustom48h12` frames at 4.0 m and 0.60 m around a 0.09 m `tag36h11` |

All three AprilTag pads use native C at `dec=1`. For the two three-level layouts the runner chooses the innermost recognized tag when several are visible. This choice affects the pose at scale changes.

The runner measures the **3D position of the pad center** on-axis or the **chosen offset point** off-axis. It applies the [near-center depth tolerance](DRONE_LANDING_SHOOTOUT.md#what-counts-as-a-successful-pose) to that point in both runs. Here the renderer knows the print scale and camera intrinsics exactly. The micrometer results describe simulated points, and the [separate SC2 test](DRONE_LANDING_SHOOTOUT.md) reports depth RMS on different images.

#### On-axis with ±1% lateral jitter

Each entry gives **recall / median position error in mm**. Totals count hits over all heights.

| Height | SC2 | Single | Center-nested | Recursive |
| --- | ---: | ---: | ---: | ---: |
| 50.00 m | 100.00% / 79.361 | 100.00% / 45.423 | 98.44% / 45.245 | 100.00% / 55.770 |
| 15.00 m | 100.00% / 0.925 | 100.00% / 13.111 | 100.00% / 23.549 | 100.00% / 102.399 |
| 5.00 m | 100.00% / 0.350 | 0.00% / — | 75.00% / 199.950 | 100.00% / 151.478 |
| 1.50 m | 100.00% / 0.070 | 0.00% / — | 100.00% / 1.501 | 100.00% / 1.543 |
| 0.50 m | 100.00% / 0.009 | 0.00% / — | 100.00% / 0.441 | 100.00% / 0.443 |
| 0.15 m | 100.00% / 0.012 | 0.00% / — | 4.69% / 3.255 | 4.69% / 3.268 |
| 0.03 m | 100.00% / 0.001 | 0.00% / — | 0.00% / — | 0.00% / — |
| **Total** | 448/448 (100.00%) | 128/448 (28.57%) | 306/448 (68.30%) | 323/448 (72.10%) |

At 50 m the single AprilTag was more accurate than SC2 (45.423 mm against 79.361 mm). At 15 m the same comparison favored SC2 (0.925 mm against 13.111 mm). At 5 m the two three-level pads had median errors of 199.950 and 151.478 mm during the change of scale. SC2 measured 0.350 mm.

<details>
<summary>All latency and pose results by height on-axis</summary>

| Height | Detector | Hits | Recall | p50 ms | p95 ms | p50 mm | p90 mm | p50 ° |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 50.00 m | SC2 | 64/64 | 100.00% | 7.471 | 10.018 | 79.361 | 182.351 | 1.053 |
| 50.00 m | Single | 64/64 | 100.00% | 21.045 | 22.976 | 45.423 | 54.118 | 0.263 |
| 50.00 m | Center-nested | 63/64 | 98.44% | 20.994 | 22.637 | 45.245 | 51.209 | 0.221 |
| 50.00 m | Recursive | 64/64 | 100.00% | 21.728 | 23.331 | 55.770 | 87.394 | 0.656 |
| 15.00 m | SC2 | 64/64 | 100.00% | 6.163 | 10.323 | 0.925 | 2.199 | 0.050 |
| 15.00 m | Single | 64/64 | 100.00% | 17.757 | 19.129 | 13.111 | 13.287 | 0.032 |
| 15.00 m | Center-nested | 64/64 | 100.00% | 17.318 | 18.569 | 23.549 | 54.059 | 1.447 |
| 15.00 m | Recursive | 64/64 | 100.00% | 19.271 | 20.246 | 102.399 | 164.379 | 8.998 |
| 5.00 m | SC2 | 64/64 | 100.00% | 5.842 | 9.597 | 0.350 | 0.525 | 0.009 |
| 5.00 m | Single | 0/64 | 0.00% | 15.675 | 16.793 | — | — | — |
| 5.00 m | Center-nested | 48/64 | 75.00% | 15.471 | 16.892 | 199.950 | 220.243 | 14.610 |
| 5.00 m | Recursive | 64/64 | 100.00% | 17.443 | 19.003 | 151.478 | 186.163 | 20.065 |
| 1.50 m | SC2 | 64/64 | 100.00% | 17.428 | 19.488 | 0.070 | 0.242 | 0.032 |
| 1.50 m | Single | 0/64 | 0.00% | 19.401 | 20.810 | — | — | — |
| 1.50 m | Center-nested | 64/64 | 100.00% | 17.151 | 18.279 | 1.501 | 2.493 | 0.639 |
| 1.50 m | Recursive | 64/64 | 100.00% | 18.727 | 20.200 | 1.543 | 2.676 | 0.641 |
| 0.50 m | SC2 | 64/64 | 100.00% | 11.162 | 12.072 | 0.009 | 0.018 | 0.006 |
| 0.50 m | Single | 0/64 | 0.00% | 20.263 | 21.129 | — | — | — |
| 0.50 m | Center-nested | 64/64 | 100.00% | 16.254 | 17.610 | 0.441 | 0.462 | 0.088 |
| 0.50 m | Recursive | 64/64 | 100.00% | 18.505 | 19.921 | 0.443 | 0.461 | 0.076 |
| 0.15 m | SC2 | 64/64 | 100.00% | 13.397 | 14.841 | 0.012 | 0.034 | 0.028 |
| 0.15 m | Single | 0/64 | 0.00% | 19.712 | 20.946 | — | — | — |
| 0.15 m | Center-nested | 3/64 | 4.69% | 15.683 | 16.982 | 3.255 | 3.428 | 4.588 |
| 0.15 m | Recursive | 3/64 | 4.69% | 17.071 | 18.283 | 3.268 | 3.441 | 4.616 |
| 0.03 m | SC2 | 64/64 | 100.00% | 8.783 | 10.052 | 0.001 | 0.001 | 0.008 |
| 0.03 m | Single | 0/64 | 0.00% | 19.698 | 20.916 | — | — | — |
| 0.03 m | Center-nested | 0/64 | 0.00% | 19.939 | 21.361 | — | — | — |
| 0.03 m | Recursive | 0/64 | 0.00% | 21.054 | 22.561 | — | — | — |

</details>

#### With a 180 mm lateral offset

| Height | SC2 | Single | Center-nested | Recursive |
| --- | ---: | ---: | ---: | ---: |
| 50.00 m | 100.00% / 96.696 | 100.00% / 45.686 | 93.75% / 45.162 | 100.00% / 50.116 |
| 15.00 m | 100.00% / 0.803 | 100.00% / 13.182 | 100.00% / 24.503 | 100.00% / 107.085 |
| 5.00 m | 100.00% / 0.335 | 0.00% / — | 70.31% / 183.564 | 100.00% / 114.118 |
| 1.50 m | 100.00% / 0.100 | 0.00% / — | 100.00% / 2.179 | 100.00% / 1.869 |
| 0.50 m | 100.00% / 0.013 | 0.00% / — | 3.12% / 4.446 | 3.12% / 4.461 |
| 0.15 m | 100.00% / 0.016 | 0.00% / — | 0.00% / — | 0.00% / — |
| 0.03 m | 98.44% / 0.001 | 0.00% / — | 0.00% / — | 0.00% / — |
| **Total** | 447/448 (99.78%) | 128/448 (28.57%) | 235/448 (52.46%) | 258/448 (57.59%) |

At 0.50 m the nominal view is only 400 mm wide. An offset can clip the small central tag while leaving other parts of the pad in view. Both three-level layouts fell to 2/64 at this height. At 3 cm, SC2 returned 64/64 poses on-axis and 63/64 off-axis, with **0.001 mm (1 µm)** median error in each case. Across both descents SC2 returned **895/896** poses (99.89%).

<details>
<summary>All latency and pose results by height with a 180 mm offset</summary>

| Height | Detector | Hits | Recall | p50 ms | p95 ms | p50 mm | p90 mm | p50 ° |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 50.00 m | SC2 | 64/64 | 100.00% | 7.683 | 10.199 | 96.696 | 191.221 | 0.950 |
| 50.00 m | Single | 64/64 | 100.00% | 20.540 | 21.567 | 45.686 | 52.752 | 0.227 |
| 50.00 m | Center-nested | 60/64 | 93.75% | 20.505 | 21.738 | 45.162 | 55.504 | 0.225 |
| 50.00 m | Recursive | 64/64 | 100.00% | 21.499 | 22.788 | 50.116 | 84.219 | 0.621 |
| 15.00 m | SC2 | 64/64 | 100.00% | 6.074 | 8.328 | 0.803 | 2.378 | 0.043 |
| 15.00 m | Single | 64/64 | 100.00% | 17.264 | 18.518 | 13.182 | 13.355 | 0.031 |
| 15.00 m | Center-nested | 64/64 | 100.00% | 17.586 | 18.817 | 24.503 | 52.481 | 1.333 |
| 15.00 m | Recursive | 64/64 | 100.00% | 19.043 | 20.370 | 107.085 | 179.888 | 8.008 |
| 5.00 m | SC2 | 64/64 | 100.00% | 6.175 | 8.865 | 0.335 | 0.490 | 0.010 |
| 5.00 m | Single | 0/64 | 0.00% | 15.370 | 16.258 | — | — | — |
| 5.00 m | Center-nested | 45/64 | 70.31% | 15.406 | 16.544 | 183.564 | 246.300 | 13.782 |
| 5.00 m | Recursive | 64/64 | 100.00% | 16.825 | 17.895 | 114.118 | 210.131 | 18.630 |
| 1.50 m | SC2 | 64/64 | 100.00% | 16.837 | 19.064 | 0.100 | 0.277 | 0.034 |
| 1.50 m | Single | 0/64 | 0.00% | 18.532 | 20.002 | — | — | — |
| 1.50 m | Center-nested | 64/64 | 100.00% | 16.551 | 17.649 | 2.179 | 4.509 | 0.482 |
| 1.50 m | Recursive | 64/64 | 100.00% | 18.372 | 19.797 | 1.869 | 5.358 | 0.429 |
| 0.50 m | SC2 | 64/64 | 100.00% | 10.881 | 11.926 | 0.013 | 0.031 | 0.011 |
| 0.50 m | Single | 0/64 | 0.00% | 19.990 | 21.545 | — | — | — |
| 0.50 m | Center-nested | 2/64 | 3.12% | 16.805 | 17.968 | 4.446 | 5.915 | 1.053 |
| 0.50 m | Recursive | 2/64 | 3.12% | 18.003 | 19.465 | 4.461 | 6.586 | 0.973 |
| 0.15 m | SC2 | 64/64 | 100.00% | 13.180 | 14.444 | 0.016 | 0.052 | 0.031 |
| 0.15 m | Single | 0/64 | 0.00% | 20.321 | 21.729 | — | — | — |
| 0.15 m | Center-nested | 0/64 | 0.00% | 19.430 | 20.520 | — | — | — |
| 0.15 m | Recursive | 0/64 | 0.00% | 20.701 | 21.882 | — | — | — |
| 0.03 m | SC2 | 63/64 | 98.44% | 7.489 | 9.116 | 0.001 | 0.002 | 0.009 |
| 0.03 m | Single | 0/64 | 0.00% | 21.327 | 22.365 | — | — | — |
| 0.03 m | Center-nested | 0/64 | 0.00% | 20.881 | 22.171 | — | — | — |
| 0.03 m | Recursive | 0/64 | 0.00% | 22.353 | 23.708 | — | — | — |

</details>

### Suite F — Clutter

Each detector saw the same **288 marker-free 640×480 frames**, with 32 examples each of Gaussian noise, rotated checkerboards, random bordered grids, chessboards with extra corner marks, crossed barcodes and grilles, masonry, glare, random rectangles and bullseye decoys. This is a separate set from the [standalone negative tests](#what-happened-in-images-without-a-marker).

Caracal enabled both `CARACAL_FLAG_ALLOW_MIRRORED` and `CARACAL_FLAG_ALLOW_INVERTED`. The other detectors used their normal search settings. The false-positive column counts **frames with any false detection / completed frames**. Crash counts use all attempts.

| Detector | False-positive frames | False detections | Crashes | p50 ms | p95 ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| FAR | 0/288 | 0 | 0/288 | 125.098 | 282.933 |
| GRID | 0/288 | 0 | 0/288 | 331.973 | 578.089 |
| ARRAY16 | 0/288 | 0 | 0/288 | 256.813 | 386.037 |
| SC2 | 0/288 | 0 | 0/288 | 20.341 | 47.811 |
| AprilTag 3 (`dec=1`) | 0/288 | 0 | 0/288 | 19.024 | 22.808 |
| AprilTag 3 (`dec=2`) | 0/288 | 0 | 0/288 | 4.945 | 7.122 |
| STag HD15 | 0/278 | 0 | 10/288 | 4.413 | 9.165 |
| OpenCV ArUco | 0/288 | 0 | 0/288 | 9.829 | 25.910 |
| OpenCV AprilTag | 0/288 | 0 | 0/288 | 56.814 | 83.681 |
| OpenCV ChArUco | 0/288 | 0 | 0/288 | 8.723 | 25.637 |

Caracal, native AprilTag and all OpenCV detectors completed every frame without a false positive. The STag build crashed on 10 frames. Its latency and false-positive counts cover the 278 completed calls. Zero observed false positives in this set gives no guarantee for other backgrounds.

Clutter can cost much more than a successful read. For example, GRID took 331.973 ms at the median here, while native AprilTag at `dec=2` took 4.945 ms. Include empty scenes when budgeting frame time.

### Reproducing the shootout

The reference run used an **AMD Ryzen Threadripper PRO 9985WX** (Zen 5), Ubuntu 24.04.2, Linux `6.8.0-155-generic` and GCC 13.3.0 Release builds (`-O3 -DNDEBUG`). Rendering could use CPUs 24–31. Each detector ran on **CPU 24** with one thread, including AprilTag (`nthreads = 1`) and OpenCV (`setNumThreads(1)`).

The external `caracal_baseline_shootout` directory contains `run_baseline_shootout.py`, the renderer and native adapters in `shootout_native.cpp`, and the reference `baseline_shootout.csv`. These files are separate from this repository. To repeat the run, use a working copy of that directory with the builds above, the STag HD15 dictionary and `libshootout_native.so` linked to Caracal, AprilTag, STag and system OpenCV. Activate a Python environment with NumPy and OpenCV 4.13.0.

The report `CARACAL_BASELINE_SHOOTOUT.md` describes a smaller marker for B and broader tilt and depth ranges for C than the supplied runner uses. The tables here use the CSV measurements. To check the actual inputs and the landing depth threshold in your copy, run this in the harness directory.

```sh
grep -E 'render_batch.*Rs_b| (tilt|z) += rng_c_pose|if z_err_m' run_baseline_shootout.py
```

Keep the reference CSV separately because the runner replaces `baseline_shootout.csv`. Run with Python assertions enabled so the STag texture is generated.

```sh
unset PYTHONOPTIMIZE
taskset -c 24-31 python -u run_baseline_shootout.py
```

If the machine uses different CPU numbers, update both the command and the runner's `RENDER_CPUS` and `SINGLE_CPU`. The driver uses fixed seeds and pairs camera poses across detectors. The perspective renderer uses 16 samples per pixel. The landing renderer changes sampling with depth and uses separate noise seeds for each pad.

The reference CSV's SHA-256 is `9af3c86d9b90e76edef2d61916adb5c710f381f87540ee16b38fbcd4d94b4196`. It identifies the original file. A fresh run will have different timings. To check the sample size, count the rows and sum `n_frames` across detectors. For descent totals, sum `hits` and `n_frames` by pad and offset before dividing.
