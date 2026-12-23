# Caracal 1.0 measurements

## One successful read

Build with GCC 13.3, CMake Release and `BUILD_SHARED_LIBS=ON`. Run `build/bench` with the desired CPU affinity. The test calls the public API synchronously on one thread and verifies ID and pose validity. It performs one warm-up and reports the median of nine batches of twelve calls.

The machine for this run was an AMD Ryzen Threadripper PRO 9985WX with Linux logical CPU 56 selected. The input was a 480 × 480, 8-bit grayscale frame. Marker 195 was centered at (239.5, 239.5) with focal lengths of 600 px, side length 0.5 m, background 128 and black/white levels 12 and 235. The ARRAY16 print spanned 192 px. Each other print spanned 220 px.

| Profile | Median µs | Min–max batch mean µs | Frames/s |
| --- | ---: | ---: | ---: |
| FAR | 2,579.725 | 2,459.655–2,621.691 | 387.64 |
| GRID | 4,351.658 | 4,133.440–4,492.994 | 229.80 |
| ARRAY16 | 232.305 | 230.634–254.498 | 4,304.68 |
| M1 | 1,110.502 | 1,058.773–1,119.268 | 900.49 |
| M3 | 994.698 | 916.192–1,039.685 | 1,005.33 |
| SC2 | 2,930.702 | 2,899.914–3,080.089 | 341.22 |

The timed region includes search, decoding, refinement and pose. Frame creation and workspace allocation happen before timing. Throughput is the reciprocal of the median latency. These warm-cache results describe one easy target per profile. Negative frames, heavy distortion, multiple prints and partial views can cost much more.

## Synthetic camera checks

Run `ctest --test-dir build -V -R integration`. An independent ray tracer samples an 880 × 880 rendered texture on a 300 mm square tilted 20°. The principal point is (239.5, 239.5) and the nominal projected side is 220 pixels. The test compares the estimated and known translations by Euclidean distance, and rotations by the angle of the relative rotation.

| Projection | Max translation error | Max rotation error | Max corner RMSE |
| --- | ---: | ---: | ---: |
| Pinhole | 0.7366 mm | 0.2511° | 0.1389 px |
| Brown–Conrady | 1.1217 mm | 0.4452° | 0.1045 px |
| Kannala–Brandt | 0.4789 mm | 0.1090° | 0.1079 px |

Each maximum is taken separately over five profiles. All fifteen cases returned the correct ID. The checks require errors below 1.5 mm, 0.75° and 0.4 px. These limits describe this synthetic fixture. They do not quantify uncertainty on a physical camera.

## Calibration and motion

Run `ctest --test-dir build -V -R metrology`. A separate scanline renderer projects GRID and ARRAY16 boards into 640 × 480 frames with four subpixel samples per pixel. The extraction step starts with perturbed intrinsics. The lens fit receives only raw image points, board points, image dimensions and model type.

Each lens uses 34 views including edge crops, with a 28 px outlier added in 16 views. Both filled all 16 image cells. A new ARRAY16 frame was decoded using each estimated camera.

| Lens | Fit RMS | Inliers | Held-out position error | Held-out angle error |
| --- | ---: | ---: | ---: | ---: |
| Brown–Conrady | 0.1189 px | 4,208 | 0.136 mm | 0.0332° |
| Kannala–Brandt | 0.1143 px | 4,545 | 0.059 mm | 0.0143° |

The same experiment used 16 synchronized pairs per model with a nominal 74 mm baseline. Translation errors were 0.0061 and 0.0194 mm respectively. Retaining only measurements on opposite halves of the board gave 0.0586 and 0.0406 mm. These are controlled simulations with known intrinsics for stereo.

A 19 ms rolling-shutter render used 2.5 rad/s yaw and camera motion along x and z. On the same 225 measured points, the global-shutter fit gave 1.5888 px RMS, 13.9931 mm position error and 7.2482° angle error. With the known motion the errors fell to 0.1012 px, 0.0033 mm and 0.0170°. Real motion estimates have noise and timestamp uncertainty.

In 600 noisy trials on a tilted board, empirical mean squared tangent errors divided by predicted variances ranged from 0.920 to 1.013. The near-front-facing sweep counted 35 changes of projected normal sign over 80 frames without history and zero with a prior initialized on the correct branch. This tests branch continuity on a trajectory where the true sign remains constant.

## Shutter blur and vibration

Run `ctest --test-dir build -V -R motion_blur` for the regression gate, or `build/motion_blur --bench` on an isolated core for the full 64-trial sweep. An independent perspective ray tracer projects a 300 mm print into 800 × 800 frames across random 3D tilts up to 24°, random motion azimuths, linear shutter smear from 0 to 40 px, 4.0 px peak-to-peak two-axis vibration and 3.5 DN Gaussian sensor noise. No IMU telemetry or blur-vector prior is supplied to the detector.

| GRID blur | Flags | Lock rate | Median pos err | p90 pos err | Median angle err | Mean 1T time |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 px | Default | 100.0% (64/64) | 0.0 mm | 0.1 mm | 0.02° | 3.50 ms |
| 0 px | `CARACAL_FLAG_MOTION_BLUR` | 100.0% (64/64) | 0.0 mm | 0.1 mm | 0.02° | 4.03 ms |
| 10 px | Default | 100.0% (64/64) | 0.2 mm | 0.6 mm | 0.09° | 5.28 ms |
| 10 px | `CARACAL_FLAG_MOTION_BLUR` | 100.0% (64/64) | 0.5 mm | 4.0 mm | 0.14° | 7.31 ms |
| 20 px | Default | 100.0% (64/64) | 4.1 mm | 7.4 mm | 0.75° | 5.05 ms |
| 20 px | `CARACAL_FLAG_MOTION_BLUR` | 100.0% (64/64) | 2.3 mm | 4.3 mm | 0.25° | 6.35 ms |
| 30 px | Default | 39.1% (25/64) | 10.5 mm | 13.0 mm | 1.44° | 5.43 ms |
| 30 px | `CARACAL_FLAG_MOTION_BLUR` | 100.0% (64/64) | 3.5 mm | 7.5 mm | 0.45° | 7.18 ms |
| 40 px | Default | 21.9% (14/64) | 20.9 mm | 56.2 mm | 2.40° | 6.51 ms |
| 40 px | `CARACAL_FLAG_MOTION_BLUR` | 100.0% (64/64) | 3.2 mm | 8.0 mm | 0.66° | 7.71 ms |

On borderless ARRAY16 sheets, 10 px of smear plus 4.0 px vibration erases local saddle crossings completely for the sharp detector (`0 / 256` across 10–40 px). Enabling `CARACAL_FLAG_MOTION_BLUR` recovers sub-millimeter to two-millimeter median 3D pose from the same caller-owned workspace.

| ARRAY16 blur | Flags | Lock rate | Median pos err | p90 pos err | Median angle err | Mean 1T time |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 px | Default | 98.4% (63/64) | 0.0 mm | 0.1 mm | 0.01° | 4.28 ms |
| 0 px | `CARACAL_FLAG_MOTION_BLUR` | 98.4% (63/64) | 0.0 mm | 0.1 mm | 0.01° | 4.26 ms |
| 10 px | `CARACAL_FLAG_MOTION_BLUR` | 81.2% (52/64) | 0.4 mm | 1.0 mm | 0.11° | 15.13 ms |
| 20 px | `CARACAL_FLAG_MOTION_BLUR` | 84.4% (54/64) | 0.6 mm | 1.2 mm | 0.16° | 15.15 ms |
| 30 px | `CARACAL_FLAG_MOTION_BLUR` | 60.9% (39/64) | 1.0 mm | 3.1 mm | 0.38° | 14.91 ms |
| 40 px | `CARACAL_FLAG_MOTION_BLUR` | 43.8% (28/64) | 2.1 mm | 7.0 mm | 0.53° | 14.62 ms |

Across 120 motion-blurred impostor frames spanning random checkerboards, QR-like binary grids, stripe patterns and noise, both GRID and ARRAY16 recorded zero false accepts (`0 / 120`), zero dynamic heap allocations and identical decoded poses across scalar, AVX2 and AVX-512BW backends.

## Scale-continuous 50 m to 3 cm descent (`CARACAL_SC2`)

Run `ctest --test-dir build -V -R test_caracal_sc2`. An independent perspective subpixel renderer projects a 4.0 m `CARACAL_SC2` pad into 640 × 480 frames (`f = 600 px`) across full `360°` yaw, random 3D tilt and fixed-focus `f/2` defocus $`\sigma_{\mathrm{px}}(z) = \sqrt{0.81^2 + (0.030 / z)^2}`$, using zero heap allocations (`--wrap=malloc`) inside the existing `caracal_workspace_size(640, 480)` arena.

| Regime | Altitude & Conditions | Lock Rate | `3 cm` Z RMS |
| --- | --- | ---: | ---: |
| Centered blind descent | `50.0 m → 0.030 m` (`12` altitudes × `8` poses, IDs `0..3663`) | `100.0%` (`96 / 96`) | `1.03 µm` (`33.89 mm` @ `50 m`) |
| `180 mm` wind-drift blind descent | `0.50 m → 0.030 m` (`14°` tilt, full `360°` yaw, clean) | `100.0%` (`96 / 96`; `16 / 16` @ `3 cm`) | `2.66 µm` |
| `15%` dirt + `20°` tilt + `180 mm` drift | Cold-start @ `15 cm` → tracked `10 → 7 → 5 → 3 cm` | `100.0%` (`32 / 32` @ `15 cm`) → `96.9%` (`31 / 32` @ `3 cm`) | `< 1.0 mm` |
| Clutter & random `GF(8)` lattices | `150` tarmac + `150` checker + `150` gravel + `200` random `GF(8)` | `0 / 650` false accepts | — |

## Stress and rejection

Each profile passed nine independent challenges with ID 195. The tests apply a Gaussian-like 3 × 3 filter, a horizontal motion filter, noise with a brightness gradient, a saturated spot, a rectangular occlusion, rectangular and circular cutouts, and two tilts of 33° and 65°. Each profile also recovered four distinct IDs in one frame and two copies of one ID in another.

Both M profiles decoded at 0.15, 0.3, 0.6, 1, 1.5, 2, 3, 5, 10 and 15 m with a 500 mm print and a 900 px focal length. The first four reads used the fine lattice. The last six used the coarse reader. This is a sequence of independent centered synthetic views. The distant fixtures use antialiased rendering at projected resolution.

A wider ARRAY16 sweep returned 140 correct IDs, 52 misses and no wrong IDs in 192 views. It crossed three IDs, four sizes (144–320 px), four tilts (0°, 33°, 55° and 65°) and four conditions (clean, filtered, mirrored with inverted contrast, and centrally occluded). Small foreshortened cells were especially difficult.

The C++ clutter test recorded zero false locks in 288 public calls per profile. It includes noisy binary grids with fake saddle corners, a case where the encoded dot has to stand out from other edge samples in the same cell. The short negative test produced zero detections in 64 frames per profile with reflection and inversion allowed. Its eight families include random samples, low-contrast noise, checkerboards, stripes, gradients, rings, periodic texture and binary noise. Some patterns repeat. The result cannot establish a deployment false-alarm probability.

The [drone study](DRONE_LANDING_SHOOTOUT.md) records historical experiments under different conditions. Its results should be kept separate from the current executable tests.
