# Caracal 1.0 measurements

## One successful read

Build with GCC 13.3, CMake Release and `BUILD_SHARED_LIBS=ON`. Run `build/bench` pinned to an isolated CPU core. The benchmark calls the public API synchronously on one thread, verifies ID and pose validity, performs one warm-up and reports the median of nine batches of twelve calls.

The baseline figures below were recorded prior to the `5ba332c` SIMD and SC2 fastpath pass on an AMD Ryzen Threadripper PRO 9985WX (Linux logical CPU 56, `2026-12` pre-`5ba332c` baseline). The input is a 480 × 480, 8-bit grayscale frame with marker 195 centered at (239.5, 239.5), focal lengths 600 px, `side_m = 0.5`, background 128 and black/white levels 12 and 235 (192 px span for ARRAY16, 220 px for all other profiles):

| Profile | Median µs | Min–max batch mean µs | Frames/s |
| --- | ---: | ---: | ---: |
| FAR | 2,579.725 | 2,459.655–2,621.691 | 387.64 |
| GRID | 4,351.658 | 4,133.440–4,492.994 | 229.80 |
| ARRAY16 | 232.305 | 230.634–254.498 | 4,304.68 |
| M1 | 1,110.502 | 1,058.773–1,119.268 | 900.49 |
| M3 | 994.698 | 916.192–1,039.685 | 1,005.33 |
| SC2 | 2,930.702 | 2,899.914–3,080.089 | 341.22 |

The timed region includes search, decoding, refinement and pose; frame creation and workspace allocation happen beforehand. Negative frames, heavy distortion, multiple prints and partial views can take substantially longer.

## Synthetic camera checks

Run `ctest --test-dir build -V -R integration`. An independent ray tracer samples an 880 × 880 texture on a 300 mm square tilted 20° (principal point `(239.5, 239.5)`, nominal projected side 220 px):

| Projection | Max translation error | Max rotation error | Max corner RMSE |
| --- | ---: | ---: | ---: |
| Pinhole | 0.7366 mm | 0.2511° | 0.1389 px |
| Brown–Conrady | 1.1217 mm | 0.4452° | 0.1045 px |
| Kannala–Brandt | 0.4789 mm | 0.1090° | 0.1079 px |

Each maximum is taken over the five grid-based profiles (`FAR`, `GRID`, `ARRAY16`, `M1`, `M3`; 15 cases total, all returning the correct ID within the 1.5 mm, 0.75° and 0.4 px gates). `SC2` is verified in its dedicated multi-scale fixture (`test_caracal_sc2`) below.

## Calibration and motion

Run `ctest --test-dir build -V -R metrology`. A separate scanline renderer projects GRID and ARRAY16 boards into 640 × 480 frames (`4` subpixel samples/px) across 34 views per lens (including edge crops and a 28 px outlier in 16 views, filling all 16 FOV cells), plus 16 synchronized stereo pairs (`74 mm` nominal baseline):

| Lens | Intrinsic fit RMS | Inliers | Held-out pos / angle err | Stereo baseline err (full / disjoint halves) |
| --- | ---: | ---: | ---: | ---: |
| Brown–Conrady | 0.1189 px | 4,208 | 0.136 mm / 0.0332° | 0.0061 mm / 0.0586 mm |
| Kannala–Brandt | 0.1143 px | 4,545 | 0.059 mm / 0.0143° | 0.0194 mm / 0.0406 mm |

On a 19 ms rolling-shutter render (`2.5 rad/s` yaw plus `x, z` translation, `225` measured points, noiseless velocity input):

| Rolling-shutter mode | Reprojection RMS | Position error | Angle error |
| --- | ---: | ---: | ---: |
| Uncompensated (`readout_time_s = 0`) | 1.5888 px | 13.9931 mm | 7.2482° |
| Row-compensated (`readout_time_s = 0.019`) | 0.1012 px | 0.0033 mm | 0.0170° |

Across 600 noisy trials on a tilted board, empirical mean squared tangent errors divided by predicted `pose_cov` variances ranged from 0.920 to 1.013. On an 80-frame near-front-facing sweep with constant true normal sign, projected normal sign flipped 35 times without history and 0 times with `has_prior_pose = 1`.

## Shutter blur and vibration

Run `ctest --test-dir build -V -R motion_blur` (or `build/motion_blur --bench` for 64 trials per cell). A perspective ray tracer projects a 300 mm print into 800 × 800 frames across tilts up to 24°, linear smear `0–40 px`, 4.0 px peak-to-peak two-axis vibration and 3.5 DN Gaussian noise without IMU input:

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

On borderless ARRAY16 sheets, `10–40 px` smear plus 4.0 px vibration reduces the sharp saddle detector to `0 / 256` locks; `CARACAL_FLAG_MOTION_BLUR` recovers `81.2%–84.4%` at `10–20 px` and tapers to `60.9%` (`30 px`) and `43.8%` (`40 px`, `2.1 mm` median position error among decoded frames):

| ARRAY16 blur | Flags | Lock rate | Median pos err | p90 pos err | Median angle err | Mean 1T time |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 px | Default | 98.4% (63/64) | 0.0 mm | 0.1 mm | 0.01° | 4.28 ms |
| 0 px | `CARACAL_FLAG_MOTION_BLUR` | 98.4% (63/64) | 0.0 mm | 0.1 mm | 0.01° | 4.26 ms |
| 10 px | `CARACAL_FLAG_MOTION_BLUR` | 81.2% (52/64) | 0.4 mm | 1.0 mm | 0.11° | 15.13 ms |
| 20 px | `CARACAL_FLAG_MOTION_BLUR` | 84.4% (54/64) | 0.6 mm | 1.2 mm | 0.16° | 15.15 ms |
| 30 px | `CARACAL_FLAG_MOTION_BLUR` | 60.9% (39/64) | 1.0 mm | 3.1 mm | 0.38° | 14.91 ms |
| 40 px | `CARACAL_FLAG_MOTION_BLUR` | 43.8% (28/64) | 2.1 mm | 7.0 mm | 0.53° | 14.62 ms |

Across 120 blurred impostor frames (checkerboards, QR-like grids, stripes and noise), both GRID and ARRAY16 recorded `0 / 120` false accepts. On positive blurred frames, scalar, AVX2 and AVX-512BW produced identical decoded poses with zero dynamic heap allocations (verified via Linux `--wrap=malloc` linker hooks in non-fuzz builds).

## Scale-continuous 50 m to 3 cm descent (`CARACAL_SC2`)

Run `ctest --test-dir build -V -R test_caracal_sc2`. A subpixel renderer projects a 4.0 m `CARACAL_SC2` pad into 640 × 480 frames (`f = 600 px`, full `360°` yaw, fixed-focus `f/2` defocus $`\sigma_{\mathrm{px}}(z) = \sqrt{0.81^2 + (0.030 / z)^2}`$, Linux `--wrap=malloc` zero-allocation check enabled):

| Regime | Altitude & Conditions | Lock Rate | `3 cm` Z RMS |
| --- | --- | ---: | ---: |
| Centered blind descent | `50.0 m → 0.030 m` (`12` altitudes × `8` poses, IDs `0..3663`) | `100.0%` (`96 / 96`) | `1.03 µm` (`33.89 mm` @ `50 m`) |
| `180 mm` wind-drift blind descent | `0.50 m → 0.030 m` (`14°` tilt, `360°` yaw, clean) | `100.0%` (`96 / 96`; `16 / 16` @ `3 cm`) | `2.66 µm` |
| `15%` dirt + `20°` tilt + `180 mm` drift | Cold-start @ `15 cm` → tracked `10 → 7 → 5 → 3 cm` | `100.0%` (`32 / 32` @ `15 cm`) → `96.9%` (`31 / 32` @ `3 cm`) | `< 1.0 mm` |
| Clutter & random `GF(8)` lattices | `150` tarmac + `150` checker + `150` gravel + `200` random `GF(8)` | `0 / 650` false accepts | — |

## Stress and rejection

In `caracal_tests`, the five grid-based profiles (`FAR`, `GRID`, `ARRAY16`, `M1`, `M3`) each passed nine distortion/occlusion challenges with ID 195 (`3 × 3` blur, horizontal motion blur, noise + gradient, saturated spot, rectangular occlusion, rectangular and circular cutouts, and `33°` / `65°` tilts), plus multi-marker frames (four distinct IDs and two copies of one ID). Both M profiles decoded at `0.15, 0.3, 0.6, 1, 1.5, 2, 3, 5, 10` and `15 m` (`500 mm` print, `f = 900 px`; fine lattice on the four closest distances, coarse reader on the six farthest), and a 192-view ARRAY16 tilt/occlusion sweep returned 140 correct IDs, 52 misses and 0 wrong IDs.

For negative rejection across those five profiles, the C++ structured-clutter suite recorded `0` false locks in `288` calls per profile, and the eight-family short negative test (`ALLOW_MIRRORED | ALLOW_INVERTED`) recorded `0` detections in `64` frames per profile (`SC2` runs its own `650`-frame negative suite above). See the [historical 0.1 drone study](DRONE_LANDING_SHOOTOUT.md) for the separate `500 mm` comparator experiments.
