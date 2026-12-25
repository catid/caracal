# Caracal Benchmarks

## One successful read

Build with GCC 13.3, CMake Release and `BUILD_SHARED_LIBS=ON`. Run `build/bench` pinned to a single CPU core. The benchmark calls the public API synchronously on one thread, verifies ID and pose validity, performs one warm-up and reports the median of nine batches of twelve calls.

The figures below were measured on one AMD Ryzen Threadripper 9980X core (AVX-512BW). The input is a 480 × 480, 8-bit grayscale frame with marker 195 centered at (239.5, 239.5), focal lengths 600 px, `side_m = 0.5`, background 128 and black/white levels 12 and 235 (192 px span for ARRAY16, 220 px for FAR, GRID and SC2):

| Profile | Median µs | Frames/s |
| --- | ---: | ---: |
| FAR | 3,090.0 | 323.62 |
| GRID | 4,318.1 | 231.58 |
| ARRAY16 | 258.6 | 3,867.69 |
| SC2 | 1,598.0 | 625.77 |

The timed region includes radiometric normalization, search, decoding, subpixel refinement and 6-DoF pose; frame creation and workspace allocation happen beforehand. Negative frames, heavy distortion, multiple prints and partial views can take longer.

## Synthetic camera checks

Run `ctest --test-dir build -V -R integration`. An independent ray tracer samples an 880 × 880 texture on a 300 mm square tilted 20° (principal point `(239.5, 239.5)`, nominal projected side 220 px):

| Projection | Max translation error | Max rotation error | Max reprojection RMSE |
| --- | ---: | ---: | ---: |
| Pinhole | 0.5586 mm | 0.1326° | 0.2147 px |
| Brown–Conrady | 0.8503 mm | 0.4452° | 0.2100 px |
| Kannala–Brandt | 0.1032 mm | 0.0557° | 0.1985 px |

Each maximum is taken over all four profiles (`FAR`, `GRID`, `ARRAY16`, `SC2`; 12 cases total, all returning the correct ID within the 1.5 mm, 0.75° and 0.4 px gates with `0` heap allocations).

## Calibration and motion

Run `ctest --test-dir build -V -R metrology`. A separate scanline renderer projects GRID and ARRAY16 boards into 640 × 480 frames (`4` subpixel samples/px) across 34 views per lens (including edge crops and a 28 px outlier in 16 views, filling all 16 FOV cells), plus 16 synchronized stereo pairs (`74 mm` nominal baseline):

| Lens | Intrinsic fit RMS | Inliers | Held-out pos / angle err | Stereo baseline err (full / disjoint halves) |
| --- | ---: | ---: | ---: | ---: |
| Brown–Conrady | 0.1189 px | 4,208 | 0.136 mm / 0.0332° | 0.0061 mm / 0.0586 mm |
| Kannala–Brandt | 0.1142 px | 4,537 | 0.062 mm / 0.0148° | 0.0189 mm / 0.0403 mm |

On a single tilted `CARACAL_SC2` view (`0.51 m` depth), `caracal_extract_points` extracts `144` debiased subpixel correspondences with `0.1565 px` RMS reprojection error. On a 19 ms rolling-shutter render (`2.5 rad/s` yaw plus `x, z` translation, `225` measured points, noiseless velocity input):

| Rolling-shutter mode | Reprojection RMS | Position error | Angle error |
| --- | ---: | ---: | ---: |
| Uncompensated (`readout_time_s = 0`) | 1.5889 px | 13.9930 mm | 7.2482° |
| Row-compensated (`readout_time_s = 0.019`) | 0.1011 px | 0.0031 mm | 0.0169° |

Across 600 noisy trials on a tilted board, empirical mean squared tangent errors divided by predicted `pose_cov` variances ranged from 0.920 to 1.013. On an 80-frame near-front-facing sweep with constant true normal sign, projected normal sign flipped 35 times without history and 0 times with `has_prior_pose = 1`.

## Shutter blur, glare and cast shadows

Run `ctest --test-dir build -V -R "motion_blur|track1_upgrades"` (or `build/motion_blur --bench` for 64 trials per cell). A perspective ray tracer projects a 300 mm print into 800 × 800 frames across tilts up to 24°, linear smear `0–40 px`, 4.0 px peak-to-peak two-axis vibration and 3.5 DN Gaussian noise without IMU input:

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

On borderless ARRAY16 sheets, `10–40 px` smear plus 4.0 px vibration reduces the sharp saddle detector to `0 / 256` locks; `CARACAL_FLAG_MOTION_BLUR` uses finite-exposure 65-character Walsh ML scoring to recover `90.6%–95.3%` at `10–20 px`, `89.1%` at `30 px`, and `85.9%` at `40 px` (`2.4 mm` median position error, `0.68°` median angle error):

| ARRAY16 blur | Flags | Lock rate | Median pos err | Median angle err |
| --- | --- | ---: | ---: | ---: |
| 0 px | Default | 98.4% (63/64) | 0.0 mm | 0.01° |
| 10 px | `CARACAL_FLAG_MOTION_BLUR` | 90.6% (58/64) | 0.5 mm | 0.13° |
| 20 px | `CARACAL_FLAG_MOTION_BLUR` | 95.3% (61/64) | 0.6 mm | 0.18° |
| 30 px | `CARACAL_FLAG_MOTION_BLUR` | 89.1% (57/64) | 1.2 mm | 0.37° |
| 40 px | `CARACAL_FLAG_MOTION_BLUR` | 85.9% (55/64) | 2.4 mm | 0.68° |

Across 120 blurred impostor frames (checkerboards, QR-like grids, stripes and noise), both GRID and ARRAY16 recorded `0 / 120` false accepts. In `track1_upgrades`, sRGB gamma linearization plus `16 × 16` regional gain normalization verified `100%` lock across `8.3:1` hard cast shadows, specular hotspots (`>= 246` glare mask), and `75°–80°` grazing tilt with `0` heap allocations (verified via Linux `--wrap=malloc` linker hooks in non-fuzz builds).

## Scale-continuous 50 m to 3 cm descent (`CARACAL_SC2`)

Run `ctest --test-dir build -V -R test_caracal_sc2`. A subpixel renderer projects a 4.0 m `CARACAL_SC2` pad (`4,096` IDs `0..4095`) into 640 × 480 frames (`f = 600–800 px`, full `360°` yaw, fixed-focus `f/2` defocus $`\sigma_{\mathrm{px}}(z) = \sqrt{0.81^2 + (0.030 / z)^2}`$, Linux `--wrap=malloc` zero-allocation check enabled):

| Regime | Altitude & Conditions | Lock Rate | Pose Accuracy |
| --- | --- | ---: | ---: |
| Centered blind descent | `50.0 m → 0.030 m` (`12` altitudes × `8` poses, IDs `0..4095`) | `100.0%` (`96 / 96`) | `0.54 µm` Z RMS @ `3 cm` (`201.1 mm` @ `50 m`) |
| `180 mm` wind-drift blind descent | `0.50 m → 0.030 m` (`14°` tilt, `360°` yaw, clean) | `100.0%` (`96 / 96`; `16 / 16` @ `3 cm`) | `1.12 µm` Z RMS @ `3 cm` |
| `15%` dirt + `20°` tilt + `180 mm` drift | Cold-start @ `15 cm` → tracked `10 → 7 → 5 → 3 cm` | `100.0%` (`32 / 32` @ `15 cm`) → `93.8%` (`30 / 32` @ `3 cm`) | `< 1.0 mm` |
| `54°–60°` blind oblique pole-polar | `0.28–0.30 m` on `1.0 m` pad (`256` subpixel bullseyes) | `100.0%` (`2 / 2` benchmark poses) | `5.2–6.7 µm` pos, `0.0054°–0.0060°` rot |
| Clutter & random `GF(8)` lattices | `150` tarmac + `150` checker + `150` gravel + `200` random `GF(8)` | `0 / 650` false accepts | — |

See the [multi-scale landing pad evaluation](DRONE_LANDING_SHOOTOUT.md) for the full 78-cell `4.0 m` outdoor and 29-cell `500 mm` indoor descent, occlusion, tilt and `1,000`-frame `H0` matrices.

## Stress and rejection

In `integration` and `caracal_tests`, all four profiles (`FAR`, `GRID`, `ARRAY16`, `SC2`) pass the nine distortion/occlusion challenges with ID 195 (`3 × 3` blur, horizontal motion blur, noise + gradient, saturated spot, rectangular occlusion, rectangular and circular cutouts, and `33°` / `65°` tilts), plus multi-marker frames (four distinct IDs and two copies of one ID). On a `500 mm` print (`f = 900 px`, `quiet = 0` on a mid-gray background), `CARACAL_SC2` decodes continuously across all ten distances `0.15, 0.3, 0.6, 1, 1.5, 2, 3, 5, 10` and `15 m` (down to a `30 px` card), and a 192-view ARRAY16 tilt/occlusion sweep returns 140 correct IDs, 52 misses and 0 wrong IDs.

For negative rejection, the C++ structured-clutter suite records `0` false locks in `288` calls per profile (`FAR`, `GRID`, `ARRAY16`), the eight-family short negative test (`ALLOW_MIRRORED | ALLOW_INVERTED`) records `0 / 64` detections on every profile (`FAR`, `GRID`, `ARRAY16`, `SC2`), and the `1,000`-frame multi-family `H0` negative-control audit records `0 / 1,000` false accepts on every profile.
