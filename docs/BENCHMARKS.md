# Caracal 1.0 measurements

## One successful read

Build with GCC 13.3, CMake Release and `BUILD_SHARED_LIBS=ON`. Run `build/bench` with the desired CPU affinity. The test calls the public API synchronously on one thread and verifies ID and pose validity. It performs one warm-up and reports the median of nine batches of twelve calls.

The machine for this run was an AMD Ryzen Threadripper PRO 9985WX with Linux logical CPU 56 selected. The input was a 480 × 480, 8-bit grayscale frame. Marker 195 was centered at (239.5, 239.5) with focal lengths of 600 px, side length 0.5 m, background 128 and black/white levels 12 and 235. The ARRAY16 print spanned 192 px. Each other print spanned 220 px.

| Profile | Median µs | Min–max batch mean µs | Frames/s |
| --- | ---: | ---: | ---: |
| FAR | 2,601.475 | 2,534.400–2,610.829 | 384.40 |
| GRID | 4,519.312 | 4,446.854–4,526.005 | 221.27 |
| ARRAY16 | 250.286 | 250.176–265.858 | 3,995.43 |
| M1 | 1,079.436 | 1,069.858–1,113.382 | 926.41 |
| M3 | 979.375 | 976.403–1,018.329 | 1,021.06 |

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

## Stress and rejection

Each profile passed nine independent challenges with ID 195. The tests apply a Gaussian-like 3 × 3 filter, a horizontal motion filter, noise with a brightness gradient, a saturated spot, a rectangular occlusion, rectangular and circular cutouts, and two tilts of 33° and 65°. Each profile also recovered four distinct IDs in one frame and two copies of one ID in another.

Both M profiles decoded at 0.15, 0.3, 0.6, 1, 1.5, 2, 3, 5, 10 and 15 m with a 500 mm print and a 900 px focal length. The first four reads used the fine lattice. The last six used the coarse reader. This is a sequence of independent centered synthetic views. The distant fixtures use antialiased rendering at projected resolution.

A wider ARRAY16 sweep returned 140 correct IDs, 52 misses and no wrong IDs in 192 views. It crossed three IDs, four sizes (144–320 px), four tilts (0°, 33°, 55° and 65°) and four conditions (clean, filtered, mirrored with inverted contrast, and centrally occluded). Small foreshortened cells were especially difficult.

The C++ clutter test recorded zero false locks in 288 public calls per profile. It includes noisy binary grids with fake saddle corners, a case where the encoded dot has to stand out from other edge samples in the same cell. The short negative test produced zero detections in 64 frames per profile with reflection and inversion allowed. Its eight families include random samples, low-contrast noise, checkerboards, stripes, gradients, rings, periodic texture and binary noise. Some patterns repeat. The result cannot establish a deployment false-alarm probability.

The [drone study](DRONE_LANDING_SHOOTOUT.md) records historical experiments under different conditions. Its results should be kept separate from the current executable tests.
