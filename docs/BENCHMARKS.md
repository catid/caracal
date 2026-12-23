# Caracal 1.0 measurements

## One successful read

Build with GCC 13.3, CMake Release and `BUILD_SHARED_LIBS=ON`. Run `build/bench` with the desired CPU affinity. The test calls the public API synchronously on one thread and verifies ID and pose validity. It performs one warm-up and reports the median of nine batches of twelve calls.

The machine for this run was an AMD Ryzen Threadripper PRO 9985WX with Linux logical CPU 56 selected. The input was a 480 × 480, 8-bit grayscale frame. Marker 195 was centered at (239.5, 239.5) with focal lengths of 600 px, side length 0.5 m, background 128 and black/white levels 12 and 235. The ARRAY16 print spanned 192 px. Each other print spanned 220 px.

| Profile | Median µs | Min–max batch mean µs | Frames/s |
| --- | ---: | ---: | ---: |
| FAR | 2,618.786 | 2,610.817–2,637.609 | 381.86 |
| GRID | 4,557.522 | 4,544.409–4,562.401 | 219.42 |
| ARRAY16 | 257.825 | 255.989–272.742 | 3,878.60 |
| M1 | 1,100.055 | 1,093.968–1,132.860 | 909.05 |
| M3 | 994.905 | 991.097–1,041.606 | 1,005.12 |

The timed region includes search, decoding, refinement and pose. Frame creation and workspace allocation happen before timing. Throughput is the reciprocal of the median latency. These warm-cache results describe one easy target per profile. Negative frames, heavy distortion, multiple prints and partial views can cost much more.

## Synthetic camera checks

Run `ctest --test-dir build -V -R integration`. An independent ray tracer samples an 880 × 880 rendered texture on a 300 mm square tilted 20°. The principal point is (239.5, 239.5) and the nominal projected side is 220 pixels. The test compares the estimated and known translations by Euclidean distance, and rotations by the angle of the relative rotation.

| Projection | Max translation error | Max rotation error | Max corner RMSE |
| --- | ---: | ---: | ---: |
| Pinhole | 0.7830 mm | 0.2565° | 0.1729 px |
| Brown–Conrady | 0.9509 mm | 0.4750° | 0.1291 px |
| Kannala–Brandt | 0.4669 mm | 0.1087° | 0.1151 px |

Each maximum is taken separately over five profiles. All fifteen cases returned the correct ID. The checks require errors below 1.5 mm, 0.75° and 0.4 px. These limits describe this synthetic fixture. They do not quantify uncertainty on a physical camera.

## Stress and rejection

Each profile passed nine independent challenges with ID 195. The tests apply a Gaussian-like 3 × 3 filter, a horizontal motion filter, noise with a brightness gradient, a saturated spot, a rectangular occlusion, rectangular and circular cutouts, and two tilts of 33° and 65°. Each profile also recovered four distinct IDs in one frame and two copies of one ID in another.

Both M profiles decoded at 0.15, 0.3, 0.6, 1, 1.5, 2, 3, 5, 10 and 15 m with a 500 mm print and a 900 px focal length. The first four reads used the fine lattice. The last six used the coarse reader. This is a sequence of independent centered synthetic views. The distant fixtures use antialiased rendering at projected resolution.

A wider ARRAY16 sweep returned 140 correct IDs, 52 misses and no wrong IDs in 192 views. It crossed three IDs, four sizes (144–320 px), four tilts (0°, 33°, 55° and 65°) and four conditions (clean, filtered, mirrored with inverted contrast, and centrally occluded). Small foreshortened cells were especially difficult.

The C++ clutter test recorded zero false locks in 288 public calls per profile. It includes noisy binary grids with fake saddle corners, a case where the encoded dot has to stand out from other edge samples in the same cell. The short negative test produced zero detections in 64 frames per profile with reflection and inversion allowed. Its eight families include random samples, low-contrast noise, checkerboards, stripes, gradients, rings, periodic texture and binary noise. Some patterns repeat. The result cannot establish a deployment false-alarm probability.

The [drone study](DRONE_LANDING_SHOOTOUT.md) records historical experiments under different conditions. Its results should be kept separate from the current executable tests.
