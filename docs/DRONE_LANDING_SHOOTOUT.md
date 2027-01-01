# What can SC2 see during a descent?

A 4 m square viewed head-on at 50 m with an 800 px focal length spans about **64 px**. At 3 cm the same 640 × 480 camera sees a patch only **24 × 18 mm** across. The outer frame has long since left the image.

The [SC2 test](../tests/test_caracal_sc2.cpp) asks whether the reader can identify the same kind of print at both scales. The results below come from **synthetic images**.

They measure the detector with known camera parameters. They don't establish a flight envelope or a touchdown accuracy.

[How the pad works](../codec_details.md#4-how-does-one-pad-work-at-different-scales) · [Print a pad](../targets/README.md) · [Camera setup](USAGE.md) · [Other measurements](BENCHMARKS.md)

## Which views worked?

Both GCC and Clang Release runs gave these counts on x86-64. Each success required one returned detection with the correct ID, a valid pose and the error checks described below.

| View | Depth | Seed pose | Observed successes | Test requirement |
| --- | --- | --- | ---: | --- |
| Near the center, clean | 12 depths from 50 m to 3 cm | None | 96/96 | 96/96 and Z RMS error ≤ 3.5 µm at 3 cm |
| Offset 180 mm, clean | 6 depths from 50 cm to 3 cm | None | 96/96 | ≥ 94/96 overall and 16/16 at 3 cm |
| Offset 180 mm, simulated dirt | First view at 15 cm | None | 32/32 | ≥ 30/32 starts |
| Same sequences | Last view at 3 cm | Propagated when available | **30/32** | ≥ 29/32 tracked endpoints |

The clean sets use independent images. The last two rows come from 32 five-frame sequences.

Two sequences failed the last check. A successful endpoint doesn't imply five uninterrupted detections.

### How large were the depth errors?

The fixture reports root mean square (RMS) error in the camera's Z direction at three endpoints. Units matter here.

| View | Depth | Images | RMS error |
| --- | ---: | ---: | ---: |
| Near center | 50 m | 8 | 201.06 mm |
| Near center | 3 cm | 8 | 0.54 µm |
| Offset 180 mm | 3 cm | 16 | 1.12 µm |

At 3 cm the 3 mm fine pitch spans roughly 80 pixels when front-facing. The simulation knows the pitch, lens, print flatness and scale exactly.

Even a 0.1% scale error alone would correspond to 30 µm at that depth. Don't transfer the micrometer figures to a physical print.

### What counts as a successful pose?

For the near-center trials, the test compares `translation[2]` to the true center depth $`z`$. It requires absolute error below $`0.20z+0.025`$ meters.

This is a loose rejection threshold. The 3 cm endpoint also has a separate RMS requirement of at most 3.5 µm.

For offset trials, a chosen point $`P=(x,y,0)`$ on a 180 mm radius lies on the optical axis. The renderer sets $`t=(0,0,z)^\mathsf{T}-RP`$. The test measures the **camera Z of that point**, which can differ from the pad center's Z and the perpendicular distance to the plane.

```math
\hat q=\hat R P+\hat t,\qquad
\lvert\hat q_z-z\rvert\lt0.20z+0.010.
```

The clean offset set also requires $`\sqrt{\hat q_x^2+\hat q_y^2}\lt0.010`$ m. The dirt sequence checks depth without that lateral requirement. None of these three sweeps imposes a separate angle-error limit.

## What information does tracking receive?

In the dirt sequences, the camera looks at the same offset point at **15, 10, 7, 5 and 3 cm**. The first image has no seed. On later frames the test can reuse the last qualifying rotation and translation, subtracting the **known change in simulated depth** from the predicted Z.

The test uses ground truth to decide whether a depth estimate qualifies for propagation. It retains the last qualifying pose through a missed frame. ID equality is checked when counting the endpoints.

That makes this a test with an assisted prediction. A deployed tracker has to supply its own prediction and reject unreliable updates.

<details>
<summary>How are the synthetic images made?</summary>

The pinhole camera has `fx = fy = 800`, `cx = 319.5` and `cy = 239.5` in a 640 × 480 image. The pad side is 4 m. Angles are composed as Z, Y, X Euler rotations.

| Set | Samples | Pose variation |
| --- | --- | --- |
| Near center | 8 per depth | X, Y, Z angles near 9°, −11°, 17° with ±2° jitter. Lateral offsets up to 1.2% of depth per axis. |
| Clean offset | 16 per depth | Random displacement direction and yaw. X and Y angles split a 14° amplitude using cosine and sine. |
| Dirt | 32 sequences | Same construction with 20° amplitude. Fixed orientation per sequence. |

The first set uses depths of 50, 32.47, 16.99, 8.89, 3.75, 1.58, 0.667, 0.281, 0.119, 0.050, 0.040 and 0.030 m. The clean offset set uses 0.50, 0.25, 0.15, 0.10, 0.05 and 0.03 m. The clean trials sample IDs from 0–4095 and the dirt sequences from 0–255.

The renderer maps subpixel locations back to the pad and samples `caracal_ink`. It uses 4 × 4 samples per pixel above 8 m and 2 × 2 otherwise.

When both fine-detail tests mark the center unresolved, it substitutes 0.255 ink coverage inside radius 0.156 times the side. This approximation is specific to the fixture.

Simulated dirt uses ellipses with semiaxes of 18–48 px and ink coverage 0.35–0.65. The renderer adds them until they cover at least 15% of **image pixels**. It changes the pattern between frames.

The near-center blur has Gaussian standard deviation 0.81 px. The offset sets use $`\sqrt{0.81^2+(0.030/z)^2}`$ px with $`z`$ in meters. Given blurred ink fraction $`a`$, the sensor draws a Poisson count of mean $`2400(0.87-0.74a)`$, adds Gaussian read noise with standard deviation 5 counts, scales to 8 bits and clips.

</details>

## What happened without a pad?

The detector returned **zero detections in 650 images** with both mirror and inversion searches enabled. These were 150 speckled surfaces, 150 rotated checkerboards, 150 collections of random spots and 200 lattices with randomized satellite dots.

The result applies to those generated negatives. It cannot give a zero false-accept probability for other surfaces. The test also exercises two steeply tilted 1 m targets, mirrored coordinates, an off-screen center and multiple markers in one frame.

## Will the 500 mm sheet give the same range?

The [500 mm sheet](printables/caracal_sc2_landing_pad_500mm.svg) carries a **450 mm marker**. It has medium bullseyes. At this size the SVG generator omits the fine field used in the closest 4 m views.

For an initial scale estimate, use $`w\approx fS/z`$ with focal length $`f`$ in pixels, side $`S`$ and depth $`z`$ in the same units. At 50 m and 800 px focal length, the 450 mm marker would span only 7.2 pixels. The 4 m results cannot predict its detection rate.

The [printable test](../tests/printables.py) checks the 450 mm artwork in a separate front-facing rasterized view. It recovered ID 195 at 0.818247 m for an expected 0.818182 m.

### How does the Blender descent compare?

The [showcase](../tools/blender_showcase/README.md#how-many-frames-had-a-usable-detection) uses a 450 mm marker, ID 93, and a different camera. At 15 m its 990 px focal length projects the marker onto about **30 px**.

The first frame missed. At 18 cm it read the ID and measured 108 points with all four outer corners out of view.

In that render the detector returned the correct ID with a valid pose in **73 of 84** independent calls, with 11 misses and no wrong IDs. The showcase counts IDs and pose flags. It doesn't apply the depth and lateral error checks above.

To [render the descent](../tools/blender_showcase/README.md#how-do-i-render-the-descent) on Linux, point `CARACAL_LIBRARY` at the shared build's `libcaracal.so`. Use Blender with path tracing, Python with Pillow and the DejaVu fonts. The full video also needs FFmpeg with `libx264`. Start with an empty `CARACAL_TEXTURES_DIR` to regenerate the ID 93 texture. The scene reuses an existing `caracal_sc2_id93.png`.

The [contact sheet](../tools/blender_showcase/README.md#how-do-i-assemble-the-contact-sheet) uses DejaVu fonts. Run `--illustrations` to assemble the saved stills and two keyframes without Blender. They illustrate a separate render. To display results from your own descent, omit that flag and supply the full sequence metrics, all 84 detection files and the corresponding keyframes. Recreating the seven stills requires extra textures and a local scene layout.

## How do I reproduce these checks?

From the repository root on Linux, build with testing enabled. The SC2 executable runs independent synthetic cases in parallel. Its elapsed time includes rendering.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON -DBUILD_TESTING=ON
cmake --build build --parallel
ctest --test-dir build -R test_caracal_sc2 -V
python3 -B tests/printables.py build
```

The fixture uses fixed random seeds. Standard library random distributions and floating-point behavior can vary across builds. See the [SC2 calculations](math/05-scale-continuous-sc2.md) for the geometry and the [benchmarks](BENCHMARKS.md) for the machine and compiler settings.
