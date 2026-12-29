# How does Caracal turn a picture into a pose?

A 120 mm FAR print fills 72 pixels in a front-facing picture. Its dark square fills 60.

The camera's focal length is 600 pixels. How far away is the paper?

```math
Z=\frac{fS}{w}=\frac{600\cdot0.120}{72}
  =\frac{600\cdot0.100}{60}=1\ \mathrm{m}.
```

Both widths work. The dark guard covers 10 of the print's 12 pitches.

Pair its 60 pixels with the full 120 mm and the same calculation gives **1.2 m**. Even a perfect edge measurement can give the wrong range.

We need to know what was printed, which part we can see and how the camera projects it. Here's the short route through those three problems.

[Worked example without algebra](codec_details.md) · [Six detailed chapters](math_details.md) · [Implementation and SIMD](simd_details.md) · [Using the API](docs/USAGE.md)

## 1. What does a gray cell tell us?

Take a signed contrast $`y_i`$, positive for light. A candidate pattern assigns sign $`s_i=+1`$ to light and $`s_i=-1`$ to dark. Its score is

```math
C(s)=\sum_i y_i s_i.
```

Suppose two prints disagree on one cell. A reading of +7 gives the light candidate a lead of 14.

A reading of +1 gives it a lead of 2. A missing sample, set to zero, gives neither candidate an advantage.

For independent Gaussian noise with equal variance and a common positive contrast, maximizing the score minimizes squared error. It also makes sense as a voting rule when the image isn't that simple. A weak reading can help without overruling several strong ones.

### How many patterns compete?

FAR and GRID share an 8 × 8 code for the **body colors**. Four rotations and four reflected orientations form the eight symmetries of a square, $`D_4`$. Reversing light and dark doubles the count again.

| Count | Meaning |
| ---: | --- |
| 65,536 | All combinations of 16 binary generator rows |
| 6,912 | Patterns with fewer than 16 distinct appearances |
| 58,624 | Remaining appearances |
| 3,664 | IDs, each accounting for 16 appearances |

Taking a complement negates the correlation. That lets the reader score one of each pair and use the sign to choose the polarity.

It keeps the best and next best magnitudes. A close competitor can be a different orientation of the **same ID**.

### How do 64 readings fit into a 4,096-point transform?

Pick one of eight groups of starting signs $`b_i`$. In each group the first 12 generator rows give a binary column $`c_i`$ per cell. The 12-bit index $`u`$ selects the signs $`b_i(-1)^{\langle u,c_i\rangle_2}`$, where the subscript denotes parity.

Place each reading at its column address, with its starting sign. Then every wanted correlation is one entry of a Walsh–Hadamard transform.

```math
a_j=\sum_{i:c_i=j} b_i y_i,\qquad
C(u)=\sum_{j=0}^{4095}(-1)^{\langle u,j\rangle_2}a_j.
```

Twelve rounds of $`(a,b)\mapsto(a+b,a-b)`$ compute all 4,096 entries. A lookup table discards unused patterns and returns the ID and orientation associated with each valid entry.

A hole in the print rotates with the paper. If the hole has the same symmetry as the square, zero its cells just once. For an asymmetric `erasure_mask`, the reader reorients the measurements before applying the mask and evaluates the scores in groups of four cells.

[Chapter 1 derives the transform, the tie rule and the minimum distance of 24.](docs/math/01-d4-codebook-and-fwht.md)

## 2. What survives when the camera sees only a crop?

A 4 × 4 crop of the body colors can match two different GRID IDs exactly. Even knowing *where* you cropped doesn't always resolve the tie. GRID and ARRAY16 also put a pattern of 16 smaller squares inside each cell.

Four fixed corners mark crossing lines. The four central squares and seven of the eight remaining squares carry the body sign $`b`$. One contrasting square, the **pip**, carries information through its position.

```math
\text{Whole-cell mean}=\frac{4b+7b-b}{16}=\frac58 b.
```

From a distance the body sign survives averaging. Up close the pip has eight possible positions. One bit helps locate the cell and two carry ID information.

### How does the reader know which patch fits?

If the 12 noncorner samples sum to $`S`$ and the predicted pip has value $`z`$, the cell score is $`b(S-2z)/12`$. Subtracting twice the pip flips its sign. An ideal light cell gives 1 for the right pip and ⅔ for any other.

For each possible placement, let every cell pick its own best body and pip consistent with the location bit. The sum is an **upper bound** on what any one ID can score there.

Try placements in decreasing order of that bound. Stop when the untried placements can't improve the second score or tie the winner.

| A 4 × 4 patch | GRID | ARRAY16 |
| --- | ---: | ---: |
| Origins in one orientation | 25 | 169 |
| Placements including a half-turn | 50 | 338 |
| Least number of different encoded bits between IDs at one placement | 11 | 13 |
| Least number between different placements, allowing any IDs | 10 | 6 |

These are bit distances for the encoded observations. Moving a pip on paper changes exactly two small squares, even if several bits change.

### Why can a crisp checkerboard fail?

A checkerboard supplies strong crossings. It doesn't supply the expected pips.

In the sharp lattice reader, at least a quarter of the observed cells must each have **both** a strong saddle and a distinct pip. The reader also checks the body, competing pip positions, stripes, correlation and accumulated evidence.

### Do the reported bits predict a false-positive rate?

For an idealized experiment, let $`m`$ measured signs be independent fair coin flips. Compare them with $`S`$ fixed candidate strings in each of $`T`$ trials.

Let $`A`$ be the event that any comparison has at most $`e`$ errors. The union bound gives

```math
\Pr(A)
\le\min\left(1,TS\,2^{-m}\sum_{j=0}^e\binom{m}{j}\right).
```

With 16 signs and 58,624 appearances, even one trial and zero errors give an upper bound of about 0.895. The bound counts duplicate restrictions. It says very little about real crops.

In a photograph the proposals are selected from the same pixels that supply the measurements. Nearby cells can share blur or texture. The reader accumulates soft evidence using

```math
E(x)=1-\log_2(1+\exp(-2x)).
```

A missing vote gives zero. A strong agreement approaches one bit. A strong contradiction can cost several bits.

The framed and sharp lattice paths subtract search penalties, including one bit per enabled mirror or inversion option. Their `vtc_bits` values are decision statistics. SC2 reports a different score in the same field.

<details>
<summary>What if motion smears the pips?</summary>

The expected rim sign is $`(7-1)b/8=0.75b`$. A blur model can therefore predict the coarse image before it knows the exact pip positions.

With `CARACAL_FLAG_MOTION_BLUR` the reader can estimate a point spread function, fit the coarse bodies, subtract their blurred contribution and recover pip evidence from the residual. ARRAY16 also has a search that integrates the moving artwork over the exposure. The two approaches have different checks and costs.

</details>

[Chapter 2 derives the integer bounds, registration search, rejection tests and blur models.](docs/math/02-cshc16-windows-and-vtc.md)

## 3. Which pixels constrain the pose?

Measure a feature at sensor pixel $`p_i`$. Its known print position $`X_i`$ is in meters relative to the marker center. A rotation $`R`$ and translation $`t`$ predict a camera point $`q_i`$, then a pixel.

```math
\begin{aligned}
q_i&=RX_i+t,\\
(x_d,y_d)&=L(q_{ix}/q_{iz},q_{iy}/q_{iz}),\\
\pi(q_i)&=(f_x x_d+c_x,f_y y_d+c_y).
\end{aligned}
```

The lens map $`L`$ can leave the ray unchanged, apply Brown–Conrady radial and tangential distortion, or use the ray angle in the Kannala–Brandt model. `caracal_extract_points` pairs measured pixels with object coordinates. The four whole-print corners can be extrapolations well outside the image.

The pose solver minimizes a robust cost on the residuals $`p_i-\pi(q_i)`$. For a planar target it starts from two possible tilts. On the ordinary planar path it compares both reprojection errors on a common set of inliers.

```math
\begin{aligned}
E&=\sqrt{\frac{1}{N}\sum_i\lVert p_i-\pi(q_i)\rVert^2},\\
\text{ambiguity}&=\max\left(1,\frac{E_{\rm high}}{\max(E_{\rm low},10^{-10})}\right).
\end{aligned}
```

A ratio near one means the two image fits are close. A previous pose can help choose a branch. The local 6 × 6 covariance, when available, concerns the chosen branch only.

### How does a rolling shutter change that prediction?

For image height $`H`$, measured row $`v`$, readout duration $`T`$, angular velocity $`\omega`$ and linear velocity $`V`$ in camera axes, the solver uses

```math
\begin{aligned}
\Delta t&=T(v/H-1/2),\\
q_{iv}&=\exp(-[\omega]_\times\Delta t)(RX_i+t-V\Delta t).
\end{aligned}
```

A 480-row sensor with a 12 ms readout observes row 0 at −6 ms and row 240 at zero. Reported pose refers to the midpoint. Exposure blur within a row is a separate effect.

[Chapter 3 covers lens inversion, subpixel fits, planar ambiguity, covariance, rigs and row timing.](docs/math/03-distortion-pose-and-rig.md)

## 4. What can several pictures tell us?

One frontal square constrains the ratio of focal length to distance. Tilt it about two different axes and the way its right angles project helps separate those two quantities.

For a pinhole camera with intrinsics $`K`$, a plane has homography $`H\sim K[r_1\ r_2\ t]`$. The first two rotation columns are orthogonal and have equal length. With $`h_i`$ the columns of $`H`$ and $`B=K^{-\mathsf{T}}K^{-1}`$, this gives two constraints per view.

```math
h_1^\mathsf{T}Bh_2=0,\qquad
h_1^\mathsf{T}Bh_1=h_2^\mathsf{T}Bh_2.
```

These constraints help initialize single-camera calibration. A robust fit then adjusts the camera parameters and the board pose of each view together.

| Problem | What stays fixed across the observations? |
| --- | --- |
| Stereo | With both lenses calibrated, a single camera 1 → camera 2 transform links synchronized views, even of disjoint board patches |
| Rigid target | Known marker → rig transforms let one rig pose explain all visible features |
| Eye in hand | The board stays fixed in the robot base. Solve for camera → gripper. |
| Eye to hand | The board stays fixed on the gripper. Solve for camera → base. |

If $`G_i`$ maps gripper to base and $`C_i`$ maps board to camera, the hand-eye solution $`X`$ makes $`G_iXC_i`$ constant for eye in hand or $`G_i^{-1}XC_i`$ constant for eye to hand. Comparing pairs of observations gives the familiar equation $`AX=XB`$.

[Chapter 4 derives the calibration fits and their uncertainty estimates.](docs/math/04-calibration-handeye-and-lean4.md) · [What the Lean proofs establish](proofs/caracal_bounds/README.md) · [What the tests measure](docs/BENCHMARKS.md)

## 5. How does a landing pad cover a change of scale?

The width calculation at the top works in reverse. With an 800 px lens, a front-facing 4 m pad spans 64 px at 50 m.

At 1 m it spans 3,200 px. A camera that could see the whole pad now sees a patch.

SC2 encodes one of 4,096 IDs at several scales, all in a common coordinate system.

| Feature | What carries the ID? | What locates the measurement? |
| --- | --- | --- |
| Square frame | 24 extended Golay bits | Square edges and eight sync tiles |
| Four rings | Nine symbols over an eight-element field, each repeated twice per ring | Reference dots on each ring |
| Medium and fine bullseyes | Data dot direction combined with address dot direction | Patches of addresses at pitches 0.00825 and 0.00075 of the side |

For a bullseye with address position 1 and data position 4, the recovered symbol is $`1\oplus4=5`$. The address patch tells us **which** of the nine symbols it is. With only a small patch visible, the reader estimates the pose near the measured features first, then shifts the origin back to the pad center.

The physical SVG omits dot fields that would be too small to print under its size rule. The 450 mm marker on the 500 mm sheet has the medium field.

A 4 m marker has both. A successful read still requires enough visible features.

[Chapter 5 works through the nine symbols, addresses and perspective correction.](docs/math/05-scale-continuous-sc2.md) · [Synthetic descent results](docs/DRONE_LANDING_SHOOTOUT.md)

## 6. How do toroidal codes and three-side geometry carry authenticated payloads?

`CARACAL_XR_ANCHOR` (`15`-bit ID on `16 × 16`) and `CARACAL_DATA_16B / 32B / 64B` (`16, 32, 64 B` payloads on `20 × 20`, `26 × 26`, `34 × 34` active grids) interleave coded cells across the square via an invertible modular affine map

```math
\begin{pmatrix}x\\y\end{pmatrix}
\equiv
\begin{pmatrix}a & b\\c & d\end{pmatrix}
\begin{pmatrix}u\\v\end{pmatrix}
\pmod{S},
\qquad \gcd(ad-bc, S)=1,
```

pre-composed in `CARACAL_DATA_*` with the modular inverse $`s^{-1}\bmod N`$ of [`Bobcat 1.0`](https://github.com/catid/bobcat)'s wire stride so sequential Zero-Tail trellis steps jump across both axes of the print.

When one side of a data tag's dark outer frame is hidden, three calibrated boundary planes $`N_{\mathrm{prev}}, N_{\mathrm{mid}}, N_{\mathrm{next}}`$ determine the parallel 3D edge direction $`d_{\parallel} = \mathrm{unit}(N_{\mathrm{prev}}\times N_{\mathrm{next}})`$, the perpendicular edge $`d_{\mathrm{mid}} = \mathrm{unit}(d_{\parallel}\times N_{\mathrm{mid}})`$, and the exact relative corner depth $`z_2`$ and side length $`L`$, reconstructing the missing fourth side before subpixel homography polish, Lucky 5-tap 2D ISI equalization, `2 × 2`-quad glare conditioning, and `40`-bit `SipHash-2-4`-gated list decoding ($`B \le 64 \implies B\cdot 2^{-40} = 2^{-34}`$).

[Chapter 6 derives the toroidal bijections, three-side square reconstruction, 5-tap ISI equalizer and 40-bit check bounds.](docs/math/06-printable-data-tags.md)
