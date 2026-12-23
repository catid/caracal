# How a square becomes a pose

Think of a marker as a message printed twice. From across the room you see the average brightness of large cells. Move closer and the little patterns inside those cells start to carry useful information of their own.

## Six ways to spend ink

| Profile | Whole side | What the reader looks for |
| --- | --- | --- |
| FAR | 12 coarse pitches | A quiet rim, a dark guard and 64 solid signs |
| GRID | 11 coarse pitches | A guard and 8 × 8 cells with alternating corners and a rim pip |
| ARRAY16 | 16 pitches | A borderless 16 × 16 lattice with position-dependent offsets |
| M1 | 11 coarse pitches | An 8 × 8 coarse word and an 88 × 88 fine lattice |
| M3 | 11 coarse pitches | The same coarse geometry with a 66 × 66 fine lattice |
| SC2 | Continuous pad | Sixteen golden-angle spot rings over two sparse 3 × 3 GF(8) De Bruijn micro-tori |

The M profiles center the payload inside concentric square bands. Each coarse pitch spans eight M1 or six M3 fine cells. Every fine cell carries a synchronization dot and a data dot at separate positions along the rim. Opposite corners form a saddle. M1 also adjusts the central area to control average fill. A local crop can identify its place on the original sheet even when the guard is outside the image.

## Soft votes and fast sums

Let $`y_i`$ be the signed contrast of cell $`i`$, positive for white. Weak or missing samples contribute little or nothing. For a candidate sign sequence $`s`$, independent equal-variance Gaussian noise makes maximum likelihood equivalent to maximizing the correlation

```math
C(s) = \sum_i y_i s_i.
```

An 8 × 8 square has eight spatial symmetries. The group $`D_4`$ combines quarter turns and reflection. Including both polarities gives sixteen states per complete orbit. FAR and GRID use 3,664 orbits. ARRAY16 has 4,096 IDs. M1 and M3 share their own 3,664-entry coarse dictionary. Choose the profile before decoding.

For one coset, write $`s_i=b_i(-1)^{\langle u,c_i\rangle}`$. Here $`b_i`$ is a known sign, $`c_i`$ is a 12-bit column and the inner product is binary. Scatter each signed observation into its column. A Walsh–Hadamard transform scores every candidate simultaneously.

```math
a_j=\sum_{i:c_i=j} b_i y_i,\qquad
C(u)=\sum_{j=0}^{4095} a_j(-1)^{\langle u,j\rangle}.
```

Twelve stages of the butterfly $`(a,b)\mapsto(a+b,a-b)`$ replace 4,096 separate dot products. Eight cosets cover the coarse search. Absolute value handles polarity. A lookup table associates an assigned maximum with an ID and orientation. The runner-up measures ambiguity.

An asymmetric logo changes which samples should be zero for each orientation. Rotate and reflect observations into canonical order first, then zero masked positions. Divide each canonical 64-bit word into 16 nibbles. For each group precompute the sixteen possible four-vote sums. Looking up and adding those sums exactly reproduces the masked dot product. SIMD byte shuffles evaluate many IDs at once.

## What counts as evidence?

Under $`H_0`$ with independent fair signs on a fixed set of $`m`$ observed cells, the number of mismatches to a fixed word is binomial. For at most $`T`$ fixed trials of $`S`$ states, a union bound gives

```math
\Pr(\text{any match with at most }e\text{ errors})
\le \min\left(1, TS\,2^{-m}\sum_{k=0}^e \binom{m}{k}\right).
```

The M coarse gate charges $`T=512`$ and $`S=58624`$ per search, requiring at least 12 residual bits. Image-driven proposals, repeated searches and structured textures can violate the fixed-trial model. A checkerboard is a good example. It can have excellent contrast on both axes, yet every row copies or negates the preceding one.

The GRID lattice reader checks saddle support, agreement with the predicted minority pip, stripe concentration, normalized correlation and margin, and soft evidence. For both GRID and ARRAY16, at least one quarter of observed cells must show a saddle and a distinct minority pip in the predicted slot together. This prevents an accidental lattice from borrowing its corner evidence and its pip evidence from disjoint sets. A single vote of strength $`z`$ contributes

```math
L(z)=1-\log_2(1+\exp(-2z)).
```

A strong agreement approaches one bit. A contradiction can cost several. The mesh score subtracts search penalties including two bits for trying four contrast scales. Its floor is 6.5 bits. Scores are useful for ranking within a profile. A measured false-lock rate still needs negative images from the deployment environment.

## Camera geometry

For a point on the print, transform meters into camera coordinates and divide by depth.

```math
(X,Y,Z)^\mathsf{T}=R(u,v,0)^\mathsf{T}+t,\qquad
x=X/Z,\quad y=Y/Z,\quad r^2=x^2+y^2.
```

Pinhole projection keeps this normalized pair unchanged. Brown–Conrady adds radial and decentering terms.

```math
\begin{aligned}
a&=1+k_1r^2+k_2r^4+k_3r^6,\\
x_d&=ax+2p_1xy+p_2(r^2+2x^2),\\
y_d&=ay+p_1(r^2+2y^2)+2p_2xy.
\end{aligned}
```

For a Kannala–Brandt fisheye use the ray angle $`\theta=\arctan r`$.

```math
\theta_d=\theta(1+k_1\theta^2+k_2\theta^4+k_3\theta^6+k_4\theta^8),
\qquad (x_d,y_d)=\frac{\theta_d}{r}(x,y).
```

At the origin use the continuous limit. Pixel coordinates are $`(f_x x_d+c_x,f_y y_d+c_y)`$. For individual inverse queries, Newton iteration solves the Brown pair or the scalar angle equation. To rectify a frame, start at each desired pinhole pixel, project forward through the lens and sample the input bilinearly.

## Measured points and two poses

The decoded warp predicts where to look. For an ARRAY16 board of side $`s`$, a saddle has coordinates $`s(i,j)/16`$ with indices from −7 to 7. GRID uses $`s(i,j)/11`$ with indices from −3 to 3. A cropped board keeps those absolute coordinates. Signed intensity differences on opposite sides of each arm give two edge profiles. Their positive derivative centroids refine the crossing directly on the sensor.

A plane induces $`H \sim K[R_1\ R_2\ t]`$. Remove the intrinsics and examine the local derivative perpendicular to the viewing ray. IPPE scales the two tangent columns so their largest singular value is one. Completing the columns to orthonormal vectors leaves a simultaneous sign choice along the ray. Fit translation for each choice, then refine the two poses against lens-projected pixels.

```math
e_i=q_i-\pi(RP_i+t),\qquad
E=\sqrt{\frac{1}{N}\sum_i \lVert e_i\rVert_2^2}.
```

The ambiguity ratio $`E_2/\max(E_1,10^{-10})`$ uses ordered RMS errors on common inliers and a lower limit of one. If both descents reach one rotation, the alternate IPPE rotation is retained with translation optimized separately. A ratio close to one warns of a possible flip. A previous pose can break near ties and start another descent. The ratio is computed before that choice.

For independent noise of standard deviation $`\sigma`$ per pixel axis, linearize the inlier prediction with respect to a left rotation increment and additive translation. The local covariance is

```math
\Sigma=\sigma^2(J^\mathsf{T}J)^{-1}.
```

It describes one minimum. It cannot encode both flip branches, incorrect print scale or correlated corner errors. A rigid marker constellation replaces each point by $`R_m P_i+t_m`$ before projection. Distinct face depths remove the planar sign construction.

For a rolling shutter with readout time $`T`$ and image height $`h`$, evaluate each observation at its measured row $`v`$. With camera velocity $`u`$ and angular velocity $`\omega`$ expressed in midpoint axes, use

```math
\Delta t=T(v/h-1/2),\qquad
Q_i=\exp(-[\omega]_\times\Delta t)(RP_i+t-u\Delta t).
```

Project $`Q_i`$ in the same residual and differentiate through the row transform. The pose is referenced to the middle row.

## Motion blur without an IMU

Long exposure smear and high-frequency rotor vibration convolve the print with an unknown point-spread function $`h`$:

```math
I = h * (B_{\mathrm{coarse}} + \Delta_{\mathrm{pip}}) + \eta.
```

Here $`B_{\mathrm{coarse}}`$ is the piecewise-constant coarse cell payload and $`\Delta_{\mathrm{pip}}`$ holds the small rim pips. Because a pip flips exactly one of the eight perimeter subpixels inside a cell, the expected rim reflectance of a cell with body sign $`b_i \in \{\pm 1\}`$ is $`\tfrac{7 - 1}{8} b_i = 0.75\, b_i`$. Unmixing $`\hat{b}_i`$ by damped Landweber iteration under $`1.0`$ interior and $`0.75`$ rim weights and subtracting $`\hat{h} * \hat{B}_{\mathrm{coarse}}`$ cancels coarse neighbor bleed before reading any pips.

On the residual $`R_{\mathrm{pip}} = I - \hat{h} * \hat{B}_{\mathrm{coarse}}`$, the eight blurred slot templates $`T_1, \dots, T_8`$ of a cell overlap through the $`8 \times 8`$ Gram matrix $`G_{jk} = \langle T_j, T_k \rangle`$. The regularized Linear-MMSE aperture

```math
\hat{\delta}_i = (G + \mu I_8)^{-1} T_i^{\mathsf{T}} R_{\mathrm{pip}}
```

unmixes the eight perimeter votes so the four-term Walsh transform and five-axis clutter gate run unchanged. Once the marker ID is verified, the binary artwork $`M_{\mathrm{id}}`$ becomes a known pilot pattern. Alternating a sparse centrosymmetric PSF solve for $`\hat{h}`$ with projective Gauss–Newton alignment of $`I`$ against $`\hat{h} * M_{\mathrm{id}}`$, then projecting onto $`\mathrm{SE}(3)`$, recovers corner and pose accuracy without ill-posed image deconvolution.

## Learning a lens and a stereo baseline

Center both point clouds and scale to RMS radius $`\sqrt{2}`$ before fitting each homography. With zero skew, Zhang’s constraints on its first two columns determine the intrinsic matrix up to the scale of $`B`$.

```math
B=K^{-\mathsf{T}}K^{-1},\quad
h_1^\mathsf{T}Bh_2=0,\quad
h_1^\mathsf{T}Bh_1=h_2^\mathsf{T}Bh_2.
```

Different tilts supply independent constraints. Strong fisheye distortion bends straight lines, so also test focal lengths with an equidistant inverse. Choose the seed with lowest robust reprojection cost. Refine intrinsics, lens coefficients and board poses by Levenberg–Marquardt. Cauchy weights $`1/(1+\lVert e_i\rVert_2^2/4)`$ reduce the influence of mislabeled points.

Only global parameters connect different views. If $`A`$ is the global normal block, $`D_v`$ a six-dimensional pose block and $`C_v`$ the coupling, eliminate each pose before solving.

```math
S=A-\sum_v C_v D_v^{-1}C_v^\mathsf{T},\qquad
S\,\delta=g-\sum_v C_v D_v^{-1}g_v.
```

Back-substitute for board poses. At convergence, invert the undamped inlier Schur complement and scale by residual variance for marginal uncertainty. Check spatial coverage and tilt diversity too. A tightly clustered data set can hide edge errors.

For stereo, keep both lenses fixed and use the inter-camera transform as the global unknown. Start with the polar rotation of the summed relative rotations. The two cameras project $`T_v P_i`$ and $`T_{12}T_v P_j`$ from one physical board. Independent indices explain why disjoint visible patches work.

## Hand-eye calibration

Let $`C_i`$ map board to camera and $`G_i`$ map gripper to base. Use $`F_i=G_i`$ for a moving camera and $`F_i=G_i^{-1}`$ for a fixed camera. In either case $`F_i X C_i`$ is constant, so

```math
A X=X B,\quad A=F_i^{-1}F_j,\quad B=C_i C_j^{-1}.
```

Park–Martin aligns rotation log vectors across motions. With this rotation, solve $`(R_A-I)t_X=R_X t_B-t_A`$ and refine both parts against the relative-motion residual. Motion around just one axis leaves a translation direction unconstrained.

## From fifty meters to three centimeters

Covering a `1,667:1` descent (`50 m` down to `3 cm` on a `4 m` pad) with one print hits two optical limits at once: dense nested checkerboards wash out macro contrast at `50 m`, while `180 mm` of lateral wind drift at `3 cm` leaves only a `32 × 24 mm` off-center patch inside the frustum with two outer pad corners behind the camera plane ($`Z \lt 0`$).

`SC2` keeps `94.6%` of the pad pure white and layers two non-overlapping structures:

```math
u_r[j] = 0.460 \times (0.60)^j \quad (j = 0,\dots,15), \qquad b(i_x, i_y) = (2 i_x + 3 i_y) \bmod 12.
```

Sixteen concentric rings rotated by the golden angle $`137.51^\circ`$ carry ten jittered primary spots for single-ring yaw plus a `24`-slot differential sub-ring at $`0.78\, u_r[j]`$ for the `12`-bit ID, keeping at least two rings simultaneously readable across `34 m → 6 mm`. Across the white canvas outside ring guard halos, two sparse dot lattices (`64 × 64` Tier M at `20 mm` pitch and `256 × 256` Tier F at `2.6 mm` pitch) place an anchor disc at each cell center and a smaller satellite disc along one of eight `45°` directions ($`\mathrm{GF}(8)`$) at dual radius $`\{0.31\,P, 0.43\,P\}`$ encoding bit $`b(i_x, i_y)`$ of the pad ID. Every oriented `3 × 3` window across both tiers has pairwise Hamming distance $`d_{\mathrm{sym}} \ge 2`$, healing single-satellite erasures and preventing `±45°` phase collisions while recentering `SE(3)` Gauss–Newton PnP around the visible point centroid.

## Further reading and formal proofs

The [six-chapter mathematical reference](math_details.md) derives the codebook distance bounds, window thresholds, spectral pruning rules, lens Jacobians and scale-continuous `SC2` guarantees in full detail. Seventeen core discrete, integer and scale-coverage bounds are machine-checked in Zero-Mathlib Lean 4 under [proofs/caracal_bounds](proofs/caracal_bounds/README.md).
