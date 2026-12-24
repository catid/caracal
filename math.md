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
| SC2 | Normalized pad | Sixteen golden-angle spot rings over two sparse dot lattices |

The M profiles center the payload inside concentric square bands. Each coarse pitch spans eight M1 or six M3 fine cells. Every fine cell carries a synchronization dot and a data dot at separate positions along the rim, while opposite corners form a saddle. A local crop can identify its place on the original sheet even when the outer guard leaves the frame.

## Soft votes and fast sums

Let $`y_i`$ be the signed contrast of cell $`i`$, positive for white. Weak or missing samples contribute little or nothing. For a candidate sign sequence $`s`$, independent equal-variance Gaussian noise makes maximum likelihood equivalent to maximizing the correlation

```math
C(s) = \sum_i y_i s_i.
```

An 8 × 8 square has eight spatial symmetries ($`D_4`$). Including both polarities gives sixteen states per free orbit. FAR, GRID, M1, M3 and SC2 index 3,664 IDs; ARRAY16 indexes 4,096.

For one coset, write $`s_i=b_i(-1)^{\langle u,c_i\rangle}`$, where $`b_i`$ is a known sign, $`c_i`$ is a 12-bit column and the inner product is binary. Scatter each signed observation into its column so a Walsh–Hadamard transform scores every candidate simultaneously:

```math
a_j=\sum_{i:c_i=j} b_i y_i,\qquad
C(u)=\sum_{j=0}^{4095} a_j(-1)^{\langle u,j\rangle}.
```

Twelve stages of $`(a,b)\mapsto(a+b,a-b)`$ replace 4,096 separate dot products. Eight unsigned cosets cover the coarse search, with magnitude handling polarity and a lookup table mapping the best valid slot to ID and orientation while tracking the runner-up margin.

When an asymmetric cutout or glare mask changes which cells are zeroed per orientation, Caracal rotates observations into canonical order first, splits each 64-bit codeword into 16 four-bit nibbles, and sums precomputed 16-entry nibble tables with SIMD byte shuffles.

## What counts as evidence?

Under $`H_0`$ with independent fair signs on $`m`$ observed cells, a union bound across $`T`$ trials of $`S`$ states gives

```math
\Pr(\text{any match with at most }e\text{ errors})
\le \min\left(1, TS\,2^{-m}\sum_{k=0}^e \binom{m}{k}\right).
```

Image-driven proposals and periodic textures (such as a pip-less checkerboard) violate a naive sign model. The GRID and ARRAY16 lattice readers therefore require active saddle contrast, orthogonal minority-pip dip, same-quadrant radial step, sync-phase separation, and soft bit-evidence

```math
L(z)=1-\log_2(1+\exp(-2z)),
```

requiring at least one quarter of observed cells to exhibit both a saddle and the predicted minority pip simultaneously, while debiting one bit per enabled mirror or polarity-inversion flag.

## Camera geometry

Transform marker meters into camera coordinates and divide by depth:

```math
(X,Y,Z)^\mathsf{T}=R(u,v,0)^\mathsf{T}+t,\qquad
x=X/Z,\quad y=Y/Z,\quad r^2=x^2+y^2.
```

Pinhole projection keeps $`(x, y)`$. Brown–Conrady adds radial and tangential distortion:

```math
\begin{aligned}
a&=1+k_1r^2+k_2r^4+k_3r^6,\\
x_d&=ax+2p_1xy+p_2(r^2+2x^2),\\
y_d&=ay+p_1(r^2+2y^2)+2p_2xy.
\end{aligned}
```

Kannala–Brandt fisheye distortion uses the ray angle $`\theta=\arctan r`$:

```math
\theta_d=\theta(1+k_1\theta^2+k_2\theta^4+k_3\theta^6+k_4\theta^8),
\qquad (x_d,y_d)=\frac{\theta_d}{r}(x,y),
```

using the continuous limit at $`r=0`$, followed by $`(f_x x_d+c_x,f_y y_d+c_y)`$ and Newton inversion for undistortion.

## Measured points and two poses

The decoded warp predicts saddle locations ($`s(i,j)/16`$ for $`i,j \in \{-7,\dots,7\}`$ on ARRAY16; $`s(i,j)/11`$ for $`i,j \in \{-3,\dots,3\}`$ on GRID), refined directly on the sensor via edge-derivative centroids.

From $`H \sim K[R_1\ R_2\ t]`$, IPPE recovers the two planar normal-reflection branches and refines both against lens-projected pixels:

```math
e_i=q_i-\pi(RP_i+t),\qquad
E=\sqrt{\frac{1}{N}\sum_i \lVert e_i\rVert_2^2}.
```

The ambiguity ratio $`\max\bigl(1,\, E_2/\max(E_1,10^{-10})\bigr)`$ flags near-planar flip sensitivity; an optional prior pose selects the continuous branch within the noise band. Linearizing inliers with respect to a left camera-frame rotation increment $`R \leftarrow \exp([\delta\omega]_\times) R`$ and additive translation $`t \leftarrow t + \delta t`$ gives local covariance

```math
\Sigma=\sigma^2(J^\mathsf{T}J)^{-1}.
```

For a rolling shutter with readout duration $`T`$, image height $`h`$, linear velocity $`u`$ and angular velocity $`\omega`$ in midpoint camera axes, row $`v`$ is evaluated at

```math
\Delta t=T(v/h-1/2),\qquad
Q_i=\exp(-[\omega]_\times\Delta t)(RP_i+t-u\Delta t).
```

## Motion blur without an IMU

Shutter smear and platform vibration convolve the marker with an unknown point-spread function $`h`$:

```math
I = h * (B_{\mathrm{coarse}} + \Delta_{\mathrm{pip}}) + \eta,
```

where $`B_{\mathrm{coarse}}`$ is the coarse cell body and $`\Delta_{\mathrm{pip}}`$ holds the single flipped perimeter pip per cell (leaving expected rim reflectance $`\tfrac{7-1}{8} b_i = 0.75\,b_i`$). When `CARACAL_FLAG_MOTION_BLUR` is enabled, Caracal estimates and subtracts the blurred coarse background in the cell domain, unmixes the eight perimeter pip slots on the residual so standard Walsh decoding and clutter checks apply, and refines the verified marker's pose directly against a fitted blurred template without deconvolving the image. Chapter 2 gives the full cell-domain Gram Landweber and Linear-MMSE equations.

## Learning a lens, stereo and hand-eye

Hartley-normalized homographies feed Zhang's absolute-conic constraints on $`B=K^{-\mathsf{T}}K^{-1}`$:

```math
h_1^\mathsf{T}Bh_2=0,\qquad
h_1^\mathsf{T}Bh_1=h_2^\mathsf{T}Bh_2.
```

Cauchy-reweighted Levenberg–Marquardt refines intrinsics, distortion and per-view poses while eliminating pose blocks via the Schur complement:

```math
S=A-\sum_v C_v D_v^{-1}C_v^\mathsf{T},\qquad
S\,\delta=g-\sum_v C_v D_v^{-1}g_v.
```

Inverting the undamped inlier Schur complement estimates marginal parameter uncertainties. Stereo bundle adjustment initializes $`T_{12}`$ from the polar rotation of summed relative rotations and jointly refines both cameras even across disjoint visible board patches.

For hand-eye calibration ($`C_i`$ board-to-camera, $`G_i`$ gripper-to-base, with $`F_i=G_i`$ for eye-in-hand and $`F_i=G_i^{-1}`$ for eye-to-hand), invariance of $`F_i X C_i`$ yields

```math
A X=X B,\qquad A=F_i^{-1}F_j,\quad B=C_i C_j^{-1},
```

initialized in closed form via Park–Martin rotation-log alignment and refined jointly on $`\mathrm{SE}(3)`$.

## From fifty meters to three centimeters

Descending from `50 m` to `3 cm` onto a `4 m` pad (`1,667:1`) stresses two regimes simultaneously: dense nested checkerboards lose macro contrast at long range, while lateral wind drift at touchdown leaves only a small off-center patch inside the camera frustum with outer pad corners behind the camera plane ($`Z \lt 0`$).

`SC2` leaves `94.6%` of the pad white and combines two non-overlapping structures: sixteen golden-angle concentric spot rings for distant centered acquisition and ID recovery, and two sparse dot lattices across the surrounding white canvas for off-center close-up positioning and centroid-recentered `SE(3)` pose estimation. Chapter 6 details the ring geometry, `3 × 3` `GF(8)` De Bruijn micro-torus and multi-window consensus bounds.

## Further reading and formal proofs

The [six-chapter mathematical reference](math_details.md) derives the codebook bounds, window thresholds, spectral pruning rules, lens Jacobians and `SC2` constructions. Seventeen core discrete, fixed-point and scale-coverage theorems are machine-checked in Zero-Mathlib Lean 4 under [proofs/caracal_bounds](proofs/caracal_bounds/README.md).
