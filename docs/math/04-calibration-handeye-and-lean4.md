# 4. How do you calibrate a camera, a stereo pair or a robot?

[Overview](../../math.md) · [All chapters](../../math_details.md) · [Previous · Pose](03-distortion-pose-and-rig.md) · [Next · SC2](05-scale-continuous-sc2.md)

Take three pictures of a square and keep just four corners in each. That gives 24 scalar image coordinates.

The three unknown board poses consume 18 parameters. There are six left for the camera.

A pinhole model needs four. Brown–Conrady needs nine. Even with perfect corner measurements, **three four-point views can't fit the Brown model here**.

More points help with the count. Different tilts and positions help separate the parameters.

## What data does each call need?

| Call | One sample | Shared unknowns |
| --- | --- | --- |
| `caracal_calibrate` | One view of a planar target | Camera intrinsics and selected lens coefficients |
| `caracal_calibrate_stereo` | Synchronized left and right views in the same board coordinates | Camera 1 → camera 2 |
| `caracal_calibrate_hand_eye` | Gripper → base and board → camera at one instant | Camera → gripper or camera → base |

The [implementation](../../src/caracal/calibrate.cpp) accepts 3–1,024 samples. For the first two calls each view needs 4–65,536 point pairs, with at most one million pairs per camera across the input.

A single-camera image dimension must be 32–65,536 pixels. Detection has its own [image size limits](../USAGE.md).

Each view references caller-owned `caracal_point_t` records. Store board positions in meters and measured sensor coordinates in pixels.

Keep the arrays alive until the call returns. For $`n`$ samples, `caracal_calibration_workspace_size(n)` returns $`262208+2048n`$ bytes in the supported range.

Use [measured features](03-distortion-pose-and-rig.md#what-should-i-give-a-calibrator). Reprojecting the corners of a homography into a grid of artificial points just repeats its assumptions.

## How can a flat board reveal focal length?

With zero skew and an ideal pinhole camera, a plane maps to the image through a homography. Its first two columns are proportional to the projections of perpendicular unit vectors.

```math
H\sim K[r_1\ r_2\ t],\qquad
K=\begin{pmatrix}f_x&0&c_x\\0&f_y&c_y\\0&0&1\end{pmatrix}.
```

Let $`h_1,h_2`$ be the first two columns of $`H`$ and $`B=K^{-\mathsf{T}}K^{-1}`$. Removing the intrinsics must recover orthogonal directions of equal length.

```math
h_1^\mathsf{T}Bh_2=0,\qquad
h_1^\mathsf{T}Bh_1=h_2^\mathsf{T}Bh_2.
```

These are two linear constraints on $`B`$ per view. Repeating a frontal orientation gives nearly the same constraints. Tilting the print about different axes makes the equations more useful.

<details>
<summary>How does the initializer handle distortion and poor starting guesses?</summary>

The Zhang initializer starts at the image center, subtracts that center from the image coordinates and uses the image width as the scale on both axes. In these coordinates it fixes $`B_{33}=1`$ and $`B_{12}=B_{21}=0`$. It uses $`(h_1+h_2)^\mathsf{T}B(h_1-h_2)=0`$ for the equal-length equation.

An uncorrected distorted image need only approximate this model. The initializer also tries equal focal lengths of 0.33, 0.36, 0.4, 0.45, 0.55, 0.75, 1, 1.4, 2 and 3 times the width. The alternatives start with a centered principal point and zero distortion coefficients.

Each trial must produce usable pose seeds for every view. The best initial robust pixel cost supplies the starting camera and board poses for the joint fit. The final focal lengths are free to differ.

</details>

## What does the joint fit minimize?

For view $`i`$, let $`T_i`$ take the board to the camera. Write $`p_{ij}`$ for the observation of point $`X_{ij}`$ and $`\pi_\theta`$ for the [selected projection](03-distortion-pose-and-rig.md#what-does-each-lens-model-predict). The fit uses a Cauchy loss with a 2 px scale.

```math
e_{ij}=p_{ij}-\pi_\theta(T_iX_{ij}),\qquad
\min_{\theta,\{T_i\}}\sum_{i,j}4\log\left(1+\frac{\lVert e_{ij}\rVert^2}{4}\right).
```

The corresponding weight is $`1/(1+\lVert e\rVert^2/4)`$. A 2 px residual has half weight. A separate **3 px** cutoff selects the inliers for reported errors and uncertainty.

| Lens | Shared parameters | `sigma_dist` order |
| --- | ---: | --- |
| Pinhole | 4 | None |
| Brown–Conrady | 9 | `k1, k2, p1, p2, k3` |
| Kannala–Brandt | 8 | `k1, k2, k3, k4` |

The first four parameters are always `fx, fy, cx, cy`. The coefficient uncertainties follow the **optimizer's order** above. Use the named coefficient fields in `caracal_camera_t` to read the estimates.

### How can the solver handle hundreds of board poses?

Each observation depends on one local pose and a small set of global parameters. Let $`G,g`$ be the shared normal block and right-hand side. For view $`i`$, let $`L_i,l_i`$ be its 6 × 6 pose block and right-hand side, with $`C_i`$ the local-by-global cross block.

Eliminating the local increments gives a Schur complement. The matrices below include the current diagonal damping when used for a trial step.

```math
S=G-\sum_i C_i^\mathsf{T}L_i^{-1}C_i,\qquad
S\,\delta\theta=g-\sum_i C_i^\mathsf{T}L_i^{-1}l_i.
```

Recover each local update independently.

```math
\delta t_i=L_i^{-1}(l_i-C_i\delta\theta).
```

Here $`\delta t_i`$ has six components, including rotation. This leaves at most nine global variables.

Damping starts at 0.001, decreases by a factor of 0.3 on an accepted step and increases eightfold on a rejected step. The solver allows up to 100 iterations.

### How should I read the error bars?

Let $`N`$ count inlier points, $`n`$ views or synchronized pairs and $`d`$ global parameters. The reported RMS divides the sum of squared **two-dimensional** residuals by $`N`$. The variance used for parameter errors accounts for fitted degrees of freedom.

```math
\begin{aligned}
\mathrm{RMS}&=\sqrt{\frac{\mathrm{SSE}}{N}},\\
\hat\sigma^2&=\frac{\mathrm{SSE}}{2N-6n-d},\\
\Sigma_\theta&=\hat\sigma^2 S^{-1}.
\end{aligned}
```

This time $`S`$ uses unweighted inliers and zero damping. The single-camera routine returns square roots of diagonal entries. These local estimates assume a fixed lens model, accurate object coordinates and independent pixel errors.

The solver requires positive residual degrees of freedom and at least four final inliers per view or stereo pair. For stereo, it pools the two eyes within each pair and also requires at least four inliers per camera across the data set.

The solver also checks conditioning. For each global parameter it checks $`S_{ii}\gt10^{-7}G_{ii}`$ and $`(S^{-1})_{ii}G_{ii}\lt10^7`$ with finite positive diagonal terms. A poorly constrained fit can return `CARACAL_DEGENERATE` even with thousands of points.

## How can I tell what to photograph next?

| Diagnostic | Interpretation | Try next |
| --- | --- | --- |
| `CARACAL_WEAK_COVERAGE` | Fewer than 12 of the 16 image cells have inliers | Move the board toward empty edges or corners |
| `CARACAL_WEAK_TILT` | Tilt span below 15° **or** standard deviation below 5° | Mix near-frontal and oblique poses |
| Large `sigma_fx` or `sigma_fy` | Depth and focal length may trade off | Vary tilt and distance, then check a held-out view |
| Large per-view RMS | That view disagrees with the shared model | Inspect blur, associations and board flatness |

Read the return status first. The two weakness flags can accompany `CARACAL_OK`. An unsuccessful joint solve can set `CARACAL_SINGULAR`, but an earlier initialization failure can return without it.

<details>
<summary>How are coverage and angle spreads calculated?</summary>

Only inlier pixels inside the sensor contribute to `cell_counts` and `fov_coverage_mask`. For width $`W`$ and height $`H`$, the bit index is $`\lfloor4u/W\rfloor+4\lfloor4v/H\rfloor`$.

The board normal $`n`$ is the third rotation column. Tilt is $`\mathrm{atan2}(\sqrt{n_x^2+n_y^2},\lvert n_z\rvert)`$ in degrees. The standard deviation uses the population denominator.

Yaw, pitch and roll use Z–Y–X Euler angles. The solver computes a circular mean for each angle and takes the RMS of wrapped deviations from that mean.

Two views at 179° and −179° are close. When the mean direction is effectively undefined, the reference angle is zero.

</details>

## Can two cameras see different parts of the board?

**Yes.** Point 0 in the left view can differ from point 0 in the right because each point carries its own board coordinates. Pair the **views by time** and use the same physical board frame and scale in both images.

Let $`T_i`$ be the board-to-left-camera pose and $`L`$ the left-to-right transform. Hold the calibrated intrinsics fixed. Each synchronized pair contributes two sets of residuals.

```math
\begin{aligned}
e_{ij}^{(1)}&=p_{ij}^{(1)}-\pi_1(T_iX_{ij}^{(1)}),\\
e_{ik}^{(2)}&=p_{ik}^{(2)}-\pi_2(LT_iX_{ik}^{(2)}).
\end{aligned}
```

There is no equality constraint between $`X_{ij}^{(1)}`$ and $`X_{ik}^{(2)}`$. This makes disjoint patches possible. It also means that recentering each crop on its own visible area would destroy the link unless you convert the coordinates back.

The shared block now has six unknowns for $`L`$. Optional per-pair results contain $`T_i`$ in **camera 1**, with inliers and RMS pooled across both eyes. The stereo result also gives separate left and right RMS values.

<details>
<summary>How does initialization handle planar ambiguity?</summary>

The solver keeps both [IPPE seeds](03-distortion-pose-and-rig.md#why-can-a-plane-have-two-plausible-poses) from each eye. For left seed $`A`$ and right seed $`B`$, a candidate link is $`BA^{-1}`$.

Each pair proposes four combinations. The solver scores a link across **all** synchronized pairs, choosing the better left seed for each one.

It also tests averaged links, using the closest orthogonal matrix for the rotations. The best initialization enters the joint fit.

</details>

### How do I interpret the baseline?

For link translation $`t`$, the baseline is $`b=\lVert t\rVert`$. At nonzero baseline, let $`u=t/b`$. The baseline uncertainty projects the translation block of the covariance onto that direction.

```math
\sigma_b=\sqrt{u^\mathsf{T}\Sigma_{tt}u}.
```

For example, the [stereo fixture](../../tests/metrology.cpp) uses translation (−74, 1, 2) mm. Its true baseline is $`\sqrt{5481}\approx74.0338`$ mm. A fitted baseline of 74.0385 mm differs by roughly 0.0047 mm.

The translation-vector error in that run was 0.0061 mm. A change perpendicular to the baseline can affect the vector appreciably while barely changing its length.

## Which way does the hand-eye transform go?

Always pass **absolute** synchronized poses $`G_i`$ from gripper to base and $`C_i`$ from board to camera. The mode determines the output $`X`$ in `caracal_hand_eye_t.transform`.

| Mode | Fixed attachment | $`X`$ | Constant product |
| --- | --- | --- | --- |
| `CARACAL_EYE_IN_HAND` | Camera on gripper, board fixed in base | Camera → gripper | $`G_iXC_i`$ maps board → base |
| `CARACAL_EYE_TO_HAND` | Board on gripper, camera fixed in base | Camera → base | $`G_i^{-1}XC_i`$ maps board → gripper |

To check a fit, compose the corresponding product for each sample. The result should remain close to a single rigid transform. This check can expose a reversed transform or synchronization error even when the camera residuals are small.

### How do the motion equations follow?

Set $`F_i=G_i`$ for eye in hand and $`F_i=G_i^{-1}`$ for eye to hand. Equating the constant products for two times gives

```math
F_iXC_i=F_jXC_j
\quad\Longrightarrow\quad
\underbrace{(F_i^{-1}F_j)}_{A}X
=X\underbrace{(C_iC_j^{-1})}_{B}.
```

The solver pairs neighbors in time and each later observation with the first, counting the first pair once. For $`n`$ poses that gives $`2n-3`$ relative motions.

Vary the rotation axis. Translations alone, or turns about only one axis, don't provide the required rotational information.

### How does the solver estimate rotation and translation?

Taking rotation logarithms gives vectors $`a=\log R_A`$ and $`b=\log R_B`$ related by $`a=R_X b`$. The Park–Martin initializer accumulates $`\sum ab^\mathsf{T}`$, completes a rank-two basis using cofactors and takes the closest orthogonal matrix. It skips rotations within about $`10^{-5}`$ rad of a half-turn in this step because the axis sign is unstable there.

With the rotation fixed, stack the translation equations and solve in least squares.

```math
(R_A-I)t_X=R_Xt_B-t_A.
```

The refinement uses up to 60 damped iterations. For $`U=AX`$ and $`V=XB`$, define $`r=\log(R_U R_V^\mathsf{T})`$ and $`d=t_U-t_V`$. The cost per motion is

```math
10^{-4}\log\left(1+10^4(\lVert r\rVert^2+\lVert d\rVert^2)\right).
```

The code combines radians and meters numerically here. It reports the two unweighted RMS residuals separately as `rot_err_rad` and `trans_err_m`.

They measure how well the motion equations agree. Measuring absolute accuracy requires an independent reference.

For $`M`$ relative motions the covariance uses the inverse weighted normal matrix scaled by $`\sum(\lVert r\rVert^2+\lVert d\rVert^2)/(6(M-1))`$. Several motions reuse the same absolute poses. Treat this as a local uncertainty estimate.

## Which calibration result is proved in Lean?

[Statement 13](../../proofs/caracal_bounds/CaracalBounds/Calibration.lean) verifies the adjugate identity for an integer pinhole matrix, symmetry and positivity under the stated hypotheses, and the two homography constraints above. Scaling by the determinant avoids division.

The numerical starting guesses, floating-point optimizer, sensor noise and mount accuracy still need tests. The [metrology fixture](../../tests/metrology.cpp) exercises the public calls. The [proof guide](../../proofs/caracal_bounds/README.md) lists all 17 statements and their assumptions.

[Next · Following a pad across scales →](05-scale-continuous-sc2.md)
