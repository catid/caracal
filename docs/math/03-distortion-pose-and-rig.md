# 3. How do measured pixels give a pose in meters?

[Overview](../../math.md) · [All chapters](../../math_details.md) · [Previous · Windows](02-cshc16-windows-and-vtc.md) · [Next · Calibration](04-calibration-handeye-and-lean4.md)

Print a 120 mm FAR square and place it front-facing 1 m away. With a 600 px focal length the whole print spans **72 px**.

The dark guard spans **60 px**. Which width belongs in the pose calculation?

Both work if paired with the right physical width. The guard is 100 mm wide.

Treating its 60 px as the full 120 mm would put the board at **1.2 m**. This is why the API distinguishes extrapolated corners from measurements.

## Which coordinates belong together?

The marker origin is at the center of the nominal print. In a frontal view, +x points right and +y down. The camera's +Z points forward.

Pixel (0, 0) is the center of the first pixel. The center of a 640 × 480 array is (319.5, 239.5).

Write $`S`$ for `side_m`. A point $`(u,v)`$ in side units has marker coordinates $`X=S(u,v,0)^\mathsf{T}`$. The [C API](../../include/caracal/caracal.h) stores the rotation in row-major order and the translation in meters.

```math
\begin{gathered}
q=RX+t,\qquad (x,y)=(q_x/q_z,q_y/q_z),\\
R^\mathsf{T}R=I,\qquad \det R=1.
\end{gathered}
```

The pose maps marker to camera. The camera origin in the pose's object frame is $`-R^\mathsf{T}t`$. A feature in front of the camera needs positive $`q_z`$.

For a mirrored read, negate the object's x coordinate **before** applying the rotation. `caracal_extract_points` already does this for you.

Apply the reflection only once. Contrast inversion doesn't change the geometry.

| API value | Domain | How it is obtained |
| --- | --- | --- |
| `corners` | Four image positions | Projection of (−½, −½), (½, −½), (½, ½), (−½, ½) in print order |
| `board_h` | Eight homography coefficients | Decoded warp in normalized print units, usually to pinhole pixels |
| `mesh_xy` | Up to 225 image positions | Internal correspondences kept during detection |
| `caracal_point_t` | Object meters and sensor pixels | An observed feature paired with its marker location |

With `board_h = {a,b,c,d,e,f,g,h}`, the warp is

```math
H(u,v)=\left(\frac{au+bv+c}{gu+hv+1},\frac{du+ev+f}{gu+hv+1}\right).
```

Feed this warp the original print coordinates, including on mirrored detections. It already contains the orientation. A single homography can't represent a nonlinear lens or the changing pose of a rolling shutter.

<details>
<summary>When can the corner coordinates be misleading?</summary>

A crop can determine a local warp while leaving the print corners far outside the image. Even a good fit near the visible features can have large extrapolation error at those corners.

For SC2 the internal fit limits projected corner coordinates to ±1,000,000 px and divides by a depth floored at 0.001 m. With lens correction and no angular prewarp, the API redistorts those four corners only if **every** coordinate lies within $`6\max(f_x,f_y)`$ pixels of its principal-point component. It still maps the mesh back to the sensor.

With angular prewarping the SC2 path rebuilds `board_h` from the mapped sensor corners. The other profiles rebuild it using a pinhole mapping at the row times. Use the actual projection model for precise overlays in either case.

</details>

## What does each lens model predict?

The normalized ray $`(x,y)`$ first passes through a lens map $`L`$. Then the intrinsics convert it to a pixel.

```math
(x_d,y_d)=L(x,y),\qquad
\pi(q)=(f_x x_d+c_x,\ f_y y_d+c_y).
```

**Pinhole** uses the identity map. **Brown–Conrady** adds radial scale and tangential displacement. With $`r^2=x^2+y^2`$,

```math
\begin{aligned}
s &= 1+k_1r^2+k_2r^4+k_3r^6,\\
x_d &= xs+2p_1xy+p_2(r^2+2x^2),\\
y_d &= ys+p_1(r^2+2y^2)+2p_2xy.
\end{aligned}
```

**Kannala–Brandt** uses the ray angle in radians. At the optical axis use the continuous limit.

```math
\begin{aligned}
\theta&=\arctan r,\\
d&=\theta(1+k_1\theta^2+k_2\theta^4+k_3\theta^6+k_4\theta^8),\\
(x_d,y_d)&=\frac{d}{r}(x,y).
\end{aligned}
```

With all four coefficients zero, the last model is still **equidistant**. A ray at 45° has pinhole radius 1 and equidistant radius $`\pi/4`$.

### Why is rectifying an image different from undistorting a point?

For each output pinhole pixel, [the rectifier](../../src/caracal/api.cpp) adds the configured window offset, forms its normalized ray and projects it through the forward lens model to sample the input. This gathers pixels into a regular grid. With `CARACAL_FLAG_UNDISTORT` cleared, the detector treats the input as pinhole.

`caracal_undistort_point` starts at a sensor pixel and has to go the other way. It returns pinhole **pixels** under the same intrinsics. To obtain a ray, subtract the principal point and divide by the corresponding focal length.

<details>
<summary>Which inverse does it choose?</summary>

For purely radial Brown–Conrady and for Kannala–Brandt the routine brackets a root on the increasing branch connected to the axis. Newton steps outside the bracket fall back to bisection. The fisheye inverse requires $`\theta\lt\pi/2`$ and recovers pinhole radius $`\tan\theta`$.

Brown–Conrady with tangential terms uses the coupled two-coordinate Newton step. A nonpositive or too small Jacobian determinant can stop the solve. The routine checks the squared normalized forward residual against $`10^{-20}`$ and returns `CARACAL_INVALID_ARGUMENT` when inversion fails.

Use sensor points with the matching distorted camera, or undistorted points with a pinhole camera. Applying both inverse corrections to the same measurements moves them twice.

</details>

## How do points land between pixels?

A decoded frame predicts a black-and-white template. [`fit`](../../src/caracal/pose.cpp) maps image pixels back to the print and estimates the brightness that would pass through a blurred pixel footprint. It can move the warp by fractions of a pixel to reduce the discrepancy.

The fit allows eight changes to the inverse projective warp, a blur width and two brightness levels. A moving template adds two streak components. Those last two coefficients are inactive in the stationary fit.

### What changes when the print is steeply tilted?

Let $`a,b`$ be the two rows of the local image-to-print Jacobian. A circular Gaussian of width $`\sigma`$ in image pixels induces widths $`r_x=\sigma\lVert a\rVert`$, $`r_y=\sigma\lVert b\rVert`$ and correlation

```math
\rho=\frac{a\cdot b}{\lVert a\rVert\lVert b\rVert}.
```

First suppose the two axes are independent. At print coordinate $`u`$, the fraction of a Gaussian footprint falling between boundaries $`l`$ and $`h`$ is a difference of normal cumulative probabilities.

```math
w_x=\Phi\left(\frac{h-u}{r_x}\right)
    -\Phi\left(\frac{l-u}{r_x}\right).
```

The product $`w_x w_y`$ gives the weight for one rectangle. Add the weights of the light rectangles and interpolate between the fitted dark and light levels. The implementation approximates these integrals by table lookup over a limited neighborhood.

The stationary reader can use a correlated two-dimensional footprint when $`\lvert\rho\rvert\gt0.24`$ and the larger width is at most 1.75 template steps. Otherwise it uses a separable approximation. The moving fit averages 13 positions along a streak.

The fit downweights large normalized residuals and can treat piled-up highlights as clipped measurements. It limits the effective blur width to 0.24–3.5 px. The ordinary framed refinement starts with six rounds and can try a streak model for selected blurred candidates.

ARRAY16 has no guard. Its projective refinement can first match decoded 2 × 2 cell neighborhoods for up to three passes, then refine saddle centers for up to five passes.

Each new warp needs at least 12 supporting matches. An essentially affine starting warp skips this step.

### What should I give a calibrator?

Call [`caracal_extract_points`](../../src/caracal/position.cpp) on the original image with the matching detection and configuration. It searches near predicted positions and reports only features with support in the image. A successful detection can yield fewer than four usable measurements.

| Profile | Features remeasured | Object coordinates in units of side |
| --- | --- | --- |
| FAR | Up to 4 dark guard corners | Both axes at ±5/12 |
| GRID | Up to 49 interior saddles | Each axis from −3/11 to 3/11 in steps of 1/11 |
| ARRAY16 | Up to 225 interior saddles | Each axis from −7/16 to 7/16 in steps of 1/16 |
| SC2 | Ring dots, frame transitions or bullseye centers | [Positions from the decoded design](05-scale-continuous-sc2.md) |

For the first three profiles the extractor searches in two local directions. It computes a weighted center of positive contrast changes along each scan and repeats the displacement estimate three times.

A saddle must have the predicted diagonal signs. A guard corner must have two supported edges.

The detection pose can use a different point set. With zero readout time the ordinary FAR, GRID and ARRAY16 path starts with whole-print corners. A failed or poor fit can trigger new measurements.

With nonzero readout it prefers at least four measured points when available. SC2 uses its own correspondences and the rig solver.

## Why can a plane have two plausible poses?

A small plane seen nearly head-on gives weak evidence about which edge is nearer. [`caracal_estimate_pose`](../../src/caracal/position.cpp) uses Infinitesimal Plane-Based Pose Estimation (IPPE) to form two seeds before refining the projected points.

First center and scale the object coordinates and normalized image rays. The homography fit uses eight unknowns, with up to three robust refits when more than four points are available. After undoing the normalization, the solver uses the ray through the object origin and the two tangent directions.

### Where does the sign ambiguity enter?

Let $`h_1,h_2,h_3`$ be columns of the homography into normalized rays. Set $`n=h_3/\lVert h_3\rVert`$. Project the first two columns onto the plane perpendicular to $`n`$ and scale their largest singular value to one.

```math
A=(I-nn^\mathsf{T})[h_1\ h_2],\qquad
[a\ b]=A/\sqrt{\lambda_{\max}(A^\mathsf{T}A)}.
```

A unit-length rotation column with transverse part $`a`$ must have longitudinal component of magnitude $`\sqrt{1-\lVert a\rVert^2}`$. Similarly for $`b`$. Orthogonality determines the product of the two signed components.

```math
r_1=a+\alpha n,\qquad r_2=b+\beta n,\qquad
\alpha\beta=-a\cdot b.
```

Negating both $`\alpha`$ and $`\beta`$ preserves the product. The two choices can coincide in the frontal limit. For each rotation, the solver fits translation by weighted linear least squares using all the rays.

The nonlinear fit compares measured and predicted pixels. For squared residual $`s=\lVert e\rVert^2`$ it uses the robust cost $`4\log(1+s/4)`$ and weight $`1/(1+s/4)`$. Each descent allows up to 24 iterations.

If both planar fits settle at almost the same rotation, the solver also tests the farther initial rotation with translation alone optimized. It takes the lower-cost solution's inliers, within 3 px, and compares both RMS errors on that **same** set.

### What does a ratio near one mean?

With the smaller and larger RMS errors $`e_1,e_2`$ in pixels, the ordinary planar result records

```math
\mathrm{pose\_ambiguity}=\max\left(1,\frac{e_2}{\max(e_1,10^{-10})}\right).
```

Errors of 0.20 and 0.21 px give 1.05. A large ratio favors the better image fit. A value near one calls for other information if the two rotations differ substantially.

A previous pose can break a close tie. With default `sigma_px` of 0.25 px, the worse fit is eligible if it is within **0.125 px** of the best. The solver also tries a refinement initialized from the prior and applies the same image-error allowance.

The reported ratio is computed before this selection.

#### How does the prior rank eligible poses?

For prior $`(R_p,t_p)`$ the distance is

```math
d=\lVert\log(RR_p^\mathsf{T})\rVert^2+
\frac{\lVert t-t_p\rVert^2}{\max(10^{-9},\lVert t_p\rVert^2)}.
```

The rotation logarithm gives a three-component rotation vector in radians. The translation normalization makes a fixed displacement less influential at longer range.

The prior selects among close fits. It doesn't add an extra observation to the final covariance.

## What does pose covariance describe?

The pose solver updates rotation on the left and adds translation in camera axes. For a small rotation vector $`\delta\omega`$ and translation $`\delta t`$,

```math
R'=\exp([\delta\omega]_\times)R,\qquad t'=t+\delta t.
```

For a point $`X`$ the corresponding first-order displacement is $`\delta\omega\times(RX)+\delta t`$. A pixel derivative $`g`$ with respect to the camera point gives the row $`[(RX)\times g,\ g]`$ in the normal equations.

The solver reevaluates the selected pose, takes the unweighted Jacobian $`J`$ of its inliers and uses the undamped inverse

```math
\Sigma=\sigma_{\mathrm{px}}^2(J^\mathsf{T}J)^{-1}.
```

Read the 6 × 6 matrix `pose_cov[6*i+j]` only when `covariance_valid` is set. The order is rotation x, y, z in radians followed by translation x, y, z in meters.

Diagonal entries are **variances**. Take square roots for local standard deviations.

This linearization assumes independent measurement errors, a fixed camera and a known print. A second pose branch, correlated measurements, a scale error or a bowed board can all produce errors outside this estimate.

## How do several prints give a single pose?

For marker $`j`$, let $`F_j`$ be its known `marker_to_rig` transform and $`T`$ the rig-to-camera transform to estimate. Every point on every visible marker contributes a residual.

```math
e_{ij}=p_{ij}-\pi(TF_jX_{ij}).
```

Supply one `caracal_rig_marker_t` per associated group. The caller decides which physical mount a detection belongs to. One group may have a single point.

The rig needs at least four observations in total, with at least three noncollinear points. Some configurations still lack a usable initializer or a well-conditioned fit.

| Visible geometry | How `caracal_localize_rig` can initialize |
| --- | --- |
| Coplanar observations | Recenter on the visible plane and use up to 4,096 sampled points for the planar seeds |
| One well-observed marker | Solve that plane and compose with the inverse mount transform |
| Noncoplanar, no usable individual plane | Try a projection-matrix fit with at least six points, then try points sharing a mount plane |

The nonlinear fit uses the original measurements, including points skipped for initialization. On the ordinary fit `matched_markers` counts groups with at least one inlier. The ordinary nonplanar result reports infinite ambiguity ratio because it didn't compare two planar branches.

## What changes with a rolling shutter?

For an image of height $`H`$, a measured row $`v`$ and readout time $`T_r`$, [the solver](../../src/caracal/position.cpp) uses the following time and camera coordinates. The velocities $`\omega,V`$ are **camera velocities in camera axes**, in rad/s and m/s.

```math
\begin{aligned}
\Delta t&=T_r\left(\frac{v}{H}-\frac12\right),\\
q_v&=\exp(-[\omega]_\times\Delta t)\left(RX+t-V\Delta t\right).
\end{aligned}
```

For 480 rows and a 12 ms readout, row 0 uses −6 ms and row 240 uses zero. The denominator is the full height. The returned pose refers to that zero-time row.

There are two distinct uses of motion. For detection, positive readout time and $`\lVert\omega\rVert^2\gt10^{-8}`$ enable an angular prewarp.

A 16 × 12 grid of rectangles interpolates the mapping, with four row-time updates per vertex. Translation would require depth, so this step uses angular motion only.

For pose fitting at known object coordinates the solver can use **both** velocities. Supply `image_height` to standalone pose and rig calls with nonzero readout. Detection fills the height from its image.

<details>
<summary>Why might covariance be missing even with a valid pose?</summary>

With zero readout time and a positive image height, the solver can try a two-component lateral displacement varying with row. It can do this after a failed rigid fit or as a check on a successful fit with at least six observations. A standalone zero-initialized options record leaves the height at zero and skips this fallback.

The extra parameters must explain substantial shear. The fit requires at least four inliers, RMS at most 1.85 px, estimated shear at least 6.5 px and a reduction in total squared error by a factor of at least 4, raised to 5.5 in selected low-error cases. It also bounds the inferred displacement.

This fallback reports RMS across all observations, `pose_ambiguity = 2.0` and `covariance_valid = 0`. The 2.0 here is a fixed value. Check the flags before interpreting the ratio or covariance.

</details>

[Next · How to calibrate a camera, a stereo pair or a robot →](04-calibration-handeye-and-lean4.md)
