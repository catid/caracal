# Chapter 4: Lens Distortion, Pixel-Aperture Homography, Pose Covariance, 3D Rigs & Rolling Shutter

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 2](02-cshc16-windows-and-vtc.md) · [Next: Ch. 5](05-calibration-handeye-and-lean4.md)

---

## 4.1 Projective Homographies & `13`-Parameter Pixel-Aperture IRLS Refinement

A planar marker mapped through a pinhole camera induces a projective homography $`H \in \mathrm{PGL}_3(\mathbb{R})`$ normalized to $`H_{33} = 1`$ (`src/caracal/internal.hpp`):

```math
H(x, y) = \left( \frac{a x + b y + c}{1 + g x + h y},\; \frac{d x + e y + f}{1 + g x + h y} \right).
```

Rather than fitting pose to binarized contour vertices alone, `pose.cpp` models continuous sensor intensity by convolving the `2D` binary marker print $`M(x, y) \in \{0, 1\}`$ (`erasure_mask` cells excluded) with an anisotropic Gaussian pixel-aperture + optical PSF kernel of local standard deviations $`(r_x, r_y) = (\lVert \nabla_u H^{-1} \rVert \sigma,\; \lVert \nabla_v H^{-1} \rVert \sigma)`$:

```math
\hat{I}(u, v) = I_{\mathrm{black}} + (I_{\mathrm{white}} - I_{\mathrm{black}}) \sum_{j} \sum_{i} M_{j, i}\, \Delta\Phi_x(i; x, r_x)\, \Delta\Phi_y(j; y, r_y),
```

where $`\Delta\Phi_x(i; x, r_x) = \Phi\bigl((\ell_{i+1} - x)/r_x\bigr) - \Phi\bigl((\ell_i - x)/r_x\bigr)`$ is evaluated from a `constexpr` `4097`-entry Taylor-integrated Gaussian CDF/PDF table (`0` `std::erf` library dependence, analytic derivatives in $`x`$, $`y`$, and $`\sigma`$). Minimizing Cauchy-reweighted residuals $`w_k = \bigl(1 + (e_k / \tau)^2\bigr)^{-1}`$ ($`\tau = 0.35 \to 0.13`$, $`I \lt 246`$ glare gate) over the `13`-parameter state (`8` homography parameters + blur $`\sigma`$ + $`I_{\mathrm{white}}, I_{\mathrm{black}}`$ + optional `2D` streak vector $`\mathbf{m}`$) refines subpixel corners (`<= 0.14 px` max corner RMSE on the synthetic `20°`-tilt camera checks in [BENCHMARKS.md](../BENCHMARKS.md)).

---

## 4.2 Camera Lens Distortion Models (`CARACAL_PINHOLE`, `CARACAL_BROWN_CONRADY` & `CARACAL_KANNALA_BRANDT`)

Let $`\mathbf{X}_{\mathrm{cam}} = (X, Y, Z)^{\mathsf{T}}`$ ($`Z \gt 0`$) be a 3D point in the camera frame with normalized perspective coordinates $`(x, y) = (X / Z,\; Y / Z)`$ and radial squared distance $`r^2 = x^2 + y^2`$ ($`r = \sqrt{r^2}`$). `CARACAL_1.0` uses three forward projection models internally and exports point undistortion through `caracal_undistort_point` (`include/caracal/caracal.h:209–212`).

### Rectilinear Pinhole (`CARACAL_PINHOLE = 0`)

```math
u = f_x x + c_x, \qquad v = f_y y + c_y, \qquad (x, y) = \left(\frac{u - c_x}{f_x},\; \frac{v - c_y}{f_y}\right).
```

### Brown–Conrady Radial-Tangential (`CARACAL_BROWN_CONRADY = 1`, `[k1, k2, p1, p2, k3]`)

```math
\begin{aligned}
x_d &= x\bigl(1 + k_1 r^2 + k_2 r^4 + k_3 r^6\bigr) + 2 p_1 x y + p_2\bigl(r^2 + 2 x^2\bigr), \\
y_d &= y\bigl(1 + k_1 r^2 + k_2 r^4 + k_3 r^6\bigr) + p_1\bigl(r^2 + 2 y^2\bigr) + 2 p_2 x y,
\end{aligned}
```

mapped to sensor pixels via $`(u, v) = (f_x x_d + c_x,\; f_y y_d + c_y)`$. Within the injective calibrated domain, `caracal_undistort_point` inverts $`(x_d, y_d) \mapsto (x, y)`$ via bracketed radial or `2×2` Jacobian Newton iteration and projects to undistorted pinhole pixels $`(f_x x + c_x,\; f_y y + c_y)`$, returning `CARACAL_INVALID_ARGUMENT` if the iterate leaves the injective branch or fails the residual tolerance.

### Kannala–Brandt Equidistant Fisheye (`CARACAL_KANNALA_BRANDT = 2`, `[k1, k2, k3, k4]`)
With incidence angle $`\theta = \arctan(r) \in [0, \pi/2)`$:

```math
\begin{aligned}
\theta_d(\theta) &= \theta\bigl(1 + k_1 \theta^2 + k_2 \theta^4 + k_3 \theta^6 + k_4 \theta^8\bigr), \\
(x_d, y_d) &= \frac{\theta_d(\theta)}{r}\,(x, y) \quad (\text{continuous limit } (x, y) \text{ as } r \to 0),
\end{aligned}
```

and $`(u, v) = (f_x x_d + c_x,\; f_y y_d + c_y)`$. Because $`\theta_d`$ is radially symmetric in $`\theta`$, `caracal_undistort_point` solves the scalar equation $`\theta_d(\theta) = r_d = \sqrt{x_d^2 + y_d^2}`$ on the monotone increasing branch ($`\theta_d'(\theta) \gt 0`$) via safeguarded Newton steps and recovers $`(x, y) = (\tan\theta / r_d)(x_d, y_d)`$.

---

## 4.3 IPPE Planar Flip Ambiguity, Temporal Branch Priors & `6×6` Pose Covariance

Undistorting observed correspondences $`\{(\mathbf{X}_k, \mathbf{u}_k)\}_{k=1}^{M}`$ ($`\mathbf{X}_k = (X_k, Y_k, 0)^{\mathsf{T}}`$ in meters on $`Z_{\mathrm{obj}} = 0`$, reflecting $`X_k \mapsto -X_k`$ when `mirrored == 1`) relates the calibrated planar homography $`\tilde{H} = [\mathbf{h}_1\;\; \mathbf{h}_2\;\; \mathbf{h}_3]`$ to rigid pose $`(R, \mathbf{t}) \in \mathrm{SE}(3)`$ ($`\det(R) = +1`$):

```math
\begin{aligned}
\lambda\, \bigl[\mathbf{h}_1 \;\; \mathbf{h}_2 \;\; \mathbf{h}_3\bigr] &= \bigl[\mathbf{r}_1 \;\; \mathbf{r}_2 \;\; \mathbf{t}\bigr], \\
\mathbf{r}_1^{\mathsf{T}} \mathbf{r}_1 = \mathbf{r}_2^{\mathsf{T}} \mathbf{r}_2 &= 1, \qquad \mathbf{r}_1^{\mathsf{T}} \mathbf{r}_2 = 0, \qquad \mathbf{r}_3 = \mathbf{r}_1 \times \mathbf{r}_2.
\end{aligned}
```

### Planar IPPE Two-Branch Ambiguity & Temporal Continuity
Under weak perspective, planar projection admits **two** local minima $`(R^{(1)}, \mathbf{t}^{(1)})`$ and $`(R^{(2)}, \mathbf{t}^{(2)})`$ related by normal reflection across the viewing ray (Collins & Bartoli 2014). Ordering their refined common-inlier RMS residuals $`e_1 \le e_2`$ defines the dimensionless **flip ambiguity ratio** (`src/caracal/position.cpp`):

```math
\mathrm{pose\_ambiguity} = \max\!\left(1,\; \frac{e_2}{\max(e_1,\, 10^{-10})}\right),
```

where values near `1` flag head-on flip sensitivity and large values indicate a well-resolved tilt. When `has_prior_pose != 0`, Caracal checks whether the runner-up lies within `0.5 * sigma_px` of $`e_1`$ and selects the branch closer in `SO(3)` geodesic angle to `prior_rotation` before final refinement (keeping `pose_ambiguity` prior-independent).

### `6×6` Tangent-Space Pose Covariance (`pose_cov[36]`)
Consistent with `caracal.h` and `src/caracal/position.cpp:174–183`, small pose perturbations act in **left camera-frame coordinates** $`\boldsymbol{\xi} = (\boldsymbol{\delta\omega}^{\mathsf{T}},\, \boldsymbol{\delta t}^{\mathsf{T}})^{\mathsf{T}} \in \mathbb{R}^6`$ via

```math
R \leftarrow \exp\bigl([\boldsymbol{\delta\omega}]_\times\bigr)\, R, \qquad \mathbf{t} \leftarrow \mathbf{t} + \boldsymbol{\delta t}.
```

Evaluating the unweighted `2M_{\mathrm{in}} × 6` pixel reprojection Jacobian $`J = \partial \mathbf{e} / \partial \boldsymbol{\xi}`$ across converged inliers ($`\lVert \mathbf{e}_k \rVert_2 \le 3\text{ px}`$) with nominal per-axis pixel noise $`\sigma_{\mathrm{px}}`$ (default `0.25 px`) yields the row-major `6×6` covariance (`pose_cov[36]`):

```math
\Sigma_{\boldsymbol{\xi}} = \sigma_{\mathrm{px}}^2\, \bigl(J^{\mathsf{T}} J\bigr)^{-1} \in \mathbb{R}^{6 \times 6}.
```

---

## 4.4 Multi-Marker Rigid 3D Rig Localization (`caracal_localize_rig`)

When markers $`i \in \{1, \dots, K\}`$ are mounted on a rigid body with known transforms $`(R_{\mathrm{rig} \leftarrow i},\, \mathbf{t}_{\mathrm{rig} \leftarrow i}) \in \mathrm{SE}(3)`$, each measured point $`\mathbf{X}_{i, k}^{\mathrm{tag}}`$ maps to rig coordinates

```math
\mathbf{X}_{i, k}^{\mathrm{rig}} = R_{\mathrm{rig} \leftarrow i}\, \mathbf{X}_{i, k}^{\mathrm{tag}} + \mathbf{t}_{\mathrm{rig} \leftarrow i} \in \mathbb{R}^3.
```

`caracal_localize_rig` jointly minimizes Cauchy-reweighted reprojection error across all matched markers:

```math
\min_{(R, \mathbf{t}) \in \mathrm{SE}(3)} \sum_{i, k} \rho\!\Bigl(\bigl\lVert \pi_{\mathrm{cam}}\bigl(R\,\mathbf{X}_{i, k}^{\mathrm{rig}} + \mathbf{t}\bigr) - \mathbf{u}_{i, k} \bigr\rVert_2^2\Bigr).
```

Non-coplanar 3D rigs eliminate planar normal-reflection symmetry (`pose_ambiguity = INFINITY`), whereas coplanar multi-marker boards reduce perspective uncertainty via wider baseline while remaining subject to planar two-branch evaluation.

---

## 4.5 IMU-Aided Rolling-Shutter Kinematic Pose Compensation

CMOS rolling-shutter sensors expose row $`v \in [0, H - 1]`$ sequentially over readout duration $`T_{\mathrm{ro}} = \mathtt{readout\_time\_s}`$. Relative to the middle row ($`v = H / 2`$), row $`v`$ has time offset

```math
\Delta t(v) = T_{\mathrm{ro}} \left(\frac{v}{H} - \frac{1}{2}\right) \in \left[-\frac{T_{\mathrm{ro}}}{2},\; +\frac{T_{\mathrm{ro}}}{2}\right].
```

Given camera angular velocity $`\boldsymbol{\omega} \in \mathbb{R}^3`$ (`ang_vel_rad_s[3]`) and camera linear velocity $`\mathbf{v}_{\mathrm{cam}} \in \mathbb{R}^3`$ (`lin_vel_m_s[3]`) expressed in midpoint camera axes (`src/caracal/position.cpp:133–137`), a 3D point $`\mathbf{X}_k`$ observed at row $`v_k`$ transforms into the instantaneous row camera frame by subtracting camera translation and rotating by the negative angular displacement:

```math
\mathbf{Q}_k = \exp\!\bigl(-[\boldsymbol{\omega}]_\times \Delta t(v_k)\bigr)\Bigl(R_{\mathrm{mid}}\,\mathbf{X}_k + \mathbf{t}_{\mathrm{mid}} - \mathbf{v}_{\mathrm{cam}}\,\Delta t(v_k)\Bigr),
```

where the `SO(3)` exponential map uses Rodrigues' formula ($`\boldsymbol{\phi} = -\boldsymbol{\omega}\,\Delta t(v_k)`$):

```math
\exp\bigl([\boldsymbol{\phi}]_\times\bigr) = I_3 + \frac{\sin\lVert\boldsymbol{\phi}\rVert}{\lVert\boldsymbol{\phi}\rVert}\,[\boldsymbol{\phi}]_\times + \frac{1 - \cos\lVert\boldsymbol{\phi}\rVert}{\lVert\boldsymbol{\phi}\rVert^2}\,[\boldsymbol{\phi}]_\times^2.
```

Projecting $`\mathbf{Q}_k`$ and differentiating through the row rotation inside Levenberg–Marquardt references the returned pose $`(R_{\mathrm{mid}}, \mathbf{t}_{\mathrm{mid}})`$ to the middle scanline (`readout_time_s == 0` bypasses the row transform).
