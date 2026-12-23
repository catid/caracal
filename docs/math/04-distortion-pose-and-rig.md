# Chapter 4: Lens Distortion, Pixel-Aperture Homography, Pose Covariance, 3D Rigs & Rolling Shutter

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 3](03-multiscale-m1-m3-and-pruning.md) · [Next: Ch. 5](05-calibration-handeye-and-lean4.md)

---

## 4.1 Projective Homographies & `13`-Parameter Pixel-Aperture IRLS Refinement

A planar marker mapped through a pinhole camera induces a projective homography $`H \in \mathrm{PGL}_3(\mathbb{R})`$ normalized to $`H_{33} = 1`$ (`src/caracal/internal.hpp`):

```math
H(x, y) = \left( \frac{a x + b y + c}{1 + g x + h y},\; \frac{d x + e y + f}{1 + g x + h y} \right).
```

Rather than fitting pose to binarized contour vertices alone (which shift inward under optical blur and saturating glare), `pose.cpp` models the **continuous physical sensor intensity** by convolving the exact `2D` binary marker print $`M(x, y) \in \{0, 1\}`$ (`erasure_mask` cells excluded) with an anisotropic Gaussian pixel-aperture + optical PSF kernel of local standard deviations $`(r_x, r_y) = (\lVert \nabla_u H^{-1} \rVert \sigma,\; \lVert \nabla_v H^{-1} \rVert \sigma)`$:

```math
\hat{I}(u, v) = I_{\mathrm{black}} + (I_{\mathrm{white}} - I_{\mathrm{black}}) \sum_{j} \sum_{i} M_{j, i}\, \Delta\Phi_x(i; x, r_x)\, \Delta\Phi_y(j; y, r_y),
```

where $`\Delta\Phi_x(i; x, r_x) = \Phi\bigl((\ell_{i+1} - x)/r_x\bigr) - \Phi\bigl((\ell_i - x)/r_x\bigr)`$ is evaluated from a `constexpr` `4097`-entry Taylor-integrated Gaussian CDF/PDF table (`0` `std::erf` library dependence, exact analytic derivatives with respect to $`x`$, $`y`$, and $`\sigma`$). Minimizing Cauchy-reweighted residuals $`w_k = \bigl(1 + (e_k / \tau)^2\bigr)^{-1}`$ ($`\tau = 0.35 \to 0.13`$, $`I \lt 246`$ glare gate) jointly over the `13`-parameter state (`8` homography parameters + blur $`\sigma`$ + $`I_{\mathrm{white}}, I_{\mathrm{black}}`$ + `2D` linear motion-blur vector $`\mathbf{m}`$) achieves sub-centipixel corner and grid alignment even under `12 px` motion blur and `82°` grazing foreshortening.

---

## 4.2 Camera Lens Distortion Models (`CARACAL_PINHOLE`, `CARACAL_BROWN_CONRADY` & `CARACAL_KANNALA_BRANDT`)

Let $`\mathbf{X}_{\mathrm{cam}} = (X, Y, Z)^{\mathsf{T}}`$ ($`Z \gt 0`$) be a 3D point in the camera frame with normalized perspective coordinates $`(x, y) = (X / Z,\; Y / Z)`$ and radial squared distance $`r^2 = x^2 + y^2`$ ($`r = \sqrt{r^2}`$). `CARACAL_1.0` supports three exact bidirectional projection models (`caracal_project_point` and `caracal_undistort_pixel`).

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

mapped to pixels via $`(u, v) = (f_x x_d + c_x,\; f_y y_d + c_y)`$. `caracal_undistort_pixel` inverts $`(x_d, y_d) \mapsto (x, y)`$ via damped `2×2` Jacobian Newton–Raphson iteration ($`\lVert J(\mathbf{x}_t)\,\Delta\mathbf{x} - (\mathbf{x}_d - \mathbf{f}(\mathbf{x}_t)) \rVert \to 0`$), converging to machine precision ($`\lt 10^{-12}`$) in `5–8` iterations.

### Kannala–Brandt Equidistant Fisheye (`CARACAL_KANNALA_BRANDT = 2`, `[k1, k2, k3, k4]`)
With incidence angle $`\theta = \arctan(r) \in [0, \pi/2)`$:

```math
\theta_d(\theta) = \theta\bigl(1 + k_1 \theta^2 + k_2 \theta^4 + k_3 \theta^6 + k_4 \theta^8\bigr), \qquad (x_d, y_d) = \frac{\theta_d(\theta)}{r}\,(x, y) \quad (\text{limit } 1 \text{ as } r \to 0),
```

and $`(u, v) = (f_x x_d + c_x,\; f_y y_d + c_y)`$. Because $`\theta_d`$ is radially symmetric in $`\theta`$, `caracal_undistort_pixel` solves the 1D polynomial equation $`\theta_d(\theta) = r_d = \sqrt{x_d^2 + y_d^2}`$ via safeguarded Newton steps $`\theta_{t+1} = \theta_t - (\theta_d(\theta_t) - r_d)/\theta_d'(\theta_t)`$ (verifying monotonicity $`\theta_d'(\theta) \gt 0`$) and recovers $`(x, y) = (\tan\theta / r_d)(x_d, y_d)`$.

---

## 4.3 IPPE Planar Flip Ambiguity, Temporal Branch Priors & `6×6` $`\mathfrak{se}(3)`$ Pose Covariance

Undistorting observed marker correspondences $`\{(\mathbf{X}_k, \mathbf{u}_k)\}_{k=1}^{M}`$ ($`\mathbf{X}_k = (X_k, Y_k, 0)^{\mathsf{T}}`$ in meters on $`Z_{\mathrm{obj}} = 0`$, scaled by `side_m`) relates the calibrated planar homography $`\tilde{H} = [\mathbf{h}_1\;\; \mathbf{h}_2\;\; \mathbf{h}_3]`$ directly to rigid pose $`(R, \mathbf{t}) \in \mathrm{SE}(3)`$ ($`\det(R) = +1`$, flipping object `+x -> -x` when `mirrored == 1`):

```math
\lambda\, \bigl[\mathbf{h}_1 \;\; \mathbf{h}_2 \;\; \mathbf{h}_3\bigr] = \bigl[\mathbf{r}_1 \;\; \mathbf{r}_2 \;\; \mathbf{t}\bigr], \qquad \mathbf{r}_1^{\mathsf{T}} \mathbf{r}_1 = \mathbf{r}_2^{\mathsf{T}} \mathbf{r}_2 = 1, \quad \mathbf{r}_1^{\mathsf{T}} \mathbf{r}_2 = 0, \quad \mathbf{r}_3 = \mathbf{r}_1 \times \mathbf{r}_2.
```

### Planar IPPE Two-Branch Ambiguity & Temporal Continuity
Under weak perspective (distant or nearly head-on views of a planar square), the first-order Jacobian of planar projection admits **two** local minima $`(R^{(1)}, \mathbf{t}^{(1)})`$ and $`(R^{(2)}, \mathbf{t}^{(2)})`$ connected by reflection of the surface normal across the line of sight (Collins & Bartoli 2014). Evaluating the reprojection RMSE $`e_1 \le e_2`$ after refining both branches yields the dimensionless **flip ambiguity ratio**:

```math
\mathrm{pose\_ambiguity} = \frac{e_2}{e_1} \ge 1 \qquad (\text{values } \gg 1 \text{ indicate a uniquely resolved tilt; values near } 1 \text{ flag head-on flip sensitivity}).
```

When a tracking loop supplies an optional temporal pose hint (`has_prior_pose != 0`, `prior_rotation[9]`, `prior_translation[3]`), Caracal selects the physically continuous IPPE branch minimizing geodesic distance $`d_{\mathrm{SO}(3)}(R^{(b)}, R_{\mathrm{prior}}) = \arccos\bigl(\tfrac{1}{2}(\operatorname{tr}(R_{\mathrm{prior}}^{\mathsf{T}} R^{(b)}) - 1)\bigr)`$ whenever the competing reprojection energies lie within the head-on noise band, and warm-starts Levenberg–Marquardt refinement (`0` overhead when `has_prior_pose == 0`).

### `6×6` Tangent-Space Pose Covariance (`pose_cov[36]`)
Parameterizing small left/local perturbations on $`\mathrm{SE}(3)`$ by $`\boldsymbol{\xi} = (\boldsymbol{\delta\omega}^{\mathsf{T}},\, \boldsymbol{\delta t}^{\mathsf{T}})^{\mathsf{T}} \in \mathbb{R}^6`$ ($`R \leftarrow R \exp([\boldsymbol{\delta\omega}]_\times)`$, $`\mathbf{t} \leftarrow \mathbf{t} + \boldsymbol{\delta t}`$, or camera-frame convention documented in `caracal.h`) with `2M × 6` reprojection Jacobian $`J = \partial \mathbf{r} / \partial \boldsymbol{\xi}`$, the Fisher information matrix at convergence is $`H_{\boldsymbol{\xi}} = J^{\mathsf{T}} W J`$. Propagating empirical or nominal pixel variance $`\hat{\sigma}_{\mathrm{px}}^2`$ produces the `6×6` row-major covariance matrix (`pose_cov[36]`):

```math
\Sigma_{\boldsymbol{\xi}} = \hat{\sigma}_{\mathrm{px}}^2\, \bigl(J^{\mathsf{T}} W J\bigr)^{-1} \in \mathbb{R}^{6 \times 6},
```

directly ready for Extended Kalman Filter (EKF) and factor-graph (`gtsam` / `ceres`) sensor fusion.

---

## 4.4 Multi-Marker Rigid 3D Rig Localization (`caracal_localize_rig`)

When multiple Caracal markers $`i \in \{1, \dots, K\}`$ are mounted on a rigid board, 3D calibration cube, or docking station with known rig-frame transforms $`(R_{\mathrm{rig} \leftarrow i},\, \mathbf{t}_{\mathrm{rig} \leftarrow i}) \in \mathrm{SE}(3)`$ and physical widths $`s_i`$, every visible corner or interior `X`-saddle correspondence $`\mathbf{X}_{i, k}^{\mathrm{tag}}`$ maps to an exact 3D rig coordinate

```math
\mathbf{X}_{i, k}^{\mathrm{rig}} = R_{\mathrm{rig} \leftarrow i}\, \mathbf{X}_{i, k}^{\mathrm{tag}} + \mathbf{t}_{\mathrm{rig} \leftarrow i} \in \mathbb{R}^3.
```

Pooling all detected markers into a single non-coplanar (or wide-baseline multi-tag planar) correspondence set eliminates single-tag planar flip ambiguity completely (`caracal_localize_rig`), solving the joint Huber-weighted `SE(3)` Levenberg–Marquardt objective

```math
\min_{(R, \mathbf{t}) \in \mathrm{SE}(3)} \sum_{i, k} \rho_{\mathrm{Huber}}\!\Bigl(\bigl\lVert \pi_{\mathrm{cam}}\bigl(R\,\mathbf{X}_{i, k}^{\mathrm{rig}} + \mathbf{t}\bigr) - \mathbf{u}_{i, k} \bigr\rVert_2^2\Bigr)
```

and returning the unified rig pose $`(R, \mathbf{t})`$, `reproj_err_px`, joint `6×6` `pose_cov[36]`, and inlier count.

---

## 4.5 IMU-Aided Rolling-Shutter Kinematic Pose Compensation

CMOS rolling-shutter cameras expose scanline $`v \in [0, H - 1]`$ sequentially over frame readout duration $`T_{\mathrm{ro}} = \mathtt{readout\_time\_s}`$. Relative to the mid-frame timestamp ($`v = H / 2`$), row $`v`$ is captured at time offset

```math
\Delta t(v) = T_{\mathrm{ro}} \left(\frac{v}{H} - \frac{1}{2}\right) \in \left[-\frac{T_{\mathrm{ro}}}{2},\; +\frac{T_{\mathrm{ro}}}{2}\right].
```

Under constant camera angular velocity $`\boldsymbol{\omega} \in \mathbb{R}^3`$ (`ang_vel_rad_s[3]`) and linear velocity $`\mathbf{v}_{\mathrm{cam}} \in \mathbb{R}^3`$ (`lin_vel_m_s[3]`, from a synchronized gyroscope/VIO filter) during the `10–33 ms` frame readout, a 3D object point $`\mathbf{X}_k`$ observed at image row $`v_k`$ experiences instantaneous pose

```math
R\bigl(v_k\bigr) = R_{\mathrm{mid}}\, \exp\!\bigl([\boldsymbol{\omega}\,\Delta t(v_k)]_\times\bigr) \quad (\text{or } \exp(-[\boldsymbol{\omega}\,\Delta t(v_k)]_\times) R_{\mathrm{mid}} \text{ per camera-motion sign}), \qquad \mathbf{t}\bigl(v_k\bigr) = \mathbf{t}_{\mathrm{mid}} + \mathbf{v}_{\mathrm{cam}}\,\Delta t(v_k),
```

where the `SO(3)` exponential map is evaluated in closed form via Rodrigues' formula:

```math
\exp\bigl([\boldsymbol{\phi}]_\times\bigr) = I_3 + \frac{\sin\lVert\boldsymbol{\phi}\rVert}{\lVert\boldsymbol{\phi}\rVert}\,[\boldsymbol{\phi}]_\times + \frac{1 - \cos\lVert\boldsymbol{\phi}\rVert}{\lVert\boldsymbol{\phi}\rVert^2}\,[\boldsymbol{\phi}]_\times^2.
```

Evaluating per-row kinematic projection inside Levenberg–Marquardt residuals (`0` overhead when `readout_time_s == 0.0`) removes rolling-shutter shear and scale distortion on fast-yawing drones (`120°/s` yaw @ `30 ms` readout) across both `caracal_detect` and `caracal_localize_rig`.
