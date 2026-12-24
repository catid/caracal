# Chapter 5: Intrinsic, Stereo & Hand-Eye Calibration (`AX = XB`) and Zero-Mathlib Lean 4 Proofs

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 4](04-distortion-pose-and-rig.md) · [Next: Ch. 6](06-scale-continuous-sc2.md)

---

## 5.1 Multi-View Camera Calibration & Quality Diagnostics (`caracal_calibrate`)

Chessboard calibrators lose outer perimeter corners whenever a board clips against the sensor edge — starving high-order radial and fisheye terms ($`r^4, r^6, \theta^8`$) near the image corners. Because `CARACAL_ARRAY16` (`225` `X`-saddles) and `CARACAL_GRID` (`49` `X`-saddles) decode global board coordinates $`(X_k, Y_k)`$ from interior `4×4` windows whenever sufficient saddle contrast remains visible, Caracal calibrates lenses directly from cropped periphery views (`src/caracal/calibrate.cpp`).

### Hartley-Normalized DLT & Zhang Absolute-Conic Initialization
For each view $`v \in \{1, \dots, V\}`$ ($`V \ge 3`$, with $`M_v \ge 4`$ noncollinear correspondences), isotropic centroid-and-scale normalization conditions the $`2 M_v \times 9`$ Direct Linear Transform system (`8×9` when $`M_v = 4`$) for $`H^{(v)} = [\mathbf{h}_1^{(v)}\;\; \mathbf{h}_2^{(v)}\;\; \mathbf{h}_3^{(v)}]`$. With $`B = K^{-\mathsf{T}} K^{-1}`$ denoting the symmetric positive-definite image of the absolute conic, orthonormality of $`\mathbf{r}_1^{(v)} = \lambda K^{-1} \mathbf{h}_1^{(v)}`$ and $`\mathbf{r}_2^{(v)} = \lambda K^{-1} \mathbf{h}_2^{(v)}`$ yields two linear constraints per view (Zhang 2000; Lean Theorem `13`):

```math
\bigl(\mathbf{h}_1^{(v)}\bigr)^{\mathsf{T}} B\, \mathbf{h}_2^{(v)} = 0, \qquad \bigl(\mathbf{h}_1^{(v)}\bigr)^{\mathsf{T}} B\, \mathbf{h}_1^{(v)} - \bigl(\mathbf{h}_2^{(v)}\bigr)^{\mathsf{T}} B\, \mathbf{h}_2^{(v)} = 0.
```

Stacking `2V` equations recovers closed-form pinhole intrinsics $`(f_x, f_y, c_x, c_y)`$ via Cholesky inversion of $`B`$ (paired with an equidistant FOV seed for `CARACAL_KANNALA_BRANDT`) and initial per-view poses $`(R^{(v)}, \mathbf{t}^{(v)}) \in \mathrm{SE}(3)`$.

### Schur-Complement Levenberg–Marquardt & Parameter Uncertainties
Jointly refining global camera parameters $`\boldsymbol{\theta}_{\mathrm{cam}} \in \mathbb{R}^{P}`$ ($`P \in \{4, 8, 9\}`$) and `V` view poses $`\boldsymbol{\xi}^{(1..V)} \in \mathbb{R}^{6V}`$ under Cauchy reweighting forms an arrowhead normal system:

```math
\begin{pmatrix}
\tilde{U} & W \\
W^{\mathsf{T}} & \tilde{V}_{\mathrm{diag}}
\end{pmatrix}
\begin{pmatrix}
\Delta\boldsymbol{\theta}_{\mathrm{cam}} \\
\Delta\boldsymbol{\xi}
\end{pmatrix}
=
\begin{pmatrix}
\mathbf{g}_{\mathrm{cam}} \\
\mathbf{g}_{\mathrm{views}}
\end{pmatrix},
```

where $`\tilde{U} = U + \lambda D_U`$ and $`\tilde{V}_{\mathrm{diag}} = \operatorname{diag}(\tilde{V}_1, \dots, \tilde{V}_V)`$ is block-diagonal in `6×6` view blocks. Eliminating the `V` pose blocks via the **Schur complement**

```math
\begin{aligned}
S_{\mathrm{cam}} &= \tilde{U} - \sum_{v = 1}^{V} W_v \tilde{V}_v^{-1} W_v^{\mathsf{T}}, \\
S_{\mathrm{cam}}\, \Delta\boldsymbol{\theta}_{\mathrm{cam}} &= \mathbf{g}_{\mathrm{cam}} - \sum_{v = 1}^{V} W_v \tilde{V}_v^{-1} \mathbf{g}_v
\end{aligned}
```

reduces the global step to an at-most `9×9` solve inside caller workspace (`0` heap allocations). At convergence, inverting the undamped inlier Schur complement estimates conditional local parameter covariance:

```math
\Sigma_{\mathrm{cam}} = \hat{\sigma}_{\mathrm{px}}^2\, \Bigl(U - \sum_{v=1}^{V} W_v V_v^{-1} W_v^{\mathsf{T}}\Bigr)^{-1}, \qquad \sigma_p = \sqrt{(\Sigma_{\mathrm{cam}})_{p, p}}.
```

`caracal_calibration_t` reports marginal standard deviations `sigma_fx`, `sigma_fy`, `sigma_cx`, `sigma_cy` and `sigma_dist[5]` (`[k1, k2, p1, p2, k3]` for Brown–Conrady; `[k1, k2, k3, k4, 0]` for Kannala–Brandt), alongside the `16`-bit `4×4` `fov_coverage_mask` (`cell_counts[16]`), angular spread diagnostics (`tilt_span_deg`, `tilt_std_deg`, `yaw_std_deg`, `pitch_std_deg`, `roll_std_deg`), and `quality_flags` (`CARACAL_WEAK_COVERAGE`, `CARACAL_WEAK_TILT`, `CARACAL_SINGULAR`).

---

## 5.2 Stereo Extrinsic Calibration Across Disjoint Board Patches (`caracal_calibrate_stereo`)

Let two calibrated, synchronized cameras observe a shared `ARRAY16` or `GRID` board across $`V \ge 3`$ pairs. Because decoded interior patches provide global board coordinates $`\mathbf{X}_k`$, **the two cameras need not observe overlapping corners** ($`\Omega_1^{(v)} \cap \Omega_2^{(v)} = \emptyset`$ is valid whenever each view decodes at least four noncollinear points).

1. **Polar-Rotation Initialization (`src/caracal/calibrate.cpp:259–299`):** From per-camera board poses $`(R_1^{(v)}, \mathbf{t}_1^{(v)})`$ and $`(R_2^{(v)}, \mathbf{t}_2^{(v)})`$, Caracal forms relative link samples $`R_{21}^{(v)} = R_2^{(v)} (R_1^{(v)})^{\mathsf{T}}`$, $`\mathbf{t}_{21}^{(v)} = \mathbf{t}_2^{(v)} - R_{21}^{(v)} \mathbf{t}_1^{(v)}`$ and projects the summed rotation matrices onto $`\mathrm{SO}(3)`$ via polar decomposition (refining across branch-consistent inliers).
2. **Joint Stereo Bundle Adjustment:** Defining per-point squared residuals $`r_{1,k}^{(v)} = \lVert \pi_1(R_1^{(v)} \mathbf{X}_k + \mathbf{t}_1^{(v)}) - \mathbf{u}_{1,k}^{(v)} \rVert_2^2`$ and $`r_{2,j}^{(v)} = \lVert \pi_2(R_{21}(R_1^{(v)} \mathbf{X}_j + \mathbf{t}_1^{(v)}) + \mathbf{t}_{21}) - \mathbf{u}_{2,j}^{(v)} \rVert_2^2`$, Caracal minimizes

```math
\min_{R_{21}, \mathbf{t}_{21}, \{R_1^{(v)}, \mathbf{t}_1^{(v)}\}} \sum_{v = 1}^{V} \left( \sum_{k \in \Omega_1^{(v)}} \rho\!\bigl(r_{1, k}^{(v)}\bigr) + \sum_{j \in \Omega_2^{(v)}} \rho\!\bigl(r_{2, j}^{(v)}\bigr) \right),
```

eliminating per-frame board poses via `6×6` Schur complements to return `camera1_to_camera2` ($`\mathbf{X}_{\mathrm{cam2}} = R_{21}\mathbf{X}_{\mathrm{cam1}} + \mathbf{t}_{21}`$), `baseline_m` and `sigma_baseline_m`.

---

## 5.3 Robot Hand-Eye Calibration ($`A_i X = X B_i`$, `caracal_calibrate_hand_eye`)

Let $`G_u \in \mathrm{SE}(3)`$ denote `gripper_to_base` from robot kinematics and $`C_u \in \mathrm{SE}(3)`$ denote `board_to_camera` from vision across $`N \ge 3`$ poses. Setting $`F_u = G_u`$ for **eye-in-hand** (`CARACAL_EYE_IN_HAND`, solving **camera-to-gripper** $`X = T_{\mathrm{gripper}\leftarrow\mathrm{cam}}`$) and $`F_u = G_u^{-1}`$ for **eye-to-hand** (`CARACAL_EYE_TO_HAND`, solving **camera-to-base** $`X = T_{\mathrm{base}\leftarrow\mathrm{cam}}`$) makes $`F_u X C_u`$ pose-invariant, yielding relative motion pairs $`A_i = F_u^{-1} F_v`$ and $`B_i = C_u C_v^{-1}`$ satisfying

```math
A_i\, X = X\, B_i \iff \begin{cases}
R_{A_i}\, R_X = R_X\, R_{B_i}, \\
\bigl(R_{A_i} - I_3\bigr)\,\mathbf{t}_X = R_X\,\mathbf{t}_{B_i} - \mathbf{t}_{A_i}.
\end{cases}
```

1. **Park & Martin (1994) Closed-Form Initialization:** Mapping $`\boldsymbol{\alpha}_i = \log_{\mathrm{SO}(3)}(R_{A_i})`$ and $`\boldsymbol{\beta}_i = \log_{\mathrm{SO}(3)}(R_{B_i})`$ turns $`R_{A_i} R_X = R_X R_{B_i}`$ into $`\boldsymbol{\alpha}_i = R_X \boldsymbol{\beta}_i`$. Polar projection of $`M = \sum_i \boldsymbol{\beta}_i \boldsymbol{\alpha}_i^{\mathsf{T}}`$ onto $`\mathrm{SO}(3)`$ (given at least two non-parallel rotation axes) initializes $`R_X`$, after which linear least squares solves $`\mathbf{t}_X`$.
2. **Coupled $`\mathrm{SE}(3)`$ Levenberg–Marquardt Refinement:** Jointly refining $`(\boldsymbol{\delta\omega}_X, \boldsymbol{\delta t}_X) \in \mathbb{R}^6`$ minimizes

```math
\begin{aligned}
\min_{X \in \mathrm{SE}(3)} \sum_{i} \Bigl(
  &w_{\mathrm{rot}}\,\bigl\lVert \log_{\mathrm{SO}(3)}\!\bigl(R_X^{\mathsf{T}} R_{A_i}^{\mathsf{T}} R_X R_{B_i}\bigr) \bigr\rVert_2^2 \\
  &+ w_{\mathrm{trans}}\,\bigl\lVert (R_{A_i} - I_3)\mathbf{t}_X - R_X \mathbf{t}_{B_i} + \mathbf{t}_{A_i} \bigr\rVert_2^2
\Bigr),
\end{aligned}
```

reporting `rot_err_rad`, `trans_err_m` and local `6×6` `cov[36]`.

---

## 5.4 Zero-Mathlib Lean 4 Formal Verification (`proofs/caracal_bounds/`, `17` Theorems)

Seventeen core algebraic, combinatorial, `int16_t` non-overflow, `VTC` union-bound, 2D suffix-pruning, Zhang `IAC`, and `CARACAL_SC2` scale-coverage and sphere-packing theorems (`stmt_01 .. stmt_17`, `17 / 17` ground non-vacuity witnesses across Pillars `A`–`G`) are machine-checked in Zero-Mathlib (`Init`-only) Lean `v4.35.0-rc2` (`0` `sorry`, `0` custom axioms, `0` `native_decide`) and independently replayed through `leanchecker`, `con-ron --verified`, and `nanoda_bin`. See the authoritative ledger and reproduction commands in [proofs/caracal_bounds/README.md](../../proofs/caracal_bounds/README.md).

---

## 5.5 Primary References

1. **Green (1966) / MacWilliams & Sloane (1977):** R. R. Green, *"A Serial Orthogonal Decoder,"* JPL Space Programs Summary 37-39-IV (1966); F. J. MacWilliams and N. J. A. Sloane, *The Theory of Error-Correcting Codes*, North-Holland (1977).
2. **Tsai & Lenz (1989) / Park & Martin (1994):** R. Y. Tsai and R. K. Lenz, *"A New Technique for Fully Autonomous and Efficient 3D Robotics Hand/Eye Calibration,"* IEEE Trans. Robot. Autom., 5(3):345–358 (1989); F. C. Park and B. J. Martin, *"Robot Sensor Calibration: Solving AX = XB on the Euclidean Group,"* IEEE Trans. Robot. Autom., 10(5):717–721 (1994).
3. **Zhang (2000):** Z. Zhang, *"A Flexible New Technique for Camera Calibration,"* IEEE TPAMI, 22(11):1330–1334 (2000).
4. **Kannala & Brandt (2006):** J. Kannala and S. S. Brandt, *"A Generic Camera Model and Calibration Method for Conventional, Wide-Angle, and Fish-Eye Lenses,"* IEEE TPAMI, 28(8):1335–1340 (2006).
5. **Collins & Bartoli (2014):** T. Collins and A. Bartoli, *"Infinitesimal Plane-Based Pose Estimation,"* IJCV, 109(3):252–286 (2014).
6. **Olson (2011) / Wang & Olson (2016) / Krogius et al. (2019):** AprilTag 1/2/3 fiducial marker systems, IEEE ICRA / IROS.
7. **Garrido-Jurado et al. (2014):** *"Automatic Generation and Detection of Highly Reliable Fiducial Markers Under Occlusion"* (ArUco / ChArUco), Pattern Recognition, 47(6):2280–2292 (2014).
