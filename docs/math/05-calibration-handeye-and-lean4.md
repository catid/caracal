# Chapter 5: Intrinsic, Stereo & Hand-Eye Calibration (`AX = XB`) and Zero-Mathlib Lean 4 Proofs

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 4](04-distortion-pose-and-rig.md)

---

## 5.1 Zero-OpenCV Multi-View Camera Calibration & Quality Diagnostics

Traditional chessboard and ChArUco calibrators lose outer perimeter corners whenever a board crops against the sensor boundary — starving radial/fisheye polynomial estimation right where $`r^4, r^6, \theta^8`$ terms have maximum leverage. Because `CARACAL_ARRAY16` (`225` `X`-saddles) and `CARACAL_GRID` (`49` `X`-saddles) identify exact board-plane coordinates $`(X_k, Y_k)`$ from **any** partially cropped `4×4` patch right up to the extreme corners of the sensor, Caracal ships built-in deterministic multi-view camera calibration (`src/caracal/calibrate.cpp`).

### Hartley-Normalized DLT & Zhang Absolute-Conic Initialization
For each view $`v \in \{1, \dots, V\}`$ ($`V \ge 3`$), isotropic centroid-and-scale normalization conditions the `8×9` Direct Linear Transform system for $`H^{(v)} = [\mathbf{h}_1^{(v)}\;\; \mathbf{h}_2^{(v)}\;\; \mathbf{h}_3^{(v)}]`$. Let $`B = K^{-\mathsf{T}} K^{-1}`$ denote the symmetric positive-definite image of the absolute conic. Since $`\mathbf{r}_1^{(v)} = \lambda K^{-1} \mathbf{h}_1^{(v)}`$ and $`\mathbf{r}_2^{(v)} = \lambda K^{-1} \mathbf{h}_2^{(v)}`$ are orthonormal, every view imposes two linear constraints on $`B`$:

```math
\bigl(\mathbf{h}_1^{(v)}\bigr)^{\mathsf{T}} B\, \mathbf{h}_2^{(v)} = 0, \qquad \bigl(\mathbf{h}_1^{(v)}\bigr)^{\mathsf{T}} B\, \mathbf{h}_1^{(v)} - \bigl(\mathbf{h}_2^{(v)}\bigr)^{\mathsf{T}} B\, \mathbf{h}_2^{(v)} = 0.
```

Stacking `2V` equations yields closed-form intrinsics $`(f_x, f_y, c_x, c_y)`$ via analytic Cholesky inversion of $`B`$ (with equidistant FOV initialization for `CARACAL_KANNALA_BRANDT`) and initial per-view extrinsics $`(R^{(v)}, \mathbf{t}^{(v)}) \in \mathrm{SE}(3)`$.

### Schur-Complement Levenberg–Marquardt & Parameter Uncertainties
Jointly refining global intrinsics+distortion $`\boldsymbol{\theta}_{\mathrm{cam}} \in \mathbb{R}^{P}`$ ($`P \le 9`$) and `V` view poses $`\boldsymbol{\xi}^{(1..V)} \in \mathbb{R}^{6V}`$ produces an arrowhead normal-equation system

```math
\begin{pmatrix} U + \lambda D_U & W \\ W^{\mathsf{T}} & V_{\mathrm{diag}} + \lambda D_V \end{pmatrix} \begin{pmatrix} \Delta\boldsymbol{\theta}_{\mathrm{cam}} \\ \Delta\boldsymbol{\xi} \end{pmatrix} = \begin{pmatrix} \mathbf{g}_{\mathrm{cam}} \\ \mathbf{g}_{\mathrm{views}} \end{pmatrix},
```

where $`V_{\mathrm{diag}} = \operatorname{diag}(V_1, \dots, V_V)`$ is block-diagonal in `6×6` view blocks. Eliminating all `V` view blocks in $`O(V)`$ time via the **Schur complement**

```math
S_{\mathrm{cam}} = \tilde{U} - \sum_{v = 1}^{V} W_v \tilde{V}_v^{-1} W_v^{\mathsf{T}}, \qquad S_{\mathrm{cam}}\, \Delta\boldsymbol{\theta}_{\mathrm{cam}} = \mathbf{g}_{\mathrm{cam}} - \sum_{v = 1}^{V} W_v \tilde{V}_v^{-1} \mathbf{g}_v
```

reduces the global solve to a `9×9` matrix inside caller workspace (`0` heap allocations, Huber/Cauchy loss). At convergence ($`\lambda \to 0`$), the marginal intrinsic+distortion covariance is simply the inverse of the undamped Schur complement:

```math
\Sigma_{\mathrm{cam}} = \hat{\sigma}_{\mathrm{px}}^2\, \Bigl(U - \sum_{v=1}^{V} W_v V_v^{-1} W_v^{\mathsf{T}}\Bigr)^{-1}, \qquad \sigma_p = \sqrt{(\Sigma_{\mathrm{cam}})_{p, p}},
```

providing exact $`1\sigma`$ uncertainties (`sigma_fx`, `sigma_fy`, `sigma_cx`, `sigma_cy`, `sigma_distortion[8]`) alongside the `16`-bit `fov_coverage_4x4` sensor-bin occupancy bitmask and angular `tilt_spread_deg` diagnostic.

---

## 5.2 Stereo Extrinsic Calibration Across Partially Overlapping FOVs (`caracal_calibrate_stereo`)

Consider two synchronized cameras (Camera 1 and Camera 2) with calibrated intrinsics observing a shared `CARACAL_ARRAY16` or `CARACAL_GRID` target across $`V`$ stereo pairs. Crucially, because `CSHC-16` decodes exact global board coordinates $`\mathbf{X}_k \in \mathbb{R}^3`$ from *any* `4×4` interior sub-window, **Camera 1 and Camera 2 do not need to see the same corners**: Camera 1 can observe the left third of an `ARRAY16` sheet while wide-baseline Camera 2 observes the right third.

For every stereo frame $`v`$ where both cameras lock onto the shared board:
1. Per-camera poses $`(R_1^{(v)}, \mathbf{t}_1^{(v)})`$ and $`(R_2^{(v)}, \mathbf{t}_2^{(v)})`$ provide a closed-form relative extrinsic sample
   $`R_{21}^{(v)} = R_2^{(v)} \bigl(R_1^{(v)}\bigr)^{\mathsf{T}}`$, $`\mathbf{t}_{21}^{(v)} = \mathbf{t}_2^{(v)} - R_{21}^{(v)} \mathbf{t}_1^{(v)}`$, averaged on $`\mathrm{SO}(3) \times \mathbb{R}^3`$ via Lie-algebra Karcher mean initialization.
2. **Joint Stereo Bundle Adjustment** refines the shared rigid baseline $`(R_{21}, \mathbf{t}_{21}) \in \mathrm{SE}(3)`$ simultaneously with all per-frame board poses $`(R_1^{(v)}, \mathbf{t}_1^{(v)})`$ across every observed point in both cameras:

```math
\min_{R_{21}, \mathbf{t}_{21}, \{R_1^{(v)}, \mathbf{t}_1^{(v)}\}} \sum_{v = 1}^{V} \left[ \sum_{k \in \Omega_1^{(v)}} \rho\!\Bigl(\bigl\lVert \pi_1\bigl(R_1^{(v)} \mathbf{X}_k + \mathbf{t}_1^{(v)}\bigr) - \mathbf{u}_{1, k}^{(v)} \bigr\rVert_2^2\Bigr) + \sum_{j \in \Omega_2^{(v)}} \rho\!\Bigl(\bigl\lVert \pi_2\bigl(R_{21}(R_1^{(v)} \mathbf{X}_j + \mathbf{t}_1^{(v)}) + \mathbf{t}_{21}\bigr) - \mathbf{u}_{2, j}^{(v)} \bigr\rVert_2^2\Bigr) \right],
```

eliminating per-frame board poses via the `6×6` Schur complement even when $`\Omega_1^{(v)} \cap \Omega_2^{(v)} = \emptyset`$.

---

## 5.3 Robot Hand-Eye Calibration ($`A_i X = X B_i`$, `caracal_calibrate_hand_eye`)

Mounting a camera on a robot wrist (**eye-in-hand**) or watching a Caracal marker attached to a robot gripper from a fixed camera (**eye-to-hand**) reduces to solving the homogeneous matrix equation on $`\mathrm{SE}(3)`$ across relative motion pairs $`(A_i, B_i)`$ constructed from $`N \ge 3`$ robot/camera pose measurements:

```math
A_i\, X = X\, B_i \iff \begin{cases} R_{A_i}\, R_X = R_X\, R_{B_i}, \\ \bigl(R_{A_i} - I_3\bigr)\,\mathbf{t}_X = R_X\,\mathbf{t}_{B_i} - \mathbf{t}_{A_i}. \end{cases}
```

Caracal solves $`A_i X = X B_i`$ in two deterministic stages (`0` heap allocations):

1. **Park & Martin (1994) / Tsai & Lenz (1989) $`\mathfrak{so}(3)`$ Closed-Form Initialization:** Taking the matrix logarithm $`\boldsymbol{\alpha}_i = \log_{\mathrm{SO}(3)}(R_{A_i}) \in \mathbb{R}^3`$ and $`\boldsymbol{\beta}_i = \log_{\mathrm{SO}(3)}(R_{B_i}) \in \mathbb{R}^3`$ turns $`R_{A_i} R_X = R_X R_{B_i}`$ into $`\boldsymbol{\alpha}_i = R_X \boldsymbol{\beta}_i`$. Forming the `3×3` cross-covariance matrix $`M = \sum_i \boldsymbol{\beta}_i \boldsymbol{\alpha}_i^{\mathsf{T}}`$ yields the optimal closed-form rotation $`R_X = (M^{\mathsf{T}} M)^{-1/2} M^{\mathsf{T}}`$ (or SVD polar projection with $`\det(R_X) = +1`$), provided motions span at least two non-parallel rotation axes. Stacking $`(R_{A_i} - I_3)\,\mathbf{t}_X = R_X \mathbf{t}_{B_i} - \mathbf{t}_{A_i}`$ then solves $`\mathbf{t}_X`$ by linear least squares.
2. **Coupled $`\mathrm{SE}(3)`$ Nonlinear Levenberg–Marquardt Refinement:** Because sequential decoupled estimation propagates rotation noise into $`\mathbf{t}_X`$, Caracal jointly refines $`(\boldsymbol{\delta\omega}_X, \boldsymbol{\delta t}_X) \in \mathbb{R}^6`$ minimizing the coupled Lie-algebra residual

```math
\min_{X \in \mathrm{SE}(3)} \sum_{i} \left( w_{\mathrm{rot}}\,\bigl\lVert \log_{\mathrm{SO}(3)}\!\bigl(R_X^{\mathsf{T}} R_{A_i}^{\mathsf{T}} R_X R_{B_i}\bigr) \bigr\rVert_2^2 + w_{\mathrm{trans}}\,\bigl\lVert (R_{A_i} - I_3)\mathbf{t}_X - R_X \mathbf{t}_{B_i} + \mathbf{t}_{A_i} \bigr\rVert_2^2 \right),
```

supporting both **eye-in-hand** (where $`A_i = T_{\mathrm{base}\leftarrow\mathrm{ee}, u}^{-1} T_{\mathrm{base}\leftarrow\mathrm{ee}, v}`$, $`B_i = T_{\mathrm{cam}\leftarrow\mathrm{tag}, u} T_{\mathrm{cam}\leftarrow\mathrm{tag}, v}^{-1}`$ solves wrist-to-camera $`X = T_{\mathrm{ee}\leftarrow\mathrm{cam}}`$) and **eye-to-hand** formulations to sub-millimeter, `< 0.1°` accuracy.

---

## 5.4 Zero-Mathlib Lean 4 Formal Verification (`proofs/caracal_bounds/`, `17` Theorems)

Caracal's discrete, arithmetic, geometric, and scale-continuous invariants are machine-checked in **`17` Zero-Mathlib (`Init`-only) Lean `v4.35.0-rc2` theorems (`01..17` + `17/17` ground witnesses)** under `proofs/caracal_bounds/` (`0` `sorry`, `0` custom axioms, `0` `native_decide`, 4-kernel verified via Lean 4, `leanchecker`, `con-ron --verified`, and `nanoda_bin`):
- **Pillar A — `CaracalBounds/D4Orbit.lean` (`01..02`, `d4_grid_action_group`, `d4_tiebreak_deterministic`):** Group laws, `16`-state Hamming isometry, $`D_4 \times \{\pm 1\}`$ closure of the `[64, 16]` parent code, permutation-invariant `(lowest id, lowest state)` top-2 tie-breaking, and widened `INT16_MIN` negation safety.
- **Pillar B — `CaracalBounds/Occlusion.lean` (`03..04`, `translate_intersection_occlusion`, `d4_crop_4x4_zero_vs_3x8_two`):** Translate-intersection pigeonhole bound ($`\lvert \mathcal{S} \cap (x \oplus \mathcal{S}) \rvert \ge 2\lvert\mathcal{S}\rvert - \lvert E\rvert`$), universal $`d_{\min} = 0`$ across all `25 / 25` `4×4` coarse crops (`>= 41,216` distinct-orbit collisions), and sharp $`d_{\min} = 2`$ across all `6 / 6` `3×8` and `8×3` strips.
- **Pillar C — `CaracalBounds/WalshInt16.lean` (`05..07`, `asym_d4_lohi_exact_no_overflow`, `joint_pip_walsh_cell_l1_bound`, `joint_pip_fwht_int16_safe`):** Exact two-byte `lo/hi` asymmetric dot-product reconstruction ($`s_g \in [-512, +512]`$, $`\sum \mathrm{hi}_g \in [-32, +32]`$) and stage-by-stage `int16_t` `FWHT` non-overflow (`64 * 362 = 23,168 <= 32,767` on `CARACAL_GRID`; `256 * 122 = 31,232 <= 32,767` on `CARACAL_ARRAY16`).
- **Pillar D — `CaracalBounds/VtcH0.lean` (`08..09`, `vtc_mir_inv_prior_debit_exact`, `vtc_h0_union_bound_pfa`):** Exact `+1/+1` bit `ALLOW_MIRRORED | ALLOW_INVERTED` hypothesis-doubling invariance and multi-hypothesis union-bound false-accept ceiling $`P_{H_0}(\mathrm{FA}) \le 2^{-\tau}`$.
- **Pillar E — `CaracalBounds/MultiScale.lean` (`10..12`, `ms_prefix_2d_no_row_wrap`, `ms_walsh_pip_identity_and_pmax`, `ms_rem_ub_suffix_pruning_exact`):** Strict 2D lattice bounds preventing 1D row-wrap false matches, $`q`$-ary Walsh pip upper-bound identity, and lossless `rem_ub` suffix pruning.
- **Pillar F — `CaracalBounds/Calibration.lean` (`13`, `zhang_iac_homography_orthogonality`):** Exact upper-triangular pinhole adjugate inversion and Zhang's (2000) IAC homography constraints ($`\mathbf{h}_1^{\mathsf{T}} B \mathbf{h}_2 = 0`$, $`\mathbf{h}_1^{\mathsf{T}} B \mathbf{h}_1 = \mathbf{h}_2^{\mathsf{T}} B \mathbf{h}_2`$, symmetry, and strict positive-definiteness of $`B`$).
- **Pillar G — `CaracalBounds/ScaleContinuousSc2.lean` (`14..17`, `sparse_albedo_farfield_contrast_gain`, `debruijn_gf8_3x3_dihedral_unique_torus_injectivity`, `golden_angle_concentric_16ring_scale_coverage`, `sc2_multi_window_consensus_and_sphere_packing_bound`):** Sparse-albedo `+3.28 dB` (`>= 1.458x`) far-field contrast gain over `0.80`-fill `M1`, closed-form `512 × 512 × 4` `3 × 3` `GF(8)` rotation-unique De Bruijn micro-torus left-inverse & injectivity, `16`-ring `0.60^j` golden-angle continuous dual-ring depth coverage (`53.33 m → 6 mm`, enclosing `50 m → 3 cm`), and $`[\mathrm{GF}(8)]^9`$ Hamming sphere-packing bound + `min_win_votes >= 2` $`H_0`$ consensus reduction.

---

## 5.5 Primary References

1. **Green (1966) / MacWilliams & Sloane (1977):** R. R. Green, *"A Serial Orthogonal Decoder,"* JPL Space Programs Summary 37-39-IV (1966); F. J. MacWilliams and N. J. A. Sloane, *The Theory of Error-Correcting Codes*, North-Holland (1977).
2. **Tsai & Lenz (1989) / Park & Martin (1994):** R. Y. Tsai and R. K. Lenz, *"A New Technique for Fully Autonomous and Efficient 3D Robotics Hand/Eye Calibration,"* IEEE Trans. Robot. Autom., 5(3):345–358 (1989); F. C. Park and B. J. Martin, *"Robot Sensor Calibration: Solving AX = XB on the Euclidean Group,"* IEEE Trans. Robot. Autom., 10(5):717–721 (1994).
3. **Zhang (2000):** Z. Zhang, *"A Flexible New Technique for Camera Calibration,"* IEEE Trans. Pattern Anal. Mach. Intell. (TPAMI), 22(11):1330–1334 (2000).
4. **Kannala & Brandt (2006):** J. Kannala and S. S. Brandt, *"A Generic Camera Model and Calibration Method for Conventional, Wide-Angle, and Fish-Eye Lenses,"* IEEE TPAMI, 28(8):1335–1340 (2006).
5. **Collins & Bartoli (2014):** T. Collins and A. Bartoli, *"Infinitesimal Plane-Based Pose Estimation,"* Int. J. Comput. Vis. (IJCV), 109(3):252–286 (2014).
6. **Olson (2011) / Wang & Olson (2016) / Krogius et al. (2019):** AprilTag 1/2/3 fiducial marker systems, IEEE ICRA / IROS.
7. **Garrido-Jurado et al. (2014):** *"Automatic Generation and Detection of Highly Reliable Fiducial Markers Under Occlusion"* (ArUco / ChArUco), Pattern Recognition, 47(6):2280–2292 (2014).
