# Chapter 6: Scale-Continuous `CARACAL_SC2` (`50 m → 3 cm`, `1,667:1`)

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 5](05-calibration-handeye-and-lean4.md)

---

## 6.1 Motivation: Optical Limits Across a `1,667:1` Descent

A vertical-takeoff-and-landing (VTOL) descent onto a `4.0 m × 4.0 m` outdoor pad with a fixed-focus `640 × 480` (`f = 600 px`, `f/2`) downward camera spans a **`1,667:1` depth ratio** from `50.0 m` entry down to `0.030 m` (`3 cm`) touchdown:

1. **Far-Field Albedo Contrast (`50 m`, `48 × 48 px` Full Pad):** At `50 m`, the `4.0 m` square subtends `48 × 48 px` (`4.36 px` per coarse module across an `11 × 11` `M1` print, or `6.0 px` per payload cell if normalized to `8` cells). Subdividing coarse cells with `80%`-fill nested micro-cells (`CARACAL_M1`) mixes unresolved dark and white ink inside the optical PSF, reducing antipodal macro-cell contrast to $`\Delta\mu_{\mathrm{M1}} = 2(4/5) - 1 = 0.60`$ (`-4.44 dB` vs unit contrast).
2. **Touchdown Lateral Drift & Negative Corner Depth (`z = 3 cm`, `180 mm` Drift):** At `z = 0.030 m`, the camera frustum covers a **`32 × 24 mm` patch** (`0.8% × 0.6%` of the `4.0 m` pad) displaced `180 mm` off-center under fixed-focus defocus $`\sigma_{\mathrm{px}}(z) = \sqrt{0.81^2 + (0.030 / z)^2}`$ (`1.29 px` at `3 cm`). No outer border or central bullseye lies in view, and under `14°–20°` tilt two of the pad's four outer `±2.0 m` corners lie at **negative camera depth** ($`Z_{\mathrm{cam}} \lt 0`$).

`CARACAL_SC2` (`CARACAL_SC2 = 5`, `3,664` IDs `0..3663`) operates inside the existing `caracal_workspace_size` arena (`0` heap allocations, `0` `.bss`) by combining a **`94.6%`-white sparse-ink canvas** with `16` golden-angle concentric spot rings and a two-tier `3 × 3` `GF(8)` micro-torus:
- **Lean Theorem `14` (`sparse_albedo_farfield_contrast_gain`):** Proves monotonicity of antipodal fill contrast $`(2n - d)/d`$ and exact `> 2×` (`+3.28 dB`) squared-contrast energy gain of `15/16`-fill (`4900 > 2 × 2304`) and `946/1000`-fill over `4/5`-fill `M1` (`0.60`), plus `0.946^2 > 0.89`. Modeling a solid dark ring spot (`0` reflectance) against the `94.6%`-white unresolved micro-lattice background yields spot-to-background contrast `0.946` vs `M1`'s `0.60` (`20 log10(0.946 / 0.60) = +3.95 dB`).

---

## 6.2 `16`-Ring Golden-Angle Concentric Constellations

In normalized pad coordinates $`(u, v) \in [-0.5, +0.5]^2`$, `CARACAL_SC2` places `16` log-polar concentric constellations at geometric scale ratio $`\gamma = 3/5 = 0.60`$:

```math
u_r[j] = 0.460 \times (0.60)^j, \qquad j \in \{0, 1, \dots, 15\},
```

spanning $`u_r[0] = 0.460`$ (`1.84 m` radius on a `4.0 m` pad) down to $`u_r[15] = 2.16 \times 10^{-4}`$ (`0.86 mm` radius on a `4.0 m` pad). Each ring $`j`$ is rotated by the golden angle $`\varphi_G = 2\pi / \Phi^2 \approx 137.507764^\circ`$ ($`\Phi = (1 + \sqrt{5})/2`$):

1. **Asymmetric `10`-Spot Pose Ring ($`r = u_r[j]`$, spot radius $`r_a = 0.046\, u_r[j]`$):** Ten primary dark circular spots at azimuths $`\theta_{j, k} = j\varphi_G + 2\pi k / 10 + \delta_k`$ carry non-uniform phase jitter $`\delta_k`$, breaking $`C_{10}`$ symmetry so a single visible ring uniquely determines in-plane yaw $`\psi \in (-\pi, \pi]`$.
2. **`24`-Slot Differential `12`-Bit ID Sub-Ring ($`r_{\mathrm{id}} = 0.78\, u_r[j]`$, spot radius $`r_b = 0.028\, u_r[j]`$):** Bit $`b \in \{0, \dots, 11\}`$ of $`\mathrm{id} \in \{0, \dots, 3{,}663\}`$ occupies slot $`2b`$ (`0`) or $`2b + 1`$ (`1`), keeping constant ink weight (`22` spots/ring) for threshold-free differential decoding:

```math
\hat{b} = \mathbf{1}\!\left[\mathcal{M}(u_{j, 2b+1}, v_{j, 2b+1}) \gt \mathcal{M}(u_{j, 2b}, v_{j, 2b})\right].
```

### Formal Dual-Ring Scale Selector vs `f = 600 px` `VGA` Geometry (Lean Theorem `16`)
- **Formal Lean 4 Statement (`golden_angle_concentric_16ring_scale_coverage`):** Parameterizes a reference optical product $`f \cdot R_0 = 1{,}600{,}000\text{ px}\cdot\text{mm}`$ (for instance $`f \approx 870\text{ px}`$ with $`R_0 = 1{,}840\text{ mm}`$, or $`f = 1{,}000\text{ px}`$ with $`R_0 = 1{,}600\text{ mm}`$) and proves across **every integer millimeter $`z_{\mathrm{mm}} \in [6, 53{,}333]`$** (including `[30, 50000]`) that `sc2SelectRingPair zMm` selects two consecutive rings $`(j, j+1)`$ simultaneously inside the focal-plane annulus **`[18 px, 225 px]`**, while adjacent rings maintain $`\ge 6{,}492\text{ mdeg}`$ (`6.492°`) and all ring pairs maintain $`\ge 588\text{ mdeg}`$ (`0.588°`) golden-angle separation modulo the `36,000 mdeg` decagon period.
- **Physical `VGA` (`f = 600 px`, `4.0 m` Pad) Projection:** Here $`f \cdot R_0 = 600 \times 1{,}840 = 1{,}104{,}000\text{ px}\cdot\text{mm}`$. At `50.0 m`, outer ring `j = 0` projects to radius $`22.08\text{ px}`$ (`>= 18 px`, single-ring acquisition + yaw/ID lock) while `j = 1` sits at $`13.25\text{ px}`$; below `36.8 m` (`j = 1` reaching `18.0 px`) down to `3.0 cm`, at least two consecutive rings project inside `[18 px, 225 px]`.

At runtime, a `160`-template complex cyclic matched-filter bank (`src/caracal_sc2_tables.hpp`) and PCA-whitened 2-point chord seeder execute the ring-acquisition stage in under `0.5 ms` on a single Threadripper PRO 9985WX core (within the `2.931 ms` full end-to-end `CARACAL_SC2` detection median in [BENCHMARKS.md](../BENCHMARKS.md)).

---

## 6.3 Two-Tier `3 × 3` `GF(8)` Micro-Torus & Lattice Covering Radius

Outside circular guard halos around the concentric spots, `CARACAL_SC2` prints two sparse dot lattices:

| Micro-Torus Tier | Dimensions $`N \times N`$ | Normalized Pitch $`u_P`$ | Pitch on `4.0 m` Pad | Anchor Radius $`R_{\mathrm{anc}}`$ | Satellite Radius $`R_{\mathrm{sat}}`$ | Dual-Radius `ID` Slots |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Tier M** (Mid-Close) | `64 × 64` (`4,096` cells) | `0.00500` | `20.00 mm` | `0.111 P` (`2.22 mm`) | `0.076 P` (`1.52 mm`) | $`\{0.31\,P,\; 0.43\,P\}`$ |
| **Tier F** (Touchdown) | `256 × 256` (`65,536` cells) | `0.00065` | `2.60 mm` | `0.111 P` (`0.289 mm`) | `0.076 P` (`0.198 mm`) | $`\{0.31\,P,\; 0.43\,P\}`$ |

Each active cell $`(i_x, i_y)`$ prints two dark discs (total area $`0.0569\,P^2`$, leaving `> 94.3%` white background): a cell-center anchor disc $`(c_x, c_y)`$ and a satellite disc offset along one of `8` quantized `45°` directions $`\theta_s = s \cdot (\pi / 4)`$ encoding $`s = T(i_x, i_y) \in \mathrm{GF}(8) = \{0, \dots, 7\}`$:

```math
\begin{aligned}
(s_x, s_y) &= (c_x, c_y) + r_{\mathrm{sat}}(i_x, i_y)\, u_P\, (\cos\theta_s,\; \sin\theta_s), \\
r_{\mathrm{sat}}(i_x, i_y) &= \begin{cases}
0.31, & \tilde{w}_{b(i_x, i_y)} = 0, \\
0.43, & \tilde{w}_{b(i_x, i_y)} = 1,
\end{cases}
\end{aligned}
```

where $`\tilde{w} = (\mathrm{id} \oplus \texttt{0x053}) \mathbin{\&} \texttt{0xFFF}`$ whitens the low `8` micro-torus ID bits:

```text
id =    0 (0x000) -> concentric raw = 0x000, micro-torus whitened = 0x053
id =  195 (0x0C3) -> concentric raw = 0x0C3, micro-torus whitened = 0x090
id =  256 (0x100) -> concentric raw = 0x100, micro-torus whitened = 0x153
id = 3663 (0xE4F) -> concentric raw = 0xE4F, micro-torus whitened = 0xE1C
```

### Algebraic Model (`262,144` Keys) vs Production Joint Dictionary (`273,440` Keys)
Under clockwise `90°` roll $`r_k \in \{0, 1, 2, 3\}`$, both cell coordinates and `45°` satellite directions rotate together:

```math
\bigl(\mathcal{R}_{r_k} W\bigr)(d_x, d_y) = \bigl(W(\mathrm{rot}_{r_k}^{-1}(d_x, d_y)) - 2 r_k\bigr) \bmod 8.
```

It is important to distinguish the two Lean 4 theorems from the precomputed production tables (`kSc2TierMPacked[1536]` + `kSc2TierFPacked[24576]`):
- **Algebraic `512 × 512` Torus (Lean Theorem `15`, `debruijn_gf8_3x3_dihedral_unique_torus_injectivity`):** Proves closed-form `O(1)` left-inverse recovery and zero-collision injectivity ($`d_{\mathrm{sym}} \ge 1`$) across all `512 × 512 × 4 = 1,048,576` oriented `3 × 3` windows constructed from an Order-9 binary De Bruijn sequence and `Z_3 × Z_3` L-triomino orientation beacons.
- **Single-Tier Sphere-Packing & Consensus Model (Lean Theorem `17`, `sc2_multi_window_consensus_and_sphere_packing_bound`):** Evaluates `[GF(8)]^9` ($`8^9 = 134{,}217{,}728`$) for a `256 × 256` torus (`4 × 256^2 = 262,144` oriented keys): disjoint radius-1 balls (`64` states) occupy `262,144 × 64 = 16,777,216 = 8^9 / 8` (`12.5%`, permitting $`d_{\mathrm{sym}} \ge 2`$), whereas disjoint radius-2 balls (`1,828` states) require `262,144 × 1,828 = 479,199,232 > 8^9` (ruling out $`d_{\mathrm{sym}} \ge 5`$ single-window error correction). Under uniform random `GF(8)` symbols, `262,144` keys have single-window (`9`-cell) collision mass `262,144 / 8^9 = 1 / 512`, dropping to `1 / 262,144` across `12` cells (`2` adjacent windows) and `1 / 2^{36}` across `18` cells (`2` disjoint windows).
- **Production Two-Tier `d_sym >= 2` Tables (`273,440` Non-Border Windows):** Across Tier M (`62^2`) and Tier F (`254^2`) combined, there are `4 × (62^2 + 254^2) = 273,440` non-border oriented `3 × 3` windows (`273,440 × 64 = 17,500,160 <= 8^9`, `13.04%` radius-1 packing; `273,440 × 1,828 = 499,848,320 > 8^9` radius-2 volume; single-window random match mass `273,440 / 8^9 ≈ 1 / 491`). Exhaustive build-time/test verification (`tests/test_caracal_sc2.cpp`) confirms pairwise Hamming distance

```math
d_{\mathrm{H}}\!\bigl(\mathcal{R}_{r_1} W_{t_1}(x_1, y_1),\; \mathcal{R}_{r_2} W_{t_2}(x_2, y_2)\bigr) \ge 2
```

for all distinct `(t_1, x_1, y_1, r_1) != (t_2, x_2, y_2, r_2)` across the `273,440`-window joint dictionary, preventing single-satellite phase collisions and allowing unique completion of any `1`-erasure (`8`-of-`9`) seed window.

### Index-`12` Sublattice `pad_id` Assignment & Covering Radius
Cell $`(i_x, i_y)`$ encodes bit bucket

```math
b(i_x, i_y) = (2 i_x + 3 i_y) \bmod 12 \in \{0, 1, \dots, 11\}.
```

The kernel sublattice $`\Lambda_{12} = \{(d_x, d_y) \in \mathbb{Z}^2 : 2 d_x + 3 d_y \equiv 0 \pmod{12}\}`$ is generated by $`b_1 = (3, 2)`$ and $`b_2 = (3, -2)`$ ($`\lVert b_1 \rVert = \lVert b_2 \rVert = \sqrt{13} \approx 3.606`$). On the unmasked infinite lattice $`\mathbb{Z}^2`$:
- Around any **integer cell center** $`(i_x, i_y) \in \mathbb{Z}^2`$, the `13`-cell closed disk of radius `2.0` cells contains all `12` residues modulo `12`.
- Across arbitrary **continuous disk centers** $`\mathbf{c} \in \mathbb{R}^2`$, the Voronoi circumcenter of triangle $`(0, 0), (3, 2), (3, -2)`$ lies at $`(13/6, 0)`$, giving exact Euclidean covering radius **$`R_{\mathrm{cov}}(\mathbb{R}^2) = 13/6 \approx 2.167\text{ cells}`$** (diameter $`13/3 \approx 4.333\text{ cells}`$, or `11.27 mm` on Tier F; cells masked by ring guard halos or sheet boundaries require neighboring unmasked cells).

Once pose $`(R, \mathbf{t})`$ is solved, Gaussian matched filtering at $`\{0.31\,P, 0.43\,P\}`$ pools soft bit votes across all visible Tier M and Tier F cells.

---

## 6.4 Visible-Centroid Recentered PnP & Multi-Window `H0` Consensus

### Visible-Centroid `SE(3)` Gauss–Newton PnP
When `180 mm` drift and `14°–20°` tilt at `3 cm` altitude place two outer `±2.0 m` pad corners behind the camera plane ($`Z_{\mathrm{cam}} \lt 0`$), four-corner homography solvers fail positive-depth checks. `CARACAL_SC2` recenters planar DLT initialization and `6`-DoF $`\mathfrak{se}(3)`$ Gauss–Newton refinement around the **visible inlier centroid** $`(\bar{X}, \bar{Y}, 0)`$:

```math
\begin{aligned}
\mathbf{q}_i(\boldsymbol{\delta\omega}, \boldsymbol{\delta t}) &= \exp([\boldsymbol{\delta\omega}]_\times)\, R \begin{pmatrix} X_i - \bar{X} \\ Y_i - \bar{Y} \\ 0 \end{pmatrix} + \mathbf{t}_{\mathrm{vis}} + \boldsymbol{\delta t}, \\
\mathbf{t}_0 &= \mathbf{t}_{\mathrm{vis}} - R \begin{pmatrix} \bar{X} \\ \bar{Y} \\ 0 \end{pmatrix},
\end{aligned}
```

then delegates to `caracal_localize_rig` to populate `pose_cov[36]` and `pose_ambiguity` with positive depth on every measured feature.

### Four-Gate `H0` Consensus Filter
Every blind micro-torus candidate must pass four checks simultaneously:
1. **Satellite Mass Ratio & `√2` Sublattice Veto:** Nearest-neighbor mass ratio $`m_{\mathrm{sat}} / m_{\mathrm{anc}} \in [0.14, 0.86]`$, blob circularity check, and `(±0.5, ±0.5)` diagonal-sublattice veto against `45°`-rotated $`\sqrt{2}\,P`$ aliases.
2. **Multi-Window / Global `GF(8)` Consensus:** Either **`>= 2` pose-consistent `3 × 3` windows** (`>= 11` distinct `GF(8)` cells) **or** a `1`-erasure seed verified across **`>= 14` global `GF(8)` cells** with **`>= 75%` paired-cell agreement** (by Theorem `17`, reducing uniform random match probability from `~1 / 491` on one window to $`\sim 2^{-18}`$ on `12` cells and $`2^{-36}`$ on `18` cells).
3. **Dual-Radius ID Margin:** Mean radial separation $`\lvert r_{\mathrm{obs}} - 0.37\,P \rvert \ge 0.018\,P`$ across `>= 8` subpixel PnP inliers.
4. **Metric Reprojection Gate:** Subpixel `SE(3)` reprojection `RMSE <= 1.20 px`.

Under `15%` dark blotch occlusion at `3 cm` (`32 × 24 mm` FOV), cold-starting at `z >= 15 cm` and propagating `has_prior_pose = 1` through `10 → 7 → 5 → 3 cm` maintains multi-anchor tracking (`>= 4` anchors, `>= 3` `GF(8)` satellites, `RMSE <= 1.20 px`); see [BENCHMARKS.md](../BENCHMARKS.md) for the full `test_caracal_sc2` empirical table.
