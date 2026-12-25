# Chapter 6: Scale-Continuous `CARACAL_SC2` (`50 m → 3 cm`, `1,667:1`)

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 5](05-calibration-handeye-and-lean4.md)

---

## 6.1 Optical Limits Across a `1,667:1` Descent & `100%`-Binary Radial Partition

A vertical-takeoff-and-landing (VTOL) descent onto a `4.0 m × 4.0 m` outdoor pad (or a `15.0 m → 5 cm` approach onto a `500 mm` indoor pad) with a fixed-focus `640 × 480` downward camera spans up to a **`1,667:1` depth ratio**:

1. **Far-Field Contrast & Small-Card Acquisition (`27–64 px` Full Pad):** At `50 m` (`f = 600–800 px` on a `4.0 m` pad) or `15 m` (`26.7 px` on a `500 mm` pad), subdividing coarse cells with dense nested checkerboards mixes unresolved dark and white ink inside the optical PSF, cutting macro contrast (Lean Theorem `14`, `sparse_albedo_farfield_contrast_gain`, proves `> 2×` / `+3.28 dB` squared-contrast energy gain for sparse-white canvases over `4/5`-fill nested grids).
2. **Mid-Range Viewport Clipping & Sector Occlusion (`0.40 m .. 3.0 m`):** Once the outer square border clips past the image boundary or a `30%–60%` sector wedge is occluded, four-corner quad detectors lose 6-DoF pose completely.
3. **Touchdown Lateral Drift, Foreshortening & Negative Origin Depth (`z = 3 cm`, `180–220 mm` Drift):** At `z = 0.030 m`, the camera frustum covers a `~30 × 23 mm` interior patch displaced off-center under fixed-focus defocus $`\sigma_{\mathrm{px}}(z) = \sqrt{0.81^2 + (0.030 / z)^2}`$, and under steep tilt the pad center `(0, 0, 0)` can lie behind the camera plane ($`t_z \le 0`$) while all visible features have positive depth $`Z_{\mathrm{cam}} \gt 0`$.

`CARACAL_SC2` (`CARACAL_SC2 = 3`, `4,096` IDs `0..4095`, `0` heap allocations, `0` `.bss`) partitions $`(u, v) \in [-0.5, +0.5]^2`$ into **three `100%`-binary, radially disjoint zones** separated by pure white moats:

| Radial Zone | Normalized Support | Algebraic Code | Active Scale Regime |
| :--- | :--- | :--- | :--- |
| **Band 1 — Outer Square Frame** | $`r \ge 0.3083`$, border $`0.442 \lt \max(\lvert u\rvert, \lvert v\rvert) \le 0.496`$ | `[24, 12, 8]` Extended Binary Golay + `8`-bit `0x35` sync ($`d_{\min} = 8`$) | Far cards (`26.7–64 px`), `75°–80°` grazing tilt, `20–40 px` blur |
| **Band 2 — Four Circular Rings** | $`u_r \in \{0.2960, 0.2108, 0.1501, 0.1069\}`$, annuli $`[0.746\,u_r, 1.038\,u_r]`$ | `18` primaries + doubly-extended $`[9, 4, 6]_8`$ Reed–Solomon ($`d_{\min} = 6`$, $`2\times`$ per ring) | `50 m → 0.40 m` approach, clipped borders & `30%–60%` missing wedges |
| **Band 3 — Bullseye Micro-Field** | Tier M $`r \le 0.0785`$ (`64×64`), Tier F $`r \le 0.0765`$ (`256×256`, punctured) | `511`-period coupled 2D $`[9, 6, 3]_8`$ LFSR + $`[9, 4, 6]_8`$ RS satellites | `2.0 m → 3 cm` clipped hover, `180–220 mm` drift & `60°` oblique close-ups |

Notice the strict radial guard bands: Band 3 ends at $`r = 0.0785 \lt 0.0797 = 0.746\,u_{r,3}`$; adjacent rings satisfy $`1.038 \times 0.712 = 0.739 \lt 0.746`$; and Ring `0` ends at $`1.038 \times 0.2960 = 0.3073 \lt 0.3083`$ (the innermost corner of the `32` spandrel tiles). Every point in $`[-0.5, +0.5]^2`$ belongs to at most one band and has pure binary ink reflectance.

---

## 6.2 Three-Band Algebraic Codes & Fast Decoders

### 1. Outer Square Border & `[24, 12, 8]` Extended Binary Golay Spandrel (`Path C`)
Inside the solid dark border ($`0.442 \lt \max(\lvert u\rvert, \lvert v\rvert) \le 0.496`$) and white moat $`[0.436, 0.442]`$, an $`8 \times 8`$ perimeter grid on $`[-0.436, +0.436]^2`$ (pitch `0.109`) selects the `32` outer spandrel tiles (`kCells32[0..31]`) satisfying $`r_{\min} \ge 0.3083`$:
- `8` mid-edge tiles carry the $`D_4`$-asymmetric sync byte `kFrameSync8 = 0x35`, breaking all `7` non-identity rotations and reflections.
- `24` corner-spandrel tiles carry the systematic `[24, 12, 8]` Extended Binary Golay codeword whitened by `0x0E42D1`:

```math
\mathrm{cw}_{32}(\mathrm{id}) = \texttt{0x35} \;\lor\; \Bigl(\bigl(\mathrm{Golay}_{24}(\mathrm{id}) \oplus \texttt{0x0E42D1}\bigr) \ll 8\Bigr), \qquad \mathrm{id} \in \{0, \dots, 4{,}095\},
```

achieving exact pairwise Hamming distance $`d_{\min} = 8`$ across all `4,096` IDs and cross-$`D_4`$ distance $`d_{\min} \ge 6`$ against non-identity dihedral states. At runtime, once RLE or `4×4` tile-contrast hull simplification refines the four outer edges to subpixel accuracy, a **`3 × 256` Byte-LUT soft maximum-likelihood scorer** evaluates all `4,096 × 8` dihedral hypotheses in `~1.8 µs` (and when optical ramp width indicates severe defocus or linear smear, solves a `32 × 32` normal-equation forward-PSF linear deconvolution over the `32` tile basis functions).

### 2. Four Disjoint `18`-Primary `[9, 4, 6]_8` Reed–Solomon Rings (`Path A`)
On ring $`j \in \{0, 1, 2, 3\}`$ ($`u_{r,j} \in \{0.2960, 0.2108, 0.1501, 0.1069\}`$), `18` primary discs of radius $`r_p = 0.038\,u_{r,j}`$ sit on $`r = u_{r,j}`$ at non-symmetric multi-harmonic azimuths:

```math
\theta_{j,k} = \phi_k + \frac{\pi}{180}\Bigl(2.1\sin(\phi_k + 1.25 j) + 2.0\sin(2\phi_k + 1.90 j) + 1.2\cos(3\phi_k + 0.85 j)\Bigr), \qquad \phi_k = \frac{2\pi k}{18}.
```

The harmonic phase modulation breaks both $`C_{18}`$ cyclic rotational symmetry and cross-ring projective congruence, allowing any **`5` consecutive visible primaries** to index a precomputed `72`-entry projective conic cross-ratio table (`kArc5[0..71]`) even when `> 55%` of the ring is cropped or occluded. When a ring is unclipped (`>= 7` convex-hull vertices), `5` hull points spaced `72°` apart initialize the full-ring ellipse directly before local `5`-arc fallback.

Over $`\mathbb{F}_8 = \mathbb{F}_2[\alpha] / (\alpha^3 + \alpha + 1)`$, each `12`-bit ID splits into four `3`-bit symbols $`(m_0, m_1, m_2, m_3) \in \mathbb{F}_8^4`$ and is encoded by a **doubly-extended $`[9, 4, 6]_8`$ Reed–Solomon MDS code** evaluated at $`\{1, \alpha, \dots, \alpha^6, 0, \infty\}`$ (exact $`d_{\min} = 9 - 4 + 1 = 6`$). Sector $`k \in \{0, \dots, 17\}`$ on ring $`j`$ encodes coordinate $`b = (k + 3j) \bmod 9`$, whitened by maximal-LFSR offset $`w_{j,k} \in \mathbb{F}_8`$, as a single isolated disc ($`r_d = 0.034\,u_{r,j}`$) on a `2 × 4` polar slot grid $`r_{\mathrm{dat}} \in \{0.78, 0.88\}\,u_{r,j}`$. Repeating all `9` MDS coordinates twice around each `18`-sector ring yields per-ring distance $`d_{\min} = 12`$ and pools soft log-likelihoods across all visible rings.

### 3. Punctured Two-Tier Concentric-Bullseye `[9, 6, 3]_8` Micro-Field (`Path B`)
Inside $`r \le 0.0785`$, `CARACAL_SC2` nests two square bullseye grids with an exact **odd `11:1` pitch ratio**:
- **Tier M (`64 × 64`, $`u_{P,M} = 0.00825`$, `33.0 mm` on a `4.0 m` pad, active disk $`r \le 0.0785`$):** `2.0 m → 0.14 m` acquisition.
- **Tier F (`256 × 256`, $`u_{P,F} = 0.00075`$, `3.0 mm` on a `4.0 m` pad, active disk $`r \le 0.0765`$):** `0.40 m → 0.03 m` touchdown. Any Tier F cell whose `3` discs approach within $`0.14\,u_{P,F}`$ of any Tier M disc is cleanly punctured (`83.3%` of Tier F cells remain unpunctured, and every `9 × 9` Tier F sub-window retains `>= 14` valid `3 × 3` patches).

Each unpunctured cell of pitch $`P`$ centers on a **radially symmetric concentric bullseye** — solid core $`r \le 0.065\,P`$, white inner moat $`0.065\,P \lt r \lt 0.112\,P`$, dark outer ring $`0.112\,P \le r \le 0.158\,P`$, and white outer moat $`0.158\,P \lt r \lt 0.242\,P`$ — surrounded by two satellite discs:
1. **Address satellite ($`r_A = 0.296\,P`$, disc radius $`0.054\,P`$):** Placed at $`\theta_A = A(x, y) \cdot (\pi/4)`$, where $`x \in [0, 63]`$ on Tier M and $`x \in [64, 319]`$ on Tier F.
2. **Payload satellite ($`r_D = 0.405\,P`$, disc radius $`0.056\,P`$):** Placed at phase-offset orbit $`\theta_D = (A(x, y) \oplus C_b) \cdot (\pi/4) + \pi/16`$, where $`C_b \in \mathbb{F}_8`$ is symbol $`b = (x \bmod 3) + 3(y \bmod 3)`$ of the marker's $`[9, 4, 6]_8`$ Reed–Solomon codeword.

To achieve maximal `511`-period 2D addressability over $`\mathbb{F}_8`$ (avoiding the period-`73` collapse of unit-norm recurrences), `CARACAL_SC2` couples two primitive-norm ($`c_0 = \alpha`$) degree-3 LFSRs:

```math
u_{t+3} = u_{t+2} \oplus \alpha u_t, \qquad v_{t+3} = v_{t+1} \oplus \alpha v_t, \qquad A(x, y) = u_{(x + s_{u,y} y) \bmod 511} \oplus \alpha\, v_{(s_{v,x} x + s_{v,y} y) \bmod 511},
```

with $`\gcd(s_{v,y} - s_{v,x} s_{u,y},\, 511) = 1`$. Every `3 × 3` window forms a systematic **`[9, 6, 3]_8` linear code** (`63 / 63` distinct single-error syndromes), giving `O(1)` closed-form single-error correction on full `3 × 3` patches and `O(1)` `2 × 2` Cramer-rule recovery (verified by the 3rd parity equation) under `1` or `2` punctured erasures. Under steep `55°–65°` oblique views where foreshortening reduces short-axis cell spacing below $`P_{\mathrm{long}} / 1.30`$, `Path B` scales spatial NMS by $`1 / \sqrt{\text{elong}}`$, isolates $`\mathbf{e}_{\mathrm{short}}`$ from nearest-neighbor steps, pairs transverse long-axis steps $`\mathbf{e}_{\mathrm{long}} \in [1.28, 2.45]\,\lVert \mathbf{e}_{\mathrm{short}} \rVert`$, and seeds homography expansion from the anchor with maximal local `5 × 5` basis support.

---

## 6.3 Pole-Polar Perspective Disk Debiasing & Visible-Centroid `SE(3)` PnP

### Second-Moment Pole-Polar Perspective Centroid Correction
Under perspective projection $`H`$, the image of a planar circle of radius $`R`$ is an ellipse whose area centroid shifts away from the projected circle center $`\mathbf{u}_p = \pi(H \mathbf{x}_0)`$ toward the camera side of the tilted plane. For a concentric bullseye (core radius $`R_{\mathrm{core}} = 0.065\,u_P`$, ring inner/outer radii $`R_{\mathrm{in}} = 0.112\,u_P`$, $`R_{\mathrm{out}} = 0.158\,u_P`$), matching the radial second moment $`\int r^3\,dr / \int r\,dr`$ yields the exact effective disk radius:

```math
r_{\mathrm{eff}} = \sqrt{\frac{R_{\mathrm{out}}^4 - R_{\mathrm{in}}^4 + R_{\mathrm{core}}^4}{R_{\mathrm{out}}^2 - R_{\mathrm{in}}^2 + R_{\mathrm{core}}^2}}\, u_P \approx 0.17047047\, u_P.
```

Given local Jacobian $`J = \partial(u_{\mathrm{px}}, v_{\mathrm{px}}) / \partial(u, v)`$, quadratic conic covariance $`C = \tfrac{1}{4} r_{\mathrm{eff}}^2 J J^{\mathsf{T}}`$, and horizon Dual-Pole vector $`\mathbf{m}_2 = H_{1,:} \times H_{2,:}`$ ($`d_m = \mathbf{m}_2 \cdot (\hat{u}_m, \hat{v}_m, 1)^{\mathsf{T}}`$), `extract_spot_pole_polar` removes perspective centroid bias analytically:

```math
\begin{pmatrix} u_{\mathrm{debias}} \\ v_{\mathrm{debias}} \end{pmatrix}
= \begin{pmatrix} \hat{u}_m \\ \hat{v}_m \end{pmatrix}
- \frac{4}{d_m} \begin{pmatrix} C_{xx} & C_{xy} \\ C_{xy} & C_{yy} \end{pmatrix} \begin{pmatrix} m_{2,0} \\ m_{2,1} \end{pmatrix},
```

reducing `54°–60°` blind oblique 3D position error on a `1.0 m` pad to **`5.2–6.7 µm`** (`0.0054°–0.0060°` rotation error across `256` extracted bullseyes).

### Visible-Centroid Recentered `SE(3)` PnP & Physical-`Z` Temporal Tracking
When close-range lateral drift and tilt place the board origin `(0, 0, 0)` or outer `±2.0 m` corners behind the camera plane ($`t_z \le 0`$), normalized `H_{33} = 1` homographies flip denominator sign relative to `det(H)`. `CARACAL_SC2` recenters planar DLT initialization and `6`-DoF $`\mathfrak{se}(3)`$ Gauss–Newton refinement around the **visible inlier centroid** $`(\bar{X}, \bar{Y}, 0)`$:

```math
\begin{aligned}
\mathbf{q}_i(\boldsymbol{\delta\omega}, \boldsymbol{\delta t}) &= \exp([\boldsymbol{\delta\omega}]_\times)\, R \begin{pmatrix} X_i - \bar{X} \\ Y_i - \bar{Y} \\ 0 \end{pmatrix} + \mathbf{t}_{\mathrm{vis}} + \boldsymbol{\delta t}, \\
\mathbf{t}_0 &= \mathbf{t}_{\mathrm{vis}} - R \begin{pmatrix} \bar{X} \\ \bar{Y} \\ 0 \end{pmatrix},
\end{aligned}
```

and keeps unnormalized physical $`Z_{\mathrm{cam}} = R_{2,0} X + R_{2,1} Y + t_z`$ in row `2` of the temporal-prior (`has_prior_pose`) projection matrix so tracked handoffs remain continuous even when $`t_z \lt 0`$.

---

## 6.4 Multi-Layer `H0` Consensus & Lean 4 Pillar G (`Theorems 14..17`)

Every candidate lock must clear strict algebraic and geometric `H0` gates (`0 / 1,000` structured clutter FPs, `0 / 600` near-valid adversarial FPs):
1. **Concentric Rings (`Path A`):** `>= 5` verified primary discs with clear inter-primary white gaps ($`\le 20\%`$ dark empty-gap veto), `[9, 4, 6]_8` log-likelihood coherence $`\ge 0.54..0.67`$, runner-up margin $`\ge 22\%..27\%`$ of total score, and `64%–100%` hard-symbol sector agreement.
2. **Bullseye Micro-Field (`Path B`):** Half-step and `(±0.5, ±0.5)` diagonal-sublattice veto, multi-window `[9, 6, 3]_8` `3 × 3` address vote consensus (`>= 6` valid cells with `>= 70%` global LFSR address agreement), `[9, 4, 6]_8` payload coherence $`\ge 0.61`$ and margin $`\ge 5.5`$, and `SE(3)` PnP reprojection verification.
3. **Golay Outer Frame (`Path C`):** `>= 20` active contrast-verified spandrel tiles (`>= 5` of `8` `0x35` sync tiles with **`0` sync errors**), balanced dark/light polarity support (`>= 3..5` tiles each), mirror-state margin veto (`best_mirror < 0.93 * best`), runner-up ratio $`\ge 1.30..1.35`$, and Hamming distance $`\le 2`$ (`0` when `< 25` tiles active).

In [proofs/caracal_bounds](../../proofs/caracal_bounds/README.md) (`CaracalBounds/ScaleContinuousSc2.lean`), four Zero-Mathlib Lean 4 theorems machine-check the foundational multi-scale design bounds:
- **Theorem `14` (`sparse_albedo_farfield_contrast_gain`):** Monotonicity of antipodal fill contrast and `> 2×` (`+3.28 dB`) squared-contrast energy gain of sparse-white canvases (`15/16` and `946/1000`) over `4/5`-fill nested checkerboards.
- **Theorem `15` (`debruijn_gf8_3x3_dihedral_unique_torus_injectivity`):** Closed-form `O(1)` `C_4`-equivariant `3 × 3` `GF(8)` window left-inverse and zero-collision injectivity across `512 × 512 × 4 = 1,048,576` oriented windows.
- **Theorem `16` (`golden_angle_concentric_16ring_scale_coverage`):** Log-polar concentric ring scale-annulus coverage across integer millimeters $`z_{\mathrm{mm}} \in [6, 53{,}333]`$ (`[30, 50000]` included).
- **Theorem `17` (`sc2_multi_window_consensus_and_sphere_packing_bound`):** `[GF(8)]^9` ($`8^9 = 134{,}217{,}728`$) Hamming-ball packing (`12.5%` radius-1 feasibility vs radius-2 overflow) and multi-window $`H_0`$ false-match decay ($`1/512 \to 2^{-18} \to 2^{-36}`$).
