# Chapter 6 — Scale-Continuous `CARACAL_SC2` (`50 m → 3 cm`, `1,667:1`)

[← Back to Mathematical Reference Index](../../math_details.md)

---

## 6.1 Why Nested Checkerboard Fiducials Stall Beyond `600:1`

A single-camera vertical-takeoff-and-landing (VTOL) descent onto a `4.0 m × 4.0 m` outdoor pad with a fixed-focus `640 × 480` (`f = 600 px`, `f/2`) downward camera spans a **`1,667:1` depth ratio** from `50.0 m` entry down to `0.030 m` (`3 cm`) deck touchdown:

1. **Far-Field Albedo Washout (`50 m`, `48 px` Full Pad):** At `50 m`, the entire `4.0 m` pad subtends `48 × 48 px` (`6.0 px` per coarse module on an `8 × 8` payload). Subdividing dark/white coarse modules with dense `80%`-fill nested micro-cells (`CARACAL_M1`) mixes unresolved foreground and background ink across the optical PSF, shrinking macro cell contrast to $`\Delta\mu_{\mathrm{M1}} = 2\,\alpha_{\mathrm{fill}} - 1 = 0.60`$ (`-4.44 dB` SNR loss vs pure binary contrast).
2. **Touchdown Lateral Drift & Pillbox Defocus (`z = 3 cm`, `180 mm` Wind Drift):** At `z = 0.030 m` above ground level (`z_agl`), the camera frustum sees only a **`32 mm × 24 mm` patch** (`0.8% × 0.6%` of the `4.0 m` pad!), displaced `180 mm` off-center by terminal wind gusts, tilted `14°–20°`, and blurred by fixed-focus defocus $`\sigma_{\mathrm{px}}(z) = \sqrt{0.81^2 + (0.030 / z)^2}`$ (`1.29 px` Gaussian blur at `z = 3 cm`). No outer frame border, nested center tag, or coarse saddle corner lies anywhere inside the frustum, and two of the pad's four outer `±2.0 m` corners project to **negative camera depth** ($`Z_{\mathrm{cam}} \lt 0`$) under `14°–20°` tilt!

**`CARACAL_SC2` (`CARACAL_SC2 = 5`, `3,664` IDs `0..3663`)** solves the entire `50 m → 3 cm` envelope in caller-owned workspace (`+0 B` added to `caracal_workspace_size`, `0` heap allocations, `0` `.bss`) by combining:
- A **`94.6%`-white sparse-ink canvas** (total micro-tier ink fraction $`\rho_{\mathrm{micro}} \approx 0.054`$), preserving $`1 - \rho_{\mathrm{micro}} = 0.946`$ macro spot contrast (**`+3.95 dB`** gain over `0.80`-fill `M1`; machine-checked in Lean 4 Theorem `14` for all $`\rho_{\mathrm{micro}} \le 0.125`$, guaranteeing at least $`1.458\times = +3.28\text{ dB}`$ contrast gain).
- **`16` Golden-Angle Jittered Concentric Constellations (`j = 0..15`)** covering `50.0 m → 0.030 m` centered descent (`96 / 96 = 100.0%` blind lock, `1.03 μm` Z RMS at `3 cm`).
- **A 2-Tier `d_sym >= 2` Distance-Healed `3 × 3` `GF(8)` De Bruijn Micro-Torus** (`64 × 64` Tier M + `256 × 256` Tier F) covering `180 mm` off-center drift down to `3 cm` (`96 / 96 = 100.0%` clean blind lock, `16 / 16 = 100.0%` at `3 cm`, `2.66 μm` Z RMS) and `15%`-mud/dirt `15 cm` cold-start (`32 / 32 = 100.0%`) with tracked multi-anchor handoff to `3 cm` (`31 / 32 = 96.9%`).

---

## 6.2 `16`-Ring Golden-Angle Concentric Constellations (`50 m → 3 cm` Centered)

In normalized pad coordinates $`(u, v) \in [-0.5, +0.5]^2`$, `CARACAL_SC2` places `16` log-polar concentric constellations at geometric scale ratio $`\gamma = 0.60`$:

```math
u_r[j] = 0.460 \times (0.60)^j, \qquad j \in \{0, 1, \dots, 15\},
```

spanning outer radius $`u_r[0] = 0.460`$ (`1.84 m` radius on a `4.0 m` pad) down to $`u_r[15] = 2.16 \times 10^{-4}`$ (`0.86 mm` radius on a `4.0 m` pad). Each ring $`j`$ is rotated by the irrational golden angle $`\varphi_G = 2\pi / \Phi^2 \approx 137.507764^\circ`$ ($`\Phi = (1 + \sqrt{5})/2`$) so radial rays of adjacent scales never align or shadow one another:

1. **Asymmetric `10`-Spot Acquisition & Pose Ring ($`r = u_r[j]`$, spot radius $`r_a = 0.046\, u_r[j]`$):** The `10` primary dark circular spots sit at golden-angle-offset azimuths $`\theta_{j, k} = j\varphi_G + 2\pi k / 10 + \delta_k`$ with non-uniform harmonic phase jitter $`\delta_k`$, breaking all $`C_{10}`$ rotational symmetry so a single ring uniquely determines in-plane yaw $`\psi \in (-\pi, \pi]`$ without reading the ID sub-ring first.
2. **`24`-Slot Differential `12`-Bit ID Sub-Ring ($`r_{\mathrm{id}} = 0.78\, u_r[j]`$, spot radius $`r_b = 0.028\, u_r[j]`$):** Each raw bit $`b \in \{0, \dots, 11\}`$ of $`\mathrm{id} \in \{0, \dots, 3{,}663\}`$ ($`(\mathrm{id} \gg b) \mathbin{\&} 1`$) occupies one of two differential angular slots $`2b`$ (bit `0`) or $`2b + 1`$ (bit `1`), yielding constant ink weight (`10 + 12 = 22` spots per ring regardless of `id`) and zero-threshold differential matched filtering:

```math
\hat{b} = \mathbf{1}\!\left[\mathcal{M}(u_{j, 2b+1}, v_{j, 2b+1}) \gt \mathcal{M}(u_{j, 2b}, v_{j, 2b})\right].
```

### Lean 4 Scale-Continuity Guarantee (`golden_angle_concentric_16ring_scale_coverage`, Theorem `16`)
On a `4.0 m` pad with `f = 600 px`, a ring $`j`$ has projected pixel radius $`R_{\mathrm{px}}(j, z) = (f \cdot \mathrm{side\_m} / z)\, u_r[j] = (2400 / z)\, 0.460 \cdot (0.60)^j`$. Defining a ring as comfortably readable whenever $`R_{\mathrm{px}}(j, z) \in [19\text{ px},\; 210\text{ px}]`$ (spot diameter `1.75–19.3 px`, completely inside the `480 px` frame), adjacent rings overlap by factor $`210 \times 0.60 / 19 = 6.63\times \gt 1.67\times`$. Theorem `16` proves in exact rational arithmetic that across the entire continuous depth interval $`z \in [0.006\text{ m},\; 53.33\text{ m}]`$ (strictly containing `50.0 m → 0.030 m`):
- For every $`z \in [0.006\text{ m},\; 53.33\text{ m}]`$, at least one ring $`j \in \{0, \dots, 15\}`$ lies inside $`[19\text{ px},\; 210\text{ px}]`$; and
- Across the entire interior range $`z \in [0.006\text{ m},\; 34.0\text{ m}]`$, **at least two consecutive rings $`(j, j+1)`$ are simultaneously active** (`20` primary spots + `24` differential ID bits per frame).

At runtime, a `160`-template complex cyclic matched-filter bank (`16` scales × `10` cyclic shifts, `constexpr`-tabulated in `src/caracal_sc2_tables.hpp`) and PCA covariance-whitened 2-point chord seeder (`1.5388 × perp` regular-decagon center predictor for steep tilts up to `70°` and multi-marker `CARACAL_FLAG_MULTIPLE` scenes) acquire all visible rings in `< 0.5 ms`.

---

## 6.3 Two-Tier `d_sym >= 2` `3 × 3` `GF(8)` De Bruijn Micro-Torus (`180 mm` Drift to `3 cm`)

Whenever off-center wind drift pushes the concentric bullseye out of the close-range frustum, `CARACAL_SC2` locks onto a two-tier sparse dot micro-lattice printed across the white background outside strict circular guard halos around the concentric spots:

| Micro-Torus Tier | Dimensions $`N \times N`$ | Normalized Pitch $`u_P`$ | Pitch on `4.0 m` Pad | Anchor Radius $`R_{\mathrm{anc}}`$ | Satellite Radius $`R_{\mathrm{sat}}`$ | Dual-Radius `ID` Slots |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Tier M** (Mid-Close) | `64 × 64` (`4,096` cells) | `0.00500` | `20.00 mm` | `0.111 P` (`2.22 mm`) | `0.076 P` (`1.52 mm`) | $`\{0.31\,P,\; 0.43\,P\}`$ |
| **Tier F** (Touchdown) | `256 × 256` (`65,536` cells) | `0.00065` | `2.60 mm` | `0.111 P` (`0.289 mm`) | `0.076 P` (`0.198 mm`) | $`\{0.31\,P,\; 0.43\,P\}`$ |

Each active cell $`(i_x, i_y)`$ prints **only two small dark discs** (total area $`\pi (0.111^2 + 0.076^2) P^2 = 0.0569\, P^2`$, leaving **`> 94.3%` pure white background**):
1. **Lattice Anchor Disc (`R_anc = 0.111 P`):** Placed at exact cell center $`(c_x, c_y) = \bigl((i_x - \tfrac{N-1}{2}) u_P,\; (i_y - \tfrac{N-1}{2}) u_P\bigr)`$ for subpixel metric PnP localization.
2. **Dual-Function `GF(8)` + `pad_id` Satellite Disc (`R_sat = 0.076 P`, mass ratio $`(0.076/0.111)^2 = 0.469`$):** Offset from its anchor along one of `8` quantized `45°` phase directions $`\theta_s = s \cdot (\pi / 4)`$ encoding symbol $`s = T(i_x, i_y) \in \mathrm{GF}(8) = \{0, \dots, 7\}`$:

```math
(s_x, s_y) = (c_x, c_y) + r_{\mathrm{sat}}(i_x, i_y)\, u_P\, (\cos\theta_s,\; \sin\theta_s), \qquad r_{\mathrm{sat}}(i_x, i_y) = \begin{cases} 0.31, & \tilde{w}_{b(i_x, i_y)} = 0, \\ 0.43, & \tilde{w}_{b(i_x, i_y)} = 1, \end{cases}
```

where $`\tilde{w} = (\mathrm{id} \oplus \texttt{0x053}) \mathbin{\&} \texttt{0xFFF}`$ whitens the low `8` micro-torus ID bits (so `id = 0` selects concentric slots $`\{0, 2, \dots, 22\}`$ and whitened micro-torus word `0x053`, while `id = 256` yields `0x153`):

```text
id =    0 (0x000) -> concentric raw = 0x000, micro-torus whitened = 0x053
id =  195 (0x0C3) -> concentric raw = 0x0C3, micro-torus whitened = 0x090
id =  256 (0x100) -> concentric raw = 0x100, micro-torus whitened = 0x153
id = 3663 (0xE4F) -> concentric raw = 0xE4F, micro-torus whitened = 0xE1C
```

### Rotation-Unique `d_sym >= 2` Joint Torus Codebook & `1`-Erasure Healing
Under a clockwise `90°` camera roll ($`r_k \in \{0, 1, 2, 3\}`$), both the `3 × 3` cell neighborhood and every satellite's `45°` direction rotate simultaneously, mapping symbol $`s \mapsto (s - 2 r_k) \bmod 8`$:

```math
\bigl(\mathcal{R}_{r_k} W\bigr)(d_x, d_y) = \bigl(W(\mathrm{rot}_{r_k}^{-1}(d_x, d_y)) - 2 r_k\bigr) \bmod 8.
```

While an algebraic linear De Bruijn torus over $`\mathrm{GF}(8)`$ (Theorem `15`, `debruijn_gf8_3x3_dihedral_unique_torus_injectivity`, proving closed-form `O(1)` left-inversion across `512 × 512 × 4 = 1,048,576` oriented windows) achieves exact uniqueness ($`d_{\mathrm{sym}} \ge 1`$), two distinct windows at Hamming distance $`d_{\mathrm{sym}} = 1`$ collide whenever a single satellite suffers a `±45°` phase error under defocus or mud occlusion.

By Theorem `17` (`sc2_multi_window_consensus_and_sphere_packing_bound`), the ambient space $`[\mathrm{GF}(8)]^9`$ contains $`8^9 = 134{,}217{,}728`$ words. Packing `273,440` oriented `3 × 3` windows (`4 × (62^2 + 254^2)` non-border windows across Tier M and Tier F combined) with disjoint radius-1 Hamming balls of volume $`1 + 9 \times 7 = 64`$ consumes only $`273{,}440 \times 64 = 17{,}500{,}160 \le 8^9`$ (`13.04%` of $`[\mathrm{GF}(8)]^9`$), whereas radius-2 balls ($`V_2 = 1{,}828`$) exceed $`8^9`$ (`479,199,232 > 134,217,728`, proving $`d_{\mathrm{sym}} \ge 5`$ impossible at $`N = 256`$). `CARACAL_SC2`'s precomputed `3`-bit packed tables (`kSc2TierMPacked[1536]` + `kSc2TierFPacked[24576]`, `~26 KiB` `.rodata`, `0 B` hash tables via arena-resident `2048`-slot inverted window hashing) are exhaustively verified across **all `273,440` jointly oriented `3 × 3` windows** to satisfy:

```math
d_{\mathrm{H}}\!\bigl(\mathcal{R}_{r_1} W_{t_1}(x_1, y_1),\; \mathcal{R}_{r_2} W_{t_2}(x_2, y_2)\bigr) \ge 2 \qquad \forall\, (t_1, x_1, y_1, r_1) \ne (t_2, x_2, y_2, r_2).
```

Consequently:
1. **Zero `1`-Symbol & Zero Cross-Tier Collisions:** No single `±45°` satellite phase error can ever map a Tier M or Tier F window to any wrong `(tier, ix, iy, rot90)`.
2. **Exact `1`-Erasure (`8`-of-`9`) Window Recovery:** Any `3 × 3` window with `1` missing/occluded satellite (`8` observed symbols) has **at most one** completion in the entire `273,440`-window joint dictionary, recovering occluded close-range seeds deterministically before global lattice verification.

### Optimal Covering-Radius Hexagonal-Delaunay `12`-Bit `pad_id` Assignment & Cross-Tier Fusion
To ensure every tiny `3 cm` camera crop observes all `12 / 12` bits of `pad_id` under arbitrary `360°` yaw and guard-halo clipping, `CARACAL_SC2` assigns cell $`(i_x, i_y)`$ to bit bucket

```math
b(i_x, i_y) = (2 i_x + 3 i_y) \bmod 12 \in \{0, 1, \dots, 11\}.
```

Among all index-`12` sublattices of $`\mathbb{Z}^2`$, the kernel $`\Lambda_{12} = \{(d_x, d_y) \in \mathbb{Z}^2 : 2 d_x + 3 d_y \equiv 0 \pmod{12}\}`$ is generated by the isotropic basis $`(3, 2)`$ and $`(3, -2)`$ of norm $`\sqrt{13} \approx 3.606`$ and inter-vector angle $`\arccos(5/13) = 67.38^\circ`$, achieving the **global minimum discrete disk covering radius $`R_{\mathrm{cov}} = \sqrt{73}/4 \approx 2.136\text{ cells}`$**: every disk of diameter `4.27` cells (`11.1 mm` on Tier F) anywhere on the pad contains all `12` ID buckets. Once pose $`(R, \mathbf{t}) \in \mathrm{SE}(3)`$ is solved, `decode_torus_id_matched` evaluates a local background-subtracted Gaussian matched filter at both candidate slots $`\{0.31\,P, 0.43\,P\}`$ across all visible cells — fusing Tier M and Tier F votes whenever Tier F's projected pitch exceeds `7.0 px` (`z <= 0.22 m`).

---

## 6.4 Cheirality-Immune Centroid PnP, `H0` Consensus & `15%`-Dirt Tracked Handoff

### Visible-Centroid Recentered `SE(3)` Gauss–Newton PnP
At $`z_{\mathrm{agl}} = 0.030\text{ m}`$, `180 mm` lateral drift, and `20°` tilt on a `4.0 m` pad, extrapolating the pad's four outer `±2.0 m` corners places two corners behind the camera plane ($`Z_{\mathrm{cam}} \lt 0`$), causing standard 4-corner homography/IPPE solvers to fail cheirality. `CARACAL_SC2` recenters both planar DLT initialization and `6`-DOF Lie-algebra $`\mathfrak{se}(3)`$ Gauss–Newton refinement around the **visible inlier centroid** $`(\bar{X}, \bar{Y}, 0)`$:

```math
\mathbf{q}_i(\boldsymbol{\delta\omega}, \boldsymbol{\delta t}) = \exp([\boldsymbol{\delta\omega}]_\times)\, R \begin{pmatrix} X_i - \bar{X} \\ Y_i - \bar{Y} \\ 0 \end{pmatrix} + \mathbf{t}_{\mathrm{vis}} + \boldsymbol{\delta t}, \qquad \mathbf{t}_0 = \mathbf{t}_{\mathrm{vis}} - R \begin{pmatrix} \bar{X} \\ \bar{Y} \\ 0 \end{pmatrix},
```

and hands the measured subpixel anchor/ring correspondences directly to `caracal_localize_rig` (which likewise recenters around the visible correspondence centroid) to populate full `6 × 6` `pose_cov` and `pose_ambiguity` with positive depth on every observed feature.

### Mandatory `H0` Multi-Window / Global `GF(8)` Consensus Gate (`0 / 650` False Accepts)
On dense gravel, asphalt speckles, or adversarial dot textures, RANSAC over `O(N^2)` anchor pairs can assemble an accidental `3 × 3` grid patch (`9` symbols = `27` bits, raw dictionary collision mass $`273{,}440 / 8^9 \approx 1 / 491`$ per trial). By Theorem `17`, requiring multi-window or exterior-cell `GF(8)` agreement crushes uniform random-lattice match probability from $`2^{-9}`$ (`9` cells) to $`2^{-18}`$ (`12` overlapping cells, two adjacent `3 × 3` windows) and $`2^{-36}`$ (`18` disjoint cells). Every blind De Bruijn detection must pass all four gates simultaneously:
1. **Unconditional NN Satellite Separation & `√2` Sublattice Veto:** Nearest-neighbor mass ratio $`m_{\mathrm{sat}} / m_{\mathrm{anc}} \in [0.14, 0.86]`$, circularity/elongation filtering on `Q8` box-filtered RLE-CCL blobs, and `(±0.5, ±0.5)` diagonal-sublattice veto rejecting `45°`-rotated $`\sqrt{2}\,P`$ aliases.
2. **Global `GF(8)` Consensus:** Either **`>= 2` agreeing `3 × 3` windows** (`>= 11` verified `GF(8)` cells = `>= 33` bits) **or** a `1`-erasure seed verified across **`>= 14` global `GF(8)` cells (`>= 42` bits)** with **`>= 75%` paired-cell `GF(8)` agreement** across the entire visible lattice.
3. **Dual-Radius Separation & Inlier Count:** Mean radial separation $`\lvert r_{\mathrm{obs}} - 0.37\,P \rvert \ge 0.018\,P`$ across `>= 8` subpixel PnP inliers.
4. **Metric Reprojection Gate:** Subpixel `SE(3)` reprojection `RMSE <= 1.20 px`.

### Clean vs `15%`-Dirt Cold-Start & `15 cm → 3 cm` Tracked Handoff (`tests/test_caracal_sc2.cpp`)
Heavy mud/dirt (`15%` random dark blotches) at `z = 3 cm` (`20°` tilt, `180 mm` drift) occludes multiple satellites per `3 × 3` window in the tiny `32 × 24 mm` FOV, reducing pure single-frame cold-start probability directly at `3 cm`. Because a landing drone acquires the pad well before `3 cm`, `CARACAL_SC2` supports **prior-pose tracked multi-anchor handoff** (`cfg.pose_options.has_prior_pose = 1`): cold-starting blindly at `z >= 15 cm` (where hundreds of Tier F cells span the FOV) and propagating `(R, t)` down through `10 cm → 7 cm → 5 cm → 3 cm` via `track_debruijn_from_pose` (requiring `>= 4` subpixel anchors, `>= 3` `GF(8)`-verified satellites, and `RMSE <= 1.20 px` on every tracked frame):

| Verification Regime (`640 × 480`, `f = 600 px`, `4.0 m` Pad) | Conditions | Blind / Tracked Lock Rate | Touchdown `3 cm` Z RMS |
| :--- | :--- | ---: | ---: |
| **Regime A — Centered Full-Envelope Blind Descent** | `50.0 m → 0.030 m` (`12` altitudes × `8` poses, IDs `0..3663`) | **`96 / 96` (`100.0%` blind)** | **`1.03 μm`** (`33.89 mm` @ `50 m`) |
| **Regime B — `180 mm` Wind-Drift Clean Blind Descent** | `0.50 m → 0.030 m` (`14°` tilt, full `360°` yaw, `f/2` defocus) | **`96 / 96` (`100.0%` blind; `16/16` @ `3 cm`)** | **`2.66 μm`** |
| **Regime C — `15%` Dirt + `20°` Tilt + `180 mm` Drift** | Cold-start @ `15 cm` → tracked `10 → 7 → 5 → 3 cm`, full `360°` yaw | **`32 / 32` (`100.0%` @ `15 cm`) → `31 / 32` (`96.9%` @ `3 cm`)** | `< 1.0 mm` |
| **Regime D — `H0` Clutter & Adversarial `GF(8)` Lattices** | `150` tarmac + `150` checker + `150` gravel + `200` random `GF(8)` lattices | **`0 / 650` (`0.000%` false accepts)** | — |
