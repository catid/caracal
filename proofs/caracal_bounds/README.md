# `caracal_bounds` — Zero-Mathlib Lean 4 Formal Verification Suite for `CARACAL_1.0`

`caracal_bounds` is a self-contained, **Zero-Mathlib (`Init`-only)** Lean 4 (`leanprover/lean4:v4.35.0-rc2`) formal proof package verifying all **17** foundational algebraic, combinatorial, fixed-point SIMD, statistical false-alarm, multi-scale branch-and-bound, planar-homography camera-calibration (`01..13`), and scale-continuous `CARACAL_SC2` (`14..17`) theorems for unified **`CARACAL_1.0`** (`libcaracal` `1.0.0`, ABI `1`).

Every theorem is checked with **`0` external dependencies** (`packages = []` in [lake-manifest.json](lake-manifest.json)), **`0` `sorry`**, **`0` custom axioms** (only Lean's standard kernel foundations `{propext, Quot.sound, Classical.choice}`), and **`0` compiler-trust reductions** (`0` `native_decide` / `Lean.ofReduceBool` / `Lean.trustCompiler`), and is independently verified by `leanchecker`, `con-ron`, and `nanoda_bin`.

---

## 1. Package Architecture & Separation of Duties

| File | Role |
| :--- | :--- |
| [lean-toolchain](lean-toolchain), [lakefile.toml](lakefile.toml) | Pinned `leanprover/lean4:v4.35.0-rc2` toolchain & Zero-Mathlib Lake build targets |
| [CaracalBounds/Defs.lean](CaracalBounds/Defs.lean) | Pure `Init`-only mathematical definitions for all 7 pillars (`A`–`G`: `D4`, occlusion, `int16` Walsh, `VTC`, multi-scale `M1`/`M3`, Zhang `IAC` calibration, and `CARACAL_SC2`) |
| [CaracalBounds/Fixtures.lean](CaracalBounds/Fixtures.lean) | Pinned `CARACAL_1.0` 16-row generator `kD4Rows`, Walsh scales (`90`, `30`), and compact `16 x 16` RREF / kernel certificates |
| [CaracalBounds/D4Orbit.lean](CaracalBounds/D4Orbit.lean) | **Pillar A (Theorems `01..02`):** $`D_4 \times \{\pm 1\}`$ 16-state group action, Hamming isometry, parent-code closure & deterministic top-2 tie-breaking |
| [CaracalBounds/Occlusion.lean](CaracalBounds/Occlusion.lean) | **Pillar B (Theorems `03..04`):** Translate-intersection occlusion distance ($`51{,}712 - 10{,}496 = 41{,}216`$ distinct-ID collisions) & $`4 \times 4`$ ($`d_{\min} = 0`$) vs $`3 \times 8`$ / $`8 \times 3`$ ($`d_{\min} = 2`$) strips |
| [CaracalBounds/WalshInt16.lean](CaracalBounds/WalshInt16.lean) | **Pillar C (Theorems `05..07`):** `scoreAsymD4` two-byte `lo/hi` split ($`[-512, +512]`$), 12-subpixel common-mode $`S`$ cancellation ($`\lVert H_4 F_n \rVert_1 \le 4`$), and $`2^m`$-point FWHT `int16` safety |
| [CaracalBounds/VtcH0.lean](CaracalBounds/VtcH0.lean) | **Pillar D (Theorems `08..09`):** `+1/+1` bit `ALLOW_MIRRORED` / `ALLOW_INVERTED` prior-debit invariance & VTC $`H_0`$ union-bound false-accept guarantee ($`P_{H_0}(\text{FA}) \le 2^{-\tau}`$) |
| [CaracalBounds/MultiScale.lean](CaracalBounds/MultiScale.lean) | **Pillar E (Theorems `10..12`):** Multi-scale `M1`/`M3` 2D prefix row-wrap prevention, $`q`$-ary ($`q \in \{4, 8\}`$) Walsh pip inversion & zero-slack `rem_ub` suffix pruning |
| [CaracalBounds/Calibration.lean](CaracalBounds/Calibration.lean) | **Pillar F (Theorem `13`):** Zhang (2000) planar-homography Image-of-the-Absolute-Conic (`IAC`) orthogonality, equal-norm constraints & positive-definiteness |
| [CaracalBounds/ScaleContinuousSc2.lean](CaracalBounds/ScaleContinuousSc2.lean) | **Pillar G (Theorems `14..17`, `CARACAL_SC2`):** Antipodal vs sparse-albedo far-field contrast inequalities (`> 2x` / `+3.28 dB` energy gain over `0.80`-fill `M1`), closed-form `512 × 512 × 4` `3 × 3` `GF(8)` rotation-unique De Bruijn micro-torus left-inverse & injectivity, `16`-ring `(3/5)^j` golden-angle dual-ring `[18 px, 225 px]` annulus selector across integer $`z_{\mathrm{mm}} \in [6, 53{,}333]`$ ($`f \cdot R_0 = 1.6 \times 10^6\text{ px}\cdot\text{mm}`$), and `N = 256` (`262,144`-key) `[GF(8)]^9` sphere-packing + `min_win_votes >= 2` `H0` consensus bound |
| [Challenge.lean](Challenge.lean) | Definition-only specification ledger (`stmt_01 .. stmt_17`), importing `CaracalBounds.Defs` and `CaracalBounds.Fixtures` **only** |
| [Solution.lean](Solution.lean) | Direct `isDefEq` theorem bindings (`sol_01 .. sol_17`) exported for external multi-kernel verification via [comparator.json](comparator.json) |
| [AxiomAudit.lean](AxiomAudit.lean) | Fail-closed compile-time metaprogramming audit enforcing 6 kernel invariants + **17/17** unconditional ground non-vacuity witnesses (`witness_01 .. witness_17`) |
| [formalization.yaml](formalization.yaml) | Machine-readable `formalization.yaml` (`v0.4`) declaration manifest synchronized with [comparator.json](comparator.json) |

---

## 2. Complete Theorem Ledger (`01..17`)

| ID | Theorem (`CaracalBounds.*`) | Module | Core Verified Guarantee |
| :-: | :--- | :--- | :--- |
| `01` | `d4_grid_action_group` | `D4Orbit` | $`\mathrm{rot}^4 = \mathrm{id}`$, $`\mathrm{mir}^2 = \mathrm{id}`$, $`\mathrm{mir} \circ \mathrm{rot} \circ \mathrm{mir} = \mathrm{rot}^3`$, two-sided `d4Inverse` on $`\mathrm{Fin}\,n \times \mathrm{Fin}\,n`$, 16-state Hamming isometry, and $`D_4 \times \{\pm 1\}`$ closure of $`E = \mathrm{span}(\texttt{kD4Rows})`$ |
| `02` | `d4_tiebreak_deterministic` | `D4Orbit` | Strict total order on distinct $`(\mathrm{cid}, \mathrm{cst})`$, permutation-invariant `(winner, nextScore)` of `d4Top2Run`, and widened `int16 -> Int` negation safety ($`-32768 \mapsto +32768`$, $`\mathrm{val} = 0 \Rightarrow \mathrm{cinv} = 0`$) |
| `03` | `translate_intersection_occlusion` | `Occlusion` | Symbolic finite translate-intersection $`\lvert S \cap (x \oplus S) \rvert \ge 2\lvert S \rvert - \lvert E \rvert`$ and distinct-orbit upgrade $`\ge 2\lvert S \rvert - \lvert E \rvert - K_{\mathrm{self}} = 51{,}712 - 10{,}496 = 41{,}216`$ |
| `04` | `d4_crop_4x4_zero_vs_3x8_two` | `Occlusion` | Injectivity of `evalParentCode kD4Rows` ($`\lvert E \rvert = 65{,}536`$), self-orbit cap $`\le 10{,}496`$, $`d_{\min} = 0`$ on all $`25/25`$ $`4 \times 4`$ crops via $`E \setminus \{0, \sim 0\}`$, and sharp $`d_{\min} = 2`$ on all $`6/6`$ $`3 \times 8`$ and $`6/6`$ $`8 \times 3`$ strips |
| `05` | `asym_d4_lohi_exact_no_overflow` | `WalshInt16` | Sharp 4-sample group range $`s_g \in [-512, +512]`$ (attained at $`y = -128`$), $`\mathrm{lo}_g \in [0, 255]`$, $`\mathrm{hi}_g \in [-2, +2]`$, $`\sum \mathrm{hi}_g \in [-32, +32] \subseteq [-128, 127]`$, $`\sum \mathrm{lo}_g \le 4080`$, and exact $`256 \sum \mathrm{hi}_g + \sum \mathrm{lo}_g = \sum s_g \in [-8192, +8192]`$ |
| `06` | `joint_pip_walsh_cell_l1_bound` | `WalshInt16` | Sharp $`\lVert H_4 \rVert_{\infty \to 1} = 8`$, 12-subpixel common-mode $`S`$ cancellation ($`\lVert H_4 F_n \rVert_1 \le 4`$ without clamping), universal $`1/2`$-ULP rounded $`\lvert h_0 \rvert + \lvert h_1 \rvert + \lvert h_2 \rvert + \lvert h_3 \rvert \le 4\,\mathrm{scale} + 2`$, and Kronecker bound |
| `07` | `joint_pip_fwht_int16_safe` | `WalshInt16` | `CARACAL_GRID` ($`\mathrm{scale} = 90 \Rightarrow 362`$, $`64 \times 362 = 23{,}168 \le 32{,}767`$) & `CARACAL_ARRAY16` ($`\mathrm{scale} = 30 \Rightarrow 122`$, $`256 \times 122 = 31{,}232 \le 32{,}767`$) budgets, L1 subadditivity, and $`2^m`$-point FWHT stage-by-stage `int16` safety |
| `08` | `vtc_mir_inv_prior_debit_exact` | `VtcH0` | Exact hypothesis scaling ($`14{,}656 \to 29{,}312 \to 58{,}624`$) and universal `+1/+1` bit prior-debit identity $`H_{\mathrm{act}} \cdot 2^{b_0} = H_0 \cdot 2^{b_0 + b_{\mathrm{mir}} + b_{\mathrm{inv}}}`$ |
| `09` | `vtc_h0_union_bound_pfa` | `VtcH0` | Multi-hypothesis, multi-$`\beta`$-look VTC $`H_0`$ union + Markov bound $`2^\tau M_{H_0}(\text{accept}) \le P_{0,\mathrm{tot}}`$ and $`n`$-cell fair-sign martingale identity $`\sum_{m \lt 2^n} \mathrm{LR}(m) = 2^n`$ ($`\mathbb{E}_0[\mathrm{LR}] = 1`$) |
| `10` | `ms_prefix_2d_no_row_wrap` | `MultiScale` | Strict 2D bounds check $`0 \le x + \mathrm{dx} \lt n \land 0 \le y + \mathrm{dy} \lt n`$ recovers unique coordinates, satisfies $`\mathrm{Matches}_{2\mathrm{D}} \le \mathrm{Matches}_{1\mathrm{D}}`$, and rejects the `M1` $`n = 22`$ row-wrap false match ($`2 \lt 3 \le 5`$) |
| `11` | `ms_walsh_pip_identity_and_pmax` | `MultiScale` | Exact $`q`$-ary ($`q = 4`$ `M1`, $`q = 8`$ `M3`) boolean-cube Walsh pip inversion $`\sum_{j \lt q} (-1)^{\mathrm{popcount}((\mathrm{pip} \oplus \mathrm{bias}) \mathbin{\&} j)} v_j = q \cdot p[\mathrm{pip}]`$ and $`T(a,\mathrm{id}) \le q \cdot \mathrm{ub\_raw}`$ |
| `12` | `ms_rem_ub_suffix_pruning_exact` | `MultiScale` | Monotone checkpoint envelope $`\mathrm{ub\_raw}(\mathrm{full}) \le \mathrm{ub\_raw}(k) + \mathrm{rem\_ub}[k+1]`$, zero-slack equivalence $`q \cdot u \le \theta \leftrightarrow u \le \lfloor \theta / q \rfloor`$, and lossless branch-and-bound pruning |
| `13` | `zhang_iac_homography_orthogonality` | `Calibration` | Exact adjugate inversion $`\mathrm{adj}(K)(Kr) = (f_x f_y d)\,r`$, Zhang's IAC homography constraints ($`h_1^\top B h_2 = 0`$, $`h_1^\top B h_1 = h_2^\top B h_2`$), symmetry, and strict positive-definiteness of $`B`$ |
| `14` | `sparse_albedo_farfield_contrast_gain` | `ScaleContinuousSc2` | Monotonicity of antipodal fill contrast $`(2 n - d) / d`$ and exact `> 2x` (`+3.28 dB`) squared-contrast energy gain of `15/16` (`4900 > 2 × 2304`) and `946/1000` antipodal fill over `4/5`-fill `Caracal M1` (`0.60`), plus `94.6%`-white sparse-canvas reflectance `0.946^2 > 0.89` (`+3.95 dB` dark-spot-against-background contrast ratio `0.946 / 0.60`) |
| `15` | `debruijn_gf8_3x3_dihedral_unique_torus_injectivity` | `ScaleContinuousSc2` | `C_4` rotation inversion on `3 × 3` `GF(8)` windows, `36/36` `Z_3 × Z_3` L-triomino (`0x00b`) orientation-phase decoding, `512/512` Order-9 De Bruijn word inversion, closed-form `O(1)` left-inverse recovery across all `512 × 512 × 4 = 1,048,576` algebraic windows ($`d_{\mathrm{sym}} \ge 1`$), and universal zero-collision injectivity |
| `16` | `golden_angle_concentric_16ring_scale_coverage` | `ScaleContinuousSc2` | Explicit dual-ring (`>= 52` spots) `[18 px, 225 px]` focal-plane annulus selector for reference optical product $`f \cdot R_0 = 1{,}600{,}000\text{ px}\cdot\text{mm}`$ across every integer millimeter $`z_{\mathrm{mm}} \in [6, 53{,}333]`$ (containing `[30, 50000]`), plus $`\ge 6{,}492\text{ mdeg}`$ adjacent and $`\ge 588\text{ mdeg}`$ all-pairs golden-angle separation modulo `36,000 mdeg` |
| `17` | `sc2_multi_window_consensus_and_sphere_packing_bound` | `ScaleContinuousSc2` | On $`[\mathrm{GF}(8)]^9`$ ($`8^9 = 134{,}217{,}728`$), the single-tier `N = 256` (`262,144`-window) formal model packs radius-1 balls at `12.5%` ($`16{,}777{,}216 \le 8^9`$, permitting $`d_{\mathrm{sym}} \ge 2`$) while radius-2 balls overflow ($`262{,}144 \times 1{,}828 = 479{,}199{,}232 \gt 8^9`$; `499,848,320 > 8^9` for the `273,440`-window production two-tier dictionary), and `min_win_votes >= 2` cuts `N = 256` uniform $`H_0`$ match mass from $`1 / 512`$ (`9` cells) to $`1 / 262{,}144`$ (`12` cells) and $`1 / 2^{36}`$ (`18` cells), alongside the general `sc2OrientedKeyCount nSide` Markov/union bound |

---

## 3. Key Mathematical Highlights

### 3.1 Distinct-ID Translate-Intersection Occlusion Theorem (`03..04`)

Let $`E = \mathrm{Im}(\texttt{evalParentCode kD4Rows}) \le \mathbb{F}_2^{64}`$ be Caracal's $`[64, 16]`$ $`D_4 \times \{\pm 1\}`$-invariant parent code ($`\lvert E \rvert = 2^{16} = 65{,}536`$), and let $`S \subseteq E`$ be any $`3{,}664`$-orbit codebook of cardinality $`\lvert S \rvert = 3{,}664 \times 16 = 58{,}624`$. For every non-trivial difference $`x \in E \setminus \{0, \sim 0\}`$, inclusion-exclusion gives

```math
\lvert S \cap (x \oplus S) \rvert \ge 2\lvert S \rvert - \lvert E \rvert = 2(58{,}624) - 65{,}536 = 51{,}712.
```

Using `16 x 16` $`\mathbb{F}_2`$ kernel-decomposition certificates (`kD4SelfLeftInv`, `kD4SelfFreeLift`, `kD4SelfFreeMask`), Theorem `04` proves that $`\mathrm{rank}_E(I + L_g) = 10`$ ($`\lvert \ker \rvert = 64`$) for $`90^\circ / 270^\circ`$ rotations $`g \in \{1, 3\}`$ and $`\mathrm{rank}_E(I + L_g) = 6`$ ($`\lvert \ker \rvert = 1{,}024`$) for $`g \in \{2, 4, 5, 6, 7\}`$. Across all 16 states of $`D_4 \times \{\pm 1\}`$, at most $`2(64 + 1024 + 64 + 4 \times 1024) = 10{,}496 \lt 51{,}712`$ codewords of $`E`$ can map into their own orbit, forcing at least $`51{,}712 - 10{,}496 = 41{,}216`$ strictly distinct-ID collisions for **every** $`x \in E \setminus \{0, \sim 0\}`$. Because all $`25 / 25`$ contiguous $`4 \times 4`$ crops possess a kernel vector in $`E \setminus \{0, \sim 0\}`$, **every** $`3{,}664`$-orbit codebook in $`E`$ has $`d_{\min} = 0`$ on every $`4 \times 4`$ crop, whereas all $`6 / 6`$ horizontal $`3 \times 8`$ and $`6 / 6`$ vertical $`8 \times 3`$ `CARACAL_GRID` strips achieve exact $`d_{\min} = 2`$.

### 3.2 12-Subpixel Common-Mode Cancellation & `int16_t` FWHT Safety (`06..07`)

Treating the four normalized cell templates $`F_n[0..3] \in [-1, +1]`$ independently would yield $`\lVert H_4 F_n \rVert_1 \le 8`$ ($`64 \times 8 \times 90 = 46{,}080 \gt 32{,}767`$, overflowing `int16_t`). In `readCell`, $`S = R + \sum_{p=0}^3 e_p`$ sums 12 normalized subpixels ($`\lvert R \rvert \le 8D`$, $`\lvert e_p \rvert \le D`$) and $`12 D \cdot F_n[p] = S - 2 e_p`$. Under $`H_4`$, $`S`$ cancels identically in rows $`1, 2, 3`$:

```math
H_4 \begin{pmatrix} S - 2e_0 \\ S - 2e_1 \\ S - 2e_2 \\ S - 2e_3 \end{pmatrix}
= \begin{pmatrix} 4R + 2(e_0 + e_1 + e_2 + e_3) \\ 2(-e_0 + e_1 - e_2 + e_3) \\ 2(-e_0 - e_1 + e_2 + e_3) \\ 2(-e_0 + e_1 + e_2 - e_3) \end{pmatrix},
```

whose $`\ell_1`$ norm is bounded by $`4\lvert R \rvert + 2\lVert H_4 e \rVert_1 \le 32D + 16D = 48D`$, proving $`\lVert H_4 F_n \rVert_1 \le 4`$ and per-cell rounded $`\sum_{k=0}^3 \lvert h_k \rvert \le 4\,\mathrm{scale} + 2`$. Thus `CARACAL_GRID` ($`64 \times 362 = 23{,}168 \le 32{,}767`$) and `CARACAL_ARRAY16` ($`256 \times 122 = 31{,}232 \le 32{,}767`$) never overflow `int16_t` at any stage of the 4096-point in-place FWHT.

---

## 4. Reproducing All Verification Gates

```bash
# 1. Strict warning-as-error build + 6-invariant compile-time AxiomAudit (17/17 witnesses)
lake build CaracalBounds Challenge Solution AxiomAudit -KleanArgs=-DwarningAsError=true

# 2. Standalone Lean kernel & leanchecker environment replay
lake env lean AxiomAudit.lean && lake env lean Solution.lean
lake env leanchecker CaracalBounds && lake env leanchecker Solution \
  && lake env leanchecker AxiomAudit

# 3. Independent external proof-kernel verification (con-ron & nanoda_bin)
lake env leanexport Solution -- \
  Solution.sol_01_d4_grid_action_group \
  Solution.sol_02_d4_tiebreak_deterministic \
  Solution.sol_03_translate_intersection_occlusion \
  Solution.sol_04_d4_crop_4x4_zero_vs_3x8_two \
  Solution.sol_05_asym_d4_lohi_exact_no_overflow \
  Solution.sol_06_joint_pip_walsh_cell_l1_bound \
  Solution.sol_07_joint_pip_fwht_int16_safe \
  Solution.sol_08_vtc_mir_inv_prior_debit_exact \
  Solution.sol_09_vtc_h0_union_bound_pfa \
  Solution.sol_10_ms_prefix_2d_no_row_wrap \
  Solution.sol_11_ms_walsh_pip_identity_and_pmax \
  Solution.sol_12_ms_rem_ub_suffix_pruning_exact \
  Solution.sol_13_zhang_iac_homography_orthogonality \
  Solution.sol_14_sparse_albedo_farfield_contrast_gain \
  Solution.sol_15_debruijn_gf8_3x3_dihedral_unique_torus_injectivity \
  Solution.sol_16_golden_angle_concentric_16ring_scale_coverage \
  Solution.sol_17_sc2_multi_window_consensus_and_sphere_packing_bound > /tmp/caracal_cone.export
lake env con-ron --verified /tmp/caracal_cone.export
```
