# Chapter 2: Occlusion Bounds, `CSHC-16` Interior `X`-Saddle Windows & Verify-Then-Commit Gates

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 1](01-d4-codebook-and-fwht.md) · [Next: Ch. 4](04-distortion-pose-and-rig.md)

---

## 2.1 The Translate-Intersection Exact Occlusion Distance Theorem

Suppose an obstacle or close-range camera frustum crops off all four outer marker borders, leaving only a subset $`W \subset \{0, \dots, 63\}`$ of visible coarse payload cells ($`\lvert W \rvert = m`$). Can the coarse `[64, 16]` codebook $`\mathcal{S} \subset \mathcal{C}_{16}`$ ($`\lvert \mathcal{S} \rvert = 58{,}624`$ active $`D_4 \times \{\pm 1\}`$ states) identify the marker from $`W`$ alone?

**Theorem 2.1 (Translate-Intersection Pigeonhole Obstruction).** Let $`\pi_W : \mathbb{F}_2^{64} \to \mathbb{F}_2^m`$ denote coordinate projection onto $`W`$. For any active subset $`\mathcal{S} \subseteq \mathcal{C}_{16}`$ satisfying $`2\,\lvert \mathcal{S} \rvert \gt \lvert \mathcal{C}_{16} \rvert`$, if there exists a nonzero kernel codeword $`x \in \mathcal{C}_{16} \setminus \{0\}`$ vanishing on $`W`$ ($`\pi_W(x) = 0`$), then the translate $`x \oplus \mathcal{S}`$ lies inside $`\mathcal{C}_{16}`$ and satisfies

```math
\lvert \mathcal{S} \rvert + \lvert x \oplus \mathcal{S} \rvert = 2\,\lvert \mathcal{S} \rvert \gt \lvert \mathcal{C}_{16} \rvert \implies \mathcal{S} \cap (x \oplus \mathcal{S}) \ne \emptyset.
```

Consequently, whenever $`\ker(\pi_W \rvert_{\mathcal{C}_{16}}) \ne \{0\}`$, there exist two distinct active states $`c_1 \ne c_2 \in \mathcal{S}`$ ($`c_2 = c_1 \oplus x`$) that agree identically on $`W`$, forcing

```math
d_{\min}\bigl(\mathcal{S}\rvert_W\bigr) = 0.
```

Applying Theorem 2.1 to $`\lvert \mathcal{S} \rvert = 58{,}624`$, $`\lvert \mathcal{C}_{16} \rvert = 65{,}536`$ ($`2\lvert \mathcal{S} \rvert = 117{,}248 \gt 65{,}536`$):
- **Every `4×4` crop ($`m = 16`$):** Rank of $`\pi_W(\mathcal{C}_{16})`$ is at most `15` (`< 16`), so $`\ker(\pi_W \rvert_{\mathcal{C}_{16}}) \ne \{0\}`$ on **all `25 / 25` contiguous `4×4` placements**, forcing **$`d_{\min} = 0`$** on coarse body polarities alone (`>= 41,216` distinct-orbit collisions proved in Lean Theorem `04`).
- **`3×8` / `8×3` strips ($`m = 24`$) & `5×5` windows ($`m = 25`$):** $`\pi_W \rvert_{\mathcal{C}_{16}}`$ becomes injective ($`\ker = \{0\}`$), lifting coarse-only distance to $`d_{\min} = 2`$ (`6 / 6` strips) and $`d_{\min} \in \{2, 3\}`$ (`16 / 16` `5×5` windows), reaching $`d_{\min} \in [10, 12]`$ across all `25 / 25` `48`-cell complements of a `4×4` erasure (`tests/caracal_windows.cpp`).

Therefore, exact zero-corner `4×4` interior decoding **provably requires sub-cell fine parity information** beyond the `64` coarse cell bits.

---

## 2.2 `CSHC-16` Microgrid Anatomy (`CARACAL_GRID` & `CARACAL_ARRAY16`)

`CARACAL_GRID` (`8×8` cells inside an `11×11` framed print, `49` interior vertices) and `CARACAL_ARRAY16` (`16×16` frameless cells, `225` interior vertices) subdivide each cell $`i`$ into a $`4 \times 4`$ microgrid $`z[0..15]`$ (`src/caracal/code.cpp`, `src/caracal/mesh.cpp`):

| Subpixel Indices (`4×4` Cell) | Count | Role & Algebraic Encoding |
| :--- | :---: | :--- |
| **`0, 3, 12, 15`** (four corners) | `4` | Fixed checkerboard saddle phases (`z[0], z[15] = +1`; `z[3], z[12] = -1` alternating by cell parity), creating a permanent **`X`-crossing** at every interior cell junction independent of marker ID |
| **`5, 6, 9, 10`** (2×2 core) | `4` | Coarse body polarity $`b_i \in \{+1, -1\}`$ (integrating to $`b_i`$ under far-range optical blur on `CARACAL_GRID`) |
| **`1, 2, 7, 11, 14, 13, 8, 4`** (`kCellEdge[0..7]`) | `8` | Perimeter **pip slots**: `7` slots share body polarity $`b_i`$, and **exactly `1` slot** `slot(4*s_i + p_i)` flips to $`-b_i`$, encoding local window-sync bit $`s_i \in \{0, 1\}`$ (`syncMask = 0x7a8b91494275410c`) and `2`-bit fine parity $`p_i \in \{0, 1, 2, 3\}`$ |

Across any visible $`4 \times 4`$ cell window (`16` cells = `16` sync bits + `16` body bits + `32` fine parity bits = `64` effective bits):
- **`CARACAL_GRID`** (`50` signed window translation/rotation states × `3,664` IDs): minimum sync distance `4 / 16`, within-state ID distance `11 / 48`, and **joint cross-state Hamming distance $`d_{\min} = 10 / 64`$** (`0` collisions across all `1,225` state pairs).
- **`CARACAL_ARRAY16`** (`338` signed window states × `4,096` IDs, affine-coset translation-breaking `offsets[4][4]`): minimum sync distance `3 / 16`, within-state ID distance `13 / 48`, and **joint cross-state distance $`d_{\min} = 6 / 64`$** (`0` collisions across all `56,953` state pairs).

---

## 2.3 Normalized 4-Term Joint Pip Walsh Transform & `int16_t` Non-Overflow Bounds

For a visible cell $`i`$ with contrast-damped normalized subpixels $`z_q \in [-1, +1]`$ ($`z_q = (2 I_q - I_{\min} - I_{\max}) / \max(I_{\max} - I_{\min}, 36)`$), let $`S_i = \sum_{q \in \text{body} \cup \text{edge}} z_q \in [-12, +12]`$ be the `12`-subpixel sum (`4` body + `8` perimeter slots). Under candidate body sign $`b_i \in \{\pm 1\}`$, sync bit $`s \in \{0, 1\}`$, and `2`-bit pip index $`p = 2 p_1 + p_2 \in \{0, 1, 2, 3\}`$, `11` subpixels have expected sign $`+b_i`$ and slot $`\sigma(s, p) = \mathrm{slot}(4s + p)`$ has expected sign $`-b_i`$. Normalizing the matched-filter cell correlation to $`[-1, +1]`$ by dividing by `12` (`src/caracal/mesh.cpp`, Lean Theorems `06..07`) gives

```math
F_i(s, p) = \frac{S_i - 2\, z_{\sigma(s, p)}}{12} \in [-1,\; +1], \qquad \mathcal{M}_i(b_i, s, p_1, p_2) = b_i\, F_i(s, 2p_1 + p_2).
```

Decomposing $`F_i(s, 0..3)`$ in the unscaled `4`-point Walsh basis $`H_4`$ (with inverse factor $`\tfrac{1}{4}`$ absorbed into the synthesis identity $`F_i = \tfrac{1}{4} H_4 \widehat{F}_i`$):

```math
\begin{aligned}
\widehat{F}_i(s, 0) &= F_i(s,0) + F_i(s,1) + F_i(s,2) + F_i(s,3), \\
\widehat{F}_i(s, 1) &= F_i(s,0) - F_i(s,1) + F_i(s,2) - F_i(s,3), \\
\widehat{F}_i(s, 2) &= F_i(s,0) + F_i(s,1) - F_i(s,2) - F_i(s,3), \\
\widehat{F}_i(s, 3) &= F_i(s,0) - F_i(s,1) - F_i(s,2) + F_i(s,3),
\end{aligned}
```

yields the exact `4`-scaled multilinear expansion

```math
4\,\mathcal{M}_i(b_i, s, p_1, p_2) = \widehat{F}_i(s, 0)\, b_i + \widehat{F}_i(s, 1)\, b_i (-1)^{p_2} + \widehat{F}_i(s, 2)\, b_i (-1)^{p_1} + \widehat{F}_i(s, 3)\, b_i (-1)^{p_1 \oplus p_2}.
```

Write $`S_i = R_i + \sum_{p=0}^3 e_p`$ where $`e_p = z_{\sigma(s, p)} \in [-1, +1]`$ are the `4` candidate pip slots for sync $`s`$ and $`R_i \in [-8, +8]`$ sums the remaining `8` subpixels (`4` body + `4` opposite-sync slots). Because the common mode $`S_i`$ cancels identically in rows `1, 2, 3` of $`H_4`$,

```math
12\,\widehat{F}_i(s, 0..3) = \begin{pmatrix} 4 R_i + 2(e_0 + e_1 + e_2 + e_3) \\ 2(-e_0 + e_1 - e_2 + e_3) \\ 2(-e_0 - e_1 + e_2 + e_3) \\ 2(-e_0 + e_1 + e_2 - e_3) \end{pmatrix} \implies \sum_{t = 0}^{3} \lvert \widehat{F}_i(s, t) \rvert \le \frac{4\lvert R_i \rvert + 2\lVert H_4 e \rVert_1}{12} \le \frac{32 + 16}{12} = 4,
```

which is half the naive $`\lVert H_4 \rVert_{\infty \to 1} = 8`$ bound! Seeding the `4` quantized terms $`\mathrm{hat}[s][t] = \operatorname{round}\bigl(\mathrm{scale} \cdot \widehat{F}_i(s, t)\bigr)`$ into `T[0..4095]` evaluates the exact joint body + pip ML score across all `4,096` IDs in **one `4096`-point `int16_t` `FWHT`**.

**Theorem 2.2 (Sharp `int16_t` Non-Overflow Bounds, Lean Theorems `06..07`).** Over $`z \in [-1, +1]^{12}`$, $`\sum_{t=0}^3 \lvert \mathrm{hat}[s][t] \rvert \le 4\,\mathrm{scale} + 2`$, giving sharp bounds `362` at `scale = 90` and `122` at `scale = 30`:
- **On `CARACAL_GRID` ($`N \le 64`$ cells, `scale = 90`):** $`64 \times 362 = 23{,}168 \le 32{,}767 = \mathtt{INT16\_MAX}`$.
- **On `CARACAL_ARRAY16` ($`N \le 256`$ cells, `scale = 30`):** $`256 \times 122 = 31{,}232 \le 32{,}767 = \mathtt{INT16\_MAX}`$.

Hence no `int16_t` `FWHT` butterfly stage can overflow on any input image.

---

## 2.4 Five-Axis $`H_0`$ Clutter Gate & Verify-Then-Commit (`VTC`) Prior Debit

Because `58,624` legal $`D_4 \times \{\pm 1\}`$ codewords exceed $`2^{15} = 32{,}768`$, a pip-less high-contrast checkerboard, 1D barcode, or foreign QR/AprilTag grid can correlate on body polarity $`S_i`$ alone. `scoreWindow` (`src/caracal/mesh.cpp`) enforces five orthogonal $`H_0`$ invariants before accepting any interior lock:
1. **Active Saddle & Contrast Support:** Minimum valid non-flat cells ($`I_{\max} - I_{\min} \ge 16`$) and anti-saddle suppression.
2. **Orthogonal Perimeter Pip Dip:** $`P_{\mathrm{orth}} = \sum_i b_i \bigl(\mathrm{mean}_{q \ne s^*}(z_q) - z_{s^*}\bigr) \ge 4.60`$, verifying that the predicted single pip slot dips against its `7` sibling perimeter slots.
3. **Same-Quadrant Radial Step (`kBodyBehindIdx`):** Verifies $`b_i (z_{\mathrm{behind}} - z_{\mathrm{edge}}) \gt 0`$ inside the same cell quadrant, rejecting `2×2` super-cell harmonics of pip-less QR/checkerboard clutter.
4. **Sync-Flip Separation & 1D Stripe Veto:** Requires winning sync phase separation $`\ge 3.50`$ over complement sync and rejects 1D barcode edge steps.
5. **Calibrated `VTC` Posterior Evidence & Symmetry Prior Debit:** Normalized SNR margin $`x`$ maps to bit-evidence via

```math
E_{\mathrm{bit}}(x) = 1 - \log_2\bigl(1 + e^{-2x}\bigr).
```

Summing independent evidence minus the log-cardinality of the active hypothesis space yields `vtc_bits`. Enabling `CARACAL_FLAG_ALLOW_MIRRORED` or `CARACAL_FLAG_ALLOW_INVERTED` doubles active hypotheses ($`\times 2`$ each), so Caracal debits **$`-1.0\text{ bit}`$ per enabled flag** (`prior_debit = 1.0 * allow_mir + 1.0 * allow_inv`), preserving the union-bound false-accept ceiling (validated across an offline design corpus of `120,000` full-frame $`H_0`$ clutter images and `48,000` adversarial `4 px/cell` windows, separate from the executable `caracal_tests` and `motion_blur` negative suites in [BENCHMARKS.md](../BENCHMARKS.md)).

---

## 2.5 Motion-Blur Cell-Domain Gram Landweber, $`8 \times 8`$ LMMSE Unmixing & Pilot-PSF Pose

When `CARACAL_FLAG_MOTION_BLUR` is enabled (`src/caracal/blur.cpp`), the observed $`4 \times 4`$-subpixel lattice $`I_{\mathrm{sub}}`$ is modeled as a planar convolution with an unknown blur-plus-vibration kernel $`h`$ supported on $`\{-5, \dots, +5\}^2`$ (`11 × 11` subpixels, `61` centrosymmetric taps):

```math
I_{\mathrm{sub}} = h * \bigl(B_{\mathrm{coarse}} + \Delta_{\mathrm{pip}}\bigr) + \eta.
```

### Stage 1 — Cell-Domain Toeplitz Gram Landweber Background Estimate
Over the `4` equiprobable pip slots of either sync parity, expected subpixel reflectance given body sign $`b_i \in \{\pm 1\}`$ is $`1.0\,b_i`$ on the `2 × 2` cell core and $`\tfrac{7(+1)+1(-1)}{8} b_i = 0.75\,b_i`$ on the `8` rim slots (`0` corner expectation on `GRID`). Convolving this single-cell weight mask with $`h`$ gives a `14 × 14` cell template $`\Psi`$ and a shift-invariant **`7 × 7` cell-domain Toeplitz Gram stencil** $`G_{\mathrm{cell}}[\Delta y, \Delta x] = \langle \Psi,\; \mathrm{shift}_{4\Delta x, 4\Delta y}\Psi \rangle`$ ($`\lvert\Delta x\rvert, \lvert\Delta y\rvert \le 3`$). Subtracting the static corner/border response $`R_0 = I_{\mathrm{sub}} - h * B_{\mathrm{corner}}`$, correlating $`g_0[c] = \langle R_0, \Psi_c \rangle`$ once, and running **`9` synchronous cell-domain Jacobi Landweber iterations** ($`b \leftarrow \operatorname{clamp}(b + \gamma (g_0 - G_{\mathrm{cell}} * b), -1.15, 1.15)`$) estimates $`\hat{b} \in [-1.15, 1.15]^N`$ with ~`45×` fewer multiply-adds than subpixel-grid Landweber. Caracal then fits a non-negative normalized centrosymmetric PSF $`\hat{h}(-z) = \hat{h}(z)`$ on the phase-balanced subpixel mask

```math
\mathcal{P} = \bigl\{(s_x, s_y) : \bigl(\lfloor s_x / 4 \rfloor + \lfloor s_y / 4 \rfloor + s_x + s_y\bigr) \bmod 2 = 0\bigr\}
```

and runs **`4` post-PSF cell-domain Gram Landweber steps** to isolate the pip residual $`R_{\mathrm{pip}} = I_{\mathrm{sub}} - \hat{h} * \hat{B}_{\mathrm{coarse}}`$ (`CARACAL_FAR` decodes directly from $`\hat{b}`$).

### Stage 2 — OTF Sidelobe Phase Branch & `8 × 8` Linear-MMSE Pip Recovery
Because a linear smear of length $`L`$ has optical transfer function $`\widehat{h}(\xi) = \operatorname{sinc}(\xi L)`$, which flips sign inside sidelobes $`\xi L \in (1, 2) \cup (3, 4)`$, `CARACAL_GRID` also tests the `90°`-rotated saddle-parity branch with an explicit $`-1.0\text{ bit}`$ `VTC` debit when needed. On $`R_{\mathrm{pip}}`$, the `8` blurred perimeter slot impulses $`T_{i,0..7}`$ interact through

```math
(G_{\mathrm{pip}})_{s_1, s_2} = \sum_{z \in \{-5, \dots, 5\}^2} \hat{h}(z)\, \hat{h}\bigl(z - (q_{s_2} - q_{s_1})\bigr), \qquad \mu = \max\bigl(10^{-4},\; 0.14\, (G_{\mathrm{pip}})_{0,0}\bigr).
```

Solving $`\hat{\delta}_i = (G_{\mathrm{pip}} + \mu I_8)^{-1} m_i`$ from matched-filter correlations $`m_{i,s} = \langle T_{i,s}, R_{\mathrm{pip}} \rangle`$ produces soft slot estimates $`\tilde{z}_{i,s} = \operatorname{clamp}(0.75\,\bar{b}_i + \hat{\delta}_{i,s}, -1.25, 1.25)`$, and clamping $`F_i(s, p) = \operatorname{clamp}((S_i - 2\tilde{z}_{i,\sigma(s,p)}) / 12, -1, 1)`$ preserves Theorem 2.2's exact `int16_t` `FWHT` bounds (`scale = 90` on `GRID`, `scale = 30` on `ARRAY16`).

### Stage 3 — Decision-Directed Pilot-PSF Pose Refinement
Once `FWHT` and the five-axis `VTC` gate verify `id`, the exact binary artwork $`M_{\mathrm{id}}`$ serves as a known pilot. Pre-aligning $`H`$ against zero-phase $`h_{\mathrm{dir}} * M_{\mathrm{id}}`$ removes outer-contour threshold shift, after which alternating centrosymmetric Pilot-PSF refits and projective Gauss–Newton alignment of $`I`$ against $`\hat{h} * M_{\mathrm{id}}`$, projected onto $`\mathrm{SE}(3)`$, refine pose without image deconvolution.

---

## 2.6 Strict 2D Window Bounds, $`q`$-ary Walsh Pip Inversion & Suffix Pruning (Lean Theorems `10..12`)

Three foundational discrete invariants in [CaracalBounds/MultiScale.lean](../../proofs/caracal_bounds/CaracalBounds/MultiScale.lean) govern 2D lattice-offset indexing and exact branch-and-bound codeword evaluation:

1. **Strict 2D Lattice Offset Bounds (`ms_prefix_2d_no_row_wrap`, Theorem `10`):** Flattening an $`n \times n`$ grid to linear index $`k = y n + x`$ and checking only $`0 \le k + \Delta k \lt n^2`$ permits row-wrap false matches across row boundaries ($`x + \Delta x \ge n`$ or $`x + \Delta x \lt 0`$). Enforcing explicit 2D coordinate bounds $`0 \le x + \Delta x \lt n \land 0 \le y + \Delta y \lt n`$ guarantees injective 2D placement and $`\mathrm{Matches}_{2\mathrm{D}} \le \mathrm{Matches}_{1\mathrm{D}}`$.
2. **Exact $`q`$-ary Boolean-Cube Walsh Pip Identity (`ms_walsh_pip_identity_and_pmax`, Theorem `11`):** For any $`q`$-slot pip vector $`p[0..q-1]`$ ($`q \in \{4, 8\}`$) and Walsh transform $`v_j = \sum_{s=0}^{q-1} (-1)^{\mathrm{popcount}(s \mathbin{\&} j)} p[s]`$,

```math
\sum_{j = 0}^{q - 1} (-1)^{\mathrm{popcount}((\mathrm{pip} \oplus \mathrm{bias}) \mathbin{\&} j)}\, v_j = q \cdot p[\mathrm{pip}], \qquad T(a, \mathrm{id}) \le q \cdot \mathrm{ub\_raw}.
```

3. **Zero-Slack Additive Suffix Pruning (`ms_rem_ub_suffix_pruning_exact`, Theorem `12`):** Precomputing per-cell maximum score $`m_t = \max_{s} p_t[s]`$ and suffix sums $`\mathrm{rem\_ub}[k] = \sum_{t=k}^{M-1} m_t`$ yields the monotone envelope $`\mathrm{ub\_raw}(\mathrm{full}) \le \mathrm{ub\_raw}(k) + \mathrm{rem\_ub}[k+1]`$. Because $`q \cdot u \le \theta \iff u \le \lfloor \theta / q \rfloor`$ over integers, pruning whenever $`\mathrm{ub\_raw}(k) + \mathrm{rem\_ub}[k+1] \le \lfloor \theta_{\mathrm{best}} / q \rfloor`$ is `100%` lossless (`0` missed ML winners).
