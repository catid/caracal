# Chapter 2: Occlusion Bounds, `CSHC-16` Interior `X`-Saddle Windows & Verify-Then-Commit Gates

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 1](01-d4-codebook-and-fwht.md) · [Next: Ch. 3](03-multiscale-m1-m3-and-pruning.md)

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
- **Every `4×4` crop ($`m = 16`$):** Rank of $`\pi_W(\mathcal{C}_{16})`$ is at most `15` (`< 16`), so $`\ker(\pi_W \rvert_{\mathcal{C}_{16}}) \ne \{0\}`$ on **all `25 / 25` contiguous `4×4` placements**, forcing **$`d_{\min} = 0`$** on coarse body polarities alone.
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

## 2.3 Exact 4-Term Joint Pip Walsh Transform & `int16_t` Non-Overflow Bounds

For a visible cell $`i`$ with contrast-damped normalized subpixels $`z_q \in [-1, +1]`$ ($`z_q = (2 I_q - I_{\min} - I_{\max}) / \max(I_{\max} - I_{\min}, 36)`$), let $`S_i = \sum_{q \in \text{body} \cup \text{edge}} z_q`$ be the `12`-subpixel sum (`4` body + `8` perimeter slots). Under candidate body bit $`b_i \in \{\pm 1\}`$, sync bit $`s \in \{0, 1\}`$, and `2`-bit pip index $`p = 2 p_1 + p_2 \in \{0, 1, 2, 3\}`$, `11` subpixels have expected sign $`+b_i`$ and slot $`\sigma(s, p) = \mathrm{slot}(4s + p)`$ has expected sign $`-b_i`$, so the matched-filter cell correlation is

```math
\mathcal{M}_i(b_i, s, p_1, p_2) = b_i \Bigl( S_i - 2\, z_{\sigma(s, 2p_1 + p_2)} \Bigr) = b_i\, F_i(s, 2p_1 + p_2).
```

Decomposing $`F_i(s, 0..3)`$ in the `4`-point Walsh basis over $`(p_1, p_2) \in \mathbb{F}_2^2`$:

```math
\begin{aligned}
\widehat{F}_i(s, 0) &= \tfrac{1}{4}\bigl(F_i(s,0) + F_i(s,1) + F_i(s,2) + F_i(s,3)\bigr), \\
\widehat{F}_i(s, 1) &= \tfrac{1}{4}\bigl(F_i(s,0) - F_i(s,1) + F_i(s,2) - F_i(s,3)\bigr), \\
\widehat{F}_i(s, 2) &= \tfrac{1}{4}\bigl(F_i(s,0) + F_i(s,1) - F_i(s,2) - F_i(s,3)\bigr), \\
\widehat{F}_i(s, 3) &= \tfrac{1}{4}\bigl(F_i(s,0) - F_i(s,1) - F_i(s,2) + F_i(s,3)\bigr),
\end{aligned}
```

yields the exact multilinear expansion

```math
\mathcal{M}_i(b_i, s, p_1, p_2) = \widehat{F}_i(s, 0)\, b_i + \widehat{F}_i(s, 1)\, b_i (-1)^{p_2} + \widehat{F}_i(s, 2)\, b_i (-1)^{p_1} + \widehat{F}_i(s, 3)\, b_i (-1)^{p_1 \oplus p_2}.
```

Because $`b_i`$, $`b_i (-1)^{p_2}`$, $`b_i (-1)^{p_1}`$, and $`b_i (-1)^{p_1 \oplus p_2}`$ are each linear parities of the `12`-bit codeword index $`u \in \{0, \dots, 4095\}`$, seeding all `4` quantized terms $`\mathrm{hat}[s][0..3] = \operatorname{round}(\mathrm{scale} \cdot \widehat{F}_i(s, 0..3))`$ into `T[0..4095]` evaluates the **exact joint body + pip ML score** across all `4,096` IDs in **one `4096`-point `int16_t` `FWHT`**.

**Theorem 2.2 (Sharp `int16_t` Non-Overflow Bounds for `scale = 90` and `scale = 30`).** Over the hypercube $`z \in [-1, +1]^{12}`$, the rounded per-cell Walsh $`\ell_1`$ sum

```math
L_1(\mathrm{scale}) = \max_{z \in [-1, +1]^{12}} \sum_{t = 0}^{3} \bigl\lvert \operatorname{round}\bigl(\mathrm{scale} \cdot \widehat{F}_i(s, t)\bigr) \bigr\rvert
```

attains sharp upper bounds $`L_1(90) = 362`$ and $`L_1(30) = 122`$ (`|S_i| <= 4` at the extreme cancellation corner where `4` selected pip subpixels oppose the `8` remaining subpixels, or `|F_i| <= 12` in general). Consequently:
- **On `CARACAL_GRID` (at most $`N \le 64`$ cells, `scale = 90`):** $`64 \times 362 = 23{,}168 \le 32{,}767 = \mathtt{INT16\_MAX}`$.
- **On `CARACAL_ARRAY16` (at most $`N \le 256`$ cells, `scale = 30`):** $`256 \times 122 = 31{,}232 \le 32{,}767 = \mathtt{INT16\_MAX}`$.

Hence no radix-4 `int16_t` `FWHT` butterfly stage can ever overflow on any input image.

---

## 2.4 Five-Axis $`H_0`$ Clutter Gate & Verify-Then-Commit (`VTC`) Prior Debit

Because `58,624` legal $`D_4 \times \{\pm 1\}`$ codewords exceed $`2^{15} = 32{,}768`$, a pip-less high-contrast checkerboard, 1D barcode, or foreign QR/AprilTag grid can correlate on body polarity $`S_i`$ alone. `scoreWindow` (`src/caracal/mesh.cpp`) enforces five orthogonal $`H_0`$ invariants before accepting any interior lock:
1. **Active Saddle & Contrast Support:** Minimum valid non-flat cells ($`I_{\max} - I_{\min} \ge 16`$) and anti-saddle suppression.
2. **Orthogonal Perimeter Pip Dip:** $`P_{\mathrm{orth}} = \sum_i b_i \bigl(\mathrm{mean}_{q \ne s^*}(z_q) - z_{s^*}\bigr) \ge 4.60`$, verifying that the predicted single pip slot genuinely dips against its `7` sibling perimeter slots.
3. **Same-Quadrant Radial Step (`kBodyBehindIdx`):** Verifies $`b_i (z_{\mathrm{behind}} - z_{\mathrm{edge}}) \gt 0`$ inside the same cell quadrant, rejecting `2×2` super-cell harmonics of pip-less QR/checkerboard clutter where both samples share one uniform quadrant (`~0`).
4. **Sync-Flip Separation & 1D Stripe Veto:** Requires winning sync phase separation $`\ge 3.50`$ over complement sync and rejects 1D barcode edge steps.
5. **Calibrated `VTC` Posterior Evidence & Symmetry Prior Debit:** Normalized SNR margin $`x`$ maps to bit-evidence via

```math
E_{\mathrm{bit}}(x) = 1 - \log_2\bigl(1 + e^{-2x}\bigr).
```

Summing independent evidence minus the log-cardinality of the active hypothesis space yields `vtc_bits`. Enabling `CARACAL_FLAG_ALLOW_MIRRORED` doubles candidate orientations ($`\times 2`$) and enabling `CARACAL_FLAG_ALLOW_INVERTED` doubles candidate polarities ($`\times 2`$), so Caracal debits **$`-1.0\text{ bit}`$ per enabled flag** (`prior_debit = 1.0 * allow_mir + 1.0 * allow_inv`), preserving the exact union-bound false-accept ceiling (`0 / 120,000` full-frame $`H_0`$ clutter frames and `0 / 48,000` adversarial `4 px/cell` windows).

---

## 2.5 Zero-IMU Motion-Blur Background Cancellation, $`8 \times 8`$ LMMSE Aperture & Pilot-PSF Super-Resolution

When `CARACAL_FLAG_MOTION_BLUR` is enabled, the observed subpixel lattice $`I_{\mathrm{sub}}`$ on the $`4 \times 4`$-subpixel cell grid is modeled as a planar convolution with an unknown blur-plus-vibration kernel $`h`$ supported on $`\{-5, \dots, +5\}^2`$:

```math
I_{\mathrm{sub}} = h * \bigl(B_{\mathrm{coarse}} + \Delta_{\mathrm{pip}}\bigr) + \eta.
```

1. **Zero-Bias Coarse Background Cancellation:** Over the `4` uniformly distributed pip slots of either sync parity, `7` of the `8` non-corner rim subpixels match body sign $`b_i \in \{\pm 1\}`$ and `1` opposes it, giving exact conditional expectation $`\mathbb{E}[M(x) \mid b_i] = 1.0\, b_i`$ on the `2 × 2` cell core and $`\tfrac{7(+1) + 1(-1)}{8} b_i = 0.75\, b_i`$ on the `8` rim slots (`0` corner expectation on `GRID`). Fitting continuous body amplitudes $`\hat{b} \in [-1, +1]^{N}`$ by `9 + 4` damped Landweber steps against the directional ramp kernel $`h_{\mathrm{dir}}(\hat{\theta}, \hat{L})`$ and then fitting a `61`-parameter centrosymmetric kernel $`h(-z) = h(z)`$ ($`\sum_z h(z) = 1`$, $`h(z) \ge 0`$) on the cell-phase-balanced subpixel mask

```math
\mathcal{P} = \bigl\{(s_x, s_y) : \bigl(\lfloor s_x / 4 \rfloor + \lfloor s_y / 4 \rfloor + s_x + s_y\bigr) \bmod 2 = 0\bigr\}
```

   samples all `16` subpixel phases uniformly at `50%` density (avoiding period-4 corner aliasing) and isolates the pip residual $`R_{\mathrm{pip}} = I_{\mathrm{sub}} - \hat{h} * \hat{B}_{\mathrm{coarse}}`$.
2. **OTF Phase-Inversion Branch & `VTC` Debit:** A linear smear of length $`L`$ has optical transfer function $`\widehat{h}(\xi) = \operatorname{sinc}(\xi L)`$, which flips sign ($`\widehat{h}(\xi) \lt 0`$) inside sidelobes $`\xi L \in (1, 2) \cup (3, 4)`$. When `CARACAL_GRID` alternating corner saddles fall in an inverted OTF lobe, the `90°`-rotated parity branch is tested with an explicit $`-1.0\text{ bit}`$ `VTC` prior debit.
3. **$`8 \times 8`$ Linear-MMSE Intra-Cell Pip Unmixing:** Let $`T_{i,s}`$ denote the unit impulse at perimeter slot $`s \in \{0, \dots, 7\}`$ convolved with $`\hat{h}`$, and let $`G_{\mathrm{pip}} \in \mathbb{R}^{8 \times 8}`$ be the correlation matrix

```math
(G_{\mathrm{pip}})_{s_1, s_2} = \sum_{z \in \{-5, \dots, 5\}^2} \hat{h}(z)\, \hat{h}\bigl(z - (q_{s_2} - q_{s_1})\bigr), \qquad \mu = \max\bigl(10^{-4},\; 0.14\, (G_{\mathrm{pip}})_{0,0}\bigr).
```

   Unmixing the `8`-slot matched-filter vector $`m_{i,s} = \langle T_{i,s}, R_{\mathrm{pip}} \rangle`$ via $`\hat{\delta}_i = (G_{\mathrm{pip}} + \mu I_8)^{-1} m_i`$ yields soft slot estimates $`\tilde{z}_{i,s} = \operatorname{clamp}(0.75\, \bar{b}_i + \hat{\delta}_{i,s}, -1.25, 1.25)`$. Clamping $`F_i(s, p) = \operatorname{clamp}((S_i - 2\tilde{z}_{i,\sigma(s,p)}) / 12, -1, 1)`$ keeps $`\lvert F_i(s, p) \rvert \le 1`$, preserving Theorem 2.2's exact `int16_t` `FWHT` non-overflow bounds (`scale = 90` on `GRID`, `scale = 30` on `ARRAY16`).
4. **Decision-Directed Pilot-PSF $`\mathrm{SE}(3)`$ Super-Resolution:** Once `FWHT` + the five-axis `VTC` gate verify `id`, the binary print $`M_{\mathrm{id}}`$ is `100%` known. Pre-aligning the homography $`H`$ against zero-phase $`h_{\mathrm{dir}} * M_{\mathrm{id}}`$ removes the $`+L/2`$ outer-threshold offset (preventing symmetric double-peak $`\tfrac{1}{2}\delta(+L/2) + \tfrac{1}{2}\delta(-L/2)`$ traps), after which two alternating outer steps refit the `61`-tap centrosymmetric Pilot-PSF $`\hat{h}`$ and projective Gauss–Newton warp $`H`$, followed by `81`-point projection onto the rigid $`\mathrm{SE}(3)`$ camera manifold.

