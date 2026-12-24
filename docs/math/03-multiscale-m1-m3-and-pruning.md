# Chapter 3: Continuous Multi-Scale Markers (`CARACAL_M1` & `CARACAL_M3`), `2D FFT` Phase & Exact Pruning

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 2](02-cshc16-windows-and-vtc.md) · [Next: Ch. 4](04-distortion-pose-and-rig.md)

---

## 3.1 The `600:1` Scale-Range & Wind-Drift Frustum Dilemma

Autonomous drone landing from $`z_{\max} = 30\text{ m}`$ cruise altitude down to $`z_{\min} = 0.05\text{ m}`$ (`5 cm`) contact spans a $`600 : 1`$ optical scale ratio across a single $`S \times S`$ (`500 × 500 mm`) pad. With focal length $`f`$ pixels on an $`N_x \times N_y`$ sensor, the nadir ground footprint at altitude $`z`$ is

```math
W_{\mathrm{FOV}}(z) = \frac{N_x}{f}\, z, \qquad H_{\mathrm{FOV}}(z) = \frac{N_y}{f}\, z.
```

For a `VGA` camera ($`640 \times 480`$, $`f = 600\text{ px}`$) at $`z = 50\text{ mm}`$, this footprint shrinks to **$`53.33 \times 40.00\text{ mm}`$** ($`87.27 \times 49.09\text{ mm}`$ on `1080p` at $`f = 1{,}100\text{ px}`$):
- **Concentric nested tags under wind drift:** A centered child marker small enough to fit inside $`40\text{ mm}`$ (`20–55 mm`) exits the frustum once lateral wind drift exceeds $`40\text{ mm}`$ (`80–200 mm`), while the `500 mm` outer border clips off-screen.
- **External multi-tag arrays near center:** Surrounding a `330 mm` primary tag with peripheral fine tags creates a `330 × 330 mm` center region with no fine tag.

In an idealized nadir interior model (away from the outer guard rim, assuming up to a half-cell alignment margin so a $`4.5\,p \times 4.5\,p`$ cell-aligned block inscribes inside the $`40 / \sqrt{2} = 20\sqrt{2}\text{ mm}`$ worst-case roll square), enclosing a complete $`4 \times 4`$ fine window across every roll angle $`\theta \in [0, 2\pi)`$ requires fine pitch $`p`$ satisfying

```math
4.5\, p \le 20\sqrt{2}\text{ mm} \implies p \le \frac{20\sqrt{2}}{4.5} \approx 6.285\text{ mm}.
```

On a $`S = 500\text{ mm}`$ print (evaluated in the [historical 0.1 landing study](../DRONE_LANDING_SHOOTOUT.md)):
- **`CARACAL_M1` (`11 / 22 / 88` cells):** Subdivides the `11×11` print into `22×22` Band-2 cells (`22.73 mm` pitch) and **`88×88` Band-3 fine cells (`5.682 mm` pitch $`\lt 6.285\text{ mm}`$)**, meeting the idealized nadir window bound (`99.93%` `1080p` / `95.45%` `VGA` overall recall in the 0.1 descent sweep, `100.00%` at `5 cm` across `0..200 mm` nadir offsets).
- **`CARACAL_M3` (`11 / 22 / 66` cells):** Uses **`66×66` wider Band-3 cells (`7.576 mm` pitch)** for higher per-cell MTF contrast on `VGA` sensors (`95.62%` `VGA` / `99.79%` `1080p` overall recall, `100.00%` at `5 cm` across the tested nadir offsets).

---

## 3.2 Three-Band Continuous Self-Synchronizing Code Hierarchy

Both `CARACAL_M1` and `CARACAL_M3` index `3,664` IDs using the `[64, 16]` $`D_4 \times \{\pm 1\}`$ coarse architecture (`8` unsigned $`D_4`$-closed cosets × `2` polarities = `16` signed coset leaders in `src/caracal/nested/code.hpp`, `src/caracal/nested/coarse.cpp`):

1. **Band 1 (`11×11` Coarse Quad, `8` Unsigned Cosets / `16` Signed Leaders, `~30 m → 0.3 m`):** Each coarse payload cell integrates predominantly to its coarse polarity $`b_{X, Y} \in \{\pm 1\}`$ (`m1_fill = 80%` majority-area duty cycle by default on `M1`). Under far-range optical blur, the micro-modulation averages out and the `4096`-point `FWHT` coarse reader decodes the `8×8` macro-grid.
2. **Band 2 (`22×22` Mid-Scale Lattice, `~1.5 m → 0.15 m`) & Band 3 (`88×88` `M1` / `66×66` `M3` Fine Lattice, `~0.35 m → 0.05 m`):** Overlapping handoff bands bridge the regime where the `500 mm` outer border begins clipping outside the camera frame. Each fine cell carries a periodic `X`-saddle carrier corner together with `2D` local synchronization symbols $`\mathrm{sync}(x, y)`$ and ID-dependent Walsh parity pips $`\mathrm{pip}(\mathrm{id}, x, y)`$ whose mean luminance preserves parent coarse polarity $`b_{\lfloor x/m \rfloor, \lfloor y/m \rfloor}`$.

---

## 3.3 `2D FFT` Carrier-Harmonic Grid Recovery Under Pillbox Defocus

A defocused circular lens aperture of blur radius $`R_{\mathrm{CoC}}`$ convolves the planar print $`I_0(\mathbf{u})`$ with a pillbox point-spread function $`h_{R}(\mathbf{u}) = (\pi R^2)^{-1} \mathbf{1}_{\lVert \mathbf{u} \rVert \le R}`$. In the `2D` spatial frequency domain:

```math
\widehat{I}(\mathbf{k}) = \widehat{I}_0(\mathbf{k}) \cdot \frac{2 J_1(2\pi R \lVert \mathbf{k} \rVert)}{2\pi R \lVert \mathbf{k} \rVert}.
```

High-order harmonics and sharp corners attenuate rapidly, breaking contour and corner detectors, while the fundamental lattice carrier harmonics $`\pm \mathbf{k}_1, \pm \mathbf{k}_2`$ retain sharp spectral peaks and phase.

On a `128 × 128` (`N = 128`) Hann-windowed image patch (`src/caracal/nested/mesh.cpp`), Caracal computes a `128 × 128` `2D FFT` $`F[k_x, k_y]`$ across a `4`-level image pyramid and scores orthogonal harmonic pairs $`S(k_x, k_y) = \lvert F[k_x, k_y] \rvert^2 \cdot \lvert F[-k_y, k_x] \rvert^2 \cdot (k_x^2 + k_y^2)`$ (plus affine non-orthogonal pairs $`\det(\mathbf{k}_1^\perp, \mathbf{k}_2) \ge 0.19 \lVert \mathbf{k}_1 \rVert \lVert \mathbf{k}_2 \rVert`$ under moderate tilt). Around each spectral peak $`(k_x, k_y)`$, log-power values $`L_- = \ln(1 + P(k - 1))`$, $`L_0 = \ln(1 + P(k))`$, and $`L_+ = \ln(1 + P(k + 1))`$ refine frequency to sub-bin precision:

```math
\delta k = \operatorname{clamp}\!\left(\frac{L_+ - L_-}{2\,\max(10^{-6},\; 2 L_0 - L_- - L_+)},\; -\tfrac{1}{2},\; +\tfrac{1}{2}\right).
```

Dual lattice basis vectors $`\mathbf{u} = -\frac{N}{\det}\,\mathbf{k}_2^\perp`$, $`\mathbf{v} = \frac{N}{\det}\,\mathbf{k}_1^\perp`$ ($`\det = \mathbf{k}_1^\perp \cdot \mathbf{k}_2 \gt 0`$) and Fourier phases $`\phi_1 = -\arg F[\mathbf{k}_1] / (2\pi)`$, $`\phi_2 = -\arg F[\mathbf{k}_2] / (2\pi)`$ reconstruct the subpixel affine grid $`\mathcal{G}(\xi, \eta) = \mathbf{o}_0 + (\xi + \phi_1)\mathbf{u} + (\eta + \phi_2)\mathbf{v}`$ without contour tracing.

---

## 3.4 2D Prefix-Bounds Safety & Exact Additive Suffix Pruning (`rem_ub`)

Given `count` visible grid cells $`\{r_0, \dots, r_{\mathrm{count}-1}\}`$ with relative integer lattice offsets $`(r_i.x,\; r_i.y)`$, sync soft-scores $`r_i.s[0..1]`$, and maximum per-cell pip contribution $`\mathrm{pmax}[i] \ge 0`$, the decoder searches over registration $`(g, x, y) \in \{0, \dots, 7\} \times \{0, \dots, n - 1\}^2`$ and marker ID $`\mathrm{id} \in \{0, \dots, 3663\}`$ (`n in {22, 66, 88}`).

### Strict 2D Prefix-Bounds Safety (`prefixMatches2D`)
Flattening a `2D` sync template `t[x + n * y]` into `1D` without separate `2D` coordinate bounds would allow $`x + r_i.x \lt 0`$ or $`x + r_i.x \ge n`$ to wrap across row boundaries into row $`y \pm 1`$. Caracal enforces componentwise `2D` bounds on every prefix and full-window probe (`src/caracal/nested/mesh.cpp`, Lean Theorem `10`):

```math
0 \le x + r_i.x \lt n \quad \land \quad 0 \le y + r_i.y \lt n,
```

charging out-of-sheet cells a deterministic boundary penalty (`-10`) rather than wrapping.

### Exact Additive Upper-Bound Suffix Pruning (`rem_ub`)
To prune the $`8 n^2`$ registration search without losing exact maximum-likelihood optimality (or the exact runner-up `next` required by `top - next >= min_margin`; sub-`2 ms` `1080p` median measured in the historical 0.1 landing study), Caracal precomputes per-cell maximum sync+pip gains and reverse suffix sums:

```math
\begin{aligned}
\mathrm{smax}[i] &= \max\bigl(r_i.s[0],\; r_i.s[1]\bigr), \\
\mathrm{rem\_ub}[i] &= \sum_{j = i}^{\mathrm{count} - 1} \bigl(\mathrm{smax}[j] + \mathrm{pmax}[j]\bigr), \qquad \mathrm{rem\_ub}[\mathrm{count}] = 0.
\end{aligned}
```

**Theorem 3.1 (Soundness of Additive Suffix Pruning, Lean Theorems `11..12`).** During sequential evaluation of cells $`0, \dots, i`$ for any registration $`(g, x, y)`$, let $`\mathrm{ub}_{\mathrm{raw}}(i)`$ accumulate $`r_k.s[t_{g}(x + r_k.x, y + r_k.y)] + \mathrm{pmax}[k]`$ for in-bounds cells ($`-10`$ for out-of-bounds cells whenever $`\mathrm{smax}[k] + \mathrm{pmax}[k] \ge -10`$). Then for every codeword ID $`\mathrm{id}`$, the full-window quantized score satisfies $`S(\mathrm{id}, g, x, y) \le q \cdot \bigl(\mathrm{ub}_{\mathrm{raw}}(i) + \mathrm{rem\_ub}[i + 1]\bigr)`$. Pruning at checkpoints $`i \in \{5, 11\}`$ whenever

```math
\begin{aligned}
\mathrm{ub}_{\mathrm{raw}}(i) + \mathrm{rem\_ub}[i + 1] &\le \mathrm{req}_{\mathrm{raw}}, \\
\mathrm{req}_{\mathrm{raw}} &= \begin{cases}
\lfloor \mathrm{next} / q \rfloor & \text{if } \mathrm{top} \ge \mathrm{min\_top}, \\
\lfloor (\mathrm{min\_top} - 1) / q \rfloor & \text{otherwise},
\end{cases}
\end{aligned}
```

never eliminates any `(id, g, x, y)` capable of changing either the winning score `top` (once `top >= min_top`) or the certified runner-up `next`.
