# Chapter 3: Continuous Multi-Scale Markers (`CARACAL_M1` & `CARACAL_M3`), `2D FFT` Phase & Exact Pruning

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Prev: Ch. 2](02-cshc16-windows-and-vtc.md) · [Next: Ch. 4](04-distortion-pose-and-rig.md)

---

## 3.1 The `600:1` Scale-Range & Wind-Drift Frustum Dilemma

Autonomous drone landing from $`z_{\max} = 30\text{ m}`$ cruise altitude down to $`z_{\min} = 0.05\text{ m}`$ (`5 cm`) contact spans a $`600 : 1`$ optical scale ratio across a single $`S \times S`$ (`500 × 500 mm`) pad. With focal length $`f`$ pixels on an $`N_x \times N_y`$ sensor, the visible ground footprint at altitude $`z`$ is

```math
W_{\mathrm{FOV}}(z) = \frac{N_x}{f}\, z, \qquad H_{\mathrm{FOV}}(z) = \frac{N_y}{f}\, z.
```

For a `VGA` camera ($`640 \times 480`$, $`f = 600\text{ px}`$) at $`z = 50\text{ mm}`$, this footprint shrinks to **$`53.33 \times 40.00\text{ mm}`$** ($`87.27 \times 49.09\text{ mm}`$ on `1080p` at $`f = 1{,}100\text{ px}`$):
- **Why Concentric Nested Tags Fail Under Wind Drift:** A centered nested child marker small enough to fit inside $`40\text{ mm}`$ (`20–55 mm`) exits the camera frustum whenever lateral wind drift exceeds $`40\text{ mm}`$ (`80–200 mm` typical in outdoor gusts), while the `500 mm` outer parent border is simultaneously clipped far outside the frame.
- **Why External Multi-Tag Arrays Fail Near Center:** Surrounding a `330 mm` primary tag with small peripheral tags creates a `330 × 330 mm` dead zone over the pad center where no fine tag exists.

Guaranteeing that every camera roll angle $`\theta \in [0, 2\pi)`$ and every translational offset inside the sheet encloses a complete $`4 \times 4`$ decoding window (plus half-cell margin, $`4.5\,p`$ inscribing inside the $`40 / \sqrt{2} = 20\sqrt{2}\text{ mm}`$ rotated square) requires fine lattice pitch $`p`$ satisfying

```math
4.5\, p \le 20\sqrt{2}\text{ mm} \implies p \le \frac{20\sqrt{2}}{4.5} \approx 6.285\text{ mm}.
```

On a $`S = 500\text{ mm}`$ print:
- **`CARACAL_M1` (`11 / 22 / 88` cells):** Subdivides the `11×11` print into `22×22` Band-2 cells (`22.73 mm` pitch) and **`88×88` Band-3 fine cells (`5.682 mm` pitch $`\lt 6.285\text{ mm}`$)**, guaranteeing geometric window containment across all `360°` roll angles down to `5 cm` touchdown (`99.93%` `1080p` / `95.45%` `VGA` all-descent recall, `100.00%` at `5 cm` across `0..200 mm` wind drift).
- **`CARACAL_M3` (`11 / 22 / 66` cells):** Uses **`66×66` wider Band-3 cells (`7.576 mm` pitch)** for higher per-cell MTF contrast on lower-resolution `VGA` sensors (`95.62%` `VGA` / `99.79%` `1080p` all-descent recall, `100.00%` at `5 cm`).

---

## 3.2 Three-Band Continuous Self-Synchronizing Code Hierarchy

Both `CARACAL_M1` and `CARACAL_M3` share the same `3,664`-ID `[64, 16]` $`D_4 \times \{\pm 1\}`$ coarse dictionary (`src/caracal/nested/code.hpp`, `src/caracal/nested/coarse.cpp`):

1. **Band 1 (`11×11` Coarse Quad / `16`-Coset `FWHT`, `30 m → 0.3 m`):** Each coarse payload cell integrates predominantly to its coarse polarity $`b_{X, Y} \in \{\pm 1\}`$ (`m1_fill = 80%` majority-area duty cycle by default on `M1`). Under far-range optical blur, the micro-modulation averages out cleanly and the `4096`-point `FWHT` coarse reader decodes the `8×8` macro-grid.
2. **Band 2 (`22×22` Mid-Scale Lattice, `1.5 m → 0.15 m`) & Band 3 (`88×88` `M1` / `66×66` `M3` Fine Lattice, `0.35 m → 0.05 m`):** Each fine cell carries a periodic `X`-saddle carrier corner together with `2D` local synchronization symbols $`\mathrm{sync}(x, y)`$ and ID-dependent Walsh parity pips $`\mathrm{pip}(\mathrm{id}, x, y)`$ whose mean luminance preserves the parent coarse cell polarity $`b_{\lfloor x/m \rfloor, \lfloor y/m \rfloor}`$.

---

## 3.3 `2D FFT` Carrier-Harmonic Grid Recovery Under Pillbox Defocus

Why do `CARACAL_M1` and `CARACAL_M3` decode **`18,000 / 18,000` (`100.00%`)** fixed-focus close-range defocus frames (including wide-open `f/2` focused at infinity at `5 cm` altitude) where edge/contour detectors drop to `0%`?

A defocused circular lens aperture of blur radius $`R_{\mathrm{CoC}}`$ convolves the ideal planar print $`I_0(\mathbf{u})`$ with a pillbox point-spread function $`h_{R}(\mathbf{u}) = (\pi R^2)^{-1} \mathbf{1}_{\lVert \mathbf{u} \rVert \le R}`$. In the `2D` spatial frequency domain:

```math
\widehat{I}(\mathbf{k}) = \widehat{I}_0(\mathbf{k}) \cdot \frac{2 J_1(2\pi R \lVert \mathbf{k} \rVert)}{2\pi R \lVert \mathbf{k} \rVert}.
```

Sharp corners and high-order harmonics attenuate rapidly, destroying contour and Harris/Shi–Tomasi corner detectors — **yet the fundamental orthogonal lattice carrier harmonics $`\pm \mathbf{k}_1, \pm \mathbf{k}_2`$ remain sharp spectral peaks** with preserved complex phase.

On a `128 × 128` (`N = 128`) Hann-windowed image patch (`src/caracal/nested/mesh.cpp`), Caracal computes a `128 × 128` `2D FFT` $`F[k_x, k_y]`$ across a `4`-level image pyramid and scores radial/orthogonal harmonic pairs $`S(k_x, k_y) = \lvert F[k_x, k_y] \rvert^2 \cdot \lvert F[-k_y, k_x] \rvert^2 \cdot (k_x^2 + k_y^2)`$ (plus affine non-orthogonal pairs $`\det(\mathbf{k}_1^\perp, \mathbf{k}_2) \ge 0.19 \lVert \mathbf{k}_1 \rVert \lVert \mathbf{k}_2 \rVert`$ under slant tilt). Around each local spectral maximum $`(k_x, k_y)`$, log-power values $`L_- = \ln(1 + P(k - 1))`$, $`L_0 = \ln(1 + P(k))`$, and $`L_+ = \ln(1 + P(k + 1))`$ refine frequency to sub-bin precision:

```math
\delta k = \operatorname{clamp}\!\left(\frac{L_+ - L_-}{2\,\max(10^{-6},\; 2 L_0 - L_- - L_+)},\; -\tfrac{1}{2},\; +\tfrac{1}{2}\right).
```

Dual lattice basis vectors $`\mathbf{u} = -\frac{N}{\det}\,\mathbf{k}_2^\perp`$, $`\mathbf{v} = \frac{N}{\det}\,\mathbf{k}_1^\perp`$ ($`\det = \mathbf{k}_1^\perp \cdot \mathbf{k}_2 \gt 0`$) and complex Fourier arguments $`\phi_1 = -\arg F[\mathbf{k}_1] / (2\pi)`$, $`\phi_2 = -\arg F[\mathbf{k}_2] / (2\pi)`$ reconstruct the subpixel affine grid $`\mathcal{G}(\xi, \eta) = \mathbf{o}_0 + (\xi + \phi_1)\mathbf{u} + (\eta + \phi_2)\mathbf{v}`$ in closed form without tracking a single contour.

---

## 3.4 2D Prefix-Bounds Safety & Exact Additive Suffix Pruning (`rem_ub`)

Given `count` visible grid cells $`\{r_0, \dots, r_{\mathrm{count}-1}\}`$ with relative integer lattice offsets $`(r_i.x,\; r_i.y)`$, sync soft-scores $`r_i.s[0..1]`$, and maximum per-cell pip contribution $`\mathrm{pmax}[i] \ge 0`$, the decoder searches for the optimal registration $`(g, x, y) \in \{0, \dots, 7\} \times \{0, \dots, n - 1\}^2`$ and marker ID $`\mathrm{id} \in \{0, \dots, 3663\}`$ (`n in {22, 66, 88}`).

### Strict 2D Prefix-Bounds Safety (`prefixMatches2D`)
Flattening a `2D` sync template `t[x + n * y]` into `1D` and adding raw `1D` offsets `(x + n*y) + (r_i.x + n*r_i.y)` without separate `2D` coordinate bounds would allow $`x + r_i.x \lt 0`$ or $`x + r_i.x \ge n`$ to **wrap across row boundaries** into an adjacent row $`y \pm 1`$, corrupting sync filtering and risking out-of-bounds reads. Caracal enforces strict componentwise `2D` bounds on every prefix and full-window probe (`src/caracal/nested/mesh.cpp`):

```math
0 \le x + r_i.x \lt n \quad \land \quad 0 \le y + r_i.y \lt n \qquad (\text{implemented via }\mathtt{unsigned}(x + r_i.x) \lt \mathtt{unsigned}(n)).
```

Out-of-sheet cells incur an exact deterministic boundary penalty (`-10`) rather than wrapping.

### Exact Additive Upper-Bound Suffix Pruning (`rem_ub`)
To accelerate registration search from `O(8 n^2 * FWHT)` down to `< 2 ms` at `1080p` **without losing exact maximum-likelihood optimality** (including preservation of the exact runner-up `next` required by the margin gate `top - next >= min_margin`), Caracal precomputes per-cell maximum sync+pip gains and reverse suffix sums:

```math
\mathrm{smax}[i] = \max\bigl(r_i.s[0],\; r_i.s[1]\bigr), \qquad \mathrm{rem\_ub}[i] = \sum_{j = i}^{\mathrm{count} - 1} \bigl(\mathrm{smax}[j] + \mathrm{pmax}[j]\bigr), \qquad \mathrm{rem\_ub}[\mathrm{count}] = 0.
```

**Theorem 3.1 (Soundness of Additive Suffix Pruning).** During sequential evaluation of cells $`0, \dots, i`$ for any registration $`(g, x, y)`$, let $`\mathrm{ub}_{\mathrm{raw}}(i)`$ accumulate $`r_k.s[t_{g}(x + r_k.x, y + r_k.y)] + \mathrm{pmax}[k]`$ for in-bounds cells ($`-10`$ for out-of-bounds cells, where $`-10 \le \mathrm{smax}[k] + \mathrm{pmax}[k]`$ whenever $`\mathrm{smax}[k] + \mathrm{pmax}[k] \ge -10`$). Then for every codeword ID $`\mathrm{id}`$, the true full-window quantized score satisfies $`S(\mathrm{id}, g, x, y) \le q \cdot \bigl(\mathrm{ub}_{\mathrm{raw}}(i) + \mathrm{rem\_ub}[i + 1]\bigr)`$. Consequently, pruning at checkpoints $`i \in \{5, 11\}`$ whenever

```math
\mathrm{ub}_{\mathrm{raw}}(i) + \mathrm{rem\_ub}[i + 1] \le \mathrm{req}_{\mathrm{raw}}, \qquad \mathrm{req}_{\mathrm{raw}} = \begin{cases} \lfloor \mathrm{next} / q \rfloor & \text{if } \mathrm{top} \ge \mathrm{min\_top}, \\ \lfloor (\mathrm{min\_top} - 1) / q \rfloor & \text{otherwise}, \end{cases}
```

never eliminates any `(id, g, x, y)` capable of changing either the winning score `top` (once `top >= min_top`) or the certified runner-up `next`.
