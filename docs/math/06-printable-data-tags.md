# How do geometry, interleaving and error correction recover a partly hidden tag?

Suppose a label carries 64 bytes of configuration data (`512` bits) plus a 40-bit check field (`k = 552` bits) across `N = 1,024` binary cells on a `34 × 34` active grid, and a thumb hides one entire edge of the outer frame plus an adjacent strip of cells. Two separate things have to succeed before the caller ever sees a byte:

1. **Geometry without four corners:** From the three surviving sides of the outer square and a calibrated camera $`K`$, the reader must reconstruct the hidden fourth side in 3D, lock the orientation and format metadata, and equalize optical blur and glare.
2. **Error correction and verification.** The print scatters neighboring coded bits across the grid. A covered patch therefore removes observations from several parts of the codeword. The 64-byte tag uses a quasi-cyclic LDPC code with $`N-K=1024-552=472`$ parity bits. The 16- and 32-byte tags use tail-biting convolutional codes. All three require the 40-bit check to pass before delivery.

[Chapter index](../../math_details.md) · [Short math guide](../../math.md) · [Architecture and walkthrough](../../codec_details.md#8-how-do-printable-optical-data-tags-carry-16-to-64-bytes) · [C99 usage](../USAGE.md#how-do-i-print-and-decode-an-optical-data-tag)

## 1. When does a 2D affine walk visit every cell once?

On an $`S \times S`$ grid indexed by $`(x,y)\in(\mathbb{Z}/S\mathbb{Z})^2`$, scan parameter coordinates $`(u,v)`$ in row-major order $`t = u + S v`$ for $`0 \le t \lt S^2`$ and map each pair through a $`2\times 2`$ integer matrix $`A`$:

```math
\begin{pmatrix}x\\y\end{pmatrix}
\equiv
\begin{pmatrix}a & b\\c & d\end{pmatrix}
\begin{pmatrix}u\\v\end{pmatrix}
\pmod{S}.
```

Over the commutative ring $`\mathbb{Z}/S\mathbb{Z}`$, $`A`$ is invertible if and only if its determinant $`\Delta = ad - bc`$ is a unit modulo $`S`$, meaning $`\gcd(\Delta \bmod S, S) = 1`$. When this holds, Cramer's rule gives an explicit two-sided inverse:

```math
A^{-1} \equiv \Delta^{-1}\begin{pmatrix}d & -b\\-c & a\end{pmatrix}\pmod S,
```

so $`(u,v)\mapsto(x,y)`$ is a bijection on all $`S^2`$ grid cells.

Skipping the fixed pilot and format cells during that walk produces a sequence $`T[0..N-1]`$ of the $`N`$ coded data cells that visits every data cell once. Consecutive entries can share a row or column after fixed cells are skipped.

| Family / Size | Active $`S`$ | Matrix $`(a,b,c,d)`$ | $`\Delta \bmod S`$ | $`\gcd(\Delta,S)`$ | Pilots / Format / Coded $`N`$ | `(N, K)` Code |
| :--- | ---: | :--- | ---: | ---: | :--- | :--- |
| `CARACAL_XR_ANCHOR` | 16 | $`(5, 2, 3, 7)`$ | 13 (`29 mod 16`) | 1 | `96 / 0 / 160` | `(160, 55)` (`15 + 40`) |
| `CARACAL_DATA_16B` | 20 | $`(8, 3, 1, 0)`$ | 17 (`-3 mod 20`) | 1 | `48 / 16 / 336` | `(336, 168)` (`128 + 40`) |
| `CARACAL_DATA_32B` | 26 | $`(2, 1, 9, 25)`$ | 15 (`41 mod 26`) | 1 | `68 / 16 / 592` | `(592, 296)` (`256 + 40`) |
| `CARACAL_DATA_64B` | 34 | $`(27, 28, 29, 31)`$ | 25 (`25 mod 34`) | 1 | `116 / 16 / 1,024` | `(1024, 552)` (`512 + 40`) |

### Why compose the torus walk with an inverse stride?

Caracal assigns a coprime placement stride $`s`$ ($`\gcd(s,N)=1`$, with $`s \in \{209,365,633\}`$). For the ordered data cells $`T[j]`$, the corresponding Bobcat wire coordinate is

```math
w \equiv s\cdot j \pmod{N}.
```

[The layout builder](../../src/caracal_data/data_internal.hpp) computes the inverse stride ($`209,133,969`$ respectively) so both printer and reader can index the same table in wire order.

```math
\mathrm{place\_torus}[w] = T\bigl((w\cdot s^{-1})\bmod N\bigr)
\implies
\mathrm{place\_torus}\bigl[(s\cdot j)\bmod N\bigr] = T[j].
```

Bobcat 2.0.0 supplies the coded bits. The placement rule depends only on the number of coded cells and the grid layout.

## 2. How do chiral pilots, format words and coset masks lock the grid?

Every active cell in `CARACAL_DATA_*` belongs to an aligned $`2\times 2`$ quad ($`(S/2)\times(S/2)`$ quads in total):

1. **Chiral pilot quads ($`8, 13, 25`$ quads plus $`16`$ outer timing cells $`\implies 48, 68, 116`$ fixed pilots):** Under each of the seven non-identity square symmetries $`g \in D_4\setminus\{e\}`$, [`verify_spec_invariants`](../../src/caracal_data/data_internal.hpp) verifies at compile time that at least $`16`$ pilot positions either leave the pilot set or flip polarity:

```math
\min_{g\in D_4\setminus\{e\}}
\sum_{p=0}^{N_{\mathrm{pilot}}-1}
\mathbf{1}\bigl[\mathrm{role}(g(c_p))\notin\{\text{pilot}\} \;\lor\; \mathrm{ink}(g(c_p))\ne\mathrm{ink}(c_p)\bigr]
\ge 16.
```

2. **First-order Reed–Muller format ring $`\mathrm{RM}(1,4)`$ ($`[16, 5, 8]`$, $`d_{\min}=8`$):** Eight perimeter-midpoint quads place `16` timing bits (`0x9635`) on their outer edge and `16` format bits on their inner edge. Writing the 5-bit descriptor as $`d = \mathrm{size} + 4\,\mathrm{mask} + 16\cdot 1 \in \{0,\dots,31\}`$ with bits $`(b_0,\dots,b_4)`$, [`rm14_encode_desc5`](../../src/caracal_data/data_internal.hpp) evaluates the affine Boolean function over $`\mathbb{F}_2^4`$ XORed with the balanced coset leader `0x6996`:

```math
c_i = \kappa_i \oplus b_0 \oplus \bigoplus_{r=1}^{4} b_r\, i_{r-1},
\qquad i = \sum_{r=1}^{4} i_{r-1} 2^{r-1} \in \{0,\dots,15\}.
```

Distinct descriptors differ in at least $`8`$ of the $`16`$ format cells. Soft maximum-likelihood correlation over the four candidate masks $`m\in\{0,1,2,3\}`$ for each candidate size recovers `mask_id` and contributes to the orientation lock score.

3. **DC-balanced 2D spatial coset masking:** Large solid ink or paper patches bias local adaptive thresholding and glare histograms. Before printing, [`encode_printed_grid`](../../src/caracal_data/data_print.cpp) evaluates four structured 2D masks $`\mu_m(x,y)\in\{0,1\}`$—checkerboard $`(x+y)\bmod 2`$, horizontal pair-checker $`(\lfloor x/2\rfloor + y)\bmod 2`$, vertical pair-checker $`(x + \lfloor y/2\rfloor)\bmod 2`$, and nonlinear $`((x\oplus y) + (x\mathbin{\&} y))\bmod 2`$—and selects

```math
m^* = \arg\min_{m\in\{0,1,2,3\}} \bigl\lvert 2\,\#\text{ink}(m) - S^2 \bigr\rvert,
```

minimizing the active grid's deviation from `50%` ink coverage. The count includes pilots and format cells. The smallest mask index wins a tie.

### How does the reader estimate ink and paper levels?

For each region, [`smooth_and_find_centroid`](../../src/caracal_data/data_vision.cpp) builds a single 256-bin histogram of rounded 4 × 4 block averages after smoothing. For a range containing $`n`$ samples, the implementation takes the first bin whose cumulative count within that range reaches $`\lfloor np/100\rfloor`$ for percentile $`p`$.

The reader tries the 8th and 78th percentiles of bins 2–247 when they contain at least 32 samples and the full 78th percentile is below 248. If that estimate is unavailable or spans fewer than 18 levels, it uses the full histogram, first at 8% and 78%, then at 2% and 98%. A final span below 18 stops the search. The midpoint of the two levels gives the threshold for [separating prints](../../codec_details.md#how-does-the-reader-find-a-narrow-print-in-a-busy-frame).

## 3. How do three visible sides reconstruct a tilted 3D square?

Let a calibrated pinhole (or pre-rectified) camera have intrinsics $`K = \mathrm{diag}(f_x, f_y, 1)`$ shifted by principal point $`(c_x, c_y)`$. An image line $`\ell : a u + b v + c = 0`$ back-projects to a plane through the camera origin with unit normal

```math
N = \frac{\bigl(a f_x,\; b f_y,\; a c_x + b c_y + c\bigr)^\mathsf{T}}
         {\bigl\lVert\bigl(a f_x,\; b f_y,\; a c_x + b c_y + c\bigr)\bigr\rVert_2}.
```

Suppose one side of the outer dark square is hidden, leaving three ordered boundary lines $`\ell_{\mathrm{prev}}, \ell_{\mathrm{mid}}, \ell_{\mathrm{next}}`$ with two visible adjacent corners $`c_1 = \ell_{\mathrm{prev}}\cap\ell_{\mathrm{mid}}`$ and $`c_2 = \ell_{\mathrm{mid}}\cap\ell_{\mathrm{next}}`$, whose normalized camera rays are $`u_k = \bigl((c_{kx}-c_x)/f_x,\; (c_{ky}-c_y)/f_y,\; 1\bigr)^\mathsf{T}`$ ($`k\in\{1,2\}`$).

Because $`\ell_{\mathrm{prev}}`$ and $`\ell_{\mathrm{next}}`$ come from **parallel** physical sides of the square, both of their back-projected planes contain the true 3D direction $`d_{\parallel}`$ of those parallel edges:

```math
d_{\parallel} = \pm\,\frac{N_{\mathrm{prev}}\times N_{\mathrm{next}}}
                          {\lVert N_{\mathrm{prev}}\times N_{\mathrm{next}}\rVert_2}.
```

Because the physical target is a **square**, the middle edge lies in plane $`N_{\mathrm{mid}}`$ and is perpendicular in 3D to $`d_{\parallel}`$, so its unit 3D direction is

```math
d_{\mathrm{mid}} = \pm\,\frac{d_{\parallel}\times N_{\mathrm{mid}}}
                             {\lVert d_{\parallel}\times N_{\mathrm{mid}}\rVert_2}.
```

Setting the 3D corner depths up to global scale by fixing $`P_1 = u_1`$ and $`P_2 = z_2 u_2`$, collinearity of $`P_2 - P_1`$ with $`d_{\mathrm{mid}}`$ implies $`(z_2 u_2 - u_1)\times d_{\mathrm{mid}} = 0`$. Solving in least squares gives estimates of the depth ratio and side length relative to $`P_{1z}=1`$.

```math
z_2 = \frac{(u_1\times d_{\mathrm{mid}})\cdot(u_2\times d_{\mathrm{mid}})}
           {\lVert u_2\times d_{\mathrm{mid}}\rVert_2^2},
\qquad
L = (z_2 u_2 - u_1)\cdot d_{\mathrm{mid}}.
```

Choosing the sign of $`d_{\parallel}`$ toward the detected tag centroid places the two missing corners at $`P_0 = P_1 + L\,d_{\parallel}`$ and $`P_3 = P_2 + L\,d_{\parallel}`$, which reproject to sensor pixels via $`K`$. If $`\lVert d_{\parallel}\times N_{\mathrm{mid}}\rVert\le0.035`$, the solver assumes equal corner depths and uses the distance between the normalized rays for $`L`$. Up to three iterations of damped Gauss–Newton homography refinement ([`polish_homography_subpixel`](../../src/caracal_data/data_vision.cpp)) then align $`H \in \mathrm{PGL}_3(\mathbb{R})`$ directly against up to `192` normal step-edge profiles across the outer frame and interior pilot transitions.

## 4. How does the 5-tap 2D equalizer invert optical blur?

The grid sampler initializes the ink and paper planes from cell intensities. If fewer than 24 samples survive the intensity cuts or the estimated levels differ by less than 14, it uses pilot medians instead. This requires at least four usable pilots of each polarity and a paper median at least 14 levels above the ink median.

Let $`z(x,y) \in [-1.8, +1.8]`$ denote the illumination-normalized contrast of cell $`(x,y)`$ relative to the fitted local ink/paper planes $`(b_{\mathrm{est}}, w_{\mathrm{est}})`$, where clean paper has target $`t = +1`$ and clean ink has target $`t = -1`$. Isotropic optical defocus and printer dot gain couple each cell to its four cardinal neighbors $`\mathcal{N}_4(x,y)`$:

```math
z(x,y) \approx (1 - 4\alpha)\,t(x,y) + \alpha \sum_{(x',y')\in\mathcal{N}_4(x,y)} t(x',y').
```

Substituting $`z(x',y')`$ for the neighbor values on unsaturated pilot cells where $`t_p \in \{-1,+1\}`$ is known yields the single-parameter linear regression residual $`e_p - \alpha g_p`$ with $`e_p = z(x_p,y_p) - t_p`$ and $`g_p = \sum_{\mathcal{N}_4} z - 4 t_p`$. [`sample_and_equalize_grid`](../../src/caracal_data/data_vision.cpp) fits the regularized tap with at least 16 valid unsaturated pilots satisfying $`\lvert z_0-t_p\rvert\le1.35`$

```math
\hat\alpha_{\mathrm{raw}}
= \mathrm{clamp}\!\left(\frac{\sum_p e_p g_p}{4 + \sum_p g_p^2},\; 0,\; 0.22\right),
\qquad
\hat\alpha = \hat\alpha_{\mathrm{raw}}\cdot
\mathrm{clamp}\!\left(1 - 2.5(\mathrm{MSE}_{\mathrm{resid}} - 0.14),\; 0,\; 1\right),
```

and applies the filter when $`\hat\alpha\gt0.005`$ and the cell and all four cardinal neighbors are valid and unsaturated.

```math
\tilde\ell(x,y)
= m(x,y) + \frac{(\ell(x,y) - m(x,y)) - \hat\alpha \sum_{(x',y')\in\mathcal{N}_4}(\ell(x',y') - m(x,y))}
                {1 - 4\hat\alpha + 10^{-6}},
\qquad m = \tfrac12(b_{\mathrm{est}} + w_{\mathrm{est}}).
```

## 5. How does the check budget affect false accepts?

Both occluded families pair soft decoding with a 40-bit `SipHash-2-4` verification tag, but enforce non-ambiguity in complementary ways:

- **Adaptive `B`-call verification bound (`CARACAL_DATA_*` and `CARACAL_XR_ANCHOR`):** Model a decoder making at most $`B \le 64`$ calls to the 40-bit `SipHash-2-4` verifier on wrong candidate messages $`\hat m_1, \dots, \hat m_\tau`$ ($`\tau \le B`$). Under a keyed PRF (or over random 40-bit tag assignments where each distinct wrong candidate has acceptance mass at most $`2^{-40}`$ conditioned on its query point), summing the probability of a first false accept at step $`r \in \{1,\dots,B\}`$ yields

```math
\Pr(\text{false accept within } B \text{ checks})
\le \min\bigl(1,\; B \cdot 2^{-40}\bigr)
\le 64 \cdot 2^{-40} = 2^{-34} \approx 5.82 \times 10^{-11}.
```

This bound covers one budget. Count each track and each push separately for Data video. Public checks detect accidental errors and offer no guarantee against deliberately constructed labels.

- **Parity-labeled check expansion & visible ball disjointness (`CARACAL_XR_ANCHOR`):** On the smaller `(160, 55)` code, [`check.cpp`](../../src/caracal_xr/check.cpp) applies the involutive parity map $`\phi : \mathbb{F}_2^{40}\to\mathbb{F}_2^{40}`$ that complements all 40 tag bits whenever their parity is odd. Flipping one logical check bit flips its parity and therefore complements the remaining 39 bits, changing **39 of 40** encoder inputs. Before decoding a masked observation with visible support $`V \subseteq \{0,\dots,159\}`$, [`separated`](../../src/caracal_xr/decode.cpp) verifies that every single logical check-bit basis vector maps to a codeword differential of visible weight at least $`9`$ on $`V`$, and [`checkMargin`](../../src/caracal_xr/decode.cpp) separately tests the visible rows of the post-label code matrix (`p.rows[j] & visible`) for strict correlation margin $`2\,\mathrm{wt}(e \land \delta) \lt \mathrm{wt}(\delta)`$ when visible hard errors $`\mathrm{wt}(e) \gt 0`$. Because accepted candidates satisfy $`\mathrm{wt}_V(e) \le 4`$ and $`4 + 4 \lt 9`$, the radius-4 visible Hamming balls around any two single-check-bit neighbors are disjoint.

[Return to the math chapters →](../../math_details.md)
