# 1. How do 64 cells identify a print and its orientation?

[Overview](../../math.md) · [All chapters](../../math_details.md) · [Next · Reading a crop](02-cshc16-windows-and-vtc.md)

A perfect upright FAR print of ID 195, sampled at ±1, scores **64**. Its closest competitor scores **16**. Each disagreement costs two points, so the nearest competitor differs in (64 − 16) / 2 = **24 cells**.

Here we'll derive the scores, explain what happens to ties and see how much of that separation survives a hole in the print. The [four-cell example](../../codec_details.md) needs no algebra.

## What counts as the same ID?

FAR and GRID share their 8 × 8 **body** colors. Read the print from the front with x increasing right and y increasing down. Bit $`j=x+8y`$ is 0 for light (+1) and 1 for dark (−1).

A clockwise turn $`\rho`$ and left-right reflection $`\mu`$ generate all eight spatial orientations of the square, the dihedral group $`D_4`$.

```math
\rho(x,y)=(7-y,x),\qquad \mu(x,y)=(7-x,y).
```

Apply the reflection first, then turn the print $`r`$ times. Inverting the contrast independently gives the 16 actions $`(-1)^a\rho^r\mu^m`$. The scorer packs the result as `state = r + 4*m + 8*a`.

All 16 appearances of one print form its **orbit**. If two of them coincided, even a perfect observation could leave the orientation ambiguous. Caracal keeps only orbits of size 16 and assigns each orbit one ID.

## Where do 3,664 IDs come from?

[The codebook](../../src/caracal/d4_codebook.hpp) contains 16 independent 64-bit rows, `kD4Rows`. XOR the rows selected by a 16-bit index to make a **parent word**. The last row is all ones, so flipping index bit 15 complements the whole word.

| Selection | Words | How to count them |
| --- | ---: | --- |
| Parent linear code | 65,536 | All row combinations |
| A nonidentity action fixes the word | 6,912 | Fewer than 16 distinct appearances |
| Usable words | 58,624 | 3,664 complete orbits |
| Entries after pairing each word with its complement | 29,312 | 8 spatial orientations per ID |

For each ID, `kD4IdU15` gives the smallest **generator index** in its orbit. `kD4Words` gives the corresponding print bits. Comparing those 64-bit integers by numerical value would choose a different convention.

<details>
<summary>How can I check the distance without comparing billions of pairs?</summary>

The difference of any two parent words is their XOR, another parent word. Count the ones in every nonzero row combination. The smallest weight gives a lower bound for any subset of the code.

| Weight | 0 | 24 | 28 | 32 | 36 | 40 | 64 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Words | 1 | 5,040 | 12,544 | 30,366 | 12,544 | 5,040 | 1 |

The opening score shows that the usable subset attains distance 24. In fact, for any parent difference $`d`$, the usable set $`S`$ and its translate $`S\oplus d`$ must intersect.

Both have more than half the parent words. [Chapter 2](02-cshc16-windows-and-vtc.md) explains what extra work it takes to require **different IDs**.

With correct cell registration and equal hard votes, $`e`$ wrong signs and $`s`$ erasures still leave the true word strictly closer whenever $`2e+s\lt24`$. With no erasures this allows 11 wrong signs. Unequal weights, the search for the square and the detector's rejection tests all lie outside that guarantee.

</details>

## Why maximize a dot product?

Let $`c_j\in\{-1,1\}`$ denote a proposed appearance. A positive sample $`y_j`$ favors light.

An erased sample is zero. The score is the total signed agreement.

```math
\begin{aligned}
C(c)&=\sum_{j=0}^{63}y_jc_j,\\
\lVert y-Ac\rVert^2&=\lVert y\rVert^2+64A^2-2A\,C(c).
\end{aligned}
```

For fixed positive contrast $`A`$ and independent equal-variance Gaussian noise, maximizing the score minimizes squared error and gives a maximum-likelihood decision. The integer scorer computes that correlation exactly for its supplied samples. Real images can have correlated blur, clipping and spatially varying contrast.

## How can one transform score 4,096 patterns?

Split the unsigned index as `k = (q << 12) | u`. The first 12 rows give a 12-bit column $`\gamma_j`$ at each cell, stored in `kD4Col`. Rows 12–14 supply one of eight starting words $`\kappa_q`$ in `kD4Coset`.

The sign at cell $`j`$ is negative when the starting bit and the binary dot product disagree. The binary dot product $`\langle u,\gamma_j\rangle_2`$ is the parity of `popcount(u & column[j])`.

```math
\begin{aligned}
w_j(q,u)&=\kappa_{q,j}\oplus\langle u,\gamma_j\rangle_2,\\
C_q(u)&=\sum_j y_j(-1)^{w_j(q,u)}.
\end{aligned}
```

For ID 195, `k = 845` and `q = 0`. The first four columns are 3834, 3076, 3653 and 404.

Their bit intersections with 845 have 3, 1, 4 and 2 ones. Odd, odd, even, even gives dark, dark, light, light.

[`seedD4Coset`](../../src/caracal/fwht.hpp) clears 4,096 entries and adds each sample at its column, with the starting sign applied. The 64 column positions are distinct.

```math
\begin{aligned}
T_q[v]&=\sum_{j\,:\,\gamma_j=v}(-1)^{\kappa_{q,j}}y_j,\\
(H_{4096}T_q)[u]&=\sum_{v=0}^{4095}(-1)^{\langle u,v\rangle_2}T_q[v]=C_q(u).
\end{aligned}
```

The fast Walsh–Hadamard transform (FWHT) evaluates this last sum by repeatedly replacing pairs $`(a,b)`$ with $`(a+b,a-b)`$. Each of 12 rounds combines entries differing in one index bit. [The scalar implementation](../../src/caracal/fwht_scalar.cpp) groups the rounds in pairs.

### How much arithmetic and how much range does this take?

Each of eight transforms takes 12 × 2,048 butterflies, or 49,152 additions and subtractions. One 4,096-entry signed 16-bit buffer takes 8,192 bytes. Seeding, table lookup and selection of the two scores are extra work.

Each intermediate is a signed sum of a subset of the original 64 samples. No sample occurs twice in one sum. This bound includes the signed-byte value −128.

```math
\lvert C_q(u)\rvert\le\sum_j\lvert y_j\rvert\le64\cdot128=8192\lt32767.
```

[How the kernels arrange those butterflies](../../simd_details.md)

## What does the runner-up mean?

Each `kD4Lut[k]` holds `(id << 4) | state` or `0xFFFF` for a discarded entry. The 32,768 two-byte entries occupy 64 KiB. For example, `kD4Lut[845] = 0x0C30` gives ID 195, state 0.

| Signed correlation | Score | Action on the stored state |
| --- | ---: | --- |
| Positive | $`C`$ | Keep it |
| Negative | $`-C`$ | Toggle bit 3 |
| Zero | 0 | Clear bit 3 |

The stored state can already contain the inversion bit. A negative correlation means **toggle** it. Each valid entry contributes one magnitude, the better of its two polarities.

Ties favor the smallest ID, then the smallest state. `next` is the largest magnitude among **other entries**.

Another orientation of the same ID can tie the winner. All-zero input returns ID 0, state 0 and `best = next = 0`.

[`caracal_score`](../../include/caracal/caracal.h) accepts all orientations and polarities. The framed detector checks the winning state against the allowed flags after scoring. A disallowed winner can cause rejection even if an allowed candidate scored well.

## What if part of the print is missing?

A glare spot belongs to the **observation**. Once a sample is erased it stays zero as the reader tests other prints.

A hole described by `erasure_mask` belongs to the **print**. It moves in the image when the paper turns.

For FAR and GRID the mask can select up to 16 body cells in canonical order. If a quarter-turn and a reflection both preserve it, the reader zeros those positions once and uses the transform above.

| Erased body cells | Mask | Minimum remaining distance |
| --- | --- | ---: |
| None | `0` | 24 |
| Center 2 × 2 | `0x0000001818000000` | 20 |
| Center 4 × 4 | `0x00003c3c3c3c0000` | 12 |

For an asymmetric cutout, [the detector](../../src/caracal/detect.cpp) turns the samples back to each of the eight print orientations and applies the same canonical mask to each copy. It scores the 3,664 printed words directly in each orientation.

On GRID, setting a nonzero mask skips the standard interior lattice search. Plan on having the frame visible for this use. An image of a [cropped unmasked marker](02-cshc16-windows-and-vtc.md) follows a different search.

### How can the direct score use small lookup tables without rounding?

Split the 64 cells into 16 groups of four. In group $`g`$, each four-bit pattern $`\nu`$ selects one of 16 possible signed sums. Let $`z`$ be the reoriented, masked observations.

```math
s_g(\nu)=\sum_{b=0}^3(-1)^{(\nu\gg b)\mathbin{\&}1}z_{4g+b},\qquad
-512\le s_g\le512.
```

One table lookup per group supplies the contribution of that group's printed pattern. The scalar path can sum these directly.

Byte-based kernels use $`h_g=\lfloor s_g/256\rfloor`$ and $`l_g=s_g-256h_g`$. For example, −7 splits into −1 and 249.

```math
\begin{gathered}
\sum_gs_g=256\sum_gh_g+\sum_gl_g,\\
-32\le\sum_gh_g\le32,\qquad 0\le\sum_gl_g\le4080.
\end{gathered}
```

The final correlation is still in [−8192, 8192]. The detector builds the grouped print table in caller workspace only when needed. [Storage and implementation](../../simd_details.md)

## Why can a high score still fail?

[The framed reader](../../src/caracal/detect.cpp) estimates black and white levels $`l,h`$ and samples a brightness $`z`$ in each cell. The linear path maps the midpoint to zero and, for a range of at least 20, the two levels to ±120.

```math
y=\operatorname{clip}\left(
\operatorname{round}\frac{120(2z-l-h)}{\max(20,h-l)},-127,127
\right).
```

Other passes can use a logarithmic response to handle shadows. Saturated samples at 246 or above are skipped. This sampling step limits the negative value to −127 even though the standalone scorer also accepts −128.

Write $`N=\sum_j y_j^2`$ for the energy. The reader tests it before scoring and recomputes it after applying any print mask in the winning orientation. The table gives the initial energy floor and the normalized score checks.

| Minimum | Ordinary | Small |
| --- | ---: | ---: |
| $`N`$ | 65,000 | 6,500 |
| $`\mathrm{best}/\sqrt{N}`$ | 4.55 | 4.60 |
| $`(\mathrm{best}-\mathrm{next})/\sqrt{N}`$ | 0.85 | 0.28 |

The [worked example](../../codec_details.md) gives $`N=6^2+7^2+1^2+4^2+60\cdot4^2=1062`$. Its normalized score is 7.86 and its normalized lead is 5.58. Both look excellent, but the energy fails **both** floors.

Small candidates can undergo further filtering. For example, the mean-subtracted passes require at least 7,500 energy after filtering.

The detector also checks border support and accumulates evidence for the predicted signs. On ordinary candidates a pattern of independently light or dark rows or columns must score strictly worse. A barcode can have strong contrast and still fail this comparison.

The evidence function, shared with the [interior reader](02-cshc16-windows-and-vtc.md), gives zero for a missing vote and approaches one bit for a strong match.

```math
E(x)=1-\log_2(1+\exp(-2x)).
```

The framed reader tries $`\beta\in\{0.5,1,2,4,8\}`$, sums $`E(8\beta y_j c_j/\sqrt{N})`$ using the aligned print signs, takes the maximum and subtracts $`14+\log_2 5`$ bits plus one per enabled mirror or inversion option. Further checks depend on size, border, geometry and contradictory contrast.

`vtc_bits` is a decision statistic. It has no universal conversion to a false-positive probability.

[Next · Why an interior crop needs more than body colors →](02-cshc16-windows-and-vtc.md)
