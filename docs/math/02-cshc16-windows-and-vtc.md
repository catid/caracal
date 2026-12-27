# 2. How can a crop identify the board?

[Overview](../../math.md) · [All chapters](../../math_details.md) · [Previous · Codebook](01-d4-codebook-and-fwht.md) · [Next · Pose](03-distortion-pose-and-rig.md)

Keep just the top-left 4 × 4 body cells of GRID IDs 1383 and 2137. AND either printed word with `0x0F0F0F0F`.

Both give **`0x0F020E08`**. There's no noise to remove and no better threshold to pick.

[Look inside one of those cells](../../codec_details.md#3-how-can-a-crop-tell-you-where-it-is). The small contrasting square, or **pip**, is in a different place. This chapter explains how the reader uses it.

## Could another 4 × 4 crop do better?

Every contiguous 4 × 4 crop admits a collision between **different IDs** when only the body colors are visible. That means some ID pairs are indistinguishable in each window. Other pairs are easy to separate.

[The window test](../../tests/caracal_windows.cpp) minimizes Hamming distance over legal appearances of different IDs at each fixed placement. Keeping a patch and covering that same patch are different experiments.

To reproduce the table, build with tests enabled and OpenMP available to the C++ compiler. From the repository root, run

```sh
OMP_NUM_THREADS=4 ctest --test-dir build -R '^caracal_windows$' -V
```

| Visible body cells | Placements | Minimum distance by placement |
| --- | ---: | ---: |
| Only a 4 × 4 patch | 25 | 0 everywhere |
| Three complete rows | 6 | 2 everywhere |
| Only a 5 × 5 patch | 16 | 2–3 |
| Only a 6 × 6 patch | 9 | 6–7 |
| Everything outside a 4 × 4 hole | 25 | 10–12 |

Turning the grid gives the same strip result for three complete columns. The table assumes a known placement and perfect sampling. Finding the lattice in a photograph adds a separate source of uncertainty.

### How do we know the collisions cross ID boundaries?

Let $`E`$ be the parent code and $`S`$ the legal appearances from [Chapter 1](01-d4-codebook-and-fwht.md). For each window $`W`$, the generator rows admit a nonzero difference $`d\in E`$ whose restriction to $`W`$ is zero. This difference cannot be the all-ones word.

Translation by $`d`$ is a bijection of $`E`$. Count the legal starting words $`u`$ such that $`u\oplus d`$ is also legal.

```math
\begin{aligned}
\lvert S\cap(S\oplus d)\rvert
&\ge 2\lvert S\rvert-\lvert E\rvert\\
&=2\cdot58624-65536=51712.
\end{aligned}
```

At most 10,496 parent words can be taken to their translate by an action within their own orbit for such a difference. Subtracting leaves at least **41,216 starting words** whose partners have another ID.

This counts ordered appearances. Reversing a pair counts again.

[Lean statements 03 and 04](../../proofs/caracal_bounds/Challenge.lean) separate the counting argument from the generator, same-orbit and crop calculations. The strip distance in statement 04 concerns parent words. The C++ test additionally checks that distinct IDs attain it.

## What does CSHC-16 print in one cell?

Each cell has 16 squares. Here `+` is light, `−` is dark and `b` is the body sign.

Number the positions on the rim clockwise. One position carries `−b` and the other seven carry `b`.

```text
+ 0 1 −
7 b b 2
6 b b 3
− 5 4 +
```

The corners have the **same pattern in every cell**. At a shared vertex they form a saddle regardless of the four body signs.

GRID has 7 × 7 = 49 interior vertices. ARRAY16 has 15 × 15 = 225.

The four corners sum to zero. The rest sum to $`(4+7-1)b=10b`$. A uniform average across the whole cell retains $`10b/16`$, enough to preserve the body sign in an ideal far view.

| Encoded bit | GRID | ARRAY16 |
| --- | --- | --- |
| Body | Coarse codebook | First linear plane with position offsets |
| Two fine bits | Two `kGridFineRows` planes driven by `kD4IdU15` | Two more linear planes with offsets |
| Synchronization | Bit of `0x7a8b91494275410c` | Fourth offset plane, independent of ID |

[`micro`](../../src/caracal/code.cpp) forms $`k=4s+2p_1+p_2`$ from the sync and fine bits. For $`k=0,\ldots,7`$, [`slot(k)`](../../src/caracal/internal.hpp) gives **0, 1, 2, 3, 7, 6, 5, 4**. A half-turn moves the pip four positions around the rim, complementing all three encoded bits and leaving the body unchanged.

ARRAY16 uses a 4 × 4 restriction of each generator plane repeatedly. Position-dependent sign changes break that repetition. This lets a small patch carry both an ID and its location in the sheet.

## How much separation do the extra bits give?

Once the saddle axes and their diagonal signs are set, a half-turn remains possible. A 4 × 4 patch on a side of $`n`$ cells has $`2(n-3)^2`$ placements including that turn.

A patch contributes 16 sync bits and 48 payload bits. Compare just the sync bits across placements, the payload at a fixed placement across IDs, or all 64 bits across different placements with IDs free.

| Profile | Placements | Pairs of placements | Sync / 16 | Within placement / 48 | Across placements / 64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| GRID | 50 | 1,225 | 4 | 11 | 10 |
| ARRAY16 | 338 | 56,953 | 3 | 13 | 6 |

These are minima for the **encoded bits** in [`caracal_windows`](../../tests/caracal_windows.cpp). Moving one pip can change several encoded bits while flipping only two small squares on paper.

## How do gray values become votes?

[`readCell`](../../src/caracal/mesh.cpp) projects the 16 square centers through a candidate homography and samples bilinearly. On each axis the offsets are ⅛, ⅜, ⅝ and ⅞ of a cell. A missing sample or a range below 16 gray levels discards the cell.

With local extremes $`l,h`$ the normalized samples and signed corner contrast are

```math
z_j=\frac{2I_j-l-h}{\max(h-l,36)},\qquad
C=\frac{z_0+z_{15}-z_3-z_{12}}{4}.
```

The denominator keeps a weak shadow from becoming a full-strength vote. The reader filters simple edge steps and flags reversed saddles. Repeated lattice coordinates contribute only the highest-contrast observation.

Let $`S`$ sum the 12 noncorner samples. For a proposed sync bit $`s`$, let $`e_p`$ be the rim value at `slot(4*s + p)`. There are four choices $`p=2p_1+p_2`$.

```math
F_p=\frac{S-2e_p}{12},\qquad M(b,p)=bF_p.
```

A perfect light cell has $`S=10`$. Predicting the right pip gives $`F=1`$.

Picking any of the other three gives $`F=2/3`$. The transform can use all four scores without making an early decision about the pip.

## How can the reader test a whole ID at once?

The four-point Walsh transform $`h=H_4F`$ expresses the choice of pip as four signed terms. The matrix is its own inverse up to a factor of four.

```math
H_4=\begin{pmatrix}
 1&1&1&1\\
 1&-1&1&-1\\
 1&1&-1&-1\\
 1&-1&-1&1
\end{pmatrix}.
```

For example, the second row gives $`4F_1=h_0-h_1+h_2-h_3`$. For a pip index $`p=2p_1+p_2`$ and body sign $`b`$, the inverse transform gives

```math
\begin{aligned}
4bF_p={}&b\big(h_0+(-1)^{p_2}h_1\\
&\quad +(-1)^{p_1}h_2+(-1)^{p_1\oplus p_2}h_3\big).
\end{aligned}
```

Multiplying Walsh signs XORs their column addresses. Write $`c_0,c_1,c_2`$ for the body and two fine columns. After applying the known sign offsets, the four terms enter the large transform at

```math
c_0,\quad c_0\oplus c_2,\quad c_0\oplus c_1,\quad c_0\oplus c_1\oplus c_2.
```

**ARRAY16** needs one signed 4,096-point transform per placement. **GRID** needs eight, one per coarse coset. GRID reads only assigned entries with state 0 from `kD4Lut` because the proposed placement already specifies the orientation.

### What is rounded? Why do signed 16-bit sums suffice?

The implementation clamps $`F_p`$ to [−1, 1] and rounds each component of $`aH_4F`$ to the nearest integer. In the sharp reader, all 12 normalized inputs already lie in [−1, 1]. Write $`S=R+\sum_p e_p`$ where $`R`$ sums the other eight values.

Only the first Walsh coefficient keeps the common term $`S`$. That coefficient has numerator $`4R+2\sum_p e_p`$.

The other three have numerators $`-2(H_4 e)_j`$. Since $`\lVert H_4e\rVert_1\le 2\lVert H_4e\rVert_2=4\lVert e\rVert_2\le8`$,

```math
\lVert H_4F\rVert_1
\le\frac{4\lvert R\rvert+2\lVert H_4e\rVert_1}{12}
\le\frac{32+16}{12}=4.
```

Rounding adds at most four half-units to the sum of magnitudes. This bounds every transform intermediate, including when several cells contribute at the same address.

| Profile | Scale $`a`$ | Per cell $`4a+2`$ | Whole board |
| --- | ---: | ---: | ---: |
| GRID | 90 | 362 | 64 × 362 = 23,168 |
| ARRAY16 | 30 | 122 | 256 × 122 = 31,232 |

[Lean statements 06 and 07](../../proofs/caracal_bounds/Challenge.lean) give the integer bounds under the stated input and rounding assumptions. The resulting search is exact for these **quantized** coefficients.

## How does the reader skip placements safely?

First, enumerate translations that keep both coordinates on the board, in each of the two orientations. Checking a flattened index alone would let a point run off one row and land in the next.

For a placement $`P`$, let $`t_i`$ be cell $`i`$'s four rounded coefficients at the required sync value. Give each cell its own choice of body and pip. The best score under that relaxation is an upper bound on the score of any one ID.

```math
U(P)=\sum_i\max_p\lvert(H_4t_i)_p\rvert.
```

Next, evaluate placements in decreasing order of this sum. [`scoreCells`](../../src/caracal/mesh.cpp) stops when `ub <= next && ub < best`.

The second comparison keeps equal winners eligible for the ID tie break. A cell-by-cell relaxation can overestimate the score, but it can't hide a better one.

<details>
<summary>What do the related pruning proofs cover?</summary>

[Lean statements 10–12](../../proofs/caracal_bounds/CaracalBounds/MultiScale.lean) address two-dimensional bounds, Walsh reconstruction with a reindexed pip vector and an additive bound on remaining terms. For example, if the partial sum is 23 and the remaining terms can add at most 7, a score above 30 is impossible.

The sharp reader sorts **complete placement bounds**. The suffix argument also works for a search that checks a partial sum before visiting all cells. A rule that discards ties needs separate care if the identity of the winner matters.

</details>

## What keeps a checkerboard from winning?

Excellent saddles say little about the presence of pips. A winning placement is a proposal until the reader checks the image evidence. This is the **verify-then-commit** (VTC) decision.

| Check | What must agree? |
| --- | --- |
| Saddle support | At least six active cells and enough signed corner contrast |
| Pip and body | The pip beats its neighbors, the core and the opposite sync choice in aggregate. At least a quarter of observed cells show both a saddle and a distinct pip. |
| Stripes | A pattern explained mostly by rows or columns needs stronger evidence |
| Correlation | The winning ID approaches the independent-cell bound and beats the runner-up |
| Evidence | The combined body and pip evidence clears a threshold after search penalties |

### Which numbers does the sharp window reader use?

Cells with $`C\lt-0.20`$ are reversed saddles. Faint ones with range below 55 are dropped.

The reader can tighten a large bounding box around strong saddles and choose a board-sized region if needed. It counts reversed saddles inside the box when strictly interior or when $`C\lt-0.25`$.

Let $`n`$ count the remaining clean cells. Reject if the counted reversals exceed $`n/4`$.

Active cells have range at least 30 and $`C\ge0.05`$. Their count $`A`$ must reach 6, and $`\sum C`$ over the clean cells must reach 2.50.

Let $`z`$ be the predicted pip, $`z'`$ its opposite-sync alternative at the same fine bits and $`\bar e`$ the mean of the other seven rim values. The core sample directly behind the pip is $`z_b`$ and the four core values average to $`\bar b`$.

| Sum across clean cells | Minimum |
| --- | --- |
| Pip contrast $`\sum D_i`$, with $`D_i=b_i(\bar e_i-z_i)`$ | $`\max(4.60,0.36A)`$ |
| Sync gap $`\sum 2b_i(z'_i-z_i)`$ | $`\max(3.50,0.28A)`$ |
| Radial step $`\sum b_i(z_{b,i}-z_i)`$ | $`\max(3.20,0.30A)`$ |
| Core agreement $`\sum b_i\bar b_i`$ | $`\max(2.20,0.22A)`$ |

In at least $`\lceil n/4\rceil`$ of the **same cells**, require $`C\gt0.30`$, $`bz\lt-0.20`$ and every other body-signed rim value more than 0.20 above $`bz`$.

Divide the best and next integer scores by $`a/3`$ to obtain $`B,N`$ on the 12-sample scale. For $`L=\sqrt{\max(1,\sum z_j^2)}`$ over all noncorner samples require $`B/L\ge6.10`$ and $`(B-N)/L\ge0.72`$.

The integer winner divided by $`\max(1,U(P))`$ must reach 0.90 if mean range exceeds 195 and $`\sum C\lt0.70n`$. Otherwise the minimum is 0.74 for more than 16 cells and 0.62 for smaller windows.

The mean of the eleven body samples is $`m_i=(S_i-z_i)/11`$. The reader tries $`\beta\in\{0.5,1,1.8,3\}`$ to allow for different contrast strengths. With $`E(x)=1-\log_2(1+\exp(-2x))`$, it computes

```math
V=\max_\beta\sum_i\left[E(\beta b_i m_i)+2E(0.4\beta D_i)\right]-P-2.
```

Start $`P`$ at 17.5 for GRID or 19.5 for ARRAY16. Add one for each enabled mirror or inversion option.

The remaining two bits account for trying four scales. The sharp reader returns this value in `vtc_bits` and requires $`V\ge6.50`$.

For the stripe check, sum $`S_i`$ within each row and add the absolute row sums. Do the same for columns.

Divide the larger total by $`\max(10^{-6},\sum_i\lvert S_i\rvert)`$. A ratio above 0.93 requires $`V\ge18`$.

The [Lean bound](../../proofs/caracal_bounds/CaracalBounds/VtcH0.lean) requires a bound on the mean likelihood ratio under the null model. It checks that assumption for a fair-sign experiment. Real body and pip terms share samples, so these thresholds alone don't give a false-positive rate for photographs.

## What changes during a long exposure?

If a moving edge crosses several small squares, a single center sample can miss its pip. [The blur reader](../../src/caracal/blur.cpp) can estimate a point spread function (PSF), the image a single bright point would leave during exposure. It fits the large cell bodies before estimating the smaller pip signals.

FAR can decode the body estimates directly. GRID and ARRAY16 can use the residual after subtracting the blurred bodies. A sufficiently long estimated smear (at least 11 pixels) can trigger a second quarter-turn hypothesis because blur can reverse the apparent saddle contrast.

### How are the bodies, blur and pips separated?

The initial kernel uses the estimated direction and length. On the rectified grid its support is 11 × 11 samples. Pairing opposite positions leaves 61 independent weights including the center.

The GRID and ARRAY16 body template gives weight 1 to the core, ¾ to the rim and 0 to the fixed corners. The rim weight averages seven matches and one reversal.

FAR uses 1 throughout. Convolving one cell with the kernel yields a 14 × 14 template $`\Psi`$.

Adjacent cells shift the template by four samples. Its overlaps therefore fit in a 7 × 7 stencil $`G`$.

Correlate the observation, after removing the predicted fixed features, with each shifted template to get $`g`$. Update all body estimates simultaneously.

```math
G_{\Delta}=\langle\Psi,\mathrm{shift}_{4\Delta}\Psi\rangle,\qquad
\gamma=\frac{0.75}{\max(10^{-3},\lVert\Psi\rVert^2)}.
```

```math
b_{\mathrm{new}}=\mathrm{clip}\left(b+\gamma(g-G*b),-1.15,1.15\right).
```

Run nine Landweber updates, refit the nonnegative normalized symmetric kernel and run four more. For the pip residual, let $`T_s`$ be the kernel centered on rim position $`s`$ and $`m_s`$ its correlation with that residual. The regularized model for the eight positions is

```math
\begin{aligned}
Q_{st}&=\langle T_s,T_t\rangle,\\
\delta&=(Q+\mu I)^{-1}m,\\
\mu&=\max(10^{-4},0.14Q_{00}).
\end{aligned}
```

The implementation adds a small diagonal safeguard and has a diagonal fallback. It clips the reconstructed rim values to ±1.25 before forming and clamping the four pip scores.

The sharp-reader proof above assumes inputs bounded by ±1. Its hypotheses don't directly cover these reconstructed samples.

<details>
<summary>How can ARRAY16 score a moving sheet without drawing 4,096 images?</summary>

Another ARRAY16 path integrates contributions along a proposed exposure path. The repeating 4 × 4 generator positions supply four Walsh terms apiece. Together with a fixed term there are 65 basis functions.

Products of two Walsh signs use the XOR of their masks. That lets the reader accumulate the template sum, image–template product and squared template sum, then evaluate all IDs using three 64-bit transforms per rotation. It checks the fixed component separately and compares centered, normalized payload correlations over four rotations.

This path and the reconstructed-pip path have their own acceptance checks. After a successful decode, the reader can use the known artwork to refine alignment against a blurred prediction.

</details>

For the time and accuracy tradeoff, see the [motion experiments](../BENCHMARKS.md).

[Next · From image measurements to a pose →](03-distortion-pose-and-rig.md)
