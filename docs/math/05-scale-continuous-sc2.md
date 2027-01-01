# 5. How does SC2 locate the same pad from far away and up close?

[Overview](../../math.md) · [All chapters](../../math_details.md) · [Calibration](04-calibration-handeye-and-lean4.md) · [Descent tests](../DRONE_LANDING_SHOOTOUT.md) · [Next · Data tags](06-printable-data-tags.md)

Suppose you see nine bullseyes with these **address** and **data** dot positions. Number the eight possible directions of each dot from 0 to 7. For this example the patch is upright.

```text
Address       Data          XOR
1 4 6         1 0 4         0 4 2
6 1 6         1 4 0         7 5 6
2 2 7         3 1 7         1 3 0
```

The address patch starts at **(30, 30)** in the medium field. The center cell contributes `1 ⊕ 4 = 5`. Reading the XOR results across the rows gives the nine symbols of **ID 195**.

That's enough to decode the ideal, aligned symbols by hand. The image reader also has to infer the axes, compare neighboring patches and fit the geometry.

A complete patch can pass the address vote by itself. The ID and geometry still have to agree.

## What actually gets printed?

Take the nominal side $`S`$ as one unit. In the front view let $`u,v`$ increase right and down from the center. Define $`m=\max(\lvert u\rvert,\lvert v\rvert)`$ and $`r=\sqrt{u^2+v^2}`$.

| Feature | Location in side units | Information |
| --- | --- | --- |
| Light outer rim | $`0.496\lt m\le0.5`$ | Clearance to the nominal edge |
| Dark square | $`0.442\lt m\le0.496`$ | A large, simple contour |
| Light gap | $`0.436\lt m\le0.442`$ | Separates border and tiles |
| Frame tiles | 32 selected cells of an 8 × 8 grid inside $`m\le0.436`$ | 8 sync bits and 24 coded bits |
| Four rings | Reference radii 0.2960, 0.2108, 0.1501, 0.1069 | Geometry plus repeated ID symbols |
| Medium field | Pitch 0.00825, outer limit 0.0785 | Address and ID |
| Fine field | Pitch 0.00075, outer limit 0.0765 | Address and ID in gaps between medium features |

A projected side of $`w`$ pixels gives a local front-facing pitch of $`0.00825w`$ or $`0.00075w`$ pixels. The ratio is 11. Tilt changes both the pitch and its direction across the image.

**Scale-continuous** describes the shared coordinates. A feature measured on any of these patterns tells you something about the same pad center and pose. Coverage depends on resolution, which portion is visible and whether the printer reproduced the features.

<details>
<summary>Why might the center of my SVG differ from a grayscale render?</summary>

The [SVG writer](../../src/caracal_sc2.cpp) uses the requested physical side. It requires an address dot diameter of at least 0.10 mm before drawing a field. For pitch $`p`$ the diameter is $`0.108pS`$.

The first whole-millimeter sides that qualify are 113 mm and 1,235 mm. A 450 mm marker has the medium field.

A 4 m marker has both. The ring dots have their own 0.04 mm diameter cutoff.

`caracal_ink` samples the ideal binary design at a point without knowing the print size. `caracal_render_gray` takes 4 × 4 subpixel samples and can substitute average ink coverage when the pixel width exceeds 0.48 times a field's pitch. Neither reproduces the physical SVG cutoffs.

[Choose a pad and print it at scale](../../targets/README.md)

</details>

## How does the frame identify a small pad?

The outer dark square spans $`0.992S`$. Inside it, the tile grid has pitch 0.109. A dark tile fills the central 88% of that width in each direction.

In [`kCells32`](../../src/caracal_sc2_tables.hpp) the first eight tiles sit near the side midpoints. The remaining 24 form four groups of six near the corners. Bit 1 means dark.

The first byte is always `0x35`.

The ID occupies 12 bits. The extended binary Golay code makes 24 bits with minimum distance 8. A fixed XOR changes the printed patterns while preserving that distance at a common orientation.

```text
frame = 0x35 | ((encode_golay24(id) ^ 0x0E42D1) << 8)
ID 195 → 0x085D1A35
```

<details>
<summary>What does the frame reader require beyond the code distance?</summary>

The encoder shifts the ID left by 11 bits, divides over the binary field by the polynomial represented by `0xC75` and appends the 11-bit remainder. Bit 23 makes the parity even.

For a proposed quadrilateral, the reader measures tile contrasts and uses three byte tables for the payload score. It compares the four rotations and checks the strongest reflected alternative. A reflected score at least 93% of the best ordinary score rejects that candidate in the current image pass.

An active tile has absolute normalized response at least 0.12. The reader needs at least 20 active tiles, including at least five active sync tiles with **no sync errors**. It also requires support for both dark and light.

| Active tiles | Maximum hard disagreements | Minimum best-to-second score ratio |
| --- | ---: | ---: |
| 20–24 | 0 | 1.35 |
| 25–32 | 2 | 1.30 |

The winning score must exceed 11.5. These image checks are stricter than a nearest-codeword decision on a fully observed, aligned 24-bit word.

</details>

## How do the dots carry the same ID?

Split the ID into four three-bit chunks $`m_0,\ldots,m_3`$, least significant first. Use the eight-element field with addition by XOR and multiplication reduced by $`X^3+X+1`$. Let $`\alpha`$ be the element represented by 2.

```math
\begin{aligned}
P(z)&=m_0+m_1 z+m_2 z^2+m_3 z^3,\\
c&=(P(1),P(\alpha),\ldots,P(\alpha^6),m_0,m_3).
\end{aligned}
```

For 195 the chunks are (3, 0, 3, 0). So $`P(1)=3\oplus3=0`$ and $`P(\alpha)=3\oplus7=4`$. Those are the first two XOR results in the opening example.

Two distinct polynomials of degree at most three agree at no more than three of the nine positions, counting $`m_3`$ as the value at infinity. Equal leading coefficients leave a difference of degree at most two. This gives the extended Reed–Solomon code with **distance 6 in symbols**.

### What do the four rings add?

Each ring has **18 reference dots** at fixed, uneven angles and **18 data dots**. Reference dots have radius $`0.038R`$ and data dots $`0.034R`$ for ring radius $`R`$. The reference pattern helps establish orientation and tilt.

The data positions divide the circle into 18 sectors of 20°. Each sector has two possible radii, $`0.78R`$ and $`0.88R`$, and four angular offsets, 4°, 8°, 12° and 16°. The eight combinations represent a symbol.

For ring $`j`$ and sector $`k`$, both zero-based, the printed position is

```math
b=(k+3j)\bmod 9,\qquad
s_{jk}=c_b\oplus W_{jk}.
```

The known mask $`W`$ is `ring_wh` in the [tables](../../src/caracal_sc2_tables.hpp). Each symbol appears twice per ring.

For ring 0, sector 0 on ID 195, the mask is 1 and $`c_0=0`$. Position 1 places the dot at 8° and $`0.78R`$.

#### How does the reader recognize a tilted ring?

A circle on a tilted plane usually looks like an ellipse. Equal angular spacing in the print wouldn't give equal spacing in the image. The reader fits candidate ellipses and compares projective cross-ratios for five points.

For image points $`p_0,\ldots,p_4`$, let $`[ijk]`$ be the signed double area of their triangle. The function `conic_5pt_cr` uses

```math
\frac{[013][024]}{[023][014]}.
```

Each point appears with equal multiplicity above and below, so the projective scale factors cancel for nondegenerate data. The reader compares two such ratios with a table of 72 five-dot arcs. Surviving hypotheses have to predict additional dots and decode the ID.

## How does a close view find its address?

Both fields use a bullseye and two dots per surviving cell. Distances in this table are fractions of that field's pitch.

| Feature | Distance from cell center | Radius |
| --- | --- | --- |
| Dark core | 0 | 0.065 |
| Dark annulus | Centered | Inner 0.112, outer 0.158 |
| Address dot | 0.296 | 0.054 |
| Data dot | 0.405 | 0.056 |

Address directions start on +x in 45° steps toward +y. Data directions have an additional 11.25° offset. Number the eight positions separately for each dot, starting at zero.

For a field with side count $`n`$ and pitch $`p`$, cell $`(i,j)`$ is centered at

```math
(u,v)=p\left(i+\tfrac12-\tfrac n2,\ j+\tfrac12-\tfrac n2\right).
```

The medium array uses $`n=64`$ and the fine array $`n=256`$. The print keeps cells only if $`r+0.47p`$ fits inside the field's outer limit. It also omits a fine cell if any of its three features comes within the sum of the two feature radii plus 0.14 fine pitches of a medium feature.

The **address coordinates** are $`(x,y)=(i,j)`$ for medium and $`(64+i,j)`$ for fine. The offset tells the two pitches apart. The data position $`D`$ combines the address $`A`$ with one ID symbol.

```math
b=(x\bmod3)+3(y\bmod3),\qquad D=A(x,y)\oplus c_b.
```

This explains why the top-left entry in the example was symbol 0. Both coordinates are multiples of three. Moving the patch by one cell changes the order in which you recover the nine symbols.

### Where does (30, 30) come from?

The compile-time tables use two sequences over the same eight-element field. Both start with (1, 0, 0). For $`t\ge3`$,

```math
U_t=U_{t-1}+\alpha U_{t-3},\qquad
V_t=V_{t-2}+\alpha V_{t-3}.
```

The coefficients selected by the table builder give

```math
\begin{aligned}
a&=(x+y)\bmod511,\\
b'&=(x+3y)\bmod511,\\
A(x,y)&=U_a+\alpha V_{b'}.
\end{aligned}
```

Each recurrence visits all 511 nonzero triples before repeating. A 3 × 3 patch is a linear function of the two starting triples, six field values in all. Three parity checks provide a syndrome.

A complete patch can correct one bad symbol. Separate solvers handle one or two known erasures.

After correction, six pivot symbols recover the two triples. The inverse tables give their sequence indices $`a,b'`$. For the example they're 60 and 120.

Since $`2\cdot256\equiv1\pmod{511}`$, the coordinate inverse is

```math
\begin{aligned}
x&=256(3a-b')\bmod511,\\
y&=256(b'-a)\bmod511.
\end{aligned}
```

Both answers are 30. This inverse assumes the patch is already oriented. The image search tries four rotations and rotates the dot directions too.

### How many votes are enough?

Each legal patch votes for a field, a common origin and a rotation. A patch with zero or one missing cell adds **two**. A patch missing two adds **one**.

The winning weight must reach two. Overlapping patches share observations.

The reader then checks at least six agreeing addresses and at least 70% agreement. For the ID, both rings and bullseyes accumulate evidence $`L_{bs}`$ for each of eight symbols at nine positions. They compare all 4,096 possible IDs.

```math
T(i)=\sum_{b=0}^8 L_{b,c_b(i)}.
```

The shared decoder requires at least seven observations, enough distinct active coordinates, a score of at least 8 and a lead over the second ID. It separately checks hard votes. The address check alone can't accept an ID.

For example, with ten bullseyes in the proposed field, at least seven addresses must match. At least eight symbol positions must be active and **all ten** hard data votes must agree with the winning ID. With fifteen bullseyes the hard-vote minimum is eleven.

<details>
<summary>How does the bullseye decision differ from a single ring?</summary>

A coordinate is active when its best and worst symbol scores differ by at least 0.75. The decoder also requires at least 7.5 total positive evidence. Coherence is the winner divided by that total.

| Search without a seed | Minimum active | Minimum lead | Minimum coherence |
| --- | ---: | ---: | ---: |
| Bullseyes | 8 for at least 10 observations, else 7 | 5.5 | 0.61 |
| Several rings | 7 | 5.5 | 0.61 |
| One resolved ring | 8 for fewer than 13 observations, else 7 | 11.2 | 0.67 |
| One distant ring with at least 11 primaries and projected outer radius at most 39 px | 7 | 4.6 | 0.54 |

At seven or fewer active coordinates the floors rise to at least 5.2 for the lead and 0.62 for coherence. The lead must also reach 27% of the best score, or 22% in the distant single-ring case. A seed-assisted ring search has its own parameters.

</details>

## What if the pad center is behind the camera?

A tilted plane can cross the camera plane outside the image. An observed patch can be in front of the lens even when the origin of the pad has negative camera Z.

[The planar initializer](../../src/caracal_sc2.cpp) centers the fit on the mean **visible** coordinates $`(\bar u,\bar v)`$. It estimates a homography, removes the pinhole intrinsics and orthogonalizes the first two directions. Once the visible center has translation $`t_v`$, the full pad center has translation

```math
t=t_v-R\begin{pmatrix}S\bar u\\S\bar v\\0\end{pmatrix}.
```

The local pose fit tests the depth of each observed point. A seed also retains the physical depth row of the projection. Dividing that row by the pad center depth before testing visibility could reverse its sign.

### Why correct the center of a circular dot?

Perspective maps a disk to an ellipse. The ellipse's brightness centroid can be offset from the projection of the disk center. The bias matters when the camera is close and the pad is tilted.

#### How does the pinhole correction work?

The reader measures a contrast-weighted centroid $`q=(u_m,v_m)^\mathsf{T}`$ inside a tapered elliptical window. Let $`J`$ be the local Jacobian of the pad-to-image homography and $`(a,b,c)`$ the last row of its adjugate. For effective disk radius $`r_d`$ in pad units, the correction uses

```math
C=\frac{r_d^2}{4}JJ^\mathsf{T},\qquad
q_{\mathrm{corr}}=q-\frac{4C(a,b)^\mathsf{T}}{a u_m+b v_m+c}.
```

A near-zero or nonfinite denominator skips this adjustment. A bullseye uses an effective radius of about 0.17047 pitches for this calculation. Its printed outer radius is 0.158 pitches.

The reader can repeat correspondence refinement twice. A new fit needs at least eight measured points and at most 1.25 px RMS reprojection error. When extracting points directly on a distorted image, the code uses a separate local centroid measurement around the distorted prediction.

## Which result does the API return?

Within one image pass, the reader tries a seed if provided, then the rings, the bullseyes and finally the frame until one succeeds. Optional passes try a horizontal reflection, inversion and both when allowed. [`caracal_detect`](../../src/caracal/api.cpp) can suppress a found quadrilateral and search again if capacity remains.

| Observation | `tier` | Value shared by `margin`, `confidence` and `vtc_bits` |
| --- | ---: | --- |
| Frame | 1 | Ten times the winning score ratio |
| Rings | 1 | Winning ID score minus second score |
| Medium bullseyes | 2 | Winning ID score minus second score |
| Fine bullseyes | 3 | Winning ID score minus second score |

These values have different scales. Tier 1 alone doesn't distinguish the frame from rings. Use the ID, geometry and pose flags to evaluate a read.

Up to 225 image points are kept in `mesh_xy`. When pose is requested the API passes the correspondences to the [rig solver](03-distortion-pose-and-rig.md) as one identity-mounted marker. Check `pose_valid` before using the output.

A far-off corner can be an extreme extrapolation. [Extract measured points](../USAGE.md) for calibration.

## What do the proofs and tests establish?

The [Lean statements](../../proofs/caracal_bounds/README.md) distinguish mathematical designs from the physical layout. Statement 15 considers an oriented 512 × 512 construction. Statement 16 studies a 16-ring model.

The printed SC2 uses period 511 and four rings.

Statement 17 includes a counting limit. A nine-symbol alphabet-8 window has $`8^9=134217728`$ possible words. A ball of radius two contains $`1+9\cdot7+36\cdot7^2=1828`$ words.

With $`4\cdot256^2=262144`$ oriented positions, that many disjoint balls cannot fit. A code of that size can't correct every pair of symbol errors in a single patch.

The [executable tests](../../tests/test_caracal_sc2.cpp) use the actual tables, generated images and public API. See [which descent trials passed and where two missed](../DRONE_LANDING_SHOOTOUT.md).

[Return to the chapter index →](../../math_details.md)
