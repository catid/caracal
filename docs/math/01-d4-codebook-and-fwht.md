# Chapter 1: The $`D_4 \times \{\pm 1\}`$ Orbit Codebook, Fast Walsh–Hadamard Decoding & Asymmetric Erasures

> **Navigation:** [5-Min Overview](../../math.md) · [Chapter Index](../../math_details.md) · [Next: Ch. 2](02-cshc16-windows-and-vtc.md)

---

## 1.1 Dihedral-Polarity Action on the `8×8` Grid

Let $`\Omega = \{0, \dots, 7\}^2`$ denote the `64` payload cells indexed in raster order $`i = x + 8 y`$ ($`0 \le i \lt 64`$). Two elementary spatial symmetries generate the `8`-element dihedral group $`D_4`$ (`src/caracal/internal.hpp`):

```math
\rho(x, y) = (7 - y,\; x) \quad (\text{clockwise } 90^\circ\text{ rotation}), \qquad \mu(x, y) = (7 - x,\; y) \quad (\text{horizontal reflection}).
```

In raster index coordinates, `rotCell8(i) = (i % 8) * 8 + 7 - (i / 8)` and `mirrorCell8(i) = i - (i % 8) + 7 - (i % 8)` satisfy $`\rho^4 = \mathrm{id}`$, $`\mu^2 = \mathrm{id}`$, and $`\rho \circ \mu = \mu \circ \rho^{-1}`$. Adjoining global contrast inversion $`-\mathrm{id} : c \mapsto -c`$ on bipolar vectors $`c \in \{+1, -1\}^{64}`$ (equivalently XOR with $`\mathbf{1}_{64} = \mathtt{0xFFFFFFFFFFFFFFFF}`$ on binary words $`w \in \mathbb{F}_2^{64}`$) yields the `16`-element direct-product symmetry group

```math
G = D_4 \times \{\pm 1\} = \bigl\{ \pm \rho^r \mu^m \;\big|\; r \in \{0, 1, 2, 3\},\; m \in \{0, 1\} \bigr\}, \qquad \lvert G \rvert = 16.
```

A fiducial dictionary is **mirror- and polarity-unambiguous** if and only if every canonical codeword $`c_i`$ belongs to a **free $`G`$-orbit** ($`\lvert G \cdot c_i \rvert = 16`$, i.e., no nontrivial rotation, mirror reflection, or contrast inversion fixes $`c_i`$) and no two canonical codewords share an orbit ($`G \cdot c_i \cap G \cdot c_j = \emptyset`$ for $`i \ne j`$). Any self-symmetric or orbit-colliding codeword would create silent pose or ID aliasing on etched metal Direct Part Marking (DPM), backlit glass, or mirrored optical relays.

---

## 1.2 The `[64, 16]` 8-Coset Semilinear Trace Code (`3,664` Orbits, $`d_{\min} = 24`$)

To combine large minimum Hamming distance with sub-microsecond soft-decision decoding, Caracal constructs a `[64, 16]` binary linear code $`\mathcal{C}_{16} \subset \mathbb{F}_2^{64}`$ (`src/caracal/d4_codebook.hpp`) partitioned into `8` unsigned cosets (`q in 0..7`, `3` coset bits + `12` Walsh bits + `1` global polarity bit = `16` bits, `65,536` codewords):

```math
\mathcal{C}_{16} = \bigsqcup_{q = 0}^{7} \Bigl( \bigl( \kappa_q \oplus \mathcal{W}_{12} \bigr) \;\sqcup\; \bigl( \overline{\kappa}_q \oplus \mathcal{W}_{12} \bigr) \Bigr),
```

where:
- $`\mathcal{W}_{12} = \{ u \cdot G_{12} \mid u \in \mathbb{F}_2^{12} \}`$ is a `[64, 12]` punctured Walsh / trace subcode whose `64` columns `kD4Col[0..63]` $`\in \{0, \dots, 4095\}`$ embed each cell $`j \in \{0, \dots, 63\}`$ into a `12`-bit frequency index, and
- $`\kappa_0, \dots, \kappa_7 \in \mathbb{F}_2^{64}`$ (`kD4Coset[0..7]`, with $`\kappa_0 = 0`$) are `8` $`D_4`$-closed coset leaders derived from semilinear $`\mathbb{F}_{2^6}`$ quadratic/trace forms, with bitwise complement $`\overline{\kappa}_q = \kappa_q \oplus \mathbf{1}_{64}`$.

Because $`\mathcal{C}_{16}`$ is closed under the entire `16`-element action of $`G = D_4 \times \{\pm 1\}`$:
- Removing the rare codewords with nontrivial $`G`$-stabilizers (`65,536 - 16 * 3,664 = 6,912` stabilized or reserved states) leaves exactly **`kD4OrbitCount = 3,664` free canonical orbits** (`58,624` active states).
- Choosing the lexicographically smallest representative in each free orbit fixes a unique canonical word `kD4Words[id]` for `id in 0..3663` and packs `(id << 4) | state` into the `64 KiB` lookup table `kD4Lut[8 * 4096]` (`0xFFFF` marking stabilized/unassigned slots).
- Across all `58,624` oriented and polarized states, the exact minimum pairwise Hamming distance is **$`d_{\min} = 24`$**, corresponding to worst-case Euclidean squared distance $`4 d_{\min} = 96`$ on unit bipolar symbols $`\{\pm 1\}^{64}`$.

---

## 1.3 Fast Walsh–Hadamard Maximum-Likelihood Decoding (`8 × 4096` FWHT)

Let $`y = (y_0, \dots, y_{63}) \in [-128, +127]^{64}`$ (`int8_t`) be the `64` locally contrast-normalized soft cell observations. Under additive white Gaussian noise, the maximum-likelihood `(id, state)` pair maximizes the inner product

```math
\langle y,\; (-1)^{\iota} (\kappa_q \oplus u G_{12}) \rangle = (-1)^{\iota} \sum_{j = 0}^{63} y_j (-1)^{\kappa_{q, j}} (-1)^{\langle u,\, \mathrm{col}(j) \rangle_2}.
```

For each coset $`q \in \{0, \dots, 7\}`$, `seedD4Coset` (`src/caracal/fwht.hpp`) initializes a sparse `4096`-entry `int16_t` buffer $`T_q[0..4095]`$ in `64` additions:

```math
T_q[\omega] = \sum_{j \,:\, \mathrm{kD4Col}[j] = \omega} (-1)^{\kappa_{q, j}}\, y_j, \qquad \omega \in \{0, \dots, 4095\}.
```

Applying the `12`-stage in-place Sylvester **Fast Walsh–Hadamard Transform** $`\widehat{T}_q = H_{4096}\, T_q`$,

```math
\widehat{T}_q[u] = \sum_{\omega = 0}^{4095} (-1)^{\langle u, \omega \rangle_2}\, T_q[\omega] = \sum_{j = 0}^{63} (-1)^{\kappa_{q, j} \oplus \langle u, \mathrm{kD4Col}[j] \rangle_2}\, y_j, \qquad u \in \{0, \dots, 4095\},
```

evaluates all `4,096` linear combinations simultaneously using `6` radix-4 stages (`6 × 1,024 = 6,144` four-point radix-4 groups, equivalent to $`12 \times 2{,}048 = 24{,}576`$ radix-2 butterfly pairs / `49,152` signed additions, `0` multiplications, `8 KiB` stack buffer). Since $`\lvert y_j \rvert \le 128`$ across `64` cells, every intermediate `int16_t` stage satisfies the exact non-overflow bound

```math
\bigl\lvert \widehat{T}_q[u] \bigr\rvert \le \sum_{j = 0}^{63} \lvert y_j \rvert \le 64 \times 128 = 8{,}192 \lt 32{,}767 = \mathtt{INT16\_MAX}.
```

For each assigned slot `packed = kD4Lut[(q << 12) | u]` (`packed != 0xFFFF`), `updateD4Top` uses $`\mathrm{sc} = \lvert \widehat{T}_q[u] \rvert`$ to score **both** normal polarity ($`\widehat{T}_q[u] \gt 0`$) and inverted polarity ($`\widehat{T}_q[u] \lt 0`$, toggling state bit `8`, with $`\widehat{T}_q[u] = 0`$ canonicalized to non-inverted `packed &= ~8u`). Ties break deterministically by **lowest `id`, then lowest `state in 0..15`**, while `next` tracks the exact maximum runner-up across all other valid orbits (sub-microsecond isolated kernel runtime on `AVX-512BW`, ~`0.20 µs` single-coset / ~`0.49 µs` full 8-coset on Threadripper PRO 9985WX).

---

## 1.4 Known `erasure_mask` Cutouts & Two-Byte Exact Asymmetric Scoring (`scoreAsymD4`)

Applications often reserve central payload cells for charging contacts, camera apertures, or vector brand emblems (`erasure_mask`, where bit index $`x + 8 y`$ is set to `1` on erased canonical cells, $`\operatorname{popcount}(\text{mask}) \le 16`$), or encounter specular glare saturating an arbitrary subset of cells ($`I \ge 246`$).

### Symmetric Mask Case
When the effective zeroed-cell mask $`M`$ is invariant under $`D_4`$ (for instance, a centered $`2 \times 2`$ hole `0x0000001818000000` leaving $`d_{\mathrm{res}} = 20`$, or a centered $`4 \times 4`$ hole `0x00003c3c3c3c0000` leaving $`d_{\mathrm{res}} = 12`$), setting $`y_j = 0`$ on $`j \in M`$ commutes with all `8` dihedral orientations, so the standard `8`-coset `FWHT` remains exact.

### Asymmetric Mask Case (`scoreAsymD4`)
When $`M`$ is not $`D_4`$-invariant (off-center emblem or partial specular glare), each dihedral orientation $`o \in \{0, \dots, 7\}`$ induces a distinct canonical-frame sample vector $`y^{(o)} \in [-128, +127]^{64}`$. Instead of executing `64` separate `4096`-point `FWHT` passes (~`110 µs` kernel time on Threadripper PRO 9985WX), Caracal lazily transposes `kD4Words[0..3663]` once per frame into `16` four-bit nibble planes `nib(g, id) = (kD4Words[id] >> (4*g)) & 0xF` inside `caracal_workspace_t` (`59.4 KiB` scratch, **`+0 B` static `.rodata`**) and applies an **exact two-byte `lo/hi` nibble-LUT decomposition** (`src/caracal/fwht.hpp`).

For each 4-cell group $`g \in \{0, \dots, 15\}`$ and 4-bit pattern $`\nu \in \{0, \dots, 15\}`$, the partial dot product is

```math
s_g(\nu) = \sum_{b = 0}^{3} (-1)^{(\nu \gg b) \mathbin{\&} 1}\, y^{(o)}_{4g + b} \in [-512,\; +512].
```

Splitting two's-complement `int16_t(s_g)` into an unsigned low byte and arithmetic-shifted signed high byte,

```math
\mathrm{lo}_g(\nu) = \mathtt{uint16\_t}(s_g) \mathbin{\&} \mathtt{0xFF} \in [0, 255], \qquad \mathrm{hi}_g(\nu) = s_g \gg 8 \in [-2, +2],
```

satisfies the exact algebraic identity $`s_g(\nu) = 256\,\mathrm{hi}_g(\nu) + \mathrm{lo}_g(\nu)`$ for every integer $`s_g`$. Summing across all `16` groups in parallel `vpshufb` / `vtbl` byte registers satisfies

```math
\sum_{g = 0}^{15} \mathrm{hi}_g(\nu_g) \in [-32,\; +32] \subset [-128,\; +127] \quad (\text{exact in }\mathtt{int8\_t}\text{ with }4\times\text{ headroom}),
```

and widening `sum_lo` in `uint16_t` (`<= 16 * 255 = 4,080`) recovers the **bit-exact** `16`-bit correlation

```math
\langle y^{(o)}, c_{\mathrm{id}} \rangle = \Bigl(\sum_{g = 0}^{15} \mathrm{hi}_g\Bigr) \cdot 256 + \sum_{g = 0}^{15} \mathrm{lo}_g \in [-8{,}192,\; +8{,}192]
```

across all `3,664 × 8 = 29,312` states (~`5.3 µs` isolated kernel runtime on Threadripper PRO 9985WX `AVX-512BW`, ~`20.6×` faster than `64×` `FWHT`, zero quantization loss, and `int`-widened magnitude `abs(int(val))` preventing `INT16_MIN` negation overflow).
