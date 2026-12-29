# Caracal 1.0 · SIMD architecture and kernel design

## SIMD architecture and kernel design

Caracal 1.0 isolates every architecture-specialized vector kernel into dedicated per-ISA translation units (`-fno-exceptions -fno-rtti -fno-lto`, `-ffp-contract=off` on photometry and geometry units, `0 B` `.bss`, `0` baseline ISA leaks, `0` weak text COMDATs, `0` `%zmm` or ARM64 `Q`-register hot-loop spills, per-function stack `≤ 12,288 B`) behind runtime `CPUID` + `XGETBV` and platform capability dispatch ([`caracal_active_backend`](src/caracal/code.cpp#L85-L128)). Across native shared/static builds (`x86-64` SSE2 baseline + `AVX2` + `AVX-512BW`, baseline `ARMv8.0-A` NEON `+simd+nocrypto`) and `0`-import freestanding WebAssembly modules (`caracal_simd128.wasm` and `caracal_scalar.wasm`, each exporting the exact [`43` `CARACAL_1.0` C99 symbols](src/caracal.exports)), every backend executes bit-identical integer scoring and trellis algebra.

### Per-TU vector kernel inventory across all six marker families

| Subsystem & Hot Operation | x86-64 Baseline (`SSE2`) | `AVX2` (`256-bit`) | `AVX-512BW` (`512-bit`, `F+BW+VL`) | `ARMv8.0-A` NEON (`128-bit`) | Freestanding `WASM32 SIMD128` (`128-bit`, `0` relaxed-SIMD) | Primary Translation Units |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **1. Frame & Lattice Image Front-End** (`4×4` tile min/max/clip, scanline run skip, `30`-px flat saddle strip skip, `4×4` gradient tensor, subcell bilinear read) | `16×u8` `_mm_min_epu8` / `_mm_sad_epu8` / `_mm_movemask_epi8` | Inherits SSE2 baseline image loops | Inherits SSE2 baseline image loops | `vminvq_u8`, `vabdq_u8`, widening `vmull_s16` / `vmlal_s16` | `wasm_edges_4x4_mask`, `wasm_skip_{ge,lt}_u8`, `wasm_tile_grad_tensor`, `wasm_fine_saddle_mask8`, `f64x2` `wasm_read_cell_16` | [`detect.cpp`](src/caracal/detect.cpp), [`mesh.cpp`](src/caracal/mesh.cpp), [`fwht_wasm_simd128.cpp#L227-L600`](src/caracal/fwht_wasm_simd128.cpp#L227-L600) |
| **2. D4 4,096-Point `int16_t` FWHT** (`FAR` / `GRID` 8-coset coarse scorer, `ARRAY16` signed window, `GRID` raw window) | Scalar 6-pass radix-4 reference ([`fwht_scalar.cpp`](src/caracal/fwht_scalar.cpp#L5-L75)) | `16×i16` fused 64-entry block seed + 3 radix-4 passes (`64 / 256 / 1024`) + runner-up mask reduction | `32×i16` (`2` `zmm` per 64-block, `__mmask32` sign blend) + 3 radix-4 passes + `cmax` early coset skip | `8×i16` (`8` `q` rows per 64-block) + 3 radix-4 passes ([`fwht_neon.cpp#L48-L214`](src/caracal/fwht_neon.cpp#L48-L214)) | `8×i16` `v128_t` 64-block seed + 3 radix-4 passes ([`fwht_wasm_simd128.cpp#L58-L225`](src/caracal/fwht_wasm_simd128.cpp#L58-L225)) | [`fwht_simd.hpp`](src/caracal/fwht_simd.hpp), [`fwht_avx2.cpp`](src/caracal/fwht_avx2.cpp), [`fwht_avx512.cpp`](src/caracal/fwht_avx512.cpp), [`fwht_neon.cpp`](src/caracal/fwht_neon.cpp) |
| **3. Asymmetric-Mask Hi/Lo Byte-Shuffle Correlator** (`3,664` IDs × 16 4-cell nibble LUTs, exact `[-8192, +8192]` `int16_t` sum) | Scalar 16-group `int16_t` table sum | `32` IDs/iter via dual `vpshufb` (`lo` `u8`, `hi` `i8`) + even/odd widening accumulate | `64` IDs/iter via 512-bit `vpshufb` across `3,712`-padded transposed dictionary (`60,032 B` workspace) | `16` IDs/iter via `vqtbl1q_u8` (`lo` / `hi`) + `vaddw_u8` / `vaddw_s8` | `16` IDs/iter via `wasm_i8x16_swizzle` + widening `u16x8` / `i16x8` accumulators | [`code.cpp#L159-L210`](src/caracal/code.cpp#L159-L210), [`fwht_avx2.cpp#L20-L96`](src/caracal/fwht_avx2.cpp#L20-L96), [`fwht_avx512.cpp#L20-L90`](src/caracal/fwht_avx512.cpp#L20-L90), [`fwht_neon.cpp#L216-L318`](src/caracal/fwht_neon.cpp#L216-L318) |
| **4. `CARACAL_XR_ANCHOR` `ZTCC-32` Trellis & Visible Distance** (`60`-clock 32-state `int16_t` ACS + `160`-bit masked disagreement count/weight) | Scalar 32-state `tick` & bit loop ([`xr_scalar.cpp`](src/caracal_xr/xr_scalar.cpp)) | `2×ymm` (`16×i16` each) shift/pack/permute ACS; `vpshufb` bit-expand + `vpsadbw` distance | Single `zmm` (`32×i16`) `vpermi2w` even/odd ACS; direct `__mmask64` bitmask blend + `vpsadbw` distance | `4×int16x8_t` `vuzp1q_s16` / `vuzp2q_s16` ACS ([`forward128.hpp`](src/caracal_xr/forward128.hpp)); `vcntq_u8` + `vpaddlq_u8` distance | `4×v128_t` `i16x8` shuffle ACS ([`forward128.hpp`](src/caracal_xr/forward128.hpp)); byte popcount + pairwise widening distance | [`xr_avx512.cpp`](src/caracal_xr/xr_avx512.cpp), [`xr_avx2.cpp`](src/caracal_xr/xr_avx2.cpp), [`xr_neon.cpp`](src/caracal_xr/xr_neon.cpp), [`xr_wasm_simd128.cpp`](src/caracal_xr/xr_wasm_simd128.cpp) |
| **5. `CARACAL_DATA_16B/32B/64B` Glare & `32 KiB` L1 Zero-Tail Trellis + `IDA*`** (privately embedded [`Bobcat 1.0`](https://github.com/catid/bobcat), `-DBOBCAT_SLIM_ZT=ON`, hidden visibility) | Scalar `int8_t` clamp + Batcher `14×8` sort + Griewank L1 `v = 11` trellis | `32×i8` `vpsubsb` `0x80`-biased half-gaps, `64`-bit permute + `vpshufb` syndrome `IDA*`, AVX2 `quads224` conditioner | `64×i8` `vpsubsb` half-gaps (`32` vectors/tick at `v = 11`), `vpermi2q` + `vpshufb` `32/64/128`-syndrome min-plus DP, AVX-512BW `quads224` | `16×i8` `vqsubq_s8` half-gaps + `vqtbl1q_u8` nibble-XOR syndrome DP + NEON `quads224` (`0` Crypto/DotProd/SVE) | `16×i8` `wasm_i8x16_sub_sat` half-gaps + `wasm_i8x16_swizzle` syndrome DP + SIMD128 `quads224` | [`data_api.cpp#L85-L98`](src/caracal_data/data_api.cpp#L85-L98), [`data_vision.cpp#L1127-L1169`](src/caracal_data/data_vision.cpp#L1127-L1169), `bobcat::fec` (`BOBCAT_SLIM_ZT`) |

### Key vectorization invariants and binary audit gates

- **Zero-Spill Narrow-Integer Formulations:** Coarse D4 FWHT stages stay in `int16_t` (`≤ 8,192` magnitude), asymmetric 4-cell dictionary lookups split `[-512, +512]` sums into exact `hi`/`lo` byte tables widened cleanly after `vpshufb` / `vqtbl1q_u8` / `i8x16.swizzle`, `CARACAL_XR_ANCHOR` bounds all 32 trellis state metrics within `160 × 63 = 10,080 < 32,767` (`1` `zmm` register for the entire 32-state column!), and `CARACAL_DATA_*` delegates to `Bobcat 1.0`'s `0x80`-biased `int8_t` half-gap and bit-sliced 64-candidate L1 Griewank replay inside `32,768 B` of `caracal_data_workspace_size`.
- **Mechanical ELF & WASM Verification ([`tests/audit_caracal.py`](tests/audit_caracal.py)):** Every CI and release build inspects compiled object files and linked shared/static/WASM binaries (`libcaracal.so`, `_libcaracal*.so`, `caracal_simd128.wasm`, `caracal_scalar.wasm`) to enforce: (1) `43/43` `CARACAL_1.0` exports with `local: *;` hiding all internal C++ and embedded `bobcat_*` symbols, (2) `0` AVX/AVX-512/SVE/Crypto/relaxed-SIMD leaks into baseline or scalar units, (3) `0` weak text COMDAT symbols in specialized AVX units, (4) `0` `%zmm` or ARM64 NEON `Q`-register stack spills in hot kernels, (5) `0 B` `.bss` and `0` hot-path heap allocations (`--wrap=malloc/calloc/realloc/aligned_alloc`), (6) `PT_LOAD ≥ 16 KiB` on x86-64 and `64 KiB` on AArch64, and (7) per-function stack usage `≤ 12,288 B`.

The sections below walk through the same mechanics step by step with small numerical examples; skip them if the summary above is already clear.

---

## Walkthrough: where SIMD helps Caracal

A camera row contains 16 consecutive pixels of value 235. The contour search wants the first pixel below 64. Can it skip all 16 in one step?

**Yes.** A single comparison on a 128-bit register can rule out all 16 bytes. If the next group starts with `235 235 12 12 …`, the first dark pixel is two places into that group.

This is **single instruction, multiple data** (SIMD). Caracal also uses vectors to score thousands of patterns.

**`cfg.backend` selects the scorer, the [monochrome XR decoder kernels](#how-does-simd-decode-monochrome-xr) or the [optical data-tag FEC kernels](#how-does-simd-accelerate-printable-data-tags).** The target and build flags determine which image loops use vectors.

[Scalar walkthrough](codec_details.md) · [Math overview](math.md) · [Measurements](docs/BENCHMARKS.md) · [C API](include/caracal/caracal.h)

## 1. Which parts of a frame use vectors?

These are the explicit vector paths in [detect.cpp](src/caracal/detect.cpp), [mesh.cpp](src/caracal/mesh.cpp), the [WebAssembly scorer](src/caracal/fwht_wasm_simd128.cpp) and the [XR decoder](src/caracal_xr/). The compiler can also vectorize ordinary C++ loops.

| Work | x86-64 (GCC or Clang) | AArch64 | WebAssembly SIMD128 |
| --- | --- | --- | --- |
| Tile extrema, clipping counts and row thresholds | SSE2 | NEON | 16-byte comparisons and reductions |
| Collect candidate edges | SSE2 rejects empty patches | NEON rejects empty patches | 16-pixel edge mask |
| Accumulate a tile's gradient products | Common C++ loop | Widening multiply-adds | Pairwise dot products |
| Find saddle candidates | SSE2 | NEON | Eight positions per mask |
| Project and interpolate a cell's 16 samples | Common C++ loop | Common C++ loop | Two positions per `f64x2` vector |
| Walsh transforms and masked codeword scores | Scalar, AVX2 or AVX-512BW | Scalar or NEON | Scalar or SIMD128 |
| XR Anchor Viterbi states and distance sums | Scalar, AVX2 or AVX-512BW | Scalar or NEON | Scalar or SIMD128 |
| Data-tag 2 × 2 glare filter and L1 Zero-Tail trellis (`Bobcat 1.0`) | Scalar, AVX2 or AVX-512BW | Scalar or NEON | Scalar or SIMD128 |

The frame and lattice searches use different subsets of this work. FAR and GRID can start from a quadrilateral.

GRID and ARRAY16 can start from interior crossings. [SC2](src/caracal_sc2.cpp) has its own ring, bullseye and square searches and doesn't call the Walsh scorer.

### How do pixels turn into a quadrilateral?

On the first segmentation pass, four loads of 16 bytes cover **four adjacent 4 × 4 tiles**. Minima and maxima down the columns, then across groups of four columns, give a contrast range for each tile. Seven or more samples at or above 246 mark a tile as saturated for this pass.

This lets the search keep connected pieces of a frame across glare. The contour search can also run through bright pixels in a special bridging pass. Unsaturated run endpoints supply the outline.

For a candidate patch, SSE2 and NEON can reject all 16 pixels when none is dark enough. The WebAssembly helper `wasm_edges_4x4_mask` also compares each dark pixel with neighbors two pixels left, right, above and below. Each set bit identifies one candidate edge point.

**The hull and quadrilateral fit still use point geometry.** The code sorts the surviving points, builds a convex hull and looks for a large quadrilateral. The subsequent line searches sample across each edge to refine it.

<details>
<summary>How does each machine skip the 16 bright pixels?</summary>

In the ordinary run search, SSE2 tests `min(pixel, threshold) == threshold` in unsigned bytes. A 16-bit mask of `0xffff` means every pixel is bright enough.

NEON checks the minimum byte of the vector. Both can step through a mixed group one pixel at a time.

WebAssembly makes a bit mask of the dark pixels. With a nonzero mask, counting trailing zeros gives the first dark position.

The reverse test finds the end of the run. Short tails use individual reads. Flipped, inverted and bridging views have separate conditions for using these loops.

</details>

### How does the reader tell a corner from a line?

A straight edge has strong gradients in one direction. A corner has gradients in two. For horizontal and vertical central differences `u` and `v` in a 4 × 4 tile, `peaks` accumulates three sums.

```text
a = sum(u²)      b = sum(v²)      c = sum(u·v)
energy = (a·b − c²) / (a + b + 1)
```

When all gradients are parallel, the numerator vanishes. NEON widens the products to 32 bits.

WebAssembly takes dot products of pairs of signed 16-bit differences. The common code takes the integer part of the energy and uses nearby responses to estimate a location.

The lattice search tests a different pattern. Its fine filter compares opposite diagonals and compares horizontal with vertical neighbors. A sum of absolute differences above 153 sends a location on for closer inspection.

The coarse filter compares opposing pairs farther apart. A passing location is only a proposal.

<details>
<summary>Why can the SSE2 filter skip 30 positions on a flat patch?</summary>

Look at a 32 × 3 strip. If every pixel has the same upper five bits, the largest intensity difference is 31. Each of the two tests compares two sums of two pixels, so each difference is at most 62.

Even together they contribute at most 124, short of the 154 needed to pass. The strip covers the neighborhoods of 30 possible centers. The filter can advance by 30 and leave the last column available for the next test.

</details>

### What does bilinear sampling cost?

Consider one projected point a quarter of a pixel to the right and halfway down this patch.

```text
 20   60      top     20 + 0.25 × (60 − 20)  = 30
100  140      bottom 100 + 0.25 × (140 − 100) = 110
              result  30 + 0.50 × (110 − 30)  = 70
```

For an ordinary unflipped, uninverted view, `wasm_read_cell_16` projects pairs of subcell centers through the homography and checks that all four neighbors of each point are available. The addresses can be unrelated. It fetches their bytes separately, then interpolates both positions together.

This optimization applies to `readCell`. Full-frame lens rectification in [api.cpp](src/caracal/api.cpp) uses the common [image sampler](src/caracal/internal.hpp).

## 2. How do 64 measurements score thousands of markers?

Use the [four measurements from the worked example](codec_details.md). A Walsh butterfly replaces `a, b` with `a + b, a − b`. Two stages give four correlations.

```text
Input              −6    −7    −1     4
Pair neighbors    −13     1     3    −5
Pair two apart    −10    −4   −16     6
```

The −16 is the score for `+ + − −`. Reverse that template's polarity and the score becomes +16.

This four-point transform illustrates the arithmetic. The actual coarse scorer places the measurements at [12-bit column indices](docs/math/01-d4-codebook-and-fwht.md) and performs eight 4,096-point transforms.

| Scorer | Signed 16-bit lanes | IDs per masked byte lookup group | Source |
| --- | ---: | ---: | --- |
| Scalar | 1 | 1 | [Reference loops](src/caracal/fwht_scalar.cpp) |
| AVX2 | 16 | 32 | [AVX2](src/caracal/fwht_avx2.cpp) |
| AVX-512BW | 32 | 64 | [AVX-512BW](src/caracal/fwht_avx512.cpp) |
| NEON | 8 | 16 | [NEON](src/caracal/fwht_neon.cpp) |
| WebAssembly SIMD128 | 8 | 16 | [SIMD128](src/caracal/fwht_wasm_simd128.cpp) |

### Why are there three ways to call the transform?

- **Coarse FAR or GRID.** `caracal_score` takes 64 signed bytes. Each of eight groups of templates, called cosets, has its own input sign changes. The largest valid magnitudes across all groups determine the two scores.
- **ARRAY16 window.** `transform` takes a seeded array. One transform scores 4,096 IDs for a placement and keeps the two largest *signed* values. The vector reductions temporarily hide the winning entry to find the runner-up, then restore it.
- **GRID window.** `transformRaw` leaves all 4,096 values in place. For each of eight cosets the window code can skip a losing group, then check the lookup table for canonical entries. The placement has already fixed the orientation.

<details>
<summary>Why group the first six Walsh stages together?</summary>

The coarse input has only 64 contributions spread over 4,096 entries. For each signed sample, the high six bits of its column select one 64-entry block. The low six bits determine the pattern of plus and minus signs within that block.

The x86-64 AVX2 kernel builds each block as four 16-lane rows. AVX-512BW uses two 32-lane vectors and masks for sign changes.

NEON and SIMD128 use eight 8-lane rows. These kernels store the 64 adjusted inputs in `t[4032..4095]` and write that last block after reading its inputs.

Three radix-4 passes at strides of 64, 256 and 1,024 elements finish the transform. Each pass combines two butterfly stages. The last also finds the largest magnitude in the coset.

Compare the [shared x86 kernels](src/caracal/fwht_simd.hpp) with the [scalar implementation](src/caracal/fwht_scalar.cpp). The scalar loop clears the array, scatters the samples and runs six radix-4 passes. Both schedules implement the same twelve stages.

</details>

### Can skipping a group change a tie?

Suppose the best two scores so far are 100 and 90. A coset with a maximum of 90 can be skipped. A maximum of 100 can change the winner or raise the runner-up to 100.

Even when both scores already equal 100, a tie can supply a smaller ID.

The skip condition is `maximum <= next && maximum < best`. Surviving lanes go through [the same tie rules](src/caracal/fwht.hpp).

The smallest ID wins, then the smallest state. A different orientation of the same ID can supply `next`.

## 3. How can a byte shuffle return an exact 16-bit score?

Suppose a cutout covers the top left of the printed payload. After a quarter-turn, a different part of the image must be ignored. For a non-symmetric `erasure_mask` the coarse reader maps the observations back to each of eight orientations and zeros the same canonical cells in each copy.

Four cells have only 16 possible sign patterns. For each group of four, tabulate the 16 signed sums.

A four-bit piece of the candidate codeword selects the right sum. Consecutive bytes of the transposed dictionary hold that selector for consecutive IDs.

One sum can range from −512 to +512. **Look it up twice**, once for its unsigned low byte and once for its signed high byte.

| Group sum | High | Low | Reconstructed |
| ---: | ---: | ---: | --- |
| −300 | −2 | 212 | −2 × 256 + 212 |
| +450 | 1 | 194 | 1 × 256 + 194 |
| Total | −1 | 406 | −256 + 406 = **150** |

The low total already exceeds 255. The kernels widen those bytes, accumulating even and odd IDs separately.

For all 16 groups the low total is at most 4,080 and the high total stays between −32 and 32. The final correlation fits in a signed 16-bit word.

AVX2 and AVX-512BW repeat a 16-byte table in each 128-bit part of the register for `vpshufb`. NEON uses `vqtbl1q_u8` and WebAssembly uses `i8x16.swizzle`. The scalar loop indexes 16-bit sums directly.

<details>
<summary>How much temporary storage does that take?</summary>

[The unpacker](src/caracal/code.cpp) expands the 3,664 canonical words into 16 rows padded to 3,712 bytes each. The frame workspace reserves 59,392 bytes for these rows plus 640 bytes of scratch, **60,032 bytes** in all.

Padding permits full loads at the end. Only real IDs enter the ranking.

The reader populates the rows when a nonzero mask changes under rotation or reflection. A centered square hole is symmetric, so the ordinary scorer can simply read zeros there. The caller always sizes the complete workspace with `caracal_workspace_size`.

</details>

## 4. Which backend will my program use?

`caracal_active_backend(CARACAL_AUTO)` returns a concrete enum. Pass it to `caracal_backend_name` to log the choice. The preference order is AVX-512BW, AVX2, NEON, WebAssembly SIMD128, then scalar.

| Question | API behavior |
| --- | --- |
| Can I request `b`? | `caracal_available(b)` accepts AUTO and supported kernels. |
| Which kernels are present? | `caracal_available_backends()` has bit `1u << b` for each available concrete backend. AUTO has no bit. |
| What if a named kernel is unavailable? | `caracal_active_backend(b)` returns `CARACAL_AUTO` as a sentinel. An explicit request in `caracal_detect`, `caracal_xr_detect` or `caracal_data_detect` returns `CARACAL_UNSUPPORTED_BACKEND` and `caracal_score` returns −1. |
| Will `CARACAL_SCALAR` turn off every vector instruction? | It selects scalar scoring, XR decoding and data-tag FEC kernels. Baseline image loops and compiler optimizations still apply. |

### How does the binary stay portable?

[The CMake build](CMakeLists.txt) probes the compiler target. In the usual GCC or Clang x86-64 build, common files use the SSE2 baseline with AVX disabled.

On x86, GCC and Clang builds using the GNU-style flags compile the AVX2 scorer separately and add the AVX-512BW scorer only for 64-bit targets. The MSVC build omits both AVX files and uses the scalar scorer. The [Python source build](bindings/python/setup.py) also omits both under MSVC and probes the compiler flags for each eligible scorer under GCC or Clang.

[The dispatcher](src/caracal/code.cpp) caches x86 capabilities. AVX-512BW selection requires **AVX2, AVX-512F, BW and VL**.

The glibc build uses compiler CPU checks. The other x86 path checks CPUID and the register state enabled by the OS via XGETBV.

AArch64 uses ARMv8-A NEON. The common native core disables exceptions, RTTI and link-time optimization. Keeping specialized functions in separate object files lets the [binary audit](tests/audit_caracal.py) check which instructions reached the baseline.

**WebAssembly needs a module choice before instantiation.** `scripts/build_wasm.sh` builds `caracal_simd128.wasm` and `caracal_scalar.wasm`. `caracal.wasm` is a copy of the SIMD128 module.

Use the scalar file on an engine without SIMD128. The [JS loader](bindings/wasm/caracal.mjs) instantiates the file you supply.

The SIMD build enables vector instructions only for [the Walsh scorer](src/caracal/fwht_wasm_simd128.cpp), [the XR kernels](src/caracal_xr/xr_wasm_simd128.cpp) and the privately embedded `Bobcat 1.0` data-tag kernels, and disables relaxed SIMD. Both modules export all 43 C functions, memory and `__heap_base` and require zero host imports.

### How does SIMD decode monochrome XR?

For `CARACAL_XR_ANCHOR`, [XR dispatch](src/caracal_xr/xr_scalar.cpp) selects two functions from the same backend. `forward` advances the 32 states of the [ZTCC-32 trellis](codec_details.md#how-does-ztcc-32-bridge-a-gap). `distance` counts and weights disagreements between a candidate and the visible coded cells.

#### Radix-2 Viterbi

The 32 states at one clock can advance together. Each destination has two possible predecessors, one even and one odd. For example, states 0 and 16 both draw from predecessors 0 and 1. They exchange the two parity costs because changing the newest input flips every generator output.

Each clock supplies three signed weights `q0, q1, q2`. A negative weight favors a coded one, a positive weight favors zero and omitted or erased outputs have zero weight. The [parity masks](src/caracal_xr/parity.hpp) select which weights to add for each branch in parallel. If one branch costs `r`, its complement costs `q0 + q1 + q2 − r`.

The first five clocks force the discarded bit to zero. Each subsequent clock adds the branch costs to the predecessor metrics, saves **odd cost minus even cost** and keeps the smaller sum in each lane.

| Translation unit | Where the 32 signed 16-bit metrics live | How predecessors line up |
| --- | --- | --- |
| [AVX-512BW](src/caracal_xr/xr_avx512.cpp) | One 512-bit vector | Two word permutations select even and odd lanes |
| [AVX2](src/caracal_xr/xr_avx2.cpp) | Two 256-bit vectors | Shifts, packing and a lane permutation separate even and odd words |
| [ARM64 NEON](src/caracal_xr/xr_neon.cpp) | Four 128-bit vectors | `vuzp1q_s16` and `vuzp2q_s16` unzip pairs |
| [WASM SIMD128](src/caracal_xr/xr_wasm_simd128.cpp) | Four 128-bit vectors | Fixed `i16x8` shuffles implement the same [128-bit loop](src/caracal_xr/forward128.hpp) |

The magnitude of any path cost or difference is at most `160 × 63 = 10,080`, so signed 16-bit lanes suffice. The sign of each saved difference picks the predecessor, with zero favoring the even one. Its magnitude gives the extra cost of the other choice. The [serial list search](src/caracal_xr/decode.cpp) can then try a different path without rerunning the SIMD pass.

#### Scoring visible disagreements

When a candidate passes the [40-bit check](codec_details.md#what-does-the-40-bit-check-verify), the decoder re-encodes its 55 message bits. It XORs the 160 coded bits with the observations and masks out erased cells. Each remaining set bit marks a disagreement.

AVX-512BW uses those bits directly as byte masks. AVX2 expands them with byte shuffles. Both sum selected weights and counts with byte sums of absolute differences against zero. NEON and SIMD128 use byte population counts and widening pairwise sums. The result packs the disagreement count into the high 16 bits and the weighted sum into the low 16 bits.

The [decoder](src/caracal_xr/decode.cpp) reads the high 16 bits to reject candidates with more than four visible disagreements. The [XR benchmark](docs/BENCHMARKS.md#single-core-latency) measures decoding alone and tracking on a full frame.

### How does SIMD accelerate printable data tags?

For `CARACAL_DATA_16B`, `CARACAL_DATA_32B` and `CARACAL_DATA_64B`, [`map_backend_to_bobcat_isa`](src/caracal_data/data_api.cpp#L85-L98) forwards the resolved Caracal backend (`SCALAR`, `AVX2`, `AVX512BW`, `NEON` or `WASM_SIMD128`) directly to the privately embedded [`Bobcat 1.0`](https://github.com/catid/bobcat) kernels (`-DBOBCAT_SLIM_ZT=ON`, linked with hidden symbol visibility so zero `bobcat_*` names enter `libcaracal`'s dynamic symbol table):

1. **Spatial 2 × 2 glare conditioning (`bobcat_glare_filter_quads224_q4`):** Processes up to 56 data quads (224 `Q3` samples) per call using vectorized `14 × 8` Batcher odd-even merge sort networks and integer mixture lookup tables with zero floating-point instructions.
2. **Biased-byte L1 Griewank trellis & projected-syndrome `IDA*` (`bobcat_decode_soft` with `BOBCAT_FLAG_LOW_RAM_32K`):** XOR-biases unsigned byte prefix metrics by `0x80` so signed saturating byte subtraction (`vpsubsb`, `vqsubq_s8`, `i8x16.sub_sat`) updates 16, 32 or 64 of the 2,048 memory-11 trellis states per vector instruction, and evaluates backward min-plus CRC syndrome lower bounds via 64-bit group permutations paired with in-lane byte XOR shuffles (`vpshufb`, `vqtbl1q_u8`, `i8x16.swizzle`) inside a fixed `32,768 B` L1 slice of `caracal_data_workspace_size`.

## 5. What speedup can I measure?

On one AMD Ryzen Threadripper PRO 9985WX logical CPU, the full 64-sample `caracal_score` call below returned ID 195, best 256 and next 74 every time. Times include checking the return values. Input preparation is outside the timed loop.

| Scorer | Median µs per call | Range of nine batch means (µs) |
| --- | ---: | ---: |
| Scalar | 45.861 | 45.838–46.046 |
| AVX2 | 6.446 | 6.430–6.463 |
| AVX-512BW | 4.009 | 4.005–4.011 |

A repeat on the same CPU gave medians of 44.718 µs for scalar, 6.366 µs for AVX2 and 3.971 µs for AVX-512BW. Both runs checked all 9,000 timed calls per backend.

The first run gives about **7.1×** the scalar throughput with AVX2 and **11.4×** with AVX-512BW on one repeated input with warm data. A frame can have no candidates or many candidates, and spends time on search, sampling and pose. Use the [whole-frame benchmark](docs/BENCHMARKS.md) to budget for a camera.

<details>
<summary>Reproduce the scorer measurement on Linux</summary>

Save this as `score.c`. Each batch makes 1,000 calls after one untimed call per backend.

The program prints microseconds per call for each batch. Sort each row and take its fifth value.

```c
#define _POSIX_C_SOURCE 200809L
#include <caracal/caracal.h>
#include <stdio.h>
#include <time.h>

static double seconds(void) {
    struct timespec now;
    clock_gettime(CLOCK_MONOTONIC, &now);
    return now.tv_sec + 1e-9 * now.tv_nsec;
}

int main(void) {
    int8_t y[64] = {-6, -7, -1, 4};
    for (int i = 4; i < 64; ++i) {
        double u = (i % 8 - 3.5) / 12, v = (i / 8 - 3.5) / 12;
        y[i] = caracal_ink(CARACAL_FAR, 195, 0, u, v) ? 4 : -4;
    }
    for (int b = CARACAL_SCALAR; b <= CARACAL_WASM_SIMD128; ++b) {
        if (!caracal_available(b)) continue;
        caracal_score_t s;
        if (caracal_score(y, b, &s)) return 1;
        printf("%s", caracal_backend_name(b));
        for (int j = 0; j < 9; ++j) {
            double start = seconds();
            for (int k = 0; k < 1000; ++k) {
                if (caracal_score(y, b, &s) || s.id != 195 ||
                    s.best != 256 || s.next != 74 ||
                    s.rot || s.mirrored || s.inverted) return 1;
            }
            printf(" %.3f", (seconds() - start) * 1000);
        }
        puts("");
    }
    return 0;
}
```

The run used GCC 13.3, the [Release shared build](README.md) and logical CPU 16. Choose a CPU allowed on your machine.

```sh
cc -std=c99 -O3 -Iinclude score.c -Lbuild -Wl,-rpath,build -lcaracal -o score
taskset -c 16 ./score
```

</details>

### How do I check the compiled kernels?

From the repository root with a Linux shared build, run the [scorer comparisons](tests/caracal_tests.cpp) and the binary audit. The [XR codec tests](tests/xr_codec.cpp) compare every stored Viterbi difference against an independent 32-bit implementation and check both halves of the packed distance. The [camera tests](tests/test_caracal_xr.cpp) compare complete detection records across available backends.

```sh
ctest --test-dir build -R 'caracal_tests|xr_codec|test_caracal_xr|test_caracal_data' --output-on-failure
python3 -B -O tests/audit_caracal.py build/libcaracal.so
```

The audit checks for wide adds and subtracts in the specialized objects, forbidden instructions in baseline objects, weak symbols in AVX objects, vector spills in selected kernels, heap imports, nonzero object BSS and stack frames over 12,288 bytes. The frame limit applies per function.

For WebAssembly, provide Clang, `wasm-ld`, LLVM inspection tools and WASI C and C++ headers. Set `WASI_SYSROOT` if the headers are outside the [script's search paths](scripts/build_wasm.sh).

```sh
scripts/build_wasm.sh
node bindings/wasm/test_node.mjs
```

[How the scores become a detection](codec_details.md) · [Integer bounds](docs/math/02-cshc16-windows-and-vtc.md) · [Proof scope](proofs/caracal_bounds/README.md)
