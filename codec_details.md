# Caracal 1.0 · Marker architecture and worked examples

## Architecture and core innovations

Caracal 1.0 packages six optical marker and payload families plus a full multi-view camera, rig, stereo, and hand-eye metrology suite into a single zero-allocation, zero-`.bss`, `-fno-exceptions -fno-rtti -fno-lto` C99/C++20 library (**[`libcaracal`](include/caracal/caracal.h)**, unified `CARACAL_1.0` ABI `1`, [`43` C99 exports](src/caracal.map) = `27` fiducial/calibration + `8` `caracal_xr_*` + `8` `caracal_data_*`, `0` leaked internal symbols, per-function stack `≤ 12,288 B`, bit-exact across x86-64 SSE2/AVX2/AVX-512BW, `ARMv8.0-A` NEON, and `0`-import freestanding WASM32 SIMD128 + Scalar). Every detector operates strictly inside a caller-owned `caracal_workspace_t` and leaves output structs untouched on rejected or empty frames.

```mermaid
flowchart LR
    Img["Grayscale Frame + Calibrated Lens"] --> Acq["Profile Front-End (Quad / Saddle Lattice / SC2 Rings & Bullseyes / 144-Ray 3-Side Square)"]
    Acq --> Phot["Photometry & Equalization (Dual-Plane Fit, Motion-Blur PSF, Lucky 5-Tap 2D ISI, Quad224 Glare)"]
    Phot --> Dec["Soft Decoder (D4 4096-FWHT / CSHC-16 Pip-Walsh / GF(8) RS+De Bruijn / ZTCC-32 SLVA / Bobcat 1.0 L1 Trellis)"]
    Dec --> Gate["Authenticity & H0 Gate (5-Gate VTC / 40-Bit Parity-Labeled or Sip40 SipHash-2-4)"]
    Gate --> Pose["Subpixel Pose & Metrology (Template / Saddle / Edge SE(3), IPPE + 6x6 Cov, Rolling Shutter)"]
```

### Unified six-family optical architecture (`CARACAL_1.0`)

| Marker Family | Printed Geometry & Code Space | Acquisition & Photometric Front-End | Soft Decoder, Authenticity Gate & Pose Solver | Primary Source Anchors |
| :--- | :--- | :--- | :--- | :--- |
| **`CARACAL_FAR`** | `12×12`-pitch framed square (`1`-pitch light rim, `1`-pitch dark guard, `8×8` solid payload), `3,664` `D4 × polarity`-unique IDs (`d_min = 24`) | `4×4` tile contrast + scanline dark-run contour hull ([`contours`](src/caracal/detect.cpp#L1183-L1403)), 4-edge subpixel line fit ([`align`](src/caracal/detect.cpp#L555-L581)), optional centered/asymmetric `erasure_mask` (`≤ 16` cells) | 8-coset `4,096`-point `int16_t` FWHT ([`fwht_simd.hpp`](src/caracal/fwht_simd.hpp#L33-L295)) or 16-group hi/lo byte-shuffle scorer ([`initAsymD4Lut`](src/caracal/code.cpp#L159-L210)); blurred-template subpixel homography & IPPE `6×6`-cov pose ([`pose.cpp`](src/caracal/pose.cpp#L257-L744)) | [`detect.cpp`](src/caracal/detect.cpp#L1499-L2139), [`d4_codebook.hpp`](src/caracal/d4_codebook.hpp), [`position.cpp`](src/caracal/position.cpp#L426-L456) |
| **`CARACAL_GRID`** | `11×11`-pitch framed square (`8×8` `CSHC-16` `4×4` micro-cells with `7×7` alternating-corner interior saddles + 1-of-8 contrasting rim pip), `3,664` IDs | Whole-frame quad search **or** cornerless interior saddle consensus ([`vertices`](src/caracal/mesh.cpp#L267-L450), [`consensus`](src/caracal/mesh.cpp#L1037-L1160)); optional single-frame PSF estimation & coarse-body blur subtraction ([`blur.cpp`](src/caracal/blur.cpp#L840-L1560)) | Two-phase additive pip-Walsh upper-bound placement search (`50` placements on `4×4` crops), 5 lattice clutter gates, up to `49` subpixel saddle measurements ([`measure`](src/caracal/position.cpp#L620-L778)) | [`mesh.cpp`](src/caracal/mesh.cpp#L509-L1472), [`blur.cpp`](src/caracal/blur.cpp#L4216-L4353) |
| **`CARACAL_ARRAY16`** | Borderless `16×16` `CSHC-16` metrology sheet (`15×15 = 225` interior saddles), `4,096` IDs, multi-instance masking | Multi-scale saddle filter (`30`-pixel flat-strip SSE2 skip in [`fine`](src/caracal/mesh.cpp#L81-L265)), lattice basis consensus, exposure-integrated moving-sheet alignment under `CARACAL_FLAG_MOTION_BLUR` ([`decodeArray16SheetExposure`](src/caracal/blur.cpp#L3042-L3420)) | Position-whitened `4,096`-point joint body+pip FWHT across up to `338` placements, sheet template polish ([`refineSheet`](src/caracal/pose.cpp#L556-L648)), up to `225` subpixel saddle correspondences (`14 µm` median 3D error) | [`mesh.cpp`](src/caracal/mesh.cpp#L81-L1472), [`pose.cpp`](src/caracal/pose.cpp#L556-L648) |
| **`CARACAL_SC2`** | 4-tier scale-continuous pad (`4,096` IDs, `1,667×` `50 m → 3 cm`): `[24, 12, 8]` Golay frame + `4` golden-angle rings + `11×` nested medium (`0.00825 S`) & fine (`0.00075 S`) bullseyes | Prior-assisted or cold cascade: ring spot extraction with pole–polar projective circle-center debiasing ([`extract_spot_pole_polar`](src/caracal_sc2.cpp#L4227-L4330)), bullseye satellite angle pair readout, and clipped-hull outer square fit | `[9, 4, 6]` `GF(8)` Reed–Solomon ML correlation ([`decode_id_9_4_6_v21`](src/caracal_sc2.cpp#L1086-L1145)) + period-`511` `GF(8)` De Bruijn `3×3` dihedral window localization (`address ⊕ data`), shifting local patch pose back to pad center (`≤ 7,573` points) | [`caracal_sc2.cpp`](src/caracal_sc2.cpp#L521-L5294), [`caracal_sc2_tables.hpp`](src/caracal_sc2_tables.hpp) |
| **`CARACAL_XR_ANCHOR`** | Borderless `16×16` square (`18×18` with `1`-cell quiet zone): `96` fixed checker/diagonal pilots + `160` coded cells, `15`-bit ID (`0..32,767`) + `32`-bit tenant | Prior-pose tracking ([`Frame::track`](src/caracal_xr/refine.cpp#L225-L260)) or cold gradient-segment extraction ([`extract`](src/caracal_xr/edges.cpp#L120-L146)), 2D spectral pitch lock ([`spectrum`](src/caracal_xr/lattice.cpp#L97-L165)), dual-plane ink/paper fit + third-surface finger rejection + `+63 / −10` glare cap ([`photometry.cpp`](src/caracal_xr/photometry.cpp#L39-L272)) | `(5u + 2v, 3u + 7v) mod 16` torus walk (`det = 29`), punctured `(47, 53, 75)₈` 32-state Zero-Tail trellis (`ZTCC-32`) + differential SLVA ([`decode.cpp`](src/caracal_xr/decode.cpp#L149-L255)), parity-labeled 40-bit `SipHash-2-4` (`≤ 4` visible hard errors, `≤ 64` checks, visible check-bit distance `≥ 9`), 2-pass edge-normal `SE(3)` pose (`6..64` points) | [`xr_api.cpp`](src/caracal_xr/xr_api.cpp#L59-L108), [`acquire.cpp`](src/caracal_xr/acquire.cpp#L75-L263), [`check.cpp`](src/caracal_xr/check.cpp#L97-L118), [`refine.cpp`](src/caracal_xr/refine.cpp#L83-L223) |
| **`CARACAL_DATA_16B` / `32B` / `64B`** | Printable optical data tags (`16 / 32 / 64 B` arbitrary payload + `32`-bit tenant): `20×20`, `26×26`, `34×34` active grid + `1`-cell dark outer frame (`F = 22, 28, 36`) + `2`-cell white quiet zone (`P = 26, 32, 40`) | `3×3` binomial smooth + `4×4` dual-histogram centroid ([`smooth_and_find_centroid`](src/caracal_data/data_vision.cpp#L380-L486)), `144`-ray outer-frame scan + 3-side calibrated projective square completion ([`complete_square_from_3_sides`](src/caracal_data/data_vision.cpp#L64-L119)), 3-iter subpixel edge homography polish, dual-plane shading fit, Lucky 5-tap 2D ISI equalizer + coherent occluder blanking ([`sample_and_equalize_grid`](src/caracal_data/data_vision.cpp#L747-L1125)) | `[16, 5, 8] RM(1, 4)` (`⊕ 0x6996`) format ring (`size`, 2-bit DC-balanced coset mask, family flag) + `48 / 68 / 116` `D4`-chiral pilots + inverse-stride 2D toroidal placement; privately embedded **[`Bobcat 1.0`](https://github.com/catid/bobcat)** (`10.5281/zenodo.25764168`) [`bobcat_glare_filter_quads224_q4`](src/caracal_data/data_vision.cpp#L1144-L1151), `(336, 168)` / `(592, 296)` / `(1024, 552)` `BOBCAT_FLAG_LOW_RAM_32K` Zero-Tail `v = 11` trellis + `IDA*`, `Sip40` public/secret VTC (`≤ 64` checks), and 9-point `6×6`-cov pose | [`data_internal.hpp`](src/caracal_data/data_internal.hpp#L139-L543), [`data_print.cpp`](src/caracal_data/data_print.cpp#L43-L308), [`data_vision.cpp`](src/caracal_data/data_vision.cpp#L64-L1245), [`data_api.cpp`](src/caracal_data/data_api.cpp#L169-L350) |

### Core algorithmic pillars

1. **D4-Symmetric Codebooks, Fast Walsh–Hadamard Correlation & Two-Phase Pip-Walsh Pruning (`FAR`, `GRID`, `ARRAY16`):**
   - [`d4_codebook.hpp`](src/caracal/d4_codebook.hpp) partitions the `[64, 16, 24]` binary parent code into `3,664` `D4 × polarity` orbits of `16` distinct appearances (`58,624` legal states), evaluated in eight `4,096`-point `int16_t` FWHT cosets ([`fwht_simd.hpp`](src/caracal/fwht_simd.hpp#L101-L295)) with deterministic `(score, -id, -state)` tie-breaking. Asymmetric `erasure_mask` cutouts switch automatically to a transposed 16-group 4-bit nibble lookup split into exact signed-high and unsigned-low byte shuffles ([`code.cpp#L159-L210`](src/caracal/code.cpp#L159-L210), certified overflow-free in `[-8192, +8192]` by Lean Theorem `05`).
   - Inside each `CSHC-16` cell, 4 alternating corners create high-energy interior saddles while 12 core/rim sub-squares encode the coarse body bit plus a 3-bit rim pip (`1` parity-location bit + `2` ID bits). [`mesh.cpp`](src/caracal/mesh.cpp#L509-L1035) ranks all candidate crop placements (`50` on `GRID`, `338` on `ARRAY16`) by an exact per-cell additive upper bound and prunes remaining placements once suffix bounds cannot overtake `best` or `next` (Lean Theorems `10–12`), gated by five structural clutter tests (saddle + pip co-occurrence, body consistency, pip runner-up margin, stripe rejection, and `vtc_bits` log-likelihood evidence).

2. **Scale-Continuous 4-Tier `SC2` (`1,667×` Dynamic Range) & Pole–Polar Projective Conic Debiasing:**
   - [`caracal_sc2.cpp`](src/caracal_sc2.cpp) embeds one `12`-bit ID across four co-centered physical scales: an outer square carrying `24` `[24, 12, 8]` extended Golay tiles and `8` orientation tiles (`tier = 1`), four golden-angle reference/data dot rings repeating a `[9, 4, 6]` `GF(8)` Reed–Solomon codeword (`tier = 1`), and two `11×`-scaled bullseye fields (`0.00825 S` `tier = 2` and `0.00075 S` `tier = 3`) whose 8-way address and data satellite dots recover local coordinates via `511×511` `GF(8)` De Bruijn windows and ID symbols via `address ⊕ data` (Lean Theorems `14–17`).
   - Under perspective tilt, the image centroid of a circular ring dot shifts away from the projected circle center. [`extract_spot_pole_polar`](src/caracal_sc2.cpp#L4227-L4330) fits the local conic and recovers the true projective center via pole–polar duality before solving pose.

3. **Occlusion-Resilient Monochrome `CARACAL_XR_ANCHOR` & `ZTCC-32` Differential List Viterbi:**
   - On `16×16` borderless prints with up to `55%+` area occlusion and `4/4` hidden corners, [`edges.cpp`](src/caracal_xr/edges.cpp) and [`lattice.cpp`](src/caracal_xr/lattice.cpp) lock onto surviving interior checker crossings, while [`photometry.cpp`](src/caracal_xr/photometry.cpp) separates ink and paper planes from constant-albedo occluders (such as fingers) and clamps glare-prone white votes to `10` against `63` for dark ink.
   - [`layout.cpp`](src/caracal_xr/layout.cpp) interleaves the `160` non-pilot cells along `(5u + 2v, 3u + 7v) mod 16` (`det = 29`, coprime to `16`) so contiguous spatial masks disperse into short trellis erasures. [`decode.cpp`](src/caracal_xr/decode.cpp) runs a SIMD radix-2 forward pass over the punctured `(47, 53, 75)₈` 32-state Zero-Tail trellis (`60` clocks = `15`-bit ID + `40`-bit parity-inverted `SipHash-2-4` tag + `5` tail zeros), enumerates reconvergent differential SLVA detours up to `kMaxChecks = 64`, enforces `hard_errors ≤ 4` against a pre-verified visible single-check-flip distance `≥ 9`, and refines `6-DoF` pose directly against `6..64` predicted dark/light cell transitions ([`refine.cpp`](src/caracal_xr/refine.cpp#L83-L223)).

4. **Printable Optical Data Tags (`CARACAL_DATA_16B / 32B / 64B`) Powered by Privately Embedded `Bobcat 1.0`:**
   - **Compile-Time Verified `2×2`-Quad Geometry & Inverse-Stride Toroidal Placement ([`data_internal.hpp#L269-L453`](src/caracal_data/data_internal.hpp#L269-L453)):** Each tag surrounds an `S × S` active grid (`S ∈ {20, 26, 34}`) with a `1`-cell solid dark outer frame (`F = S + 2 ∈ {22, 28, 36}`) and a `2`-cell white quiet zone (`P = S + 6 ∈ {26, 32, 40}`). All active cells partition cleanly into `2×2` quads: `8 / 13 / 25` chiral anchor quads (`32 / 52 / 100` pilot cells), `8` perimeter-midpoint timing/format quads (`16` outer `0x9635` timing pilots + `16` inner `[16, 5, 8] RM(1, 4)` coset-`0x6996` format cells encoding `(size_id, mask_id, family_flag)` at `d_min = 8`), and `84 / 148 / 256` data quads (`N = 336 / 592 / 1,024` coded cells). Compile-time `consteval` checks certify `≥ 16` pilot mismatches under all `7` non-identity `D4` symmetries and compose the invertible 2D torus walk `(a·u + b·v, c·u + d·v) mod S` (`(8,3,1,0)` `det ≡ 17 mod 20`; `(2,1,9,25)` `det ≡ 15 mod 26`; `(27,28,29,31)` `det ≡ 25 mod 34`) with the modular inverse `s⁻¹ mod N` (`209`, `133`, `969`) of Bobcat's 1D wire stride so sequential Zero-Tail trellis emissions step directly along the 2D torus. At print time ([`encode_printed_grid`](src/caracal_data/data_print.cpp#L43-L137)), the encoder tests all four 2D spatial coset masks and picks the `mask_id ∈ {0..3}` closest to `50%` active ink balance.
   - **3-Side Calibrated Projective Square Completion & Lucky 5-Tap 2D ISI Equalization ([`data_vision.cpp#L64-L1169`](src/caracal_data/data_vision.cpp#L64-L1169)):** From a contrast-weighted `4×4`-downsampled centroid, [`scan_outer_frame_rays`](src/caracal_data/data_vision.cpp#L488-L576) casts `144` radial rays inward from the white quiet zone onto the dark outer frame and fits up to `4` RANSAC + IRLS boundary lines. Even when one entire edge is clipped or occluded (`3` surviving sides), [`complete_square_from_3_sides`](src/caracal_data/data_vision.cpp#L64-L119) back-projects the two opposite edge planes through the calibrated intrinsics `(fx, fy, cx, cy)` to recover the 3D vanishing direction `N_prev × N_next` and the true metric side length in camera space, reconstructing the missing fourth side before joint pilot + `RM(1, 4)` orientation/size locking and 3-iteration Gauss–Newton subpixel edge homography polish ([`polish_homography_subpixel`](src/caracal_data/data_vision.cpp#L260-L378)). [`sample_and_equalize_grid`](src/caracal_data/data_vision.cpp#L747-L1125) then fits tilted ink/paper illumination planes, calibrates a pilot-driven 5-tap 2D spatial inter-symbol-interference (ISI) linear equalizer (`α_isi ∈ [0, 0.22]` gated by pilot residual MSE, Lucky 1965), flags specular glare halos, and blanks spatially coherent flat-reflectance opaque occluder quads to `Q3 = 0` erasures.
   - **Spatial `2×2`-Quad Glare Conditioning, `32 KiB` L1 Zero-Tail Trellis + `IDA*` & `Sip40` Authentication ([`data_vision.cpp#L1127-L1169`](src/caracal_data/data_vision.cpp#L1127-L1169), [`data_api.cpp#L264-L349`](src/caracal_data/data_api.cpp#L264-L349)):** Serpentine-ordered `2×2` data quads pass in `224`-bit blocks through [`Bobcat 1.0`](https://github.com/catid/bobcat)'s `bobcat_glare_filter_quads224_q4` (`14×8` Batcher odd-even merge sort + Box–Tiao Gaussian/Cauchy mixture LUT + `2×2` pedestal subtraction), are de-masked and de-interleaved into codeword order, and decoded by `bobcat_decode_soft` (`BOBCAT_FLAG_LOW_RAM_32K`, `32,768 B` L1 Griewank-checkpointed `v = 11` Zero-Tail trellis + projected-syndrome `IDA*` list search) gated by `bobcat_sip40_open` (`40`-bit `SipHash-2-4` + XOR stream whitening keyed by `(tenant, size, PUBLIC/SECRET key)` with `max_verify_calls ≤ 64`). Only after `Sip40` authentication succeeds does [`caracal_data_detect`](src/caracal_data/data_api.cpp#L298-L349) map a `3×3` outer-frame grid back through the lens model into [`caracal_estimate_pose`](src/caracal/position.cpp#L445-L456) (`6×6` pose covariance) and commit `*out`.

5. **Multi-Lens Calibration, Disjoint-View Stereo, 3D Rigs & Rolling-Shutter Metrology (`position.cpp`, `calibrate.cpp`):**
   - [`caracal_extract_points`](src/caracal/position.cpp#L828-L886) separates raw subpixel sensor observations from extrapolated whole-print corners across `CARACAL_PINHOLE`, `CARACAL_BROWN_CONRADY` (`k1..k3, p1, p2`), and `CARACAL_KANNALA_BRANDT` (`k1..k4` fisheye). [`caracal_estimate_pose`](src/caracal/position.cpp#L445-L456) initializes both planar IPPE tilt branches, refines each with Huber-reweighted Levenberg–Marquardt including per-row IMU rolling-shutter kinematics `exp(-[ω]× Δt)(R X + t - V Δt)`, and reports `pose_ambiguity` plus local `6×6` `se(3)` covariance.
   - [`calibrate.cpp`](src/caracal/calibrate.cpp) provides Zhang-initialized single-camera calibration with `4×4` FOV-cell and Euler-spread diagnostics (`caracal_calibrate`), synchronized stereo calibration across **disjoint** board patches (`caracal_calibrate_stereo`), multi-marker 3D rigid-body localization (`caracal_localize_rig`), and Park–Martin `AX = XB` eye-in-hand / eye-to-hand robot calibration (`caracal_calibrate_hand_eye`).

The sections below walk through the same mechanics step by step with small numerical examples; skip them if the summary above is already clear.

---

## Walkthrough: reading a marker from four votes

A camera sees the first four cells of a FAR marker. The first two look dark, the third is barely dark and the fourth looks light. Which of these two prints fits better?

| From left to right | Cell 0 | Cell 1 | Cell 2 | Cell 3 |
| --- | ---: | ---: | ---: | ---: |
| Measured contrast | −6 | −7 | −1 | +4 |
| ID 195 | Dark | Dark | Light | Light |
| ID 0 | Dark | Light | Dark | Light |

Both prints agree with three of the four observations. **ID 195 fits better.** Its one disagreement is on the faint −1, while ID 0 disagrees on the strong −7.

Give a match the magnitude of the measurement and a mismatch its negative. A missing measurement contributes zero.

```text
ID 195     6 + 7 − 1 + 4 = 16
ID   0     6 − 7 + 1 + 4 =  4
```

That's a **soft decision**. Keeping the strength of each vote breaks a tie that counting black and white cells can't break.

## Do those four votes identify the print?

No. We compared just two upright prints.

Other IDs and orientations fit all four votes. With the other 60 samples set to zero, `caracal_score` returns a tie at **18**.

Now fill the remaining cells from the real ID 195 print, giving each one weight 4. ID 195 earns `16 + 60 × 4 = 256`.

The next best score is **74**. The reader has both a winner and a measure of how close the competition came.

<details>
<summary>Try those exact numbers with the C API</summary>

FAR is 12 cell pitches across, including its guard and light rim. The centers of the eight payload cells along one axis lie at −3.5 through +3.5 pitches from the middle. Divide by 12 to get the coordinates that `caracal_ink` expects.

```c
#include <caracal/caracal.h>
#include <stdio.h>

int main(void) {
    int8_t y[64] = {-6, -7, -1, 4};
    caracal_score_t s;
    if (caracal_score(y, CARACAL_AUTO, &s)) return 1;
    printf("%d %d\n", s.best, s.next);  /* 18 18 */
    for (int i = 4; i < 64; ++i) {
        double u = (i % 8 - 3.5) / 12, v = (i / 8 - 3.5) / 12;
        y[i] = caracal_ink(CARACAL_FAR, 195, 0, u, v) ? 4 : -4;
    }
    if (caracal_score(y, CARACAL_AUTO, &s)) return 1;
    printf("%d %d %d\n", s.id, s.best, s.next);  /* 195 256 74 */
    return 0;
}
```

These are inputs to the scorer. `caracal_detect` also needs to find the square, measure contrast and reject accidental matches. A winning score by itself doesn't establish a detection.

</details>

[Find a square](#1-how-does-the-camera-find-the-square) · [Read an ID](#2-what-if-the-print-is-upside-down) · [Read a crop](#3-how-can-a-crop-tell-you-where-it-is) · [Read a pad](#4-how-does-one-pad-work-at-different-scales) · [Fit a pose](#5-how-does-a-square-give-you-a-pose) · [Calibrate](#6-how-do-you-learn-the-camera-parameters) · [Monochrome XR](#7-how-does-monochrome-xr-read-a-covered-marker) · [Printable data tags](#8-how-do-printable-optical-data-tags-carry-16-to-64-bytes)

## 1. How does the camera find the square?

Imagine placing a 100 mm GRID print on a desk. An 8 × 8 grid of cells at the center carries the ID.

A dark guard surrounds them. A light rim separates the guard from the desk.

| Print | What the reader can start with | IDs or payload |
| --- | --- | ---: |
| FAR | A dark square around 8 × 8 solid cells | IDs 0–3663 |
| GRID | A similar square or crossings inside its 8 × 8 patterned cells | IDs 0–3663 |
| ARRAY16 | Crossings in a borderless 16 × 16 sheet | IDs 0–4095 |
| SC2 | A coded frame, a ring of dots or a patch of bullseyes | IDs 0–4095 |
| [`CARACAL_XR_ANCHOR`](#7-how-does-monochrome-xr-read-a-covered-marker) | Interior checkers in a borderless 16 × 16 square | IDs 0–32767 |
| [`CARACAL_DATA_16B` / `32B` / `64B`](#8-how-do-printable-optical-data-tags-carry-16-to-64-bytes) | At least three sides of the dark outer square and chiral interior pilots | 16, 32 or 64 bytes |

For FAR and GRID, one search groups neighboring 4 × 4 **image pixels** with strong local contrast. Another follows dark runs along scanlines. A run can be much thinner than a tile, which helps when you're looking almost along the paper.

Edge points give a convex outline. Four points on that outline propose a quadrilateral. The reader searches across its sides for brightness transitions and fits lines through consistent edge samples.

### How do you read a square that looks like a trapezoid?

A **homography** maps a point on the flat print to a point in a pinhole image. Four suitable corner pairs determine it. Even if the far edge looks shorter, the reader can now ask where the center of each printed cell should fall.

Those positions usually land between pixels. The reader interpolates nearby gray values and uses the guard, light rim and payload to estimate the available contrast.

Bright glare can erase a measurement. An erased cell casts no vote.

<details>
<summary>Where could the four signed numbers in the example come from?</summary>

Suppose the reader estimates black at 0 and white at 240. Halfway between them is 120. On the linear sampling path, subtracting 120 gives the vote directly.

| Sample | 114 | 113 | 119 | 124 |
| --- | ---: | ---: | ---: | ---: |
| Vote | −6 | −7 | −1 | +4 |

These samples are all close to gray. Even after we fill the other 60 cells with votes of magnitude 4, the sum of squared votes is only **1,062**. The ordinary framed reader asks for at least **65,000**.

The scorer can tell us which print fits those votes. The image reader has good reason to ask for a clearer view.

[Contrast, shadows and the acceptance checks](docs/math/01-d4-codebook-and-fwht.md#why-can-a-high-score-still-fail)

</details>

## 2. What if the print is upside down?

Rotate the 8 × 8 grid clockwise. Cell (0, 0) moves to (7, 0). Turn it again and the same cell lands at (7, 7).

The **ID stays the same**, but which printed corner is at the top of the picture has changed.

A square has four rotations and four reflected orientations. Together these eight operations form the group **D4**.

Reversing light and dark gives 16 appearances per ID. FAR and GRID give each ID a set of 16 distinct coarse patterns that no other ID uses.

The framed reader compares all of them. If the winning coarse pattern requires a reflection or inversion the application hasn't allowed, that candidate fails. Relabeling it as the best ordinary print could silently give the wrong pose.

### Can you score all those patterns without reading the cells again?

Take two measurements `a` and `b`. Their sum scores the pattern `+ +` and their difference scores `+ −`. Negating each score covers the two opposite patterns.

Try this on the first two measurements and then the last two. Combine the resulting sums and differences the same way.

```text
First pair       −6 + (−7) = −13       −6 − (−7) =  1
Second pair      −1 +   4  =   3       −1 −   4  = −5
Combine sums    −13 +   3  = −10      −13 −   3  = −16
Combine diffs     1 + (−5) =  −4        1 − (−5) =   6
```

The −16 scores `+ + − −`. Flip all four signs to get `− − + +`, the start of ID 195, and its score is +16. Flipping the pattern behind −4 gives the start of ID 0 and its score of +4.

This is a four-point **fast Walsh–Hadamard transform** (FWHT). The full reader puts the 64 measurements into a 4,096-entry array at positions specified by the codebook. Twelve rounds of sums and differences evaluate 4,096 patterns together.

Eight choices of the starting signs cover the coarse dictionary. A lookup table discards unused entries and translates the others into IDs and orientations.

Tied scores favor the lowest ID, then the lowest packed state `rotation + 4 × mirrored + 8 × inverted`. Even another orientation of the winning ID can be the runner-up.

<details>
<summary>What changes if I cut a hole for a logo?</summary>

A centered square cutout covers the same cells when you turn the paper. Give those cells zero weight once.

A wide, shallow rectangle covers a different set after a quarter-turn. The reader first puts the observations in each possible orientation, then erases the specified cells in print coordinates.

For that second case the reader groups the cells four at a time. There are only 16 possible dark and light patterns in a group.

It tabulates their scores and adds the 16 group scores for each candidate. The result is the same dot product as in the opening example.

[How to specify the mask](docs/USAGE.md) · [Codebook and distance bounds](docs/math/01-d4-codebook-and-fwht.md)

</details>

## 3. How can a crop tell you where it is?

Hide everything except the upper left 4 × 4 payload cells. Here are the body colors of two real GRID markers. `+` means light and `−` means dark.

```text
ID 1383           ID 2137
+ + + −           + + + −
+ − − −           + − − −
+ − + +           + − + +
− − − −           − − − −
```

Even a perfect camera couldn't distinguish these two from the body colors alone. Zoom in on just the first cell. Each GRID and ARRAY16 cell is a **4 × 4 pattern of smaller squares**, called CSHC-16.

```text
ID 1383           ID 2137
+ − + −           + + + −
+ + + +           + + + −
+ + + +           + + + +
− + + +           − + + +
```

The four corners are fixed. The middle four squares carry the body color. Of the eight remaining squares, seven agree with the body.

One, the **pip**, has the opposite color. It moved from the top edge to the right edge. Now the prints differ.

<details>
<summary>Can I reproduce this crop without a camera?</summary>

Render the two GRID prints at 550 px. The extra margin takes 55 px per edge. The built-in light rim and dark guard take another 60.

That puts the start of the first cell at pixel (115, 115). Each cell is 40 px wide.

```python
import caracal

reader = caracal.Detector(160, 160, caracal.GRID)
reader.config.side_m = 0.180
camera = reader.config.camera
camera.fx = camera.fy = 1200
camera.cx = camera.cy = 274.5 - 115

for marker_id in (1383, 2137):
    image = caracal.render(caracal.GRID, marker_id, pixels=550)
    crop = bytearray()
    for y in range(115, 275):
        start = y * 550 + 115
        crop.extend(image[start:start + 160])
    hit, = reader.detect(crop, capacity=1)
    points = reader.points(crop, hit)
    print(hit.id, len(points), round(hit.corners[0], 1))
```

Expect `1383 9 -60.5` and `2137 9 -60.5`. A 4 × 4 patch contains nine interior crossings.

The predicted left edge of the full print is **60 pixels beyond** the crop's left boundary at −0.5. No outside corner appears in either input.

</details>

### What do the corners and pip each tell us?

Where four cells meet, the corner colors alternate around the junction. That makes a bright diagonal crossing a dark one, called a **saddle**.

Nearby saddles reveal the local cell spacing and the directions of the rows and columns. A half-turn preserves the diagonals.

The pip has eight possible positions. One bit helps locate the patch on the board. Two more depend on the ID.

GRID uses a fixed pattern of location bits. ARRAY16 repeats a small code with position-dependent sign changes so that moving four cells doesn't simply reproduce the same message.

### Which placement wins?

A 4 × 4 crop fits at 5 × 5 positions in GRID. Two remaining orientations make **50 placements**.

On ARRAY16 the same count is 13 × 13 × 2 = **338**. A larger crop leaves fewer positions to try.

A placement fixes the location bit in each cell. Imagine letting each cell choose its own best body and pip among the remaining possibilities. Adding those scores gives an **upper bound**.

A single ID must explain all the cells together, so it can't do better. The reader tries promising placements first and stops when the rest can't improve the two scores or change a winning tie.

The winner still needs convincing crossings, the expected pip contrast and clear separation from alternatives. For example, on a 16-cell observation at least four cells must each show both the right saddle and a distinct pip. A plain checkerboard can supply excellent crossings and still fail.

<details>
<summary>How does the reader score a pip it can barely see?</summary>

Add the 12 measurements outside the corners. Call the sum `S`.

If the predicted pip has measurement `z`, subtract `2·z` to reverse its contribution. For a dark body, reverse the sign of the whole result.

In the first cell of ID 1383 above, eleven light squares and one dark square give `S = 10` at unit contrast. The right pip gives `10 − 2·(−1) = 12`. The wrong pip gives `10 − 2·(+1) = 8`.

Once the placement fixes the location bit, four pip positions remain. A four-point Walsh transform expresses those four scores as contributions to the larger transform. This lets the ID search use the measurements directly, even when the darkest square is uncertain.

[Window distances, search bounds and acceptance tests](docs/math/02-cshc16-windows-and-vtc.md)

</details>

### What if the camera moved during exposure?

A moving camera can spread a small pip over several neighbors. With `CARACAL_FLAG_MOTION_BLUR`, the reader can estimate the smear from one frame.

It can fit the larger cell bodies first, predict how they blur, then look for the smaller pip signals in what's left. FAR only needs the body signals.

ARRAY16 can also score how much time a moving sample spends over each part of a cell. After decoding, the known artwork gives the reader a template for refining the alignment.

The extra search takes time, and on a lightly blurred image it can increase pose error. See the [measured tradeoffs](docs/BENCHMARKS.md).

## 4. How does one pad work at different scales?

A 4 m SC2 pad seen straight on through a camera with a focal length of 800 pixels spans 64 pixels at 50 m. At 1 m it would span 3,200 pixels. The 640-pixel-wide camera in the [descent test](docs/DRONE_LANDING_SHOOTOUT.md) can now see only a patch.

**The ID lives at several scales.** All the features have known positions relative to the same center. The reader can work out where that center is even after it leaves the image.

| What the camera can resolve | How it identifies the pad | Reported `tier` |
| --- | --- | ---: |
| Outer square | 8 orientation tiles and 24 coded tiles | 1 |
| One or more of four rings | Data dots between known reference dots | 1 |
| Medium bullseyes | Two smaller dots next to each bullseye | 2 |
| Fine bullseyes | The same idea at 1/11 of the medium spacing | 3 |

This table follows an approach to the pad. The reader itself tries a supplied prior pose first, then the rings, the bullseyes and finally the frame. It can start from a single image.

### How can I tell which bullseye I'm looking at?

Each bullseye has an **address dot** and a **data dot**. Each dot can occupy one of eight angular positions.

A patch of addresses tells you where the patch belongs. The data positions tell you which ID was printed.

Number the positions of each dot from 0 to 7. In the medium field on pad 195, the cell at column 31, row 31 has address position 1 and data position 4. Write those numbers in binary and combine them with XOR, which flips the bits where the second operand has a 1.

```text
Address     001
Data        100
XOR         101  = 5
```

That gives one of nine symbols for ID 195. Do the same calculation on the surrounding eight bullseyes and you get [all nine symbols](docs/math/05-scale-continuous-sc2.md). The reader uses the addresses to propose a placement, then checks the individual addresses and the ID symbols against that proposal.

<details>
<summary>Can I make the same pad at any size?</summary>

At 4 m the medium and fine spacings are 33 mm and 3 mm. At 450 mm the fine address dots would be only 0.03645 mm across. The SVG generator leaves out a field when its address dot would be smaller than 0.10 mm.

A close view needs enough visible, distinct features. Looking at a blank part of the pad or magnifying one dot until it fills the frame can lose the detection. The reader can't infer arbitrary missing detail from the previous image.

[Print dimensions](targets/README.md) · [SC2 codes and geometry](docs/math/05-scale-continuous-sc2.md) · [What the descent tests measure](docs/DRONE_LANDING_SHOOTOUT.md)

</details>

## 5. How does a square give you a pose?

A 100 mm marker seen straight on is 60 pixels wide. A camera with a focal length of 600 pixels sees it at about `600 × 0.100 / 60 = 1 m`. If you enter 110 mm for the same print, you'll estimate 1.1 m instead.

A tilted marker gives more information. The nearer edge can look longer and two parallel sides can appear to converge. Once the ID tells us which corner is which, we can estimate a rotation and a translation that explain the picture.

### How do you measure less than one pixel?

Suppose an edge would give intensity 20 on one side and 220 on the other. A pixel reading 70 is a quarter of the way from dark to light. With uniform illumination and a sharp straight edge, that's consistent with light covering a quarter of the pixel.

The real reader has to allow for blur. On a framed print it can predict how much light the known artwork would send to nearby pixels, then adjust the warp, black and white levels and blur width. On a lattice it can follow both arms of a crossing and look for their common center.

| Quantity | What it tells you |
| --- | --- |
| `corners` | Where the four corners of the **whole print** project, even outside the image |
| `mesh_xy` | Image positions kept by the detector, if any |
| `caracal_extract_points` | Which visible features could be measured on the original image, each paired with its physical position |

For example, a FAR print has a light rim. You can measure the four corners of the dark guard even when the outer edge of the white paper blends into the background.

The fitted geometry extends those measurements to the nominal print corners. Use the measured points for calibration.

### Why does the lens matter?

The simple division by depth assumes a pinhole. A real lens can bend a straight line near the edge of the image.

Brown–Conrady models radial and tangential displacement. Kannala–Brandt uses the ray angle, which helps with fisheye lenses.

Given a lens model, the reader can search a rectified image where lines are straight. When fitting a pose to sensor measurements, it predicts where each feature would land **through that lens**. The distance between the prediction and the measurement is the reprojection error.

### Can two poses explain the same picture?

Yes, within measurement error. Hold a small print almost face-on and tilt its upper edge a little toward or away from you. The difference in the image can be tiny.

This is a **perspective-n-point** (PnP) problem. We know the positions of n points on the paper and their positions in the image. We want the pose that projects the first set onto the second.

For a plane, Caracal uses infinitesimal plane-based pose estimation (IPPE) to get two initial tilts. It refines each pose against the observed pixels, giving less weight to points with large errors.

A planar `pose_ambiguity` ratio near 1 means the two reprojection errors are close. A plausible previous pose can help select between close fits.

The 6 × 6 covariance describes local uncertainty around a chosen solution. It can't represent two separate solutions.

<details>
<summary>What if the image rows were taken at different times?</summary>

A rolling-shutter sensor reads the top and bottom rows at different times. If a camera rotates while the sensor is reading, a vertical edge can lean. Given the readout time and camera velocity, the solver predicts each point at its measured row and reports a pose at the middle of the readout.

Exposure blur spreads a feature **within** a row's exposure. Rolling shutter shifts observations **between** rows. A camera can exhibit both.

[Projection equations, pose branches, timing and covariance](docs/math/03-distortion-pose-and-rig.md)

</details>

## 6. How do you learn the camera parameters?

One frontal image of a square tells you the ratio of focal length to distance. A 600 px lens at 1 m and a 1,200 px lens at 2 m give it the same apparent width. Taking ten copies of that image leaves the same uncertainty.

Tilt the board in different directions and move it across the frame. The right angles and equal physical spacings are known. The way those properties change in the images helps separate focal length, lens distortion and the pose of each view.

The solver first estimates how the plane maps into each image. Then it adjusts one set of lens parameters and a separate board pose for each picture to reduce the reprojection errors.

**Keep the measurements from every view.** In particular, a calibration point near the edge can tell you more about distortion than another one close to the center. After fitting, look at the 4 × 4 coverage map, tilt spread and residuals on images you didn't use for the fit.

### What if I have two cameras?

Imagine that the left camera sees only the left half of a large board and the right camera sees only the right half. Both sets of points have coordinates in the same board frame. That gives the two cameras a shared reference even with no common visible dot.

Calibrate the lenses first. For each synchronized pair the solver estimates one board pose. A single rigid transform from camera 1 to camera 2 must make all the right-camera measurements line up too.

### What if I have several prints or a robot?

For a rigid target, measure how each print sits in the rig. Transform each observed point into that common 3D frame. One rig pose then predicts measurements from several faces, even when some prints are only partly visible.

For a robot, collect **synchronized absolute poses** of the gripper in the base and the board in the camera. Move through rotations about more than one axis. The fixed relationship you're looking for depends on which part carries the camera.

| Setup | What moves with the gripper? | What the solver returns |
| --- | --- | --- |
| Eye in hand | Camera | Camera → gripper |
| Eye to hand | Board | Camera → base |

Compare two exposures. The robot motion and the apparent motion of the board constrain the same unknown mount from two directions. [The hand-eye equations](docs/math/04-calibration-handeye-and-lean4.md#how-do-the-motion-equations-follow) show how the fixed board pose cancels out.

A useful check is to transform the board poses into the frame where the board should be fixed. They should agree across the motions. A timing mismatch, reversed transform or loose mount can spoil that agreement even when every individual picture fits well.

## 7. How does monochrome XR read a covered marker?

![Clean CARACAL_XR_ANCHOR print on the left. On the right, libcaracal gets a cold lock on ID 42 with 55% occlusion and 4/4 corners hidden.](docs/images/08_caracal_xr_profiles.png)

The borderless **16 × 16** square of `CARACAL_XR_ANCHOR` contains **96 fixed cells** for alignment and **160 coded cells** for a 15-bit ID and a 40-bit check. In the right panel, only 72 coded cells are visible through the opening. The reader finds the grid from surviving edges and reads the cells in an order that spreads the missing bits out.

### What stays visible when the corners disappear?

On a cold start, [edge segments](src/caracal_xr/edges.cpp) reveal two families of parallel lines on the paper. In a rectified view the [lattice search](src/caracal_xr/lattice.cpp) looks for a spacing common to both directions. The [reader](src/caracal_xr/acquire.cpp) slides the known pattern of fixed cells over that grid to find the origin and orientation. A supplied pose lets it try the predicted grid first.

Anchor has a 4 × 4 array of checker crossings. Each crossing uses four fixed cells and has two more fixed cells on a diagonal. Four intact crossings with no three in a line can establish a patch. The fixed cells must also distinguish that patch from shifted, rotated and reflected alternatives.

### How does the reader handle gamma and glare?

[Adaptive gamma handling](src/caracal_xr/photometry.cpp) starts with the gray levels the camera actually delivered. The reader samples each cell at the center and four nearby positions. It fits separate, gently sloping brightness planes for ink and paper. A finger can supply a third, nearly constant gray level. Neighboring transitions help identify which two levels belong to the print, even when the finger occupies most of the image patch.

In XR, positive evidence favors ink, negative favors paper and zero means **erased**. Saturated glare can make black ink look white. The reader erases clipped highlights and weakens nearby white votes. If strong white votes greatly outnumber strong black ones, the [decoder](src/caracal_xr/decode.cpp) caps white weight at **10** while black can still reach **63**. It applies this asymmetric cap while the signs still mean physical ink and paper, before undoing the fixed pattern of bit flips used for printing.

### How does the 2D torus walk work?

Imagine that the right edge joins the left and the bottom joins the top. Walk through the input coordinates `(u, v)` from 0 to 15 in row order, with `u` changing fastest. The [layout](src/caracal_xr/layout.cpp) maps each pair to a cell on the square.

```text
(x, y) = (5u + 2v, 3u + 7v) mod 16
```

One step along a row moves five columns right and three rows down, wrapping at the edges. The next row starts two columns right and seven rows down from the previous row's start. The determinant is `5 × 7 − 2 × 3 = 29`, coprime to 16, so the walk visits every cell exactly once. **Skip fixed cells after mapping.** The first four visits show how this works. (0, 0) is fixed, (5, 3) gets bit 0, (10, 6) is fixed and (15, 9) gets bit 1.

Cover columns 0 through 8 of Anchor. Here are twelve consecutive coded bits in decoder order. A dash means the cell is hidden.

```text
Coded bit     115 116 117 118 119 120 121 122 123 124 125 126
Print column   15   8   7   8  13   7  12   1  11   0   5  15
Visible?        Y   –   –   –   Y   –   Y   –   Y   –   –   Y
```

The same strip hides **three bits** at 116–118, **two** at 124–125 and two isolated bits in between. These gaps count coded bits, several of which can belong to one trellis step. Longer gaps occur elsewhere, so the area of an occlusion alone can't predict whether the reader will succeed.

### How does ZTCC-32 bridge a gap?

The encoder remembers the last five input bits, giving **32 states**. Each new bit combines with selected bits of that memory to make parity bits. A bit can therefore leave evidence in several later cells. The encoder starts at zero and clocks in **five zeros** after the message to return to zero. This is a zero-terminated convolutional code.

The 55 message bits and five zeros take **60 clocks**. At each clock the three [generator taps](src/caracal_xr/codec.hpp) `(47,53,75)₈` produce three parity bits. The encoder omits the first output at clocks 0, 3, 6, …, 57. This **puncturing** leaves `60 × 3 − 20 = 160` bits, one for each coded cell.

The decoder assigns zero cost to punctured outputs and erased cells. A visible disagreement costs the strength of its vote.

Draw the 32 states in a column for each clock. Connect each state to the two possible next states, one for an input of 0 and one for 1. This diagram is the **trellis**. Every possible message traces a path from zero back to zero.

The Viterbi pass keeps the cheaper of two ways into each state. It also saves their signed cost difference. Starting at the known final state, the reader follows the cheaper choices backward to recover the best message.

What if that message fails the check? The **differential serial list Viterbi algorithm (SLVA)** uses the saved differences to try alternatives in order of cost. It changes one choice and traces back only until the path rejoins its parent. If a winning path has ties, the reader must resolve the entire equal-cost group. Two admissible winners or an unfinished tie group give no read.

### What does the 40-bit check verify?

[SipHash-2-4](src/caracal_xr/check.cpp) binds the print type, payload length, tenant and payload. In `CARACAL_XR_PUBLIC` mode the library uses a fixed public key so anyone can reproduce the check. In `CARACAL_XR_SECRET` mode the printer and reader share a private 16-byte key. The check authenticates the message under that key. A copy of the same printed pattern carries the same check.

Anchor complements all 40 check bits when their parity is odd. That reversible labeling spreads a one-bit change in the logical check across 39 encoder inputs.

The reader requires an **exact** check match and allows at most **four** disagreements with visible coded cells. Erasures don't count as disagreements. Before decoding, the reader requires each single logical check-bit change to affect at least nine visible coded bits. If two words differ in nine places, no observation can be within four errors of both. The [decoder limits](src/caracal_xr/codec.hpp) are `kMaxErrors = 4` per candidate and `kMaxChecks = 64` exact checks for the entire detection call.

### How does the post-MAC pose fit work?

Once the message authentication code (MAC) passes, the reader can redraw the exact pattern. Each visible pair of unlike neighbors now predicts a dark-to-light edge. The [post-MAC SE(3) refinement](src/caracal_xr/refine.cpp) makes two updates to rotation and translation using those edges through the calibrated lens, accounting for row timing when supplied.

Gamma can shift every apparent edge midpoint toward the same shade. The fit removes that shared offset so the shift doesn't look like a change in depth. Intersecting measured grid lines yields **6–64 sensor observations** in `points`. The four outer `corners` are projections of the fitted pose, marked in `extrapolated_mask`.

[Print and track an XR marker in C](docs/USAGE.md#how-do-i-print-and-track-a-monochrome-xr-marker) · [Read the equations](math.md) · [How the XR SIMD kernels work](simd_details.md#how-does-simd-decode-monochrome-xr)

## 8. How do printable optical data tags carry 16 to 64 bytes?

Fiducial IDs name an entry in a table. Sometimes the paper itself needs to carry a self-contained record—a 16-byte hardware serial and calibration nonce, a 32-byte cryptographic digest, or a 64-byte offline configuration parcel—while still yielding a metric 6-DoF pose and rejecting clutter without false accepts.

`CARACAL_DATA_16B`, `CARACAL_DATA_32B` and `CARACAL_DATA_64B` wrap an `S × S` active square (`20 × 20`, `26 × 26` or `34 × 34` cells) inside a one-cell dark outer frame and a two-cell white quiet zone. Every 2 × 2 block of active cells has one of three jobs:

| Tag size | Payload + 40-bit check (`k`) | Coded cells (`n`) | Active `S × S` | Outer frame `F × F` | Padded print `P × P` | Fixed pilots / format / data quads |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `CARACAL_DATA_16B` | 128 + 40 = 168 bits | 336 | 20 × 20 | 22 × 22 | 26 × 26 | 48 pilots, 16 format, 84 data quads |
| `CARACAL_DATA_32B` | 256 + 40 = 296 bits | 592 | 26 × 26 | 28 × 28 | 32 × 32 | 68 pilots, 16 format, 148 data quads |
| `CARACAL_DATA_64B` | 512 + 40 = 552 bits | 1,024 | 34 × 34 | 36 × 36 | 40 × 40 | 116 pilots, 16 format, 256 data quads |

### How can three edges determine a tilted square?

Suppose a thumb or crop hides one entire side of the dark outer frame. Two intersecting edges alone leave an infinite family of parallelograms. Three edges of a **square** viewed through a calibrated camera do not.

In [`complete_square_from_3_sides`](src/caracal_data/data_vision.cpp#L64-L119), the two opposite surviving edges define planes through the camera center whose cross product gives the 3D direction of those parallel sides. Crossing that direction with the middle edge's plane recovers the perpendicular 3D side vector and the relative depth ratio between its two visible corners. Stepping one side length along the parallel direction places the two missing corners in 3D before reprojecting them to pixels.

Once a candidate quadrilateral is proposed from the 144 radial boundary rays, the reader tests all four quarter-turns against the asymmetric pilot pattern (which differs in at least 16 cells under every non-identity rotation or reflection) and the 16-bit `[16, 5, 8]` first-order Reed–Muller format ring (`d_min = 8`), then polishes the 8-parameter homography across up to 192 outer-frame and internal pilot step edges.

### How do the equalizer, glare filter and Bobcat 1.0 decoder cooperate?

Defocus and printer dot gain bleed each dark cell into its four cardinal neighbors. Because the 48 to 116 pilot cells have known target signs (`−1` for ink, `+1` for paper), [`sample_and_equalize_grid`](src/caracal_data/data_vision.cpp#L951-L1012) estimates one scalar spillover tap `alpha` by least squares on unsaturated pilots and subtracts `alpha` times the four neighbor deviations before quantizing to signed `Q3` soft values.

Next, [`condition_active_grid_bobcat`](src/caracal_data/data_vision.cpp#L1127-L1169) groups the data quads in 224-bit blocks and calls [`Bobcat 1.0`](https://github.com/catid/bobcat)'s [`bobcat_glare_filter_quads224_q4`](https://doi.org/10.5281/zenodo.25764168), which attenuates specular highlights and localized 2 × 2 halo pedestals using integer order statistics and a two-component Gaussian/Cauchy mixture table. After undoing the chosen 2D ink-balancing mask and the 2D toroidal permutation, `bobcat_decode_soft` runs its 32 KiB L1 Griewank-checkpointed memory-11 Zero-Tail trellis and projected-syndrome `IDA*` search (`CARACAL_DATA_ULTRA_FAST` through `CARACAL_DATA_DEEP`), testing at most `max_verify_calls` (`≤ 64`) candidates against the 40-bit `SipHash-2-4` tag (`bobcat_sip40_open`). Only an authenticated codeword writes the payload and 9-point 6-DoF pose to `caracal_data_detection_t`.

[Print and decode a data tag in C](docs/USAGE.md#how-do-i-print-and-decode-an-optical-data-tag) · [Data-tag equations](docs/math/06-printable-data-tags.md) · [Measurements](docs/BENCHMARKS.md)
