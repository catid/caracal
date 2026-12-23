# Caracal Benchmarks & Validation (`0.1.0-alpha` Preview)

> **Preview Posture (`0.1.0-alpha`):** All numbers below come from reproducible single-thread C++20/C99 test harnesses and Blender Cycles optical simulations. The `caracal.h` C99 ABI and printed code dictionaries are **not frozen yet** and will be refined prior to a `1.0` print freeze.

---

## 1. Algebraic Parameters of Shipped `0.1.0-alpha` Profiles

`CARACAL_FAR` and `CARACAL_GRID` share the `[64, 16]` 8-coset $`D_4 \times \{\pm 1\}`$ semilinear trace-orbit codebook (`3,664` free orbits `0..3663`, exact minimum Hamming distance $`d = 24`$ across all `16` rotation, mirror, and contrast-polarity states, with residual distance $`d_{\mathrm{res}} = 20`$ under a $`2 \times 2`$ center cutout and $`d_{\mathrm{res}} = 12`$ under any $`\le 16`$-cell `erasure_mask`). `CARACAL_ARRAY16` provides `4,096` borderless `16×16` sheet IDs (`0..4095`).

| Profile | Print Width (Cells) | Payload Structure | Fixed Interior `X`-Saddles | Coarse Rotational Distance |
| :--- | ---: | :--- | ---: | ---: |
| `CARACAL_FAR` | `12` | Solid `8×8` + `1`-cell black border + `1`-cell white quiet zone | `0` | `24` |
| `CARACAL_GRID` | `11` | `CSHC-16` `8×8` + `1`-cell black border + `0.5`-cell white quiet zone | `49` | `24` |
| `CARACAL_ARRAY16` | `16` | Frameless `CSHC-16` `16×16` (`64×64` microgrid, no outer border) | `225` | Window-synchronized |

For zero-corner interior crops (`0 / 4` outer corners visible), every $`4 \times 4`$ cell window (`16` cells = `16` sync bits + `48` fine payload bits) is certified across all dictionary ID pairs (`3,664` `CARACAL_GRID` IDs and `4,096` `CARACAL_ARRAY16` IDs) and all signed window state pairs (`tests/caracal_windows.cpp`):

| Family | Signed `4×4` Window States | Distinct State Pairs | Min Sync Distance (`/16`) | Within-State ID Distance (`/48`) | Min Joint Cross-State Distance (`/64`) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `CARACAL_GRID` | `50` | `1,225` | `4` | `11` | `10` |
| `CARACAL_ARRAY16` | `338` | `56,953` | `3` | `13` | `6` |

Exhaustive finite-crop distance certification on the coarse `[64, 16]` $`D_4 \times \{\pm 1\}`$ body codebook alone (`3,664` IDs × `16` symmetries, `tests/caracal_windows.cpp`) demonstrates why `CARACAL_GRID` combines coarse cell polarities with perimeter `CSHC-16` pip and sync slots on partial interior crops:

| Visible / Surviving Coarse Geometry | Distinct Crop Placements | Coarse-Only $`d_{\min}`$ | `CARACAL_GRID` Joint $`d_{\min}`$ |
| :--- | ---: | ---: | ---: |
| Contiguous `4×4` window (`16 / 64` cells) | `25 / 25` | `0` (all `25` collide) | **`10`** (`/64` body + sync + pips) |
| Contiguous `3×8` or `8×3` strip (`24 / 64` cells) | `6 / 6` | `2` | **`>= 14`** |
| Contiguous `5×5` window (`25 / 64` cells) | `16 / 16` | `2..3` | **`>= 16`** |
| Contiguous `6×6` window (`36 / 64` cells) | `9 / 9` | `6..7` | **`>= 22`** |
| Arbitrary `4×4` erasure (`48 / 64` surviving cells) | `25 / 25` | **`10..12`** (`12` centered) | **`>= 30`** |

---

## 2. SIMD `FWHT` Kernel & Full-Frame Detector Latency

Single-orientation `[4096]` signed `int16_t` Fast Walsh–Hadamard Transform (`FWHT`) latency (including runtime ISA dispatch, 64-sample projection, radix-4 transform, and top-2 runner-up tracking inside `8 KiB` of stack scratch, `0` heap allocations, `0` BSS bytes):

| Platform & ISA Backend | `FWHT` Median (`p50`) | `FWHT` Tail (`p95`) | Transform Scratch |
| :--- | ---: | ---: | ---: |
| x86-64 `AVX-512BW` (AMD Threadripper PRO 9985WX, fused projection + radix-4) | **`0.200 µs`** | `0.212 µs` | `8 KiB` stack |
| x86-64 `AVX2` (AMD Threadripper PRO 9985WX, 16-lane `int16_t`) | **`0.704 µs`** | `0.751 µs` | `8 KiB` stack |
| ARM64 `NEON` (8-lane `int16x8_t`) | **`2.230 µs`** | — | `8 KiB` stack |
| Portable C++20 `Scalar` (AMD Threadripper PRO 9985WX) | `6.595 µs` | `6.628 µs` | `8 KiB` stack |

For quads with **asymmetric specular glare or partial occlusion** (where zeroed saturated cells break $`D_4`$ mask symmetry across the `8` dihedral orientations), `libcaracal` lazily unpacks `kD4Words[3664]` once per frame (`5.12 µs` SWAR `8×8` transpose into `59.4 KiB` of `caracal_workspace_t`, **`+0 B` `.rodata` / `.wasm`**) and evaluates exact unquantized `int16_t` `16×4` nibble-LUT dot products across all `3,664 × 8 = 29,312` signed codeword orientations (`0` vector stack spills):

| Platform & ISA Backend (`scoreAsymD4`, `29,312` States) | Latency / Quad | Throughput | Speedup vs `64×` `4096`-pt SIMD `FWHT` |
| :--- | ---: | ---: | ---: |
| x86-64 `AVX-512BW` (AMD Threadripper PRO 9985WX, `64` IDs/iter `vpshufb`) | **`5.33 µs`** | `187.8 k/s` | **`20.64×`** (`109.92 µs` -> `5.33 µs`) |
| x86-64 `AVX2` (AMD Threadripper PRO 9985WX, `32` IDs/iter `vpshufb`) | **`8.56 µs`** | `116.8 k/s` | **`12.84×`** (`109.92 µs` -> `8.56 µs`) |
| ARM64 `NEON` (`Neoverse-V2`, baseline `ARMv8.0-A`, `16` IDs/iter `2× vqtbl1q_u8`) | **`25.95 µs`** | `38.5 k/s` | **`9.67×`** (`250.89 µs` -> `25.95 µs`) |
| Portable C++20 `Scalar` (AMD Threadripper PRO 9985WX / `Neoverse-V2`) | `68.53 µs` / `151.96 µs` | `14.6 k/s` / `6.6 k/s` | `1.60×` / `1.65×` |

End-to-end single-thread full-frame detection + 6-DoF pose estimation latency in milliseconds (`p50 / p95`, `200` trials per cell, `120 px` marker at `640×480` VGA $`f_x = 600`$ and `1920×1080` HD $`f_x = 1100`$, AMD Threadripper PRO 9985WX):

| Resolution | Detector / Profile | Single-Tag (`ms` `p50/p95`) | Multi-Tag (`ms` `p50/p95`) | Tag-Free $`H_0`$ Clutter (`ms` `p50/p95`) |
| :--- | :--- | ---: | ---: | ---: |
| `640×480` | `CARACAL_FAR` | **`2.71 / 2.97`** | `15.10 / 19.83` | `20.88 / 52.03` |
| `640×480` | `CARACAL_GRID` | **`3.61 / 4.16`** | `17.88 / 22.79` | `22.99 / 55.05` |
| `640×480` | `CARACAL_ARRAY16` | **`1.01 / 2.25`** | **`2.57 / 2.99`** | **`2.44 / 5.09`** |
| `640×480` | AprilTag 3 `36h11` (`decimate=1`) | `12.66 / 14.74` | `12.66 / 14.74` | `9.38 / 12.71` |
| `1920×1080` | `CARACAL_FAR` | **`3.26 / 4.59`** | **`32.51 / 43.93`** | **`39.36 / 114.72`** |
| `1920×1080` | `CARACAL_GRID` | **`4.14 / 6.30`** | **`36.77 / 52.81`** | **`47.47 / 125.79`** |
| `1920×1080` | `CARACAL_ARRAY16` | **`2.98 / 8.18`** | **`11.95 / 18.37`** | **`10.08 / 15.45`** |

Bare-metal `ARM64` (`Neoverse-V2` `aarch64`, `64 KiB` pages, baseline `ARMv8.0-A` NEON with `0` Q-register spills, padded mobile Y-plane `stride = width + 64`) single-thread full-frame detection + 6-DoF pose latency (`p50` ms and FPS across `GCC 13.3` and `Clang 18.1` with the full 16-state $`D_4 \times \{\pm 1\}`$ codebook):

| Resolution | Profile | Mode | `GCC 13.3` `p50` (`ms` / `FPS`) | `Clang 18.1` `p50` (`ms` / `FPS`) |
| :--- | :--- | :--- | ---: | ---: |
| `1280×720` | `CARACAL_FAR` | Single-Tag | **`4.86 ms` (`205.9 FPS`)** | **`5.76 ms` (`173.7 FPS`)** |
| `1280×720` | `CARACAL_FAR` | Tag-Free $`H_0`$ Clutter | `16.31 ms` (`61.3 FPS`) | `15.96 ms` (`62.7 FPS`) |
| `1280×720` | `CARACAL_GRID` | Single-Tag | **`7.94 ms` (`126.0 FPS`)** | **`9.54 ms` (`104.9 FPS`)** |
| `1280×720` | `CARACAL_GRID` | Tag-Free $`H_0`$ Clutter | `16.84 ms` (`59.4 FPS`) | `16.48 ms` (`60.7 FPS`) |
| `1280×720` | `CARACAL_ARRAY16` | Single-Tag | **`1.92 ms` (`521.9 FPS`)** | **`1.62 ms` (`615.7 FPS`)** |
| `1280×720` | `CARACAL_ARRAY16` | Tag-Free $`H_0`$ Clutter | **`0.59 ms` (`1,707.3 FPS`)** | **`0.60 ms` (`1,677.8 FPS`)** |
| `1920×1080` | `CARACAL_FAR` | Single-Tag | **`8.52 ms` (`117.4 FPS`)** | **`10.04 ms` (`99.6 FPS`)** |
| `1920×1080` | `CARACAL_GRID` | Single-Tag | **`13.34 ms` (`75.0 FPS`)** | **`16.06 ms` (`62.3 FPS`)** |
| `1920×1080` | `CARACAL_ARRAY16` | Single-Tag | **`2.63 ms` (`380.3 FPS`)** | **`2.26 ms` (`443.1 FPS`)** |
| `1920×1080` | `CARACAL_ARRAY16` | Tag-Free $`H_0`$ Clutter | **`1.33 ms` (`753.3 FPS`)** | **`1.34 ms` (`743.7 FPS`)** |
| `1920×1080` | AprilTag 3 `36h11` (`decimate=1`) | `96.06 / 132.16` | `96.06 / 132.16` | `83.64 / 112.65` |

---

## 3. Optical Robustness & Zero-Corner Occlusion (`200` Paired Trials / Condition)

Across `109` optical conditions (`65,400` positive trials total across the three `Caracal` profiles), `libcaracal` committed **`0` wrong IDs**. Counts below report exact ID + 6-DoF pose recoveries out of `200` paired optical draws per condition:

| Optical Stress Condition | `CARACAL_FAR` (`/200`) | `CARACAL_GRID` (`/200`) | `CARACAL_ARRAY16` (`/200`) | AprilTag 3 `36h11` (`d=1`) (`/200`) |
| :--- | ---: | ---: | ---: | ---: |
| Small footprint (`30 px` print width) | **`200`** | **`200`** | — | **`200`** |
| Grazing tilt `78°` | **`200`** | **`200`** | — | **`200`** |
| Grazing tilt `80°` | **`200`** | **`200`** | — | `199` |
| Grazing tilt `82°` | **`200`** | `190` | — | `163` |
| Grazing tilt `82°` + `15%` specular glare | **`166`** | `165` | — | `0` |
| Defocus blur ($`\sigma = 2.5\text{ px}`$ PSF) | **`200`** | **`200`** | — | **`200`** |
| Defocus blur ($`\sigma = 3.0\text{ px}`$ PSF) | **`200`** | **`200`** | — | **`200`** |
| Linear motion blur (`12 px`) | **`200`** | **`200`** | — | **`200`** |
| Dim low-contrast (`20 px`, `45/165 DN`, $`\sigma = 1.2\text{ px}`$) | **`101`** | `65` | `0` | `4` |
| Centered crop (`25%` area, **`0 / 4` outer corners**) | `0` | **`200`** | **`200`** | `0` |
| Centered crop (`35%` area, **`0 / 4` outer corners**) | `0` | **`200`** | **`200`** | `0` |
| Centered crop (`50%` area, **`0 / 4` outer corners**) | `0` | **`200`** | **`200`** | `0` |
| Centered crop (`75%` area, **`0 / 4` outer corners**) | `0` | **`200`** | **`200`** | `18` |

---

## 4. Null-Hypothesis Clutter Audit ($`H_0`$)

Each profile was tested with `multiple = 1` enabled across `100,000` distinct `160×160` structured clutter crops (checkerboards, barcodes, text, grids, high-contrast edges) and `20,000` `640×480` VGA clutter frames (**`8.704 × 10^9` pixels** per profile):

| Detector (`multiple = 1`) | Frames Tested | Total Pixels Scanned | False Accepts | Wrong Positive IDs (`/21,800`) |
| :--- | ---: | ---: | ---: | ---: |
| `CARACAL_FAR` | `120,000` | `8,704,000,000` | **`0`** | **`0`** |
| `CARACAL_GRID` | `120,000` | `8,704,000,000` | **`0`** | **`0`** |
| `CARACAL_ARRAY16` | `120,000` | `8,704,000,000` | **`0`** | **`0`** |
| AprilTag 3 `36h11` (`d=1`) | `120,000` | `8,704,000,000` | `5` | `0` |

*Methodological note:* Zero false accepts over `120,000` synthetic and natural-negative frames confirm threshold calibration against structured clutter (including 1D barcode rejection), but do not establish a population false-accept rate on unseen camera deployments.

### Adversarial `4×4` Window & Specular-Glare Stress Audit (`CARACAL_GRID` & `CARACAL_ARRAY16`)

`CARACAL_GRID` and `CARACAL_ARRAY16` score interior `X`-saddle meshes with an exact 4-term Joint Pip Walsh expansion (`int16_t` quantization `scale = 90` on `64`-cell `CARACAL_GRID` and `scale = 30` on `256`-cell `CARACAL_ARRAY16`, zero `int16_t` butterfly overflow), coupled with a 5-axis $`H_0`$ gate (active saddle support, orthogonal + radial same-quadrant pip step and interior body coherence, 1D stripe veto, $`L_1 / L_2`$ runner-up margin, and calibrated VTC log-evidence with `+1.0` bit prior debit each for `ALLOW_MIRRORED` and `ALLOW_INVERTED`) and $`C_4`$-invariant deduplicated multi-window sheet union:

- **Adversarial $`H_0`$ Torture Suite (`8` families including foreign binary QR grids, rotated checkerboards, 1D barcodes, brick/tile lattices, and Gaussian noise across all `4` `MIR` / `INV` flag combinations):** **`0 / 48,000`** `4 px/cell` window false locks, **`0 / 40,000`** `24 px/cell` window false locks, **`0 / 19,935`** `linkMesh` false-base locks, and **`0 / 10,000`** full-frame `caracal_detect` false accepts.
- **Zero-Corner `4×4` Crop Under `2×2` Interior Noisy Specular Glare (`248..255 DN` non-flat glare + $`\sigma = 0.95`$ Gaussian sensor noise):** **`346 / 400` (`86.5%`)** exact-ID lock at `4 px/cell` and **`399 / 400` (`99.8%`)** at `24 px/cell`, with **`0` wrong IDs**.

---

## 5. Known-Erasure Cutouts & Research Preview Capabilities

### A. Center Cutouts (`erasure_mask` — Shipped in `caracal.h`)
Replacing the central $`4 \times 4`$ payload cells (`16` of `64` cells, `erasure_mask = 0x00003c3c3c3c0000`) with arbitrary non-fiducial artwork (stripes, concentric rings, or a solid vector emblem; `60` trials × `3` artworks = `180` trials per condition) leaves residual cyclic Hamming distance $`d_{\mathrm{res}} = 12`$ ($`d_{\mathrm{res}} = 20`$ for a $`2 \times 2`$ hole `0x0000001818000000`):

| Condition (`4×4` `16`-Cell Center Emblem) | `CARACAL_FAR` Unmasked | `CARACAL_FAR` + `erasure_mask` | `CARACAL_GRID` Unmasked | `CARACAL_GRID` + `erasure_mask` |
| :--- | ---: | ---: | ---: | ---: |
| Nominal (`120 px`) | `148 / 180` | **`180 / 180`** (`0.15 mm` `p50`) | `149 / 180` | **`180 / 180`** (`0.14 mm` `p50`) |
| Steep grazing (`82°` tilt) | `147 / 180` | **`180 / 180`** (`6.72 mm` `p50`) | `138 / 180` | **`180 / 180`** (`7.11 mm` `p50`) |
| Long range (`15 px` tag) | `58 / 180` | **`180 / 180`** | `67 / 180` | **`177 / 180`** |
| `4:1` shadow + `15%` specular glare | `133 / 180` | **`156 / 180`** | `142 / 180` | **`171 / 180`** |

### B. Polarity- & Mirror-Aware Direct Part Marking ($`D_4 \times \{\pm 1\}`$ — Shipped via `detect_flags`)
A `[64, 16]` 8-coset `GF(64)` trace subcode quotiented by the `16`-element symmetry group $`D_4 \times \{\pm 1\}`$ (`4` rotations × `2` reflections × `2` global contrast polarities) yields **`3,664` free signed orbits** at exact minimum Hamming distance $`d = 24`$ (`0` mirror or polarity aliases; `0.49 µs` positive / `0.93 µs` $`H_0`$ full 8-coset `AVX-512BW` `FWHT`):
- **Globally contrast-inverted brushed metal (`30 / 45 / 60 DN` anisotropic grain):** **`600 / 600` (`100%`)** recall, **`0` wrong IDs**, and **`0 / 20,000`** $`H_0`$ clutter accepts (vs `0 / 600` for polarity-fixed `CARACAL_FAR` and default single-pass `AprilTag`).

### C. Extreme Fisheye (`170°`) & Cylindrical Surface Calibration (Research Preview)
- **`170°` Equisolid Fisheye (`100` views, outer-20% high-distortion sensor perimeter):** Local `X`-saddle mesh growth recovers **`80.3%`** of outer-perimeter corners with **`0` wrong labels**, `0.057%` $`f_x`$ error, and `0.000059` $`k_1`$ error (vs `31.9%` / `39.2%` outer recall for `OpenCV ChArUco 6×6` / `4×4`, and `73.8%` outer recall for `AprilGrid` `tag36h11`; `AprilGrid` achieves tighter overall reprojection RMS `0.1386 px` vs `0.2725 px`).
- **Curved Cylindrical Surfaces (`30 / 50 / 100 mm` diameter pipes up to `40°` view angle):** **`360 / 360` (`100%`)** lock with **`0.883°` / `0.064 mm`** median pose error via strip saddle unwarping (where planar quad detectors collapse to `60 / 360`).

---

## 6. Close-Range Geometric Limits & Pre-`1.0` Roadmap

At normal incidence with a VGA camera ($`640 \times 480`$, $`f = 600\text{ px}`$), the physical field of view at distance $`z`$ is $`(640z/600,\; 480z/600)`$ — just **`53.3 × 40.0 mm`** at $`z = 50\text{ mm}`$. Guaranteeing a complete $`4 \times 4`$ cell window across every camera roll angle $`\theta`$ and translational phase requires physical cell pitch $`p`$ satisfying:

```math
p \le \frac{20\sqrt{2}}{4.5} \approx 6.285\text{ mm}
```

Accordingly, on a `420 mm` `CARACAL_GRID` (`38.2 mm` pitch) or `500 mm` `CARACAL_ARRAY16` (`31.25 mm` pitch), uninterrupted full-window lock extends from `15–20 m` down to `~0.16–0.18 m` (as shown in the rooftop drone descent). Reaching `50 mm` contact altitude on a `500 mm` pad requires finer micro-subdivision, which is an active target for the `1.0` print specification alongside:
1. Adding an optional user-supplied pixel-to-ray lens distortion callback (`struct_size`-versioned `caracal_config_t`) for direct fisheye PnP;
2. Expanding empirical validation from synthetic Cycles + real negative photos to physical printed markers across global-shutter and rolling-shutter cameras.

---

## 7. Prior Art & Credits

Caracal builds on decades of open fiducial marker and coding-theory research:
- **AprilTag 1 / 2 / 3:** Edwin Olson (2011), John Wang & Edwin Olson (2016), Maximilian Krogius, Acshi Haggenmiller & Edwin Olson (2019).
- **ArUco & ChArUco:** Sergio Garrido-Jurado, Rafael Muñoz-Salinas, Francisco José Madrid-Cuevas & Manuel Jesús Marín-Jiménez (2014).
- **Rune-Tag, Stag & TopoTag:** Filippo Bergamasco et al. (2011), Burak Benligiray, Cihan Topal & Cuneyt Akinlar (2019), Guoxing Yu et al. (2020).
- **Fast Walsh–Hadamard & First-Order Reed–Muller Decoding:** Green machine / Sylvester-Hadamard soft-decision correlation decoding (Green 1966; MacWilliams & Sloane 1977).
