# Multi-Scale Drone Landing Pad Shootout (`500 mm` Square, `30 m` to `5 cm`)

> [!NOTE]
> **Historical study.** The charts and counts below describe the original 0.1 synthetic comparison on a Threadripper PRO 9985WX. Caracal 1.0 includes M1 and M3 by default. For current measurements and reproducible commands see [Benchmarks](BENCHMARKS.md). This study did not evaluate flight safety.

---

## 1. Executive Summary: Why Touchdown Wind Drift Breaks Nested Pads

Precision drone landing from `30 m` cruise altitude down to `5 cm` touchdown forces a `600:1` scale change across a single `500 × 500 mm` pad. At `5 cm` above the pad, a downward `VGA` camera (`640 × 480`, `f = 600 px`) sees just **`53.33 × 40.00 mm`** of the surface (`87.27 × 49.09 mm` at `1080p`, `f = 1,100 px`).

Classic multi-scale landing pads nest smaller tags inside larger ones or place auxiliary fine tags around a large primary marker. When the vehicle hovers directly over the pad center (`0 mm` offset), a `20–64 mm` inner tag fills the frame cleanly. Under `80–200 mm` of lateral wind drift during final descent, however, the small centered tag exits the camera frustum while the outer parent border is clipped off-screen — leaving hard-quad detectors blind right before touchdown.

Caracal **`M1`** (`88 × 88` fine cells) and **`M3`** (`66 × 66` fine cells) eliminate discrete scale handoffs by modulating a continuous, self-synchronizing interior micro-lattice directly onto the `8 × 8` coarse `D4 × {+1, -1}` orbit codeword. From `30 m` to `0.3 m`, the coarse `FWHT` reader decodes the whole sheet; below `0.3 m`, `2D FFT` lattice phase estimation plus `FWHT` translation/ID correlation locks 6-DoF pose from **any** `53 × 40 mm` interior patch with zero visible outer borders.

![Seven 500 x 500 mm binary landing-pad geometries at identical physical scale showing the 53.33 x 40.00 mm VGA field of view at 5 cm touchdown under centered hover and 160 mm lateral wind drift](charts/landing_pad_geometries_side_by_side.png)

### Headline Comparison (`500 × 500 mm` Sheet)

| Pad / Reader | All-Descent Recall (`VGA` / `1080p`) | Far `15–30 m` (`VGA` / `1080p`) | Close Wind `80–200 mm` (`VGA` / `1080p`) | Touchdown `5 cm` (`VGA` / `1080p`) | Defocus `200 mm` Drift (`VGA` / `1080p`) | `1080p` CPU `p50 / p95` (`ms`) | `H0` False IDs (`/ 140k`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Caracal `M1`** (`88 × 88`) | **`95.45%` / `99.93%`** | `68.31%` / **`99.50%`** | **`100.00%` / `100.00%`** | **`100.00%` / `100.00%`** | **`100.00%` / `100.00%`** | **`1.99 / 2.72`** | **`0`** |
| **Caracal `M3`** (`66 × 66`) | **`95.62%`** / `99.79%` | `69.71%` / `98.55%` | **`100.00%` / `100.00%`** | **`100.00%` / `100.00%`** | **`100.00%` / `100.00%`** | **`1.93 / 2.47`** | **`0`** |
| **`FAR12_RS16_m8`** (`96 × 96`) | `91.95%` / `98.48%` | `67.36%` / **`99.98%`** | `96.44%` / `96.14%` | `93.43%` / `87.79%` | `93.51%` / `91.29%` | `2.04 / 8.45` | **`0`** |
| **`CARACAL_GRID`** (single-scale) | `68.25%` / `66.59%` | `76.60%` / `99.43%` | `21.03%` / `12.50%` | `0.00%` / `0.00%` | — | `26.58 / 105.10` | — |
| **`CARACAL_FAR`** (single-scale) | `44.30%` / `48.24%` | **`87.29%` / `100.00%`** | `0.00%` / `0.00%` | `0.00%` / `0.00%` | — | `11.16 / 63.04` | — |
| **`P1` Concentric Nested `FAR`** | `68.65%` / `77.72%` | `74.64%` / **`99.98%`** | `5.81%` / `17.25%` | `0.00%` / `1.57%` | `0.00%` / `4.40%` | `70.49 / 152.62` | `12` *(0 mapped)* |
| **`P2` External Multi-Tag `FAR`** | `57.72%` / `72.78%` | `52.81%` / `99.26%` | `24.03%` / `37.95%` | `0.36%` / `2.14%` | `37.13%` / `46.38%` | `48.77 / 156.65` | `1` *(0 mapped)* |
| **`P3` Nested AprilTag 3** (`48h12`) | `57.67%` / `68.47%` | `34.38%` / `63.10%` | `2.73%` / `13.33%` | `0.00%` / `0.00%` | `0.00%` / `1.20%` | `74.30 / 100.45` | **`0`** |
| **`P4 IdealQR`** (erasure-aware) | `55.70%` / `66.93%` | `0.00%` / `0.00%` | `9.59%` / `23.56%` | `14.50%` / `21.86%` | `0.00%` / `6.11%` | `17.79 / 123.24` | **`0`** |
| **`P4 OpenCV`** (`OpenCV 4.6` QR) | `42.47%` / `58.45%` | `0.00%` / `0.00%` | `1.38%` / `20.06%` | `15.50%` / `22.14%` | `0.00%` / `0.49%` | `79.98 / 219.47` | **`0`** |

---

> [!NOTE]
> **`CARACAL_SC2` (`50 m → 3 cm`, `1,667:1` Production Profile):** Beyond the `30 m → 5 cm` (`600:1`) `500 mm` checkerboard study below, `CARACAL_SC2` (`caracal_profile_t = 5`, [Ch. 6 Math Reference](math/06-scale-continuous-sc2.md)) combines `16` golden-angle concentric spot constellations with a `94.6%`-white 2-tier $`d_{\mathrm{sym}} \ge 2`$ `3 × 3` $`\mathrm{GF}(8)`$ De Bruijn micro-torus (`64 × 64` + `256 × 256`), achieving `96 / 96` (`100.0%`) blind centered lock from `50.0 m` to `0.030 m` (`1.03 μm` Z RMS), `96 / 96` (`100.0%`, `16 / 16` at `3 cm`, `2.66 μm` Z RMS) blind lock under `180 mm` wind drift + `14°` tilt + `f/2` defocus, `31 / 32` (`96.9%`) `15 cm → 3 cm` tracked handoff under `15%` mud/dirt + `20°` tilt, and `0 / 650` $`H_0`$ false accepts (`tests/test_caracal_sc2.cpp`).

## 2. Evaluated `500 × 500 mm` Pad Geometries

Every layout is printed within an identical `500 × 500 mm` outer square (`12–235 DN` reflectance, no ground-truth scale or crop hints supplied to any reader):

- **`M1` & `M3` (Caracal Single-Code Multi-Scale):** `11 × 11` coarse print carrying an `8 × 8` `[64, 16]` `D4 × {+1, -1}` orbit codeword (`d = 24`), subdivided continuously into `88 × 88` fine cells (`M1`, `8 × 8` micro-cells per coarse cell, `0.80` fill) or `66 × 66` fine cells (`M3`, `6 × 6` micro-cells per coarse cell). One unified code serves far, mid, and `5 cm` close-up regimes without discrete sub-tags.
- **`FAR12_RS16_m8` (`RS16 m8`):** `12 × 12` coarse `CARACAL_FAR` geometry (`96 × 96` fine cells) combining outer-frame `FWHT` correlation at distance with `GF(256)` Reed–Solomon interior window decoding at close range.
- **`P1` (Concentric Center-Nested `CARACAL_FAR`):** Three concentric `12 × 12` `CARACAL_FAR` markers at `500 / 166.67 / 55.56 mm`. Each child fills its parent's central `4 × 4` payload cells (`erasure_mask = 0x00003c3c3c3c0000`, reducing the parent's rotational Hamming distance from `24` intact to `12` masked). Decoded via two production multi-tag passes (masked for outer/middle, unmasked for inner) selecting the highest `VTC` score.
- **`P2` (External Multi-Scale `CARACAL_FAR`):** Evaluates external child placement (cf. [US 9,791,865 B2](https://patents.google.com/patent/US9791865B2/en) Figures 1, 3, and 4, which illustrate both concentric nesting and placing at least one child level outside the parent's outer boundary). One `330 mm` primary tag occupies `[-250, 80] mm` on both axes, flanked outside its boundary by five `110 mm` mid-scale tags and `34` `36 mm` fine-scale tags (`40` distinct non-overlapping tags total, each retaining its `1`-module white quiet zone).
- **`P3` (Concentric AprilTag 3 `Custom48h12`):** Three concentric `Custom48h12` markers (`10 × 10` total width, `6 × 6` reversed pose border, `2 × 2` unused center) at `500 / 180 / 64 mm` using a bit-center-compatible ID triplet (`3065 / 458 / 2` verified across all `144` bit centers). Decoded with the reference AprilTag 3 C library (`decimate = 1`, edge refinement enabled, Hamming limit `1`).
- **`P4` (Concentric Nested QR `Version 1-H`):** Three concentric `21 × 21` `QR V1-H` symbols (`+2`-module quiet zones) at `500 / 100 / 20 mm`, tested on identical rendered frames with two decoders:
  - **`P4 OpenCV`:** Stock `OpenCV 4.6` `QRCodeDetector` + `SOLVEPNP_IPPE_SQUARE`.
  - **`P4 IdealQR`:** An image-based, erasure-aware `QR V1-H` reader with `1:1:3:1:1` contour finder grouping, projective edge refinement, `9`-point bilinear module integration, and `GF(256)` `RS(26, 9)` (`0x11d`) Berlekamp–Massey + Forney error-and-erasure decoding (`2t + e <= 17`, marking child-occluded parent bytes as known erasures).

---

## 3. Descent & Lateral Wind-Drift Recall (`30 m` to `5 cm`, `58,800` Frames per Reader)

Each reader is evaluated across **`21` altitudes** (`30 m` down to `0.05 m`), **`7` lateral offsets** (`0, 20, 40, 80, 120, 160, 200 mm`), and **`200` randomized roll/azimuth trials** per cell (`29,400` frames on `VGA` + `29,400` frames on `1080p` = **`58,800` frames per reader**):

- **Far (`15–30 m`):** Pools `15 m`, `20 m`, and `30 m` across all offsets (`4,200` frames per camera).
- **Close Center (`0–40 mm`):** Pools `8` close altitudes (`0.05–0.25 m`) across `0, 20, 40 mm` lateral offsets (`4,800` frames per camera).
- **Close Wind (`80–200 mm`):** Pools `8` close altitudes (`0.05–0.25 m`) across `80, 120, 160, 200 mm` lateral offsets (`6,400` frames per camera).

![Correct-ID recall curves from 30 m to 5 cm on VGA and 1080p comparing centered hover (0-40 mm) against lateral wind drift (80-200 mm)](charts/landing_pad_shootout_depth_drift.png)

![Per-altitude and per-offset recall heatmaps across all 21 depths (30 m to 0.05 m) and 7 lateral offsets (0 to 200 mm) on VGA and 1080p](charts/landing_pad_shootout_heatmaps.png)

### `VGA` (`640 × 480`, `f = 600 px`, `29,400` Frames per Reader)

| Reader | Correct Frames | All (`%`) | `15–30 m` (`%`) | `30 m` (`%`) | Close Center (`%`) | Close Wind (`%`) | Close `0 mm` (`%`) | `5 cm` All Offsets (`%`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`M3`** | **`28,111`** | **`95.62`** | `69.71` | `16.07` | **`100.00`** | **`100.00`** | **`100.00`** | **`100.00`** |
| **`M1`** | `28,063` | `95.45` | `68.31` | `13.50` | **`100.00`** | **`100.00`** | **`100.00`** | **`100.00`** |
| **`RS16 m8`** | `27,032` | `91.95` | `67.36` | `4.29` | `97.06` | `96.44` | `99.38` | `93.43` |
| **Disjoint Board** *(1×300 + 64×50 mm `GRID`)* | `23,879` | `81.22` | `34.05` | `0.00` | `64.96` | `83.30` | `59.19` | `21.79` |
| **`P1` Concentric `FAR`** | `20,184` | `68.65` | `74.64` | `24.21` | `70.92` | `5.81` | `85.31` | `0.00` |
| **`CARACAL_GRID`** | `20,066` | `68.25` | `76.60` | `31.79` | `31.31` | `21.03` | `36.38` | `0.00` |
| **`P2` External `FAR`** | `16,971` | `57.72` | `52.81` | `0.00` | `0.58` | `24.03` | `0.00` | `0.36` |
| **`P3` AprilTag 3 `48h12`** | `16,955` | `57.67` | `34.38` | `0.00` | `60.94` | `2.73` | `78.06` | `0.00` |
| **`P4 IdealQR`** | `16,377` | `55.70` | `0.00` | `0.00` | `84.98` | `9.59` | **`100.00`** | `14.50` |
| **`CARACAL_ARRAY16`** | `15,684` | `53.35` | `0.00` | `0.00` | `53.56` | `51.48` | `57.25` | `0.00` |
| **`CARACAL_FAR`** | `13,023` | `44.30` | **`87.29`** | **`62.00`** | `0.00` | `0.00` | `0.00` | `0.00` |
| **`P4 OpenCV`** | `12,485` | `42.47` | `0.00` | `0.00` | `68.73` | `1.38` | `93.62` | `15.50` |

### `1080p` (`1920 × 1080`, `f = 1,100 px`, `29,400` Frames per Reader)

| Reader | Correct Frames | All (`%`) | `15–30 m` (`%`) | `30 m` (`%`) | Close Center (`%`) | Close Wind (`%`) | Close `0 mm` (`%`) | `5 cm` All Offsets (`%`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`M1`** | **`29,379`** | **`99.93`** | `99.50` | `98.50` | **`100.00`** | **`100.00`** | **`100.00`** | **`100.00`** |
| **`M3`** | `29,339` | `99.79` | `98.55` | `95.64` | **`100.00`** | **`100.00`** | **`100.00`** | **`100.00`** |
| **`RS16 m8`** | `28,954` | `98.48` | `99.98` | `99.93` | `96.88` | `96.14` | **`100.00`** | `87.79` |
| **Disjoint Board** *(1×300 + 64×50 mm `GRID`)* | `27,536` | `93.66` | `95.52` | `87.43` | `83.65` | `86.08` | `83.94` | `39.86` |
| **`P1` Concentric `FAR`** | `22,851` | `77.72` | `99.98` | `99.93` | `79.42` | `17.25` | `88.75` | `1.57` |
| **`P2` External `FAR`** | `21,396` | `72.78` | `99.26` | `97.86` | `18.69` | `37.95` | `19.06` | `2.14` |
| **`P3` AprilTag 3 `48h12`** | `20,131` | `68.47` | `63.10` | `86.93` | `73.90` | `13.33` | `87.19` | `0.00` |
| **`P4 IdealQR`** | `19,676` | `66.93` | `0.00` | `0.00` | `91.38` | `23.56` | **`100.00`** | `21.86` |
| **`CARACAL_GRID`** | `19,576` | `66.59` | `99.43` | `98.29` | `12.50` | `12.50` | `12.50` | `0.00` |
| **`P4 OpenCV`** | `17,184` | `58.45` | `0.00` | `0.00` | `88.71` | `20.06` | `96.56` | `22.14` |
| **`CARACAL_ARRAY16`** | `17,046` | `57.98` | `0.00` | `0.00` | `39.83` | `39.92` | `39.81` | `0.00` |
| **`CARACAL_FAR`** | `14,184` | `48.24` | **`100.00`** | **`100.00`** | `0.00` | `0.00` | `0.00` | `0.00` |

### Key Findings from the `58,800`-Frame Descent Sweep

1. **Zero Close-Wind Dropouts on `M1` and `M3`:** Both `M1` and `M3` decoded **`6,400 / 6,400` (`100.00%`)** close-wind frames on `VGA` and **`6,400 / 6,400` (`100.00%`)** on `1080p`, as well as **`1,400 / 1,400` (`100.00%`)** frames at `5 cm` touchdown across all lateral offsets up to `200 mm`. In paired frame-by-frame comparisons across all `12,800` pooled close-wind frames, `M3` succeeded on `11,324` frames where `P1` failed (`0` where `P1` beat `M3`), `11,772` where `P3` AprilTag failed (`0` reverse), and `10,678` where `P4 IdealQR` failed (`0` reverse).
2. **The Concentric- vs. External-Child Dead-Zone Dilemma (`P1`/`P3`/`P4` vs. `P2`):** Concentric designs (`P1`, `P3`, `P4`) work well on dead-center hover (`78%–100%` at `0 mm`), but collapse to `1.4%–9.6%` (`VGA`) and `13.3%–23.6%` (`1080p`) once `80–200 mm` wind drift pushes the tiny inner symbol out of frame. Moving child tags outside the primary tag (`P2`) raises close-wind recall to `24.03%` / `37.95%`, but creates a **center blind spot** (`0.58%` `VGA` / `18.69%` `1080p` on close-center hover) because the large `330 mm` primary tag covers the pad center.
3. **Long-Range Acquisition Ceiling (`15–30 m`):** Neither QR reader decoded a single frame between `15 m` and `30 m` (`0 / 8,400` pooled frames across `VGA` and `1080p`) because `25 × 25`-module `QR V1-H` finder patterns blur below Nyquist. `P4 IdealQR` first reaches `100%` at `10 m` (`1080p`) and `5 m` (`VGA`), where `P4 OpenCV` still reads only `6.43%` and `7.64%`. By contrast, `M1` reads `99.50%` (`1080p`) across `15–30 m` (`98.50%` at `30 m`).

---

## 4. Fixed-Focus Lens Defocus Sweep (`18,000` Frames per Reader)

Downward drone cameras use fixed-focus lenses (`f = 3 mm`), creating severe circle-of-confusion pillbox defocus at `5–25 cm` touchdown altitudes. Testing all **`9` aperture/focus combinations** (`f/2`, `f/2.8`, `f/4` focused at `0.5 m`, `1.5 m`, or `infinity`) across `5` close altitudes at `0 mm` and `200 mm` lateral offset (`4,500` frames per camera and offset = **`18,000` frames per reader**):

| Reader | `VGA` `0 mm` (`%`) | `VGA` `200 mm` (`%`) | `1080p` `0 mm` (`%`) | `1080p` `200 mm` (`%`) | `f/2, inf` `0 / 200 mm` (`%`) | `f/4, 0.5 m` `0 / 200 mm` (`%`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **`M1`** | **`100.00`** | **`100.00`** | **`100.00`** | **`100.00`** | **`100.0 / 100.0`** | **`100.0 / 100.0`** |
| **`M3`** | **`100.00`** | **`100.00`** | **`100.00`** | **`100.00`** | **`100.0 / 100.0`** | **`100.0 / 100.0`** |
| **`RS16 m8`** | `90.91` | `93.51` | `91.73` | `91.29` | `67.2 / 82.2` | `99.6 / 96.0` |
| **`P4 IdealQR`** | `85.47` | `0.00` | `79.20` | `6.11` | `50.7 / 0.0` | `99.2 / 3.8` |
| **`P3` AprilTag 3** | `65.82` | `0.00` | `71.36` | `1.20` | `60.7 / 0.6` | `72.6 / 0.6` |
| **`P1` Concentric `FAR`** | `65.73` | `0.00` | `62.84` | `4.40` | `74.2 / 2.2` | `52.2 / 2.2` |
| **`P4 OpenCV`** | `63.62` | `0.00` | `73.09` | `0.49` | `46.9 / 0.0` | `89.5 / 0.2` |
| **`P2` External `FAR`** | `0.00` | `37.13` | `19.78` | `46.38` | `10.0 / 41.8` | `10.0 / 41.7` |

Both **`M1` and `M3` decoded all `18,000 / 18,000` defocus frames (`100.00%`)**, including wide-open `f/2` focused at `infinity` under `200 mm` wind drift — because low-pass optical pillbox blur preserves the fundamental carrier harmonics extracted by the `2D FFT` lattice estimator and soft-decision `FWHT` correlator.

---

## 5. Decode Latency, 6-DoF Pose Precision & `140,000`-Frame `H0` Clutter Gate

![Optical stress recall matrix, single-thread CPU decode latency (p50 and p95), H0 false-positive counts across 140,000 structured clutter frames, and close-range recall bars](charts/landing_pad_stress_and_cost.png)

Single-thread CPU latency (`p50 / p95`, including misses), 6-DoF pose accuracy (`p50 / p95`), wrong-ID counts across the descent sweep, and false-positive counts on a held-out **`140,000`-frame tag-free `H0` structured-clutter corpus** (`100,000` `160×160`, `20,000` `VGA`, and `20,000` `128×128` frames spanning checkerboards, brick/grid facades, framed binary clutter, nested shapes, shadow/glare, and polygons/text):

| Reader | `VGA` CPU `p50 / p95` (`ms`) | `1080p` CPU `p50 / p95` (`ms`) | `1080p` Rotation `p50 / p95` (`deg`) | Close-Wind Pos `p95` (`VGA` / `1080p` `mm`) | Descent Wrong IDs (`/ 58.8k`) | `H0` Raw / Pad-Mapped False Frames (`/ 140k`) | `H0` Clutter CPU `p50 / p95` (`ms`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`M3`** | **`0.69 / 6.91`** | **`1.93 / 2.47`** | `0.011 / 0.135` | `0.122 / 0.169` | **`0`** | **`0 / —`** | `2.86 / 8.65` |
| **`M1`** | `0.76 / 6.88` | `1.99 / 2.72` | **`0.010 / 0.128`** | **`0.109 / 0.143`** | **`0`** | **`0 / —`** | `3.00 / 8.89` |
| **`RS16 m8`** | `0.78 / 9.08` | `2.04 / 8.45` | `0.007 / 0.244` | — | **`0`** | **`0 / —`** | `3.74 / 11.31` |
| **`CARACAL_ARRAY16`** | `1.15 / 2.28` | `3.90 / 8.08` | `0.041 / 2.760` | — | **`0`** | — | — |
| **`P4 IdealQR`** | `1.70 / 3.86` | `17.79 / 123.24` | `0.080 / 1.570` | — | **`0`** | **`0 / 0`** | **`0.18 / 2.13`** |
| **`CARACAL_FAR`** | `5.94 / 18.43` | `11.16 / 63.04` | `0.057 / 3.800` | — | **`0`** | — | — |
| **`CARACAL_GRID`** | `10.66 / 39.64` | `26.58 / 105.10` | `0.020 / 4.080` | — | **`0`** | — | — |
| **`P3` AprilTag 3** | `10.48 / 11.75` | `74.30 / 100.45` | `0.431 / 11.100` | — | **`0`** | **`0 / 0`** | `0.81 / 9.75` |
| **`P2` External `FAR`** | `14.99 / 57.47` | `48.77 / 156.65` | `0.075 / 5.510` | — | **`0`** | `1 / 0` | `7.53 / 25.16` |
| **`P1` Concentric `FAR`** | `31.53 / 63.38` | `70.49 / 152.62` | `0.153 / 4.090` | — | **`0`** | `12 / 0` | `15.22 / 50.52` |
| **`P4 OpenCV`** | `13.66 / 21.52` | `79.98 / 219.47` | `0.083 / 1.080` | — | **`0`** | **`0 / 0`** | `6.40 / 11.47` |

- **Sub-`2 ms` `1080p` Latency (`35×–41×` Faster than Multi-Tag / AprilTag / OpenCV):** At `1080p`, `M3` (`1.93 ms` `p50`, `2.47 ms` `p95`) and `M1` (`1.99 ms` `p50`, `2.72 ms` `p95`) sustain **`> 360–500 FPS` on a single CPU core**, whereas `P1` (`70.5 ms`), `P3` AprilTag 3 (`74.3 ms`), and `P4 OpenCV` (`80.0 ms` `p50`, `2,933 ms` `p99`, `9,606 ms` max) spend `35×–41×` more CPU searching full-resolution contours and multi-tag hypotheses.
- **Sub-Millimeter Close-Wind Pose & `0 / 140,000` False Accepts:** Across close-wind hover (`5–25 cm`, `80–200 mm` drift), `M1` and `M3` hold `p95` 3D sheet-center error below **`0.17 mm`** with **`0` wrong IDs** across all `58,800` descent frames and **`0` false detections** across all `140,000` structured-clutter `H0` frames. (On `P1`, masking `16` center cells reduces parent Hamming distance from `24` to `12`, allowing `12` unmapped raw clutter detections before pad-ID filtering.)

---

## 6. Extreme Optical Stress & Honest Engineering Tradeoffs

Correct detections **out of `200` `VGA` trials** per isolated stress condition (`0` wrong IDs returned by any reader):

| Stress Condition (`200` `VGA` Trials / Cell) | `M1` | `M3` | `RS16 m8` | `GRID` | `FAR` | `P1` | `P2` | `P3` | `P4 IdealQR` | `P4 OpenCV` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `10 px` sheet (`0°–25°` tilt) | `21` | `23` | `4` | `68` | **`114`** | `41` | `0` | `0` | `0` | `0` |
| `12 px` sheet (`0°–25°` tilt) | `149` | `150` | `134` | `159` | **`188`** | `137` | `14` | `0` | `0` | `0` |
| `15 px` sheet (`0°–25°` tilt) | `187` | `184` | `189` | `191` | **`198`** | **`198`** | `107` | `29` | `0` | `0` |
| `20 px` sheet (`0°–25°` tilt) | `197` | `196` | **`200`** | **`200`** | **`200`** | **`200`** | `197` | `179` | `0` | `0` |
| `30 px` sheet (`0°–25°` tilt) | **`200`** | **`200`** | **`200`** | **`200`** | **`200`** | **`200`** | **`200`** | `131` | `0` | `0` |
| Grazing tilt `78°` (`140 px`) | `199` | `199` | **`200`** | **`200`** | **`200`** | **`200`** | `199` | `168` | `2` | `0` |
| Grazing tilt `80°` (`140 px`) | `192` | `196` | **`200`** | **`200`** | **`200`** | **`200`** | `186` | `171` | `0` | `0` |
| Grazing tilt `82°` (`140 px`) | `145` | `151` | `185` | `199` | **`200`** | **`200`** | `157` | `147` | `0` | `0` |
| Gaussian blur `PSF 2.5 px` (`80 px`) | `196` | `197` | **`200`** | **`200`** | **`200`** | **`200`** | **`200`** | `198` | `0` | `0` |
| Gaussian blur `PSF 3.0 px` (`80 px`) | `179` | `180` | `183` | **`200`** | **`200`** | **`200`** | `68` | `198` | `0` | `0` |
| Linear motion blur `12 px` (`100 px`) | `197` | `198` | **`200`** | **`200`** | **`200`** | **`200`** | `174` | `144` | `0` | `0` |
| Grazing `80°` + `15%` specular glare | `13` | `15` | `11` | **`199`** | `192` | `192` | `100` | `0` | `0` | `0` |
| Harsh sunlight + `gamma = 2.2` (`120 px`) | **`200`** | **`200`** | **`200`** | **`200`** | **`200`** | **`200`** | **`200`** | **`200`** | **`200`** | `191` |
| Close tilt `30°` at `20 cm` (near-centered) | **`200`** | **`200`** | `99` | `19` | `0` | **`200`** | `25` | **`200`** | **`200`** | `178` |
| Close tilt `45°` at `20 cm` (near-centered) | `196` | `192` | `77` | `2` | `0` | **`200`** | `113` | **`200`** | **`200`** | `164` |
| Close tilt `60°` at `20 cm` (near-centered) | `146` | `111` | `46` | `0` | `0` | **`200`** | `139` | **`200`** | **`200`** | `2` |
| Close tilt `30°` at `10 cm` (near-centered) | `158` | `104` | `86` | `0` | `0` | **`200`** | `0` | `186` | **`200`** | `140` |
| Close tilt `45°` at `10 cm` (near-centered) | `66` | `77` | `25` | `0` | `0` | **`200`** | `7` | `192` | **`200`** | `90` |
| Close tilt `60°` at `10 cm` (near-centered) | `26` | `18` | `7` | `0` | `0` | **`200`** | `117` | `193` | **`200`** | `0` |

### When to Choose Each Geometry

- **Vertical / Nadir Drone Landing (`30 m` to `5 cm` with lateral wind drift & fixed-focus defocus):** Choose **`M3` (`VGA`)** or **`M1` (`1080p`, or single-sheet dual-camera fleets)**. Both sustain `100.00%` close-wind and defocus recall down to `5 cm`, `< 2 ms` `1080p` median latency, and `0 / 140,000` clutter false accepts (`M1` also leads `M3` in `4` of the `6` close-tilt stress cells).
- **Steep Close-Range Slant Approaches (`45°–60°` camera pitch at `10–20 cm`, nearly centered):** Perspective foreshortening warps local lattice frequency across a single `2D FFT` patch (`M1` drops to `26 / 200` at `60°`, `10 cm`), whereas a small centered inner quad (`P1` `200 / 200`, `P4 IdealQR` `200 / 200`, `P3` `193 / 200`) fits inside the slanted view when lateral drift stays small.
- **Extreme Grazing Angles with Specular Glare (`80°` + `15%` glare) or Tiny `10 px` Distant Targets:** Shipped **`CARACAL_GRID`** (`199 / 200` glare) and **`CARACAL_FAR`** (`192 / 200` glare, `114 / 200` at `10 px`) remain the strongest profiles whenever a solid outer frame is visible in the camera frustum.
