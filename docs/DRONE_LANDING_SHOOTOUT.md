# Multi-Scale Landing Pad Evaluation (`CARACAL_SC2`)

> **Navigation:** [Overview](../README.md) · [Practical Usage](USAGE.md) · [Benchmarks](BENCHMARKS.md) · [Math Overview](../math.md) · [Ch. 6 — Scale-Continuous SC2](math/06-scale-continuous-sc2.md)

---

## 1. Overview & Unified 3-Band Binary Geometry

Autonomous vertical landing requires a single passive target that locks reliably at entry altitude (when the entire pad subtends `27–48 px`), transitions smoothly without dead zones as outer features clip past the sensor border, and maintains sub-millimeter 6-DoF pose down to `3–5 cm` touchdown under `100–220 mm` lateral wind drift, tilt, cast shadows, and partial occlusion.

`CARACAL_SC2` (`4,096` IDs `0..4095`) partitions the normalized unit square $`[-0.5, +0.5]^2`$ into three **radially disjoint, `100%`-binary** concentric zones separated by continuous white moats (compatible with standard laser printing, vinyl cutting, CNC stencils, and UV-cured aluminum-composite sign board):

1. **Outer Square Border & `[24, 12, 8]` Golay Spandrel ($`r \ge 0.3083`$):** Solid black outer square frame ($`0.442 \lt \max(\lvert u vert, \lvert v vert) \le 0.496`$) enclosing `32` spandrel binary tiles (`8` $`D_4`$-asymmetric sync bits `0x35` + `24` whitened Extended Binary Golay bits `0x0E42D1`, exact $`d_{\min} = 8`$, cross-$`D_4`$ $`d_{\min} = 6`$). Provides long-range small-card (`26.7–48 px`), `75°–80°` grazing-tilt, and `20–40 px` blur recovery via `3 × 256` Byte-LUT soft ML decoding and `32 × 32` forward-PSF linear deconvolution.
2. **Four Disjoint `18`-Primary `[9, 4, 6]_8` Reed–Solomon Rings ($`u_r \in \{0.2960, 0.2108, 0.1501, 0.1069\}`$):** Geometric scale ratio $`0.712 pprox 1/\sqrt{2}`$ with non-symmetric multi-harmonic primary spacing (`5`-point projective cross-ratio partial-arc acquisition) and doubly-extended $`[9, 4, 6]_8`$ MDS symbols ($`d_{\min} = 6`$, repeated twice per ring for $`d_{\min} = 12`$), recovering exact ID and 6-DoF pose even under `30%–60%` missing wedges when the outer square border is clipped or occluded.
3. **Central Punctured Two-Tier Concentric-Bullseye Micro-Field ($`r \le 0.0785`$):** Radially symmetric `(core, inner moat, ring)` bullseye anchors (`0.000 px` satellite centroid pull) on a `64 × 64` mid-close grid ($`u_P = 0.00825`$, `33.0 mm` on a `4.0 m` pad) and an odd-`11:1` white-moat punctured `256 × 256` touchdown grid ($`u_P = 0.00075`$, `3.0 mm` on a `4.0 m` pad), indexed by a maximal `511`-period coupled 2D $`[9, 6, 3]_8`$ LFSR (`O(1)` single-error + `1/2`-erasure Cramer solver) and $`[9, 4, 6]_8`$ payload satellites.

---

## 2. `4.0 m` Outdoor Helipad Matrix (`50.0 m → 0.03 m`, `78` Cells × `24` Trials)

Evaluated across `1,872` synthetic camera frames (`640 × 480`, `f = 800 px` plus `f = 600 px` wide-FOV checks, `24` paired random poses/IDs per cell, fixed-focus optical PSF, sensor noise, and lighting gradients):

| Condition Group (`4.0 m` Pad) | Cells | Blind ID Recall | Blind 6-DoF Pose Recall | Tracked (`has_prior_pose`) | Wrong IDs |
| :--- | :---: | ---: | ---: | ---: | :---: |
| **`alt22` continuous descent (`50.0 m → 0.03 m`, `12°` tilt)** | `22` | **`99.8%`** (`min 95.8%`) | **`99.6%`** (`0.03°` @ `3 cm`) | **`100.0%`** (`22 / 22` at `100%`) | `0` |
| **`trans_20_40cm` fine `2 cm` transition sweep (`0.20..0.40 m`)** | `11` | **`99.6%`** (`min 95.8%`) | **`99.6%`** (`0.02°–0.09°`) | **`100.0%`** (`11 / 11` at `100%`) | `0` |
| **`lateral_drift` off-center touchdown (`100..220 mm` drift)** | `12` | **`99.3%`** (`min 95.8%`) | **`99.3%`** | **`99.7%`** | `0` |
| **`missing_wedge` radial sector occlusion (`25%..60%` @ `8 m`)** | `6` | **`84.7%`** (`min 75.0%`) | **`84.7%`** | **`88.9%`** | `0` |
| **`slot_dirt` random blotches (`10%, 15%, 25%` @ `8 m`)** | `3` | **`100.0%`** | **`100.0%`** | **`100.0%`** | `0` |
| **`interior_blob` & `dirt + 45% wedge` (`30%..60%` @ `8 m`)** | `5` | **`44.2%`** (`30%`: `91.7%`) | **`44.2%`** | **`45.8%`** | `0` |
| **`grazing_tilt` (`45°..75°` @ `8 m`) & `far_tilt` (`60°..70°` @ `30 m`)** | `7` | **`97.6%`** (`min 83.3%`) | **`97.6%`** | **`98.8%`** | `0` |
| **`optical_blur` (`σ = 2..4 px` defocus, `16..36 px` smear @ `8 m`)** | `6` | **`97.2%`** (`min 91.7%`) | **`97.2%`** | **`97.9%`** | `0` |
| **`print_dpi` quantization (`150, 300, 600 DPI` @ `0.20 m + 180 mm`)** | `3` | **`100.0%`** (`0.0 pp` loss) | **`100.0%`** | **`100.0%`** | `0` |
| **`focal_600px` wide-FOV checks (`50 m`, `0.28 m`, `0.20 m + 180 mm`)** | `3` | **`100.0%`** | **`100.0%`** | **`100.0%`** | `0` |
| **All `78` Outdoor Cells (`1,872` Frames)** | **`78`** | **`94.60%`** | **`94.39%`** | **`95.35%`** | **`0`** |

### Selected Altitude Checkpoints (`50.0 m → 0.03 m`, `4.0 m` Pad, Blind Single-Frame)

| Altitude `z` | Active Band | Blind ID / Pose Recall | Median Rotation Error |
| ---: | :--- | ---: | ---: |
| `50.00 m` | `[24, 12, 8]` Golay border + Ring `0` (`37.8 px` radius) | `100.0% / 100.0%` | `0.32°` |
| `20.00 m` | Rings `0–2` (`[9, 4, 6]_8` multi-ring consensus) | `100.0% / 100.0%` | `0.33°` |
| `5.00 m` | Rings `0–3` (`72` primaries + `72` data spots) | `100.0% / 100.0%` | `0.08°` |
| `1.00 m` | Inner rings (`outer border clipped`) | `100.0% / 100.0%` | `0.12°` |
| `0.40 m` | Ring `3` → `64 × 64` Tier M bullseye handoff | `100.0% / 100.0%` | `0.03°` |
| `0.28 m` | `64 × 64` Tier M bullseye micro-field | `100.0% / 100.0%` | `0.04°` |
| `0.10 m` | Tier M + `256 × 256` punctured Tier F bullseyes | `100.0% / 100.0%` | `0.23°` |
| `0.05 m` | `256 × 256` punctured Tier F bullseyes | `100.0% / 100.0%` | `0.03°` |
| `0.03 m` | `256 × 256` punctured Tier F bullseyes (`3 cm` touchdown) | `100.0% / 100.0%` | `0.03°` |

---

## 3. `500 mm` Indoor Pad Matrix (`15.0 m → 0.05 m`, `29` Cells × `24` Trials)

On a `500 × 500 mm` indoor pad (`640 × 480`, `f = 800 px`, `696` frames), `CARACAL_SC2` spans `300:1` range from a `26.7 px` distant card at `15.0 m` down to `5 cm` close-up hover where the outer border and outer rings lie completely outside the viewport:

| `500 mm` Indoor Regime | Representative Cells | Blind ID / 6-DoF Pose Recall | Median Rotation Error | Wrong IDs |
| :--- | :--- | ---: | ---: | :---: |
| **Far acquisition (`15.0 m`, `10.0 m`, `6.0 m`)** | `26.7 px`, `40.0 px`, `66.7 px` full pad | `100.0% / 93.1%` (`100%` @ `<= 10 m`) | `0.23°–2.56°` | `0` |
| **Mid approach (`3.5 m`, `2.0 m`, `1.0 m`)** | Unclipped concentric rings | `100.0% / 100.0%` | `0.13°–0.62°` | `0` |
| **Clipped close-up (`0.50, 0.25, 0.14, 0.08, 0.05 m`)** | Outer border clipped out of frame | `99.2% / 98.3%` (`100%` @ `0.05–0.25 m`) | `0.03°–0.08°` | `0` |
| **Off-center close-up drift (`35 mm @ 8 cm`, `25 mm @ 5 cm`)** | Pure interior micro-field crop | `95.8% / 87.5%` (`100%` @ `5 cm`) | `0.21°–0.63°` | `0` |
| **Steep grazing tilt (`45°, 60°, 70°, 75°, 80°` @ `1.5 m`)** | Up to `5.76:1` foreshortening (`80°`) | `94.2% / 94.2%` (`83.3%` @ `80°`) | `0.05°–0.30°` | `0` |
| **Missing sector wedges (`30%, 45%, 60%` @ `1.5 m`)** | Partial-arc `[9, 4, 6]_8` recovery | `76.4% / 72.2%` (`70.8%` @ `60%` wedge) | `0.71°–1.02°` | `0` |
| **Blur & lighting (`20 px` smear, `σ = 3–5 px`, `5:1` shadow)** | `sRGB γ = 2.2` + hard shadow edge | `100.0% / 100.0%` (`79.2%` ID @ `40 px`) | `0.08°–1.73°` | `0` |
| **All `29` Indoor Cells (`696` Frames)** | `15.0 m → 0.05 m` + stress | **`89.08% / 85.49%`** | — | **`0`** |

Compare single-scale profiles when selecting a target:
- Use **`CARACAL_FAR`** when you only need long-range / grazing-tilt detection of a small unclipped square (`20–80 px`) without close-up borderless hover.
- Use **`CARACAL_GRID`** (`49` `X`-saddles) or **`CARACAL_ARRAY16`** (`225` `X`-saddles, `0.26 ms` median) for camera/stereo calibration boards, tabletop manipulation, and `CARACAL_FLAG_MOTION_BLUR` (`0–40 px` shutter smear recovery).
- Use **`CARACAL_SC2`** whenever a single passive target must maintain continuous ID and 6-DoF pose across `300:1` to `1,667:1` scale changes (`50 m → 3 cm` on `4.0 m` outdoor pads or `15 m → 5 cm` on `500 mm` indoor pads).

---

## 4. Negative-Control False-Accept Audit & Single-Thread Clutter Latency

Across `1,000` structured `640 × 480` non-marker clutter frames (`250` architectural/tarmac edge scenes, `250` high-contrast checkerboards/grids, `250` natural gravel/foliage textures, and `250` periodic dot/ring patterns) plus `600` near-valid adversarial frames (`200` random `GF(8)` bullseye lattices, `200` random `18`-spot concentric rings, and `200` random `32`-tile square frames) on a single Threadripper 9980X core:

| Negative Suite (`640 × 480`, `1T`) | Frames | False Accepts | `p50` Latency | `p95` Latency | `p99` Latency | Max Latency |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Common `H0` structured clutter (4 families)** | `1,000` | **`0 / 1,000`** | `8.59 ms` | `14.96 ms` | `15.66 ms` | `15.99 ms` |
| **Adversarial near-valid rings, frames & `GF(8)` bullseyes** | `600` | **`0 / 600`** | `< 9.5 ms` | `< 15.5 ms` | `< 16.0 ms` | `< 16.5 ms` |
