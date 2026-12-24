# Multi-Scale Drone Landing Pad Shootout (`500 mm` Square, `30 m` to `5 cm`)

> [!NOTE]
> **Historical Caracal 0.1 study (`500 mm` square pads).** The charts and tables below record the original 0.1 synthetic comparison on a Threadripper PRO 9985WX, prior to `CARACAL_SC2`, optional `CARACAL_FLAG_MOTION_BLUR` recovery and later SIMD fastpaths. Caracal 1.0 ships `M1` and `M3` in the unified library; see [Benchmarks](BENCHMARKS.md) for current executable tests and the separate `4.0 m` `SC2` (`50 m` to `3 cm`) experiment. This study did not evaluate flight safety.

---

## 1. Overview: Touchdown Wind Drift on `500 × 500 mm` Pads

Descending from `30 m` cruise altitude to `5 cm` touchdown spans a `600:1` scale ratio across a `500 × 500 mm` pad. At `5 cm` altitude, a downward `VGA` camera (`640 × 480`, `f = 600 px`) sees only **`53.33 × 40.00 mm`** (`87.27 × 49.09 mm` at `1080p`, `f = 1,100 px`).

Concentric nested pads place small child markers (`20–64 mm`; a `64 mm` child already clips slightly along the `40 mm` `VGA` axis at `5 cm`) at the center of a larger parent square. Under `80–200 mm` lateral wind drift near touchdown, the centered child exits the frustum while the `500 mm` outer border clips off-screen. Moving child tags outside the primary tag creates the opposite blind spot over the pad center.

Caracal **`M1`** (`88 × 88` fine cells) and **`M3`** (`66 × 66` fine cells) modulate a self-synchronizing micro-lattice across the entire `8 × 8` coarse codeword. At long and mid range, the coarse `FWHT` reader decodes the framed square (overlapping around `1.5–0.3 m` with the mid-scale `22 × 22` band once the `500 mm` sheet exceeds the `VGA` frame); at close range, `2D FFT` carrier-phase recovery plus `FWHT` window correlation decodes interior patches without visible outer borders under moderate nadir tilts.

*Historical Caracal 0.1 comparison (`500 mm` targets; predates `SC2` and `CARACAL_FLAG_MOTION_BLUR`).*

![Seven 500 x 500 mm binary landing-pad geometries at identical physical scale showing the 53.33 x 40.00 mm VGA field of view at 5 cm touchdown under centered hover and 160 mm lateral wind drift](charts/landing_pad_geometries_side_by_side.png)

### All-Reader Summary (`500 × 500 mm` Sheet, `58,800` Descent Frames / Reader)

| Pad / Reader | `VGA` Overall Recall | `1080p` Overall Recall | `1080p` Median / `p95` (`ms`) |
| :--- | ---: | ---: | ---: |
| **Caracal `M3`** (`66 × 66`) | **`95.62%`** | `99.79%` | **`1.93 / 2.47`** |
| **Caracal `M1`** (`88 × 88`) | `95.45%` | **`99.93%`** | `1.99 / 2.72` |
| **`FAR12_RS16_m8`** (`96 × 96` research baseline) | `91.95%` | `98.48%` | `2.04 / 8.45` |
| **Disjoint Board** (`1×300 + 64×50 mm` `GRID`) | `81.22%` | `93.66%` | — |
| **`P1` Concentric Nested `FAR`** | `68.65%` | `77.72%` | `70.49 / 152.62` |
| **`CARACAL_GRID`** (single-scale) | `68.25%` | `66.59%` | `26.58 / 105.10` |
| **`P2` External Multi-Tag `FAR`** | `57.72%` | `72.78%` | `48.77 / 156.65` |
| **`P3` Nested AprilTag 3** (`Custom48h12`) | `57.67%` | `68.47%` | `74.30 / 100.45` |
| **`P4 IdealQR`** (erasure-aware `QR V1-H`) | `55.70%` | `66.93%` | `17.79 / 123.24` |
| **`CARACAL_ARRAY16`** (borderless `16 × 16`) | `53.35%` | `57.98%` | `3.90 / 8.08` |
| **`CARACAL_FAR`** (single-scale) | `44.30%` | `48.24%` | `11.16 / 63.04` |
| **`P4 OpenCV`** (`OpenCV 4.6` `QR V1-H`) | `42.47%` | `58.45%` | `79.98 / 219.47` |

This historical comparison uses `500 mm` pads; the [SC2 benchmarks](BENCHMARKS.md) cover a separate `4.0 m` pad tested from `50 m` to `3 cm`.

---

## 2. Evaluated `500 × 500 mm` Pad Geometries

All twelve readers operate on identical `500 × 500 mm` outer footprints (`12–235 DN`, zero scale or crop priors). Seven principal multi-scale and nested pad layouts are illustrated in the figure above alongside five single-scale / multi-board baseline readers in the recall tables:

- **`M1` & `M3` (Caracal Single-Code Multi-Scale):** `11 × 11` coarse `[64, 16]` `D4 × {+1, -1}` print (`d = 24`) subdivided into `22 × 22` mid-band and `88 × 88` (`M1`, `0.80` fill) or `66 × 66` (`M3`) fine cells.
- **`FAR12_RS16_m8` (`RS16 m8`):** `12 × 12` coarse `FAR` layout (`96 × 96` fine cells) with `GF(256)` Reed–Solomon interior window decoding.
- **`P1` (Concentric Center-Nested `CARACAL_FAR`):** Three concentric `FAR` tags (`500 / 166.67 / 55.56 mm`), each child occupying its parent's central `4 × 4` payload (`erasure_mask = 0x00003c3c3c3c0000`, reducing parent distance `24 → 12`).
- **`P2` (External Multi-Scale `CARACAL_FAR`):** One off-center `330 mm` primary tag (`[-250, 80] mm`) flanked externally by five `110 mm` mid tags and `34` `36 mm` fine tags (`40` non-overlapping tags; cf. [US 9,791,865 B2](https://patents.google.com/patent/US9791865B2/en) Figs. 1, 3, 4).
- **`P3` (Concentric AprilTag 3 `Custom48h12`):** Three concentric `10 × 10` `Custom48h12` tags (`500 / 180 / 64 mm`, center-compatible IDs `3065 / 458 / 2`), decoded with reference AprilTag 3 (`decimate = 1`, Hamming `<= 1`).
- **`P4` (Concentric Nested QR `Version 1-H`):** Three concentric `21 × 21` `QR V1-H` symbols (`500 / 100 / 20 mm`) decoded by stock `OpenCV 4.6` (`P4 OpenCV`) and by an erasure-aware `RS(26, 9)` reader (`P4 IdealQR`).
- **Additional Baselines in Tables:** Single-scale `CARACAL_FAR`, `CARACAL_GRID`, `CARACAL_ARRAY16`, and a `Disjoint Board` (`1 × 300 mm` + `64 × 50 mm` `GRID` markers).

---

## 3. Descent & Lateral Wind-Drift Recall (`30 m` to `5 cm`, `58,800` Frames / Reader)

Evaluated across **`21` altitudes** (`30 m` to `0.05 m`), **`7` lateral offsets** (`0, 20, 40, 80, 120, 160, 200 mm`) and **`200` roll/azimuth trials** per cell (`29,400` `VGA` + `29,400` `1080p` frames). **Far (`15–30 m`)** pools `15, 20, 30 m` (`4,200` frames/camera); **Close Center (`0–40 mm`)** pools `0.05–0.25 m` across `0–40 mm` (`4,800` frames); **Close Wind (`80–200 mm`)** pools `0.05–0.25 m` across `80–200 mm` (`6,400` frames).

*Historical Caracal 0.1 recall curves and depth-offset heatmaps (`500 mm` targets; pre-`SC2`, pre-`CARACAL_FLAG_MOTION_BLUR`).*

![Correct-ID recall curves from 30 m to 5 cm on VGA and 1080p comparing centered hover (0-40 mm) against lateral wind drift (80-200 mm)](charts/landing_pad_shootout_depth_drift.png)

![Per-altitude and per-offset recall heatmaps across all 21 depths (30 m to 0.05 m) and 7 lateral offsets (0 to 200 mm) on VGA and 1080p](charts/landing_pad_shootout_heatmaps.png)

### `VGA` (`640 × 480`, `f = 600 px`, `29,400` Frames per Reader)

| Reader | Correct Frames | All (`%`) | `15–30 m` (`%`) | `30 m` (`%`) | Close Center (`%`) | Close Wind (`%`) | Close `0 mm` (`%`) | `5 cm` All Offsets (`%`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`M3`** | **`28,111`** | **`95.62`** | `69.71` | `16.07` | **`100.00`** | **`100.00`** | **`100.00`** | **`100.00`** |
| **`M1`** | `28,063` | `95.45` | `68.31` | `13.50` | **`100.00`** | **`100.00`** | **`100.00`** | **`100.00`** |
| **`RS16 m8`** | `27,032` | `91.95` | `67.36` | `4.29` | `97.06` | `96.44` | `99.38` | `93.43` |
| **Disjoint Board** | `23,879` | `81.22` | `34.05` | `0.00` | `64.96` | `83.30` | `59.19` | `21.79` |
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
| **Disjoint Board** | `27,536` | `93.66` | `95.52` | `87.43` | `83.65` | `86.08` | `83.94` | `39.86` |
| **`P1` Concentric `FAR`** | `22,851` | `77.72` | `99.98` | `99.93` | `79.42` | `17.25` | `88.75` | `1.57` |
| **`P2` External `FAR`** | `21,396` | `72.78` | `99.26` | `97.86` | `18.69` | `37.95` | `19.06` | `2.14` |
| **`P3` AprilTag 3 `48h12`** | `20,131` | `68.47` | `63.10` | `86.93` | `73.90` | `13.33` | `87.19` | `0.00` |
| **`P4 IdealQR`** | `19,676` | `66.93` | `0.00` | `0.00` | `91.38` | `23.56` | **`100.00`** | `21.86` |
| **`CARACAL_GRID`** | `19,576` | `66.59` | `99.43` | `98.29` | `12.50` | `12.50` | `12.50` | `0.00` |
| **`P4 OpenCV`** | `17,184` | `58.45` | `0.00` | `0.00` | `88.71` | `20.06` | `96.56` | `22.14` |
| **`CARACAL_ARRAY16`** | `17,046` | `57.98` | `0.00` | `0.00` | `39.83` | `39.92` | `39.81` | `0.00` |
| **`CARACAL_FAR`** | `14,184` | `48.24` | **`100.00`** | **`100.00`** | `0.00` | `0.00` | `0.00` | `0.00` |

### Descent Sweep Conclusions

1. **Close-wind continuity:** `M1` and `M3` were the only designs with zero close-wind and `5 cm` touchdown dropouts across `0–200 mm` lateral offsets (`0` paired close-wind frames where `P1`, `P3` or `P4` decoded and `M3` missed).
2. **Concentric vs. external child tradeoff:** Concentric tags (`P1`, `P3`, `P4`) hold centered hover but drop sharply under `80–200 mm` wind drift, whereas external child placement (`P2`) leaves a dead zone over the `330 mm` primary tag near center.
3. **Long-range finder limit:** Neither `25 × 25`-module QR reader resolved frames at `15–30 m` (first reaching full lock at `10 m` on `1080p` and `5 m` on `VGA`), whereas `8 × 8` coarse `FWHT` correlation stayed above Nyquist at `30 m` on `1080p`.

---

## 4. Fixed-Focus Lens Defocus Sweep (`18,000` Frames per Reader)

Testing **`9` fixed-focus `f = 3 mm` lens settings** (`f/2`, `f/2.8`, `f/4` focused at `0.5 m`, `1.5 m`, or `infinity`) across `5` close altitudes (`5–25 cm`) at `0 mm` and `200 mm` lateral offset (`4,500` frames per camera and offset):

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

Low-pass pillbox defocus attenuates sharp corners while preserving the fundamental lattice carrier harmonics used by `M1` and `M3`'s `2D FFT` + `FWHT` estimator.

---

## 5. Decode Latency, Pose Precision & `140,000`-Frame `H0` Clutter Gate

*Historical Caracal 0.1 optical stress, single-thread latency and `140,000`-frame `H0` clutter comparison (predates `SC2`, `CARACAL_FLAG_MOTION_BLUR` and later SIMD fastpaths).*

![Optical stress recall matrix, single-thread CPU decode latency (p50 and p95), H0 false-positive counts across 140,000 structured clutter frames, and close-range recall bars](charts/landing_pad_stress_and_cost.png)

Evaluated across the descent sweep and a **`140,000`-frame tag-free `H0` structured-clutter corpus** (`100,000` `160×160`, `20,000` `VGA` and `20,000` `128×128` frames of checkerboards, facades, framed binary grids, nested shapes, glare and text):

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

At `1080p`, `M3` (`1.93 ms` median, `~518 FPS` reciprocal; `2.47 ms` `p95`, `~405 FPS`) and `M1` (`1.99 ms` median, `~503 FPS`; `2.72 ms` `p95`, `~368 FPS`) ran `35×–41×` faster at median than `P1`, `P3` AprilTag 3 and `P4 OpenCV`, with `< 0.17 mm` close-wind `p95` position error and `0 / 140,000` clutter false accepts (on `P1`, masking `16` center cells drops parent distance `24 → 12`, admitting `12` unmapped clutter hits before ID filtering).

---

## 6. Optical Stress Matrix & 0.1 Study Tradeoffs

Correct detections **out of `200` `VGA` trials** per condition (`0` wrong IDs returned):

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

### Takeaways from the Original 0.1 Comparison

- **Nadir descent (`30 m` to `5 cm`, `500 mm` pad, wind drift & defocus):** In this 0.1 study, `M3` led on `VGA` and `M1` led on `1080p` across wind-drifted and defocused touchdown views.
- **Steep close-range slant (`45°–60°` tilt at `10–20 cm`, near-centered):** Strong perspective chirp across a single `2D FFT` patch degraded `M1` and `M3`, whereas centered inner quads (`P1`, `P4 IdealQR`, `P3`) remained decodable when lateral drift was small.
- **Extreme grazing glare (`80°` + `15%` glare) or `10 px` distant targets:** Single-scale `GRID` and `FAR` retained the highest recall whenever the full outer guard frame stayed in view.
