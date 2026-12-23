# Caracal Mathematical Specification & Chapter Index (`CARACAL_1.0`)

> **Navigation:** [Overview](README.md) · [5-Minute Math Overview](math.md) · [Practical Usage](docs/USAGE.md) · [Benchmarks](docs/BENCHMARKS.md) · [Drone Landing Shootout](docs/DRONE_LANDING_SHOOTOUT.md)

This index maps the algebraic code constructions, soft-decision Fast Walsh–Hadamard Transform (`FWHT`) decoders, `CSHC-16` interior window combinatorics, multi-scale `2D FFT` + branch-and-bound pruning, projective/fisheye camera geometry, 6-DoF pose uncertainty, multi-marker 3D rigs, IMU rolling-shutter compensation, zero-OpenCV intrinsic/stereo/hand-eye calibration, and Zero-Mathlib Lean 4 formal proofs for **`CARACAL_1.0`**.

---

## 1. Chapter Directory

| Chapter | Core Mathematical Topics |
| :--- | :--- |
| **[Ch. 1 — D4 × {±1} Codebook & FWHT](docs/math/01-d4-codebook-and-fwht.md)** | `[64, 16]` 8-coset $`\mathbb{F}_{2^6}`$ semilinear trace subcode, free $`D_4 \times \{\pm 1\}`$ orbit quotient (`3,664` IDs, `58,624` states, $`d_{\min} = 24`$), radix-4 `4096`-point `int16_t` `FWHT`, deterministic `(id, state)` tie-breaking, known `erasure_mask` residual distance, and `scoreAsymD4` two-byte `lo/hi` exact `[-512, +512]` SIMD dot-product split. |
| **[Ch. 2 — CSHC-16 Windows & VTC Gate](docs/math/02-cshc16-windows-and-vtc.md)** | Translate-intersection exact occlusion distance theorem ($`2\lvert\mathcal{S}\rvert \gt \lvert\mathcal{C}\rvert \implies d_{\min}(W) = 0`$), `CSHC-16` $`4 \times 4`$ cell layout (`X`-saddles + body + `8` perimeter pip slots), 4-term Joint Pip Walsh transform, exact `int16_t` non-overflow bounds (`scale = 90` max `23,168`; `scale = 30` max `31,232`), 5-axis $`H_0`$ clutter gate, and calibrated `VTC` log-evidence with `+1/+1` bit `MIR`/`INV` prior debit. |
| **[Ch. 3 — Multi-Scale M1/M3 & Pruning](docs/math/03-multiscale-m1-m3-and-pruning.md)** | Close-range camera frustum pitch bound ($`p \le 20\sqrt{2}/4.5 \approx 6.285\text{ mm}`$), unified 3-band `CARACAL_M1` (`11/22/88`) and `CARACAL_M3` (`11/22/66`) lattices, `2D FFT` carrier peak & parabolic sub-bin phase recovery under pillbox defocus, 2D prefix-bounds safety ($`x + r_x \lt n \land y + r_y \lt n`$), and exact additive suffix upper-bound pruning (`rem_ub`). |
| **[Ch. 4 — Distortion, Pose, 3D Rigs & Rolling Shutter](docs/math/04-distortion-pose-and-rig.md)** | Projective homography group, `13`-parameter Gaussian pixel-aperture IRLS template refinement, `CARACAL_BROWN_CONRADY` and `CARACAL_KANNALA_BRANDT` projection & Newton undistortion, IPPE planar flip ambiguity & temporal branch continuity, `6×6` $`\mathfrak{se}(3)`$ pose covariance, multi-marker 3D rig localization, and IMU-aided rolling-shutter kinematic pose compensation. |
| **[Ch. 5 — Calibration, Hand-Eye & Lean 4 Proofs](docs/math/05-calibration-handeye-and-lean4.md)** | Zhang absolute-conic + Schur-complement LM camera calibration & parameter uncertainty, stereo extrinsic calibration across partially overlapping `ARRAY16`/`GRID` FOVs, Park–Martin $`\mathfrak{so}(3)`$ + $`\mathrm{SE}(3)`$ LM robot hand-eye calibration ($`A_i X = X B_i`$), 17 Zero-Mathlib Lean 4 formal proofs (`proofs/caracal_bounds/`), and primary references. |
| **[Ch. 6 — Scale-Continuous SC2 (50 m → 3 cm)](docs/math/06-scale-continuous-sc2.md)** | `94.6%`-white sparse-albedo `+3.95 dB` far-field contrast gain, `16`-ring `0.60^j` golden-angle concentric constellations (`24`-slot differential ID sub-ring), 2-tier $`d_{\mathrm{sym}} \ge 2`$ `3×3` $`\mathrm{GF}(8)`$ De Bruijn micro-torus (`64×64` + `256×256`), hexagonal-Delaunay `(2 i_x + 3 i_y) mod 12` dual-radius `pad_id` fusion, cheirality-immune visible-centroid `SE(3)` PnP, and multi-window $`H_0`$ consensus (`0/650` false accepts). |

---

## 2. Unified `CARACAL_1.0` Six-Profile Registry

| Profile (`caracal_profile_t`) | Enum | Print Width (Cells) | IDs | Interior Structure | Primary Operating Regime & Guarantees |
| :--- | :---: | :---: | :---: | :--- | :--- |
| **`CARACAL_FAR`** | `0` | `12.0` (`8` payload + `2×1` border + `2×1` quiet) | `3,664` | Solid `8×8` cells (`0` interior saddles) | Maximum MTF contrast at `10–30 px`, `82°` grazing tilt, heavy blur; $`d_{\min} = 24`$ (`12` under `4×4` `erasure_mask`) |
| **`CARACAL_GRID`** | `1` | `11.0` (`8` payload + `2×1` border + `2×0.5` quiet) | `3,664` | `CSHC-16` `32×32` microgrid (`49` `X`-saddles) | Continuous `15 m → 0.16 m` tracking + zero-corner `4×4` interior window lock ($`d_{\min} = 10`$ joint window, `scale = 90`) |
| **`CARACAL_ARRAY16`** | `2` | `16.0` (frameless `16×16` cells) | `4,096` | `CSHC-16` `64×64` microgrid (`225` `X`-saddles) | Close-up borderless sheets & edge-cropped camera/stereo calibration targets ($`d_{\min} = 6`$ joint window, `scale = 30`) |
| **`CARACAL_M1`** | `3` | `11.0` (`11 / 22 / 88` 3-band hierarchy) | `3,664` | `8×8` micro-cells/coarse cell (`m1_fill` default `80%`) | Single-code `30 m → 5 cm` (`600:1`) `1080p`/dual-camera drone landing under `200 mm` wind drift & `f/2` defocus (`< 2 ms` `p50`) |
| **`CARACAL_M3`** | `4` | `11.0` (`11 / 22 / 66` 3-band hierarchy) | `3,664` | `6×6` wide micro-cells/coarse cell | Single-code `30 m → 5 cm` `VGA`/wide-FOV drone landing (`95.62%` VGA / `99.79%` 1080p all-descent, `100%` `5 cm` touchdown) |
| **`CARACAL_SC2`** | `5` | `1.0` (`94.6%`-white continuous log-polar + 2-tier micro-torus) | `3,664` | `16` `0.60^j` golden-angle rings + `64×64` & `256×256` $`d_{\mathrm{sym}} \ge 2`$ `3×3` $`\mathrm{GF}(8)`$ De Bruijn micro-tori | Continuous `50 m → 3 cm` (`1,667:1`) blind VTOL descent (`100%` centered `1.03 μm` Z RMS, `100%` `180 mm`-drift `3 cm` blind `2.66 μm` Z RMS, `15%`-dirt `15 cm → 3 cm` tracked handoff) |

---

## 3. Coordinate, Pixel-Center & Group Conventions

- **Image Pixel Centers (`caracal.h`):** Pixel `(0, 0)` has continuous center $`(u, v) = (0.0, 0.0)`$, so an image of dimensions $`W \times H`$ spans pixel centers $`[0, W - 1] \times [0, H - 1]`$ with geometric principal point $`(c_x, c_y) = \bigl((W - 1)/2,\; (H - 1)/2\bigr)`$.
- **Normalized Print Coordinates (`caracal_ink`):** Marker print coordinates $`(u_{\mathrm{tag}}, v_{\mathrm{tag}}) \in [-0.5, +0.5]^2`$ span the full physical square of side `side_m` meters (including border and quiet zone on `FAR`/`GRID`/`M1`/`M3`, or all `16×16` cells on frameless `ARRAY16`), with `+u` right and `+v` down.
- **3D Object-to-Camera Pose (`rotation[9]`, `translation[3]`):** Camera `+X` points right, `+Y` down, and `+Z` forward along the optical axis (meters). Marker origin sits at `(0, 0, 0)` with `+x` right (`-x` when `mirrored == 1` so $`R \in \mathrm{SO}(3)`$ always maintains $`\det(R) = +1`$), `+y` down, and `+z` into the marker plane ($`\mathbf{x}_{\mathrm{cam}} = R\,\mathbf{x}_{\mathrm{obj}} + \mathbf{t}`$, row-major `rotation[0..8]`).
- **Bipolar Sign Mapping:** Binary bit $`b \in \{0, 1\}`$ maps to real bipolar symbol $`(-1)^b \in \{+1, -1\}`$ via `sign(word, i) = ((word >> i) & 1) ? -1 : +1`, turning `GF(2)` XOR $`b_1 \oplus b_2`$ into real multiplication $`(-1)^{b_1} (-1)^{b_2} = (-1)^{b_1 \oplus b_2}`$.
- **16-State Dihedral-Polarity Encoding (`state in 0..15`):** Every oriented and polarized codeword state is indexed as

```math
\mathrm{state} = r + 4 m + 8 \iota, \qquad r \in \{0, 1, 2, 3\},\; m \in \{0, 1\},\; \iota \in \{0, 1\},
```

where $`r`$ counts clockwise quarter-turns, $`m`$ indicates horizontal reflection (`mirror_x` applied before rotation), and $`\iota`$ indicates global contrast inversion (`black <-> white`).
