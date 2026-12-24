# Caracal Mathematical Specification & Chapter Index (`CARACAL_1.0`)

> **Navigation:** [Overview](README.md) · [5-Minute Math Overview](math.md) · [Practical Usage](docs/USAGE.md) · [Benchmarks](docs/BENCHMARKS.md) · [Drone Landing Shootout](docs/DRONE_LANDING_SHOOTOUT.md)

---

## 1. Chapter Directory

| Chapter | Central Question & Topics |
| :--- | :--- |
| **[Ch. 1 — D4 × {±1} Codebook & FWHT](docs/math/01-d4-codebook-and-fwht.md)** | How to decode `3,664` mirror- and polarity-free `8×8` orbits ($`d_{\min} = 24`$) via the `[64, 16]` semilinear trace code, `4,096`-point `int16_t` `FWHT`, and two-byte asymmetric erasure scoring. |
| **[Ch. 2 — CSHC-16 Windows & VTC Gate](docs/math/02-cshc16-windows-and-vtc.md)** | Why zero-corner `4×4` crops require sub-cell parity, how the 4-term Joint Pip Walsh transform stays within `int16_t`, the 5-axis $`H_0`$ clutter gate, and cell-domain Gram Landweber motion-blur recovery. |
| **[Ch. 3 — Multi-Scale M1/M3 & Pruning](docs/math/03-multiscale-m1-m3-and-pruning.md)** | How continuous 3-band `M1`/`M3` lattices, `2D FFT` carrier-harmonic phase recovery, and exact additive suffix upper-bound pruning maintain lock across `600:1` scale changes. |
| **[Ch. 4 — Distortion, Pose, 3D Rigs & Rolling Shutter](docs/math/04-distortion-pose-and-rig.md)** | Pixel-aperture homography refinement, Brown–Conrady and Kannala–Brandt lens models, IPPE planar ambiguity, `6×6` tangent pose covariance, rigid 3D rigs, and rolling-shutter kinematics. |
| **[Ch. 5 — Calibration, Hand-Eye & Lean 4 Proofs](docs/math/05-calibration-handeye-and-lean4.md)** | Zhang absolute-conic + Schur-complement camera calibration, partially overlapping stereo extrinsics, Park–Martin $`AX = XB`$ hand-eye calibration, and the 17 Zero-Mathlib Lean 4 proofs. |
| **[Ch. 6 — Scale-Continuous SC2](docs/math/06-scale-continuous-sc2.md)** | Sparse-albedo far-field contrast, `16`-ring golden-angle concentric constellations, the two-tier $`d_{\mathrm{sym}} \ge 2`$ `3×3` `GF(8)` De Bruijn micro-torus, visible-centroid PnP, and multi-window $`H_0`$ consensus. |

---

## 2. Unified `CARACAL_1.0` Six-Profile Registry

| Profile (`caracal_profile_t`) | Enum | Print Width (Cells) | IDs | Geometry | Practical Use Case |
| :--- | :---: | :---: | :---: | :--- | :--- |
| **`CARACAL_FAR`** | `0` | `12.0` (`8` payload + `2` border + `2` quiet) | `3,664` | Solid `8×8` cells (`0` interior saddles) | Small distant targets, grazing tilt, center cutouts (`<= 16` masked cells) |
| **`CARACAL_GRID`** | `1` | `11.0` (`8` payload + `2` border + `1` quiet) | `3,664` | `CSHC-16` `32×32` microgrid (`49` `X`-saddles) | Framed general-purpose markers and cropped interior calibration views |
| **`CARACAL_ARRAY16`** | `2` | `16.0` (borderless `16×16` cells) | `4,096` | `CSHC-16` `64×64` microgrid (`225` `X`-saddles) | Close-up work surfaces and intrinsic / stereo camera calibration boards |
| **`CARACAL_M1`** | `3` | `11.0` (`11 / 22 / 88` 3-band lattice) | `3,664` | `8×8` fine cells per coarse module (`80%` fill) | High-resolution (`1080p`) multi-scale landing pads (`500 mm` class) |
| **`CARACAL_M3`** | `4` | `11.0` (`11 / 22 / 66` 3-band lattice) | `3,664` | `6×6` fine cells per coarse module | Wide-FOV / `VGA` multi-scale landing pads (`500 mm` class) |
| **`CARACAL_SC2`** | `5` | `1.0` (`94.6%`-white normalized pad) | `3,664` | `16` golden-angle rings + `64×64` & `256×256` `GF(8)` micro-tori | Large outdoor VTOL landing pads (`50 m → 3 cm` tested on a `4.0 m` square) |

---

## 3. Coordinate, Pixel-Center & Group Conventions

- **Image Pixel Centers (`caracal.h`):** Pixel `(0, 0)` has continuous center $`(u, v) = (0.0, 0.0)`$; an image of dimensions $`W \times H`$ spans $`[0, W - 1] \times [0, H - 1]`$ with geometric center $`\bigl((W - 1)/2,\; (H - 1)/2\bigr)`$.
- **Normalized Print Coordinates (`caracal_ink`):** Marker print coordinates $`(u_{\mathrm{tag}}, v_{\mathrm{tag}}) \in [-0.5, +0.5]^2`$ span the physical square of side `side_m` meters (`+u` right, `+v` down).
- **3D Object-to-Camera Pose (`rotation[9]`, `translation[3]`):** Camera `+X` points right, `+Y` down, and `+Z` forward (meters). Marker origin sits at `(0, 0, 0)` with `+x` right (reflect object `x` first when `mirrored == 1` so $`\det(R) = +1`$), `+y` down, and $`\mathbf{x}_{\mathrm{cam}} = R\,\mathbf{x}_{\mathrm{obj}} + \mathbf{t}`$ (`rotation[0..8]` row-major).
- **Bipolar Sign & 16-State Dihedral-Polarity Encoding (`state in 0..15`):** Binary bit $`b \in \{0, 1\}`$ maps to $`(-1)^b \in \{+1, -1\}`$, and oriented/polarized states are indexed as

```math
\mathrm{state} = r + 4 m + 8 \iota, \qquad r \in \{0, 1, 2, 3\},\; m \in \{0, 1\},\; \iota \in \{0, 1\},
```

where $`r`$ counts clockwise quarter-turns, $`m`$ indicates horizontal reflection before rotation, and $`\iota`$ indicates global contrast inversion.
