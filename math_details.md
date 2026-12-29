# Caracal math chapters

If a cropped marker returns the right ID but its center seems to jump, there are two questions to ask. Did the reader place the crop correctly on the print? Did it choose between two nearly equal pose fits?

[Chapter 2](docs/math/02-cshc16-windows-and-vtc.md) handles the first question and [Chapter 3](docs/math/03-distortion-pose-and-rig.md) handles the second.

[Worked example](codec_details.md) · [Short math guide](math.md) · [SIMD kernels](simd_details.md) · [API guide](docs/USAGE.md)

## Where should I start?

| Chapter | Question | What you'll find |
| --- | --- | --- |
| [1 · Codebook and FWHT](docs/math/01-d4-codebook-and-fwht.md) | How do 64 cells distinguish 3,664 IDs? | Square symmetries, distance, soft correlations, ties and print-coordinate erasures |
| [2 · CSHC-16 windows](docs/math/02-cshc16-windows-and-vtc.md) | How can the reader place an interior crop? | Coarse collisions, pip positions, integer bounds, registration, clutter checks and exposure blur |
| [3 · Projection and pose](docs/math/03-distortion-pose-and-rig.md) | Which image points support a pose? | Lens maps, subpixel measurements, planar ambiguity, covariance, rigs and rolling shutter |
| [4 · Calibration](docs/math/04-calibration-handeye-and-lean4.md) | What must several views agree on? | Camera parameters, stereo across disjoint patches, hand-eye transforms and conditioning |
| [5 · SC2](docs/math/05-scale-continuous-sc2.md) | How can a small patch locate the pad center? | Frame and ring codes, bullseye addresses, print cutoffs and perspective bias |
| [6 · Toroidal XR and data tags](docs/math/06-printable-data-tags.md) | How do occluded tags recover 15-bit IDs or 16–64 B payloads? | Modular torus walks, inverse-stride composition, 3-side square completion, 5-tap 2D ISI equalization and 40-bit `SipHash-2-4` bounds |

## Which constants describe the prints?

| `caracal_profile_t` | Value | IDs | `caracal_print_width` | Feature coordinates |
| --- | ---: | --- | ---: | --- |
| `CARACAL_FAR` | 0 | 0–3663 | 12 | Guard corners at ±5/12 of the side |
| `CARACAL_GRID` | 1 | 0–3663 | 11 | 7 × 7 interior saddles at pitch 1/11 |
| `CARACAL_ARRAY16` | 2 | 0–4095 | 16 | 15 × 15 interior saddles at pitch 1/16 |
| `CARACAL_SC2` | 3 | 0–4095 | 16 | Ring radii and field pitches in fractions of the side |

For the first three profiles the width counts cell pitches across the whole print. For SC2 the return value is an API convention.

SC2 has no single cell pitch. Use width 0 in `caracal_ink` to select the standard design.

For monochrome XR and printable optical data tags (`caracal_xr_*` and `caracal_data_*`), `side_m` always measures the active or outer-frame square **excluding** the white quiet zone:

| Family / Size | Payload | Coded `(N, K)` | Active grid | Measured `side_m` span | Padded print (with quiet zone) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `CARACAL_XR_ANCHOR` | 15 bits | `(160, 55)` | 16 × 16 | 16 × 16 borderless square | 18 × 18 (`1`-cell margin) |
| `CARACAL_DATA_16B` | 16 B | `(336, 168)` | 20 × 20 | 22 × 22 outer dark frame | 26 × 26 (`2`-cell margin) |
| `CARACAL_DATA_32B` | 32 B | `(592, 296)` | 26 × 26 | 28 × 28 outer dark frame | 32 × 32 (`2`-cell margin) |
| `CARACAL_DATA_64B` | 64 B | `(1024, 552)` | 34 × 34 | 36 × 36 outer dark frame | 40 × 40 (`2`-cell margin) |

## Which coordinate system does a formula use?

| Quantity | Origin and units |
| --- | --- |
| Print sample $`(u,v)`$ | Center of the print, both axes from −½ to +½ in side lengths |
| Marker point $`X`$ | Center of the print in meters, z = 0 on the paper |
| Camera point $`q=RX+t`$ | Camera center in meters, +X right, +Y down, +Z forward |
| Normalized ray $`(x,y)`$ | Camera coordinates divided by depth, before lens distortion |
| Sensor observation | Integer pixel centers, (0, 0) at the top left |
| Pose increment | Three rotation components in radians followed by three translations in meters |

In a frontal view, print x points right and y points down. For a mirrored observation, reflect marker x before applying the proper rotation. The [point extractor](src/caracal/position.cpp) includes that reflection in the returned object coordinates.

For the coarse code, bit $`j=x+8y`$ represents a light cell when zero and a dark cell when one. A state $`r+4m+8a`$ applies a left-right reflection if $`m=1`$, then $`r`$ clockwise quarter-turns, then contrast inversion if $`a=1`$.

## How can I check a claim?

| Question | Evidence |
| --- | --- |
| What does a concrete print contain? | [Print sampler](src/caracal/code.cpp), [coarse dictionary](src/caracal/d4_codebook.hpp) and [SC2 tables](src/caracal_sc2_tables.hpp) |
| Does a crop uniquely determine the ID? | [Window enumeration](tests/caracal_windows.cpp) for the specific codes and window model |
| What is mathematically guaranteed? | [17 Lean results](proofs/caracal_bounds/README.md), with the assumptions of each model |
| How accurate is the fitted pose? | [Metrology fixture](tests/metrology.cpp) and [measured errors](docs/BENCHMARKS.md) |
| How much scale change has been exercised? | [Synthetic SC2 descent](docs/DRONE_LANDING_SHOOTOUT.md) |
| What does the caller supply and receive? | [C99 header](include/caracal/caracal.h) and [usage examples](docs/USAGE.md) |

<details>
<summary>Where do the main geometric methods come from?</summary>

- Zhang, *A Flexible New Technique for Camera Calibration* (2000), for planar homography constraints.
- Kannala and Brandt, *A Generic Camera Model and Calibration Method for Conventional, Wide-Angle, and Fish-Eye Lenses* (2006), for angle-based projection.
- Collins and Bartoli, *Infinitesimal Plane-Based Pose Estimation* (2014), for two planar pose seeds.
- Park and Martin's 1994 work on solving $`AX=XB`$ on the Euclidean group, for the rotation-logarithm hand-eye initializer.
- Lucky, *Automatic Equalization for Digital Communication* (1965), and Korf, *Depth-First Iterative-Deepening: An Optimal Admissible Tree Search* (1985), for the pilot-calibrated 5-tap 2D spatial equalizer and [`Bobcat 1.0`](https://github.com/catid/bobcat)'s projected-syndrome `IDA*` Zero-Tail trellis decoder (`10.5281/zenodo.25764168`).

The chapters describe the particular conventions, approximations and tests in this implementation.

</details>
