# Printable Calibration Targets & Multi-Scale Landing Pads (12 Ready-to-Print Vector SVGs)

Download the SVG matching your paper or rigid board format. Print at **100% Actual Size** with **Fit-to-Page** and automatic scaling disabled. Verify the `100 mm` calibration ruler bar between tick centers with calipers and measure the printed square independently before trusting metric depth. Mount the sheet flat on a rigid, matte substrate.

| Sheet | Media Size (mm) | Profile | Marker Side (mm) | `side_m` (m) | Typical Use Case |
| :--- | :--- | :--- | ---: | ---: | :--- |
| [FAR US Letter](caracal_far_us_letter.svg) | 215.9 × 279.4 | `CARACAL_FAR` | 180 | 0.180 | Long-range robot / dock marker |
| [GRID US Letter](caracal_grid_us_letter.svg) | 215.9 × 279.4 | `CARACAL_GRID` | 180 | 0.180 | Occlusion-tolerant marker + 49-saddle board |
| [ARRAY16 US Letter](caracal_array16_us_letter.svg) | 215.9 × 279.4 | `CARACAL_ARRAY16` | 180 | 0.180 | 225-saddle intrinsic / stereo calibration board |
| [SC2 US Letter](caracal_sc2_us_letter.svg) | 215.9 × 279.4 | `CARACAL_SC2` | 180 | 0.180 | Benchtop multi-scale approach & touchdown target |
| [GRID ISO A4](caracal_grid_a4.svg) | 210 × 297 | `CARACAL_GRID` | 180 | 0.180 | ISO A4 49-saddle board & general fiducial |
| [ARRAY16 ISO A4](caracal_array16_a4.svg) | 210 × 297 | `CARACAL_ARRAY16` | 180 | 0.180 | ISO A4 225-saddle camera calibration target |
| [SC2 ISO A4](caracal_sc2_a4.svg) | 210 × 297 | `CARACAL_SC2` | 180 | 0.180 | ISO A4 multi-scale approach & touchdown target |
| [ARRAY16 ISO A3](caracal_array16_a3.svg) | 297 × 420 | `CARACAL_ARRAY16` | 264 | 0.264 | Large-FOV / fisheye / stereo calibration board |
| [SC2 ISO A3](caracal_sc2_a3.svg) | 297 × 420 | `CARACAL_SC2` | 264 | 0.264 | Medium UAV / AGV multi-scale docking target |
| [ARRAY16 US Tabloid](caracal_array16_tabloid_11x17.svg) | 279.4 × 431.8 | `CARACAL_ARRAY16` | 248 | 0.248 | 11×17 in wide-baseline stereo calibration board |
| [SC2 US Tabloid](caracal_sc2_tabloid_11x17.svg) | 279.4 × 431.8 | `CARACAL_SC2` | 248 | 0.248 | 11×17 in multi-scale docking target |
| [SC2 500 mm Landing Pad](caracal_sc2_landing_pad_500mm.svg) | 500 × 500 | `CARACAL_SC2` | 450 | 0.450 | Indoor UAV landing pad (`450 mm` marker on `500 mm` media) |

Every sheet encodes **ID 195** (`100%` binary black-and-white vector geometry) with a `100 mm` physical verification ruler and printing instructions in the reserved bottom footer. On the `500 × 500 mm` landing-pad sheet, the printed marker square is **`450 mm` (`side_m = 0.450`)** so the ruler and footer sit outside the quiet zone. Full-bleed `500 mm` (`side_m = 0.500`) and `4.0 m` (`side_m = 4.000`) multi-scale evaluations are reported in [DRONE_LANDING_SHOOTOUT.md](../DRONE_LANDING_SHOOTOUT.md), matching calibrated `SC2` sheets are mirrored in [targets/README.md](../../targets/README.md), and distinct IDs (`0..4095` on `ARRAY16`/`SC2`, `0..3663` on `FAR`/`GRID`) can be generated via `caracal_gen`.

See [docs/USAGE.md](../USAGE.md) for camera calibration and `caracal_gen` CLI options. To regenerate all 12 sheets from a shared build, run `python3 -B tests/printables.py build --write`; omit `--write` to verify byte-identical SVG output and 12/12 end-to-end rasterized 6-DoF pose round trips.
