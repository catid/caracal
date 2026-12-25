# Calibrated `CARACAL_SC2` Printable Targets (4 Vector SVGs)

These `100%`-binary vector SVG sheets render `CARACAL_SC2` (`ID 195`, `4,096`-ID space `0..4095`) with an integrated **100 mm verification ruler** for desktop bench testing, lab metrology, and indoor landing-pad trials (the US Tabloid sheet is available alongside these in [docs/printables/README.md](../docs/printables/README.md)):

| File | Sheet Format | Page Size | Marker `side_mm` | Rendered Tiers at `side_mm` |
| :--- | :--- | :--- | ---: | :--- |
| [caracal_sc2_us_letter.svg](caracal_sc2_us_letter.svg) | US Letter | `215.9 × 279.4 mm` | `180 mm` | `[24, 12, 8]` Golay border + `4` `[9, 4, 6]_8` rings + `64 × 64` Tier M |
| [caracal_sc2_a4.svg](caracal_sc2_a4.svg) | ISO A4 | `210.0 × 297.0 mm` | `180 mm` | `[24, 12, 8]` Golay border + `4` `[9, 4, 6]_8` rings + `64 × 64` Tier M |
| [caracal_sc2_a3.svg](caracal_sc2_a3.svg) | ISO A3 | `297.0 × 420.0 mm` | `264 mm` | `[24, 12, 8]` Golay border + `4` `[9, 4, 6]_8` rings + `64 × 64` Tier M |
| [caracal_sc2_landing_pad_500mm.svg](caracal_sc2_landing_pad_500mm.svg) | `500 mm` Pad | `500.0 × 500.0 mm` | `450 mm` | `[24, 12, 8]` Golay border + `4` `[9, 4, 6]_8` rings + `64 × 64` Tier M |

## Printing & Metrology Checklist

1. Print at **100% Actual Size** (disable *Fit to Page* and printer auto-scaling) on matte stock or rigid matte aluminum-composite sign board.
2. Measure the **100 mm** bar at the bottom of the sheet with calipers or a steel rule, then measure the printed outer square width and pass that exact value in meters as `cfg.side_m` (`0.450` on the `500 mm` media sheet).
3. When generating `CARACAL_SC2` vector output through `caracal_render_svg` or `caracal_gen`, concentric ring spots smaller than `0.04 mm` diameter and micro-field satellite discs smaller than `0.10 mm` diameter at the requested `side_mm` are omitted automatically so desktop sheets stay compact (`~270 KiB`) without sub-dot printer clutter (the `256 × 256` punctured Tier F micro-field activates automatically on larger `>= 1.24 m` outdoor landing pads).

## Generating Full-Scale `1.5 m – 4.0 m` Outdoor Helipads

To generate a `4.0 m` (`4,000 mm`) outdoor VTOL landing pad carrying the `[24, 12, 8]` Golay + `8`-sync outer frame, all `4` concentric `18`-sector `[9, 4, 6]_8` Reed–Solomon rings, the `64 × 64` Tier M concentric-bullseye micro-field (`33.0 mm` pitch), and the `256 × 256` punctured Tier F micro-field (`3.0 mm` pitch, `0.324 mm` satellite diameter `>= 0.10 mm`) for the `50 m → 3 cm` (`1,667:1`) envelope:

```sh
build/caracal_gen --profile SC2 --id 195 --side-mm 4000 --quiet 0.02 helipad_4000mm.svg
```
