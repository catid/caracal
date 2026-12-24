# Calibrated `CARACAL_SC2` Printable Targets (4 Vector SVGs)

These vector SVG sheets render `CARACAL_SC2` (`ID 195`) with an integrated **100 mm verification ruler** for desktop bench testing, lab metrology, and small-pad descent trials (note that there is no US Tabloid sheet in this directory):

| File | Sheet Format | Page Size | Marker `side_mm` | Rendered Tiers at `side_mm` |
| :--- | :--- | :--- | ---: | :--- |
| [caracal_sc2_us_letter.svg](caracal_sc2_us_letter.svg) | US Letter | `215.9 × 279.4 mm` | `180 mm` | Concentric rings (`>= 0.04 mm` spots) + `64 × 64` Tier M |
| [caracal_sc2_a4.svg](caracal_sc2_a4.svg) | ISO A4 | `210.0 × 297.0 mm` | `180 mm` | Concentric rings (`>= 0.04 mm` spots) + `64 × 64` Tier M |
| [caracal_sc2_a3.svg](caracal_sc2_a3.svg) | ISO A3 | `297.0 × 420.0 mm` | `264 mm` | Concentric rings (`>= 0.04 mm` spots) + `64 × 64` Tier M |
| [caracal_sc2_landing_pad_500mm.svg](caracal_sc2_landing_pad_500mm.svg) | `500 mm` Pad | `500.0 × 500.0 mm` | `450 mm` | Concentric rings (`>= 0.04 mm` spots) + `64 × 64` Tier M |

## Printing & Metrology Checklist

1. Print at **100% Actual Size** (disable *Fit to Page* and printer auto-scaling) on matte stock or rigid matte aluminum-composite sign board.
2. Measure the **100 mm** bar at the bottom of the sheet with calipers or a steel rule, then measure the printed square width and pass that exact value in meters as `cfg.side_m` (`0.450` on the `500 mm` media sheet).
3. When generating `CARACAL_SC2` vector output through `caracal_render_svg` or `caracal_gen`, concentric ring spots smaller than `0.04 mm` diameter and micro-torus discs smaller than `0.12 mm` diameter at the requested `side_mm` are omitted automatically so desktop sheets stay compact (`~500 KiB`) without sub-dot clutter (the `256 × 256` Tier F micro-torus requires larger outdoor pad dimensions such as `1.5–4.0 m`).

## Generating Full-Scale `1.5 m – 4.0 m` Outdoor Helipads

To generate a `4.0 m` (`4,000 mm`) outdoor VTOL landing pad carrying all `16` golden-angle concentric constellations (innermost primary spot `~0.080 mm >= 0.04 mm`), the `64 × 64` Tier M micro-torus (`20.0 mm` pitch), and the `256 × 256` Tier F micro-torus (`2.60 mm` pitch, `0.395 mm` satellite diameter `>= 0.12 mm`) for the `50 m → 3 cm` (`1,667:1`) envelope:

```sh
build/caracal_gen --profile SC2 --id 195 --side-mm 4000 --quiet 0.02 helipad_4000mm.svg
```
