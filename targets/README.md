# Calibrated `CARACAL_SC2` Printable Targets

These vector SVG sheets render `CARACAL_SC2` (`ID 195`) with an integrated **100 mm verification ruler** for desktop bench testing, lab metrology, and small-pad descent trials:

| File | Sheet Format | Page Size | Marker `side_mm` | Active Printed Tiers |
| :--- | :--- | :--- | ---: | :--- |
| `caracal_sc2_us_letter.svg` | US Letter | `215.9 × 279.4 mm` | `180 mm` | `16`-ring golden-angle constellations + `64 × 64` Tier M micro-torus |
| `caracal_sc2_a4.svg` | ISO A4 | `210.0 × 297.0 mm` | `180 mm` | `16`-ring golden-angle constellations + `64 × 64` Tier M micro-torus |
| `caracal_sc2_a3.svg` | ISO A3 | `297.0 × 420.0 mm` | `264 mm` | `16`-ring golden-angle constellations + `64 × 64` Tier M micro-torus |
| `caracal_sc2_landing_pad_500mm.svg` | `500 mm` Pad | `500.0 × 500.0 mm` | `450 mm` | `16`-ring golden-angle constellations + `64 × 64` Tier M micro-torus |

## Printing & Metrology Checklist

1. Print at **100% Actual Size** (disable *Fit to Page* and printer auto-scaling) on matte stock or rigid matte aluminum-composite sign board.
2. Measure the **100 mm** bar at the bottom of the sheet with calipers or a steel rule, then measure the printed square width and pass that exact value in meters as `cfg.side_m`.
3. `sc2_render_svg` automatically prunes vector dots smaller than `0.12 mm` diameter at the requested `side_mm` so desktop sheets stay compact (`~500 KiB`) without unprintable sub-dot clutter.

## Generating Full-Scale `1.5 m – 4.0 m` Outdoor Helipads

To generate a full `4.0 m` (`4,000 mm`) outdoor VTOL landing pad carrying all `16` golden-angle concentric constellations, the `64 × 64` Tier M micro-torus (`20.0 mm` pitch), and the `256 × 256` Tier F micro-torus (`2.60 mm` pitch, `0.395 mm` satellite dots) for continuous `50 m → 3 cm` (`1,667:1`) blind descent:

```sh
build/caracal_gen --profile SC2 --id 195 --side-mm 4000 --quiet 0.02 helipad_4000mm.svg
```
