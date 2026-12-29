# Which marker should I print?

For a first camera test, print **[GRID on A4](caracal_grid_a4.svg)** or **[GRID on US Letter](caracal_grid_us_letter.svg)**. Both encode ID 195 on a 180 mm square. Set `profile = CARACAL_GRID` and `side_m = 0.180`.

Use FAR for a simple framed target, ARRAY16 for more calibration points, or SC2 for a camera that approaches the target until the frame disappears from view. To generate a borderless monochrome XR print or a 16, 32 or 64-byte printable optical data tag as SVG, use [`caracal_xr_render_svg`](../USAGE.md#how-do-i-print-and-track-a-monochrome-xr-marker) or [`caracal_data_render_svg`](../USAGE.md#how-do-i-print-and-decode-an-optical-data-tag).

## What size goes into the detector?

Every link below opens an SVG for **ID 195**. The last column gives the nominal marker side in meters. The page includes space for margins and a ruler.

| Paper or board | Page size (mm) | Download a marker | `side_m` |
| --- | ---: | --- | ---: |
| US Letter | 215.9 × 279.4 | [FAR](caracal_far_us_letter.svg) · [GRID](caracal_grid_us_letter.svg) · [ARRAY16](caracal_array16_us_letter.svg) · [SC2](caracal_sc2_us_letter.svg) | 0.180 |
| A4 | 210 × 297 | [GRID](caracal_grid_a4.svg) · [ARRAY16](caracal_array16_a4.svg) · [SC2](caracal_sc2_a4.svg) | 0.180 |
| A3 | 297 × 420 | [ARRAY16](caracal_array16_a3.svg) · [SC2](caracal_sc2_a3.svg) | 0.264 |
| US Tabloid | 279.4 × 431.8 | [ARRAY16](caracal_array16_tabloid_11x17.svg) · [SC2](caracal_sc2_tabloid_11x17.svg) | 0.248 |
| Square pad | 500 × 500 | [SC2](caracal_sc2_landing_pad_500mm.svg) | **0.450** |

**The 500 mm sheet carries a 450 mm marker.** Entering 0.500 for that print overstates depth by about 11%. The [SC2 printing guide](../../targets/README.md) explains which details appear at each size.

## How do I check the scale?

1. Print the SVG at **100% actual size**. Disable fit-to-page and automatic scaling. Mount it flat on a matte backing.
2. Measure between the centers of the 0 and 100 mm ticks. Check the square in both directions. Unequal scaling across the axes calls for a reprint.
3. Use the measured side of the whole marker in meters, including its built-in light rim. Exclude the page margin, footer and any extra quiet zone.

If the light rim blends into the paper, measure across the outside edges of the dark frame. Divide that width by the fraction below to recover the whole side.

| Marker | Dark frame as a fraction of the side | Example |
| --- | ---: | --- |
| FAR | 10/12 | 150 mm across the frame → 180 mm side |
| GRID | 10/11 | 163.64 mm across the frame → about 180 mm side |
| SC2 | 0.992 | 446.4 mm across the frame → 450 mm side |
| ARRAY16 | No frame | 16 cell pitches span the side |

## How do I change the ID?

From the repository root, use the [generator](../../tools/caracal_gen.cpp) in a [CMake build](../../README.md). For example, this makes an A4 sheet with the same dimensions as the GRID example.

```sh
build/caracal_gen --sheet a4 --profile GRID --id 42 --side-mm 180 grid-42.svg
```

[Use the print in a camera program](../USAGE.md) · [How the marker works](../../codec_details.md)

<details>
<summary>How can I verify all 12 files from source?</summary>

With a Linux shared build, run the [sheet test](../../tests/printables.py) from the repository root with Python assertions enabled.

```sh
python3 -B tests/printables.py build
```

It generates comparison files in the build directory, checks byte identity, page geometry and ruler ticks, then rasterizes the artwork and checks detection, ID and depth. The allowed relative depth error is below 0.5% in this synthetic view. A physical printer can add its own scale error.

Appending `--write` regenerates the SVGs in this directory.

</details>
