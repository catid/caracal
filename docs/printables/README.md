# Print a calibration target or landing pad

Download the SVG for your paper size. Print at **100% Actual Size** with Fit-to-Page and automatic scaling disabled. Verify the 100 mm bar between tick centers and check the marker width and height independently. Mount the sheet flat.

| Sheet | Page in mm | Marker side in mm | Detector side in meters |
| --- | --- | ---: | ---: |
| [ARRAY16 US Letter](caracal_array16_us_letter.svg) | 215.9 × 279.4 | 180 | 0.180 |
| [ARRAY16 A4](caracal_array16_a4.svg) | 210 × 297 | 180 | 0.180 |
| [GRID A4](caracal_grid_a4.svg) | 210 × 297 | 180 | 0.180 |
| [ARRAY16 A3](caracal_array16_a3.svg) | 297 × 420 | 264 | 0.264 |
| [ARRAY16 US Tabloid](caracal_array16_tabloid_11x17.svg) | 279.4 × 431.8 | 248 | 0.248 |
| [M1 landing pad](caracal_m1_landing_pad_500mm.svg) | 500 × 500 | 450 | 0.450 |
| [M3 landing pad](caracal_m3_landing_pad_500mm.svg) | 500 × 500 | 450 | 0.450 |

Every sheet encodes **ID 195**. The bottom margin includes the ruler and printing instructions. Select the corresponding profile and measured marker side. For a rig with several prints, use different IDs so the reader can associate them with their surveyed positions.

The [usage guide](../USAGE.md) describes calibration and marker generation. To regenerate this set from a Linux shared build, run `python3 -B tests/printables.py build --write` from the project root. Omit `--write` to compare regenerated files and check the decoded geometry.
