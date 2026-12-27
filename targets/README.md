# Which SC2 pad fits my camera?

Suppose the printer takes 500 mm square stock. The [pad sheet](caracal_sc2_landing_pad_500mm.svg) reserves space for a ruler and prints **450 mm of marker**. Use `CARACAL_SC2`, ID 195 and `side_m = 0.450`.

| Download | Page (mm) | Marker (mm) | `side_m` |
| --- | ---: | ---: | ---: |
| [US Letter](caracal_sc2_us_letter.svg) | 215.9 × 279.4 | 180 | 0.180 |
| [A4](caracal_sc2_a4.svg) | 210 × 297 | 180 | 0.180 |
| [A3](caracal_sc2_a3.svg) | 297 × 420 | 264 | 0.264 |
| [Square pad](caracal_sc2_landing_pad_500mm.svg) | 500 × 500 | 450 | 0.450 |

These files match the [full print collection](../docs/printables/README.md), which also has [US Tabloid](../docs/printables/caracal_sc2_tabloid_11x17.svg). Print at actual size.

Disable automatic scaling and measure between the 0 and 100 mm ticks. The dark frame spans 99.2% of the nominal marker side.

## Why does the center look different on a large print?

Each sheet here has a coded square frame, four rings of dots and a central field of bullseyes. On a large enough marker the SVG generator adds a finer field between those bullseyes.

**Generate at the final physical size.** Enlarging a desktop SVG won't add the missing dots. Shrinking a large SVG can put them below the printer's resolution.

| Field | Center spacing as a fraction of the side | First whole-mm side included in SVG | Spacing on a 4 m marker |
| --- | ---: | ---: | ---: |
| Medium | 0.00825 | 113 mm | 33 mm |
| Fine | 0.00075 | 1,235 mm | 3 mm |

<details>
<summary>Where do the two size cutoffs come from?</summary>

The [SVG renderer](../src/caracal_sc2.cpp) tests the diameter of the address dot, which is 0.108 times the spacing. It omits an entire field below 0.10 mm. At 4,000 mm the fine dot measures 0.108 × 3 = 0.324 mm.

The four larger rings use a separate 0.04 mm diameter cutoff for primary and data dots. These are drawing rules. Check a sample from the printer for distinct dots and white gaps before producing a full pad.

</details>

## How do I make a 4 m marker?

Run the [generator](../tools/caracal_gen.cpp) from the repository root after [building Caracal](../README.md).

```sh
build/caracal_gen --profile SC2 --id 195 --side-mm 4000 --quiet 0.02 pad.svg
```

This adds 80 mm of white space per edge. The SVG is **4,160 mm** wide and the detector needs **`side_m = 4.000`**.

Use `--quiet 0` for artwork exactly 4 m wide. You can choose IDs from 0 through 4095.

For a centered, front-facing view, multiply the marker side by focal length in pixels and divide by depth in the same length units. At 50 m with an 800 px lens, a 4 m marker spans 64 px. Close in, check whether the visible patch still contains enough bullseyes to identify the pad.

## How do I check or regenerate the sheets?

The [printable test](../tests/printables.py) needs `build/caracal_gen`, `build/libcaracal.so` and Python with assertions enabled. From the repository root on Linux, run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON -DCARACAL_BUILD_TOOLS=ON
cmake --build build --parallel
unset PYTHONOPTIMIZE
python3 -B tests/printables.py build
```

This checks all 12 sheets in `docs/printables/` and verifies that the four SVGs here match their namesakes byte for byte. To refresh the artwork, run `python3 -B tests/printables.py build --write`, then repeat the check. The Tabloid sheet stays in `docs/printables/`.

The [Blender showcase](../tools/blender_showcase/README.md#how-do-i-render-the-descent) uses a separate grayscale texture for ID 93. To regenerate it, point `CARACAL_LIBRARY` at the shared library and give Blender an empty `CARACAL_TEXTURES_DIR`.

[See the synthetic descent tests](../docs/DRONE_LANDING_SHOOTOUT.md) · [How SC2 reads a crop](../docs/math/05-scale-continuous-sc2.md) · [Configure a detector](../docs/USAGE.md)
