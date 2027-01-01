# How do I reproduce the Caracal showcase?

Start with one picture. You can run the detector, save its measurements and draw the overlay without Blender. For a scene with a moving camera, use the SC2 descent below.

![FAR, GRID and ARRAY16 examples, GRID geometry and two views of an SC2 descent](../../docs/images/00_caracal_showcase_contact_sheet.png)

The insets show the detector input separately from each illustration. The metal target uses FAR with `CARACAL_FLAG_ALLOW_INVERTED` enabled. The calibration board uses GRID. See the [measured benchmarks](../../docs/BENCHMARKS.md) for controlled tests.

## How can I check one frame?

Run these commands from the repository root on Linux with Python, Pillow and the DejaVu fonts installed. The overlay script looks for the fonts under `/usr/share/fonts/truetype/dejavu`.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
export CARACAL_LIBRARY="`pwd`/build/libcaracal.so"
build/caracal_gen --profile GRID --id 195 --pixels 1100 build/grid.pgm
python3 -B tools/blender_showcase/annotate_hud.py hud \
  --image build/grid.pgm --profile grid --fx 2400 --fy 2400 --side-m 0.180 \
  --title "GRID" --mode-label "GRID test" \
  --out build/grid-hud.png --save-json build/grid.json
```

Open `build/grid.json`. Look for `family` equal to `CARACAL_GRID`, ID **195**, 49 extracted points and a Z translation of about **0.491 m**. The print spans 880 pixels inside the margin, so the depth estimate should be close to 2400 × 0.180 / 880.

The automatic caption uses the reported family, tier and extracted point count. The corner count refers to the image bounds.

The JSON stores the requested family and the actual read. A manual `--mode-label` changes the caption only.

<details>
<summary>What goes into the overlay?</summary>

1. Pillow converts the picture to grayscale. A lookup table applies the inverse sRGB transfer curve. Input that is already linear will be transformed again.
2. The script uses the [Python binding](../../bindings/python/README.md) with pinhole intrinsics, pose and refinement. Negative principal-point arguments default to the image center. `--profile auto` selects SC2. Specify `far`, `grid`, `array16` or `sc2` explicitly.
3. The default capacity is one detection. `--multiple` raises it to 16. The script times the Python `detect` call and extracts points afterward.
4. At eight or more extracted features it fits pose again using those measurements. The reported `reproj_err_px` and transform then refer to that fit. `altitude_m` is the absolute Z component of translation when the pose is valid.

`visible_outer_corners` counts projected corners inside the image bounds. An object can obscure a corner whose projection is inside the image. `mesh_count` and `extracted_points_count` can also differ because extraction makes fresh measurements.

</details>

## How do I render the descent?

The scene puts a **450 mm SC2 marker, ID 93**, on a 500 mm pad. It produces a 1,320 × 1,328 downward view and a 942 × 948 chase view. Only the downward camera feeds the detector.

Use a Blender build with path tracing and its bundled Python. The shared setup requests CPU rendering.

The commands below put generated textures and output under `build/showcase`. Keep the environment from the first example.

```sh
export CARACAL_WORK_ROOT="`pwd`/build/showcase"
export CARACAL_TEXTURES_DIR="`pwd`/build/showcase/textures"
export CARACAL_BLENDER_THREADS=8
export CUDA_VISIBLE_DEVICES="" HIP_VISIBLE_DEVICES=""
blender -b -noaudio --factory-startup --python-exit-code 1 \
  -P tools/blender_showcase/drone_landing.py -- --mode keyframes
python3 -B tools/blender_showcase/compose_drone_video.py --keyframes-only
```

The renderer reuses `caracal_sc2_id93.png` if present. Otherwise it calls `caracal.render` for a 2,640 × 2,640 texture without an extra margin. Use an empty texture directory when you need a fresh render.

The scene uses the grayscale renderer, which selects detail by pixel scale. The [printable SVG](../../targets/README.md) selects it by physical size.

| Frame | 0 | 20 | 42 | 64 | 83 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Scripted height in meters | 15 | 5 | 1.5 | 0.40 | 0.18 |
| ID in one CPU render | Miss | 93 | 93 | 93 | 93 |
| Extracted points | — | 107 | 144 | 144 | 108 |

The compositor reads `renders/drone_landing/trajectory.json` under `CARACAL_WORK_ROOT`. It writes per-frame JSON under `detections/`, annotated images under `hud/`, paired views under `split/` and the five selected images under `keyframes/`, all inside that descent directory.

The trajectory provides camera intrinsics and the print size. The overlay runs a separate detection on each frame. The animation uses a different target and camera from the [4 m synthetic descent](../../docs/DRONE_LANDING_SHOOTOUT.md).

<details>
<summary>How do I get the full 84 frames and video?</summary>

Use the full sequence for MP4 or GIF. Install FFmpeg with `libx264` and make `ffmpeg` available on the search path.

```sh
blender -b -noaudio --factory-startup --python-exit-code 1 \
  -P tools/blender_showcase/drone_landing.py -- --mode full --skip-existing
python3 -B tools/blender_showcase/compose_drone_video.py
```

`--start` and `--end` select an inclusive range from 0 through 83 in full mode. Complete both views for every frame before running the full compositor. `--skip-existing` checks for files and can reuse stale renders if settings changed.

The chase camera uses 16 samples per pixel. The downward camera uses 96 above 2.5 m, 32 above 0.9 m through 2.5 m and 16 elsewhere. `--samples` overrides both cameras.

The compositor writes `full_sequence_metrics.json` in the descent directory. Its frame summaries store the extracted point count under `mesh_count`.

For the detector's own mesh count, read the individual JSON files. The MP4 at 24 fps and the GIF at 12 fps are written one level up under `renders/`.

</details>

### How many frames had a usable detection?

With Blender 5.3.1 on CPU, the default sample counts and the GCC shared build, **73 of 84 frames** contained ID 93 with a valid pose. There were no wrong IDs.

The 11 misses were frames 0, 2, 7, 9–14, 17 and 33. The first view projects the print onto about 990 × 0.45 / 15 ≈ 30 px.

Of the 73 reads, 72 used tier 1 and one used tier 2. In 18 reads, all four projected corners lay outside the image. Frame 83 is one example.

These counts apply to this CPU render. The gallery and animation show a separate render, including a detection at 15 m. Sampling and texture reuse can change which frames succeed.

![A 450 mm SC2 target viewed from the side and the downward camera during a simulated descent](../../docs/images/caracal_drone_landing_showcase.gif)

## How do I assemble the contact sheet?

To assemble the published illustrations without Blender or frame logs, run this from the repository root. It uses the saved keyframes and leaves out sequence statistics.

```sh
mkdir -p build/showcase
CARACAL_STILLS_DIR=docs/images CARACAL_FRAMES_DIR=docs/images \
  CARACAL_CONTACT_SHEET_OUT=build/showcase/gallery.png \
  python3 -B -W error::UserWarning tools/blender_showcase/build_contact_sheet.py --illustrations
```

For a measured contact sheet, run the full descent first and keep the same `CARACAL_WORK_ROOT`. The builder checks the 84 detection files against the summary and uses the keyframes from that run.

```sh
export CARACAL_STILLS_DIR="`pwd`/docs/images"
export CARACAL_CONTACT_SHEET_OUT="`pwd`/build/showcase/contact.png"
python3 -B tools/blender_showcase/build_contact_sheet.py
```

<details>
<summary>Can I render the seven stills from scratch?</summary>

The six application scenes and the exploded GRID diagram depend on additional local files and machine settings. The descent recipe doesn't supply those inputs.

| Script | What it needs |
| --- | --- |
| `app_stills.py` | Six scenes with separate presentation and detector views. It loads named textures, including an inverted metal surface, a calibration board and a logo cutout. |
| `compose_stills.py` | Render metadata and sensor images, a HUD program at `tools/tools/annotate_hud.py` and additional metadata fields such as `range_m` and `board_pose` |
| `visual_anatomy_3d.py` | A square `tools/textures/caracal_grid_id93.png` with width divisible by 44. It checks the 2 × 2 cores and alternating corners, then draws three illustrative layers. |
| `build_contact_sheet.py` | Seven finished stills, two descent keyframes, all 84 detection files and the full sequence metrics |

The two Blender still generators look for `common` under `tools/scenes` and require Linux CPU affinity exactly 76–91 with both GPU visibility variables empty. The textures and that directory layout aren't shipped.

The bundled HUD accepts four explicit marker profiles and `auto`. The still compositor also requests `dpm` and `board`, which the HUD parser doesn't accept.

The contact sheet combines seven stills and two keyframes on a 2,560 × 1,600 canvas.

</details>

## Which numbers should I use?

For measurements, use the detector JSON and the [benchmark fixtures](../../docs/BENCHMARKS.md). The showcase has fixed captions and illustrative graphics.

See [how the SC2 frame, rings and bullseyes work](../../docs/math/05-scale-continuous-sc2.md).

Keep highlights below clipping when making test scenes. Parts of the framed reader treat values of 246 and above as saturated.

The template fit can model a clipping plateau separately. There is no single brightness cutoff for every stage.
