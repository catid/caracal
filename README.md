# <img src="docs/logo.svg" alt="Caracal logo" width="64" height="64" align="absmiddle">&nbsp; Caracal — Soft-Decision 3D Fiducial Markers

> **Preview Status (`0.1.0-alpha`):** Early research preview — APIs and print dictionaries are **not frozen yet** and will evolve before `1.0`. See [docs/BENCHMARKS.md](docs/BENCHMARKS.md) for optical, SIMD, and null-clutter benchmarks.

Classic fiducial markers like AprilTag and ArUco work well at medium range, straight on, when all four outer corners are cleanly visible. Push them into real robotics and drone flight — `80°` grazing approach angles, heavy motion blur, specular glare, or hovering inches off the ground where the outer border crops out of frame — and hard-threshold quad detectors drop lock right when you need pose most.

**Caracal (`libcaracal`)** approaches fiducials like a radio receiver: zero-allocation C99, sub-microsecond soft-decision **Fast Walsh–Hadamard Transform (`FWHT`)** decoding, **Verify-Then-Commit (`VTC`)** false-positive rejection (`0` false accepts across `120,000` clutter frames), and interior checkerboard **`X`-saddle meshes** that keep locking 6-DoF pose even when every outer corner disappears.

![Autonomous drone landing continuously on ONE single un-nested CARACAL_GRID tag from 15.0 m down to 0.18 m, transitioning smoothly into zero-corner 4x4 interior window lock](docs/images/caracal_drone_landing_showcase.gif)

*Every image and animation frame below uses genuine `libcaracal` encoder bits rendered in Blender Cycles and decoded live by the real C99 `libcaracal` detector (`84 / 84` descent frames locked, `0` wrong IDs, `2.06 mm` median depth error, and `0.003 mm` depth error at `0.18 m` with `0 / 4` outer corners visible).*

---

## How Caracal Works

Instead of relying on a single binary threshold and four outer quad corners, Caracal splits one un-nested physical print into cooperating optical layers:

![3D exploded architectural anatomy of CARACAL_GRID showing the physical checkerboard sub-grid print, the coarse 8x8 Walsh coset plane, the fine 49-saddle X-crossing mesh, and the VTC margin gate](docs/images/07_caracal_visual_anatomy_3d.png)

1. **Coarse `8×8` Soft-Decision Layer (Far Range & Steep Angles):** From far away, camera blur naturally integrates each cell into an `8×8` grayscale grid. Caracal runs an exact integer `FWHT` across the full signed codebook (`d = 24` minimum Hamming distance across rotations) — no hard bit slicing, so weak contrast, `82°` tilt, and heavy defocus still decode cleanly.
2. **Fine Interior `X`-Saddle Layer (Close Range & Partial Occlusion):** Up close, every interior cell junction of a `CARACAL_GRID` marker forms a high-contrast checkerboard `X`-crossing. Any visible `4×4` interior patch uniquely identifies the marker ID, local `(x, y)` coordinates, orientation, and 6-DoF camera pose — with **zero outer corners required** and **zero nested child tags**.
3. **Verify-Then-Commit (`VTC`) Margin Gate:** Every candidate decode must clear a strict likelihood-ratio margin over the best competing codeword and clutter floor before reporting a pose (`0` false accepts across `120,000` null clutter frames and `0` wrong IDs across `65,400` positive trials).

---

## Code Families & Why Each Looks the Way It Does

### 1. `CARACAL_FAR` — Long Range, Extreme Tilt & Heavy Blur

![CARACAL_FAR mounted in a robotics warehouse aisle, decoded live at 76 degrees grazing tilt and 10.58 m range](docs/images/01_caracal_far_grazing_tilt.png)

- **Visual design:** Solid `8×8` payload cells framed by a crisp 1-cell black border and 1-cell white quiet zone (`12×12` total print).
- **Why it looks this way:** Putting 100% of every cell's ink area into solid squares maximizes optical modulation transfer (contrast) when a marker shrinks to `20–30 px` across, tilts past `80°`, or smears under `3 px` defocus and `12 px` motion blur (`200 / 200` recall at `30 px` and `82°` tilt).

---

### 2. `CARACAL_GRID` — Near-to-Far Hybrid & Zero-Corner Occlusion

![CARACAL_GRID partially occluded by a foreground crate hiding all four outer corners while locking 42 interior X-saddles](docs/images/02_caracal_grid_zero_corner_occlusion.png)

- **Visual design:** An `11×11` hybrid marker whose `8×8` coarse cells carry a fine checkerboard sub-grid producing **`49` fixed interior `X`-crossings** plus a sliding-window local sync code.
- **Why it looks this way:** From `15 m` away, your camera reads the coarse `8×8` pattern; as a robot docks or a crate blocks all four borders, the detector switches seamlessly to the interior `X`-saddles (`200 / 200` across every zero-corner crop fraction). Notice how the drone descent above stays locked continuously on **one single `CARACAL_GRID` print** from `15.0 m` straight down to `0.18 m`:

| Far Acquisition (`15.0 m`) | Full `49`-Saddle Lock (`1.50 m`) | Zero-Corner `4×4` Window Lock (`0.18 m`) |
| :---: | :---: | :---: |
| ![15.0 m coarse lock](docs/images/kf_01_15m.png) | ![1.50 m 49-saddle lock](docs/images/kf_03_1p5m.png) | ![0.18 m zero-corner lock](docs/images/kf_05_0p18m.png) |

---

### 3. `CARACAL_ARRAY16` — Frameless Close-Range Hover & Surface Tracking

![CARACAL_ARRAY16 borderless 16x16 microgrid mat tracked from inches above by a hovering quadcopter with zero outer border visible](docs/images/03_caracal_array16_frameless_closeup.png)

- **Visual design:** A completely **borderless** `16×16` checkerboard sheet (`64×64` microgrid with **`225` fixed interior `X`-crossings**).
- **Why it looks this way:** When a camera hovers inches above a workbench or indoor landing deck, outer borders are never in view anyway — dropping the frame completely turns every square centimeter into active tracking surface (`1.0 ms` VGA runtime, `198–200 / 200` recall from `2.0 m` down to `0.16 m`).

---

### 4. Known-Erasure Center Cutouts (`erasure_mask`)

![CARACAL_FAR on an inductive drone charging dock with a centered Caracal cat-ears emblem cleanly ignored via erasure_mask](docs/images/06_caracal_logo_erasure_mask.png)

- **Visual design:** A standard `CARACAL_FAR` or `CARACAL_GRID` marker with a center cutout (`2×2` or `4×4` cells) reserved for a logo, charging puck, status LED, or mounting bolt.
- **Why it looks this way:** Passing the known cutout bitmask in `erasure_mask` tells the soft-decision `FWHT` decoder to zero those cell weights instead of letting a logo corrupt bit likelihoods — preserving exact distance `d = 12` even across a `4×4` `16`-cell puncture (`180 / 180` recall even at `82°` tilt).

---

### 5. Mirror- & Polarity-Aware Direct Part Marking (`D₄ × {±1}`)

![Laser-etched polarity-inverted Caracal marker on dark-anodized brushed aerospace aluminum under raking specular glare](docs/images/04_caracal_dpm_brushed_metal_glare.png)

- **Visual design:** Contrast-inverted laser-etched or dot-peened marker on brushed aluminum where raking glare flips dark marks brighter than the metal surface.
- **Why it looks this way:** `CARACAL_FAR` and `CARACAL_GRID` use a `D₄ × {±1}` signed-orbit codebook (`3,664` IDs `0..3663`, exact `d = 24` across all `16` rotation, mirror, and polarity states). By default (`CARACAL_FLAG_NONE`), mirrored tags and inverted prints are strictly rejected with `0` wrong IDs. Opt into `CARACAL_FLAG_ALLOW_MIRRORED` or `CARACAL_FLAG_ALLOW_INVERTED` in `cfg.detect_flags` to auto-detect flipped phone cameras, mirrors, and laser-etched metal inside `libcaracal` — with zero caller buffer copy, `det.mirrored` / `det.inverted` flags, and right-handed `det(R) = +1` poses.

---

### 6. Research Preview: Wide-Angle Fisheye & Curved-Surface Calibration

![158-degree equisolid fisheye camera viewing a 12-tile Caracal calibration board and curved cylinder with all 588 interior X-saddles locked](docs/images/05_caracal_fisheye_calibration_rig.png)

- **Visual design:** Dense checkerboard `X`-saddle tiles viewed through an extreme `158°` fisheye lens alongside a curved cylindrical surface (`Ø 55 mm` pipe).
- **Why it looks this way:** Extreme wide-angle lenses bow straight outer borders into curves (breaking straight-edge quad finders), whereas local `X`-saddle neighborhoods stay locally linear — delivering `2×–2.5×` higher outer-20% corner recall than ChArUco at `170°` fisheye (`0` wrong labels) and `360 / 360` lock on curved pipes up to `40°`.

---

## Code Comparison at a Glance

| Profile / Capability | Print Geometry | Distance & Robustness | Best For |
| :--- | :--- | :--- | :--- |
| **`CARACAL_FAR`** | Solid `8×8` (`12×12` print) | `d = 24`, `200/200` at `30 px` & `82°` tilt | Long-range acquisition, steep angles, heavy blur |
| **`CARACAL_GRID`** | `8×8` hybrid (`11×11`, `49` `X`-saddles) | `d = 24` coarse + unique `4×4` interior window | Continuous far-to-near tracking & zero-corner occlusion |
| **`CARACAL_ARRAY16`** | Frameless `16×16` (`225` `X`-saddles) | Unique `4×4` window, `1.0 ms` VGA | Close-up borderless hover & workbench tracking |
| **`erasure_mask`** | Known center hole (`≤ 4×4` cells) | `d = 12` residual (`180/180` even at `82°`) | Branded docks, fasteners, optical ports, charging pads |
| **`ALLOW_MIRRORED` / `ALLOW_INVERTED`** | `D₄ × {±1}` orbit code (`0..3663`) + saddle chirality | `d = 24` across all `16` states (`0` mirror/invert aliases) | Etched metal DPM, backlit glass, mirrors, selfie cameras |
| **Fisheye / Curved** *(preview)* | Local `X`-saddle lattice | `80.3%` outer `170°` corners, `360/360` `40°` pipes | Multi-camera fisheye calibration & cylindrical robotics |

---

## Quick Start (C99)

`libcaracal` has zero external runtime dependencies, zero static mutable state (`0` BSS bytes), and zero internal heap allocations — callers supply one reusable scratch buffer sized by `caracal_workspace_size()`.

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Render a `CARACAL_GRID` marker with `caracal_ink()` and decode its 6-DoF pose with `caracal_detect()`:

```c
#include <caracal/caracal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    enum { W = 640, H = 480, TAG_PX = 264 };
    uint8_t *gray = (uint8_t *)malloc(W * H);
    size_t ws_bytes = caracal_workspace_size(W, H);
    void *ws_mem = malloc(ws_bytes);
    if (!gray || !ws_mem) return 1;

    for (int i = 0; i < W * H; ++i) gray[i] = 148;
    for (int y = 0; y < TAG_PX; ++y) {
        for (int x = 0; x < TAG_PX; ++x) {
            double u = (x + 0.5) / TAG_PX - 0.5;
            double v = (y + 0.5) / TAG_PX - 0.5;
            int ink = caracal_ink(CARACAL_GRID, 93, 0.0, u, v);
            gray[((H - TAG_PX) / 2 + y) * W + (W - TAG_PX) / 2 + x] =
                (uint8_t)(ink ? 232 : 16);
        }
    }

    caracal_config_t cfg = {0};
    cfg.profile = CARACAL_GRID;
    cfg.fx = 600.0; cfg.fy = 600.0;
    cfg.cx = (W - 1) * 0.5; cfg.cy = (H - 1) * 0.5;
    cfg.side_m = 0.30; /* 300 mm physical print width */

    caracal_workspace_t ws = {ws_mem, ws_bytes};
    caracal_detection_t det;
    int n = caracal_detect(&cfg, ws, gray, W, H, W, &det, 1);
    if (n != 1 || det.id != 93 || !det.pose_valid) return 1;

    printf("Decoded ID=%d  Z=%.3f m  VTC=%.1f bits\n",
           det.id, det.translation[2], det.vtc_bits);
    free(ws_mem);
    free(gray);
    return 0;
}
```

- **Detailed measurements & `0.x` roadmap:** [docs/BENCHMARKS.md](docs/BENCHMARKS.md)
- **Multi-scale drone landing pad shootout (`30 m -> 5 cm`, wind drift, defocus & `140k` `H0` clutter):** [docs/DRONE_LANDING_SHOOTOUT.md](docs/DRONE_LANDING_SHOOTOUT.md)
  Compares single-code `M1`/`M3` (`99.9%` `1080p` descent, `100%` close-wind & defocus, `< 2 ms` `p50`, `0 / 140k` `H0`) against nested `FAR` / external multi-tag (`US 9,791,865 B2` arrangements), AprilTag 3 `Custom48h12`, and nested QR.
- **Blender 4.3 Cycles scene & live-HUD scripts:** [tools/blender_showcase/](tools/blender_showcase/README.md)

### Mobile, Edge & WebAssembly (ARM64 NEON, WASM SIMD128, Optional Multiscale)

Caracal runs everywhere from desktop `AVX-512` / `AVX2` down to baseline `ARMv8.0-A` NEON and browser WebAssembly, with zero runtime dependencies and zero frame copies (pass mobile camera Y-plane strides directly into `caracal_detect()`).

- **iOS / macOS / visionOS (`SwiftPM` & `XCFramework`):** Add this repo directly via [`Package.swift`](Package.swift) (`import Caracal`), or run `./scripts/build_ios_xcframework.sh` on macOS for a universal `Caracal.xcframework`.
- **Android (`16 KiB` pages) & Raspberry Pi (`ARM64 NEON`):** Run `./scripts/build_android.sh` with `ANDROID_NDK_HOME` for `arm64-v8a` / `armeabi-v7a` / `x86_64`, or standard CMake on Raspberry Pi (`64-bit aarch64` baseline `ARMv8.0-A` NEON & `32-bit armhf`).
- **Freestanding WebAssembly SIMD128 (Browser & Node, `0` imports):** Run `./scripts/build_wasm.sh` (Clang + WASI sysroot, no Emscripten) to build `caracal_simd128.wasm` and scalar fallback modules with zero-copy ESM/TypeScript bindings in [`bindings/wasm/`](bindings/wasm/caracal.mjs) and Node V8 verification (`node bindings/wasm/test_node.mjs`).
- **Optional Multiscale `M1` / `M3` (`libcaracal_ms`):** Pass `-DCARACAL_ENABLE_MULTISCALE=ON` to CMake (enabled automatically in `./scripts/build_wasm.sh`, off by default natively) to build the experimental single-code multi-scale `M1` / `M3` detector alongside `libcaracal`.

## Full Showcase Contact Sheet

![Caracal 3x3 photorealistic Blender Cycles showcase contact sheet and real-detector verification summary](docs/images/00_caracal_showcase_contact_sheet.png)

*Note: AI research tools (including Google Gemini and OpenAI models) assisted with algorithm exploration, optical simulation, and benchmarking; all implementations are independently tested and verified.*

## License

BSD-3-Clause — Copyright (c) 2026 Christopher A. Taylor. See **[License.md](License.md)** and **[PATENTS.md](PATENTS.md)** (irrevocable patent grant & non-assertion pledge).
