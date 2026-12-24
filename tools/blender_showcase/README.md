# Blender 3D Showcase & Real-Detector Compositor Scripts

This folder contains the procedural **Blender 4.3+ (`bpy`) Cycles** scene generators and live `libcaracal` HUD compositors used to produce the renders in [`docs/images/`](../../docs/images/).

Every fiducial texture rendered in these scenes is generated directly from `caracal_render_gray()` / `caracal_ink()` (or the $`D_4 \times \{\pm 1\}`$ signed-orbit research encoder), rendered in physical meter units on CPU Cycles, and passed into the compiled C99 `libcaracal` (`CARACAL_1.0`) detector to draw live bounding reticles, interior `X`-saddle / `66×66` `M3` lattices, 6-DoF pose axes, and telemetry cards.

## Scripts

| Script | Role |
| :--- | :--- |
| `common.py` | Meter-scale procedural meshes, PBR & deterministic zero-bounce flat/cel materials, and CPU Cycles setup |
| `drone_landing.py` | 84-frame autonomous quadrotor descent (`15.0 m` down to `0.18 m`) over a single `450 mm` `CARACAL_M3` landing pad (`ID 93`) with flat/cel shading for crisp zero-dither GIF compression |
| `compose_drone_video.py` | Runs `libcaracal` `1.0` (`CARACAL_M3`) across all 84 belly-cam frames and composes the split-screen descent GIF/MP4 + keyframes (`kf_01_15m.png`, `kf_03_1p5m.png`, `kf_05_0p18m.png`) |
| `app_stills.py` | Procedural 3D Blender scenes `01` through `06` (warehouse grazing rack, occluded case, frameless close-up sheet, brushed-metal DPM, `158°` fisheye bench, and center-emblem dock) |
| `compose_stills.py` | Runs `libcaracal` on the optical sensor views from `app_stills.py` and inlays the live detector picture-in-picture cards |
| `visual_anatomy_3d.py` | Isometric 3-layer glass-exploded architectural diagram of `CARACAL_GRID` (`07_caracal_visual_anatomy_3d.png`) |
| `build_contact_sheet.py` | Assembles the `3×3` summary contact sheet (`00_caracal_showcase_contact_sheet.png`) |
| `annotate_hud.py` | Standalone `PIL` + `libcaracal` `1.0` + `ffmpeg` high-contrast HUD overlay, split-screen compositor, and 2-pass palette GIF encoder |

## Headless CPU Rendering Notes

All scripts run headlessly on CPU Cycles (`0%` GPU, Python `PIL`, `numpy`, and `ffmpeg` in `PATH`):

```bash
CUDA_VISIBLE_DEVICES="" HIP_VISIBLE_DEVICES="" \
  blender -b -noaudio --factory-startup \
    -P tools/blender_showcase/drone_landing.py -- --mode full
```

When rendering custom scenes for `libcaracal`, keep diffuse white paper below `246 DN` (`libcaracal` treats pixels $`\ge 246`$ DN as clipped specular glare and excludes them from contour and pose normal equations).
