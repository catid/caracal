# Blender 3D Showcase & Real-Detector Compositor Scripts

This folder contains the procedural **Blender 4.3 (`bpy`) Cycles** scene generators and live `libcaracal` HUD compositors used to produce the renders in [`docs/images/`](../../docs/images/).

Every fiducial texture rendered in these scenes is generated directly from `caracal_ink()` (or the $`D_4 \times \{\pm 1\}`$ signed-orbit research encoder), path-traced in physical meter units with Blender Cycles + OpenImageDenoise, and passed unmodified into the compiled C99 `libcaracal` detector to draw live bounding quads, interior `X`-saddle meshes, 6-DoF pose axes, and `VTC` telemetry.

## Scripts

| Script | Role |
| :--- | :--- |
| `common.py` | Meter-scale procedural meshes, PBR materials (matte print, brushed anodized aluminum, carbon quadrotor), and CPU Cycles + OpenImageDenoise setup |
| `drone_landing.py` | 84-frame rooftop autonomous quadrotor descent (`15.0 m` down to `0.18 m`) over a single `420 mm` `CARACAL_GRID` marker (`ID 93`) |
| `compose_drone_video.py` | Runs `libcaracal` across all 84 belly-cam frames and composes the split-screen descent animation + keyframes (`kf_01_15m.png`, `kf_03_1p5m.png`, `kf_05_0p18m.png`) |
| `app_stills.py` | Procedural 3D Blender scenes `01` through `06` (warehouse grazing rack, occluded case, frameless close-up sheet, brushed-metal DPM, `158°` fisheye bench, and center-emblem dock) |
| `compose_stills.py` | Runs `libcaracal` on the optical sensor views from `app_stills.py` and inlays the live detector picture-in-picture cards |
| `visual_anatomy_3d.py` | Isometric 3-layer glass-exploded architectural diagram of `CARACAL_GRID` (`07_caracal_visual_anatomy_3d.png`) |
| `build_contact_sheet.py` | Assembles the `3×3` summary contact sheet (`00_caracal_showcase_contact_sheet.png`) |
| `annotate_hud.py` | Standalone `PIL` + `ffmpeg` HUD overlay, split-screen compositor, and 2-pass palette GIF encoder |

## Headless CPU Rendering Notes

All scripts run headlessly on CPU Cycles with OpenImageDenoise (`Blender 4.3.2`, Python `PIL`, `numpy`, and `ffmpeg` in `PATH`):

```bash
CUDA_VISIBLE_DEVICES="" HIP_VISIBLE_DEVICES="" \
  blender -b -noaudio --factory-startup -P tools/blender_showcase/visual_anatomy_3d.py
```

When rendering custom scenes for `libcaracal`, keep `scene.view_settings.view_transform = 'Standard'` and calibrate lighting so diffuse white paper lands below `246 DN` (`libcaracal` treats pixels $`\ge 246`$ DN as clipped specular glare and excludes them from contour and pose normal equations).
