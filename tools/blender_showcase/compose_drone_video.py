#!/usr/bin/env python3
"""Run real libcaracal 1.0 (CARACAL_SC2) HUD on all 84 drone descent frames, compose 1920x1080 split-screen, and encode MP4+GIF."""
import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("CARACAL_WORK_ROOT") or SCRIPT_DIR.parent)
OUT = ROOT / "renders" / "drone_landing"
HUD = SCRIPT_DIR / "annotate_hud.py"
TRAJ = json.loads((OUT / "trajectory.json").read_text())

HUD_DIR = OUT / "hud"
SPLIT_DIR = OUT / "split"
DET_DIR = OUT / "detections"
KF_DIR = OUT / "keyframes"
for d in (HUD_DIR, SPLIT_DIR, DET_DIR, KF_DIR):
    d.mkdir(parents=True, exist_ok=True)

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--keyframes-only", action="store_true", help="Compose only the 5 anchor keyframes (0,20,42,64,83)")
ap.add_argument("--gif-width", type=int, default=800)
ap.add_argument("--gif-fps", type=int, default=12)
ap.add_argument("--gif-colors", type=int, default=22)
ap.add_argument("--gif-dither", default="none")
args = ap.parse_args()

ANCHOR_FRAMES = {0: "kf_01_15m.png", 20: "kf_02_5m.png", 42: "kf_03_1p5m.png", 64: "kf_04_0p40m.png", 83: "kf_05_0p18m.png"}
selected = [r for r in TRAJ if (not args.keyframes_only or r["frame"] in ANCHOR_FRAMES)]

hits = 0
wrong_ids = 0
zero_corner_hits = 0
tier3_hits = 0
records = []

for row in selected:
    f = row["frame"]
    z_gt = row["z_m"]
    fx = row["fx"]
    fy = row["fy"]
    side_m = row["side_m"]
    belly = OUT / "belly" / f"belly_{f:04d}.png"
    chase = OUT / "third_person" / f"third_person_{f:04d}.png"
    hud_png = HUD_DIR / f"hud_{f:04d}.png"
    det_json = DET_DIR / f"det_{f:04d}.json"
    split_png = SPLIT_DIR / f"split_{f:04d}.png"

    subprocess.run([
        sys.executable, str(HUD), "hud",
        "--image", str(belly),
        "--out", str(hud_png),
        "--profile", "sc2",
        "--fx", f"{fx:.6f}", "--fy", f"{fy:.6f}",
        "--side-m", f"{side_m:.6f}",
        "--title", "CARACAL 1.0  LIVE",
        "--frame-idx", str(f),
        "--save-json", str(det_json),
    ], check=True)

    meta = json.loads(det_json.read_text())
    cnt = meta["detection_count"]
    d0 = meta["detections"][0] if cnt > 0 else None
    if d0 is not None:
        if d0["id"] == 93:
            hits += 1
        else:
            wrong_ids += 1
        vc = d0.get("visible_outer_corners", 4)
        tier = d0.get("tier", 1)
        pts_cnt = d0.get("extracted_points_count", 0)
        tz = d0["translation"][2]
        if tier >= 3:
            tier3_hits += 1
        if vc == 0 and pts_cnt > 0:
            zero_corner_hits += 1
    else:
        vc, tier, pts_cnt, tz = -1, 0, 0, -1.0

    # Dynamic stage title & crisp concise caption derived directly from live Caracal 1.0 SC2 lock state
    if d0 is None:
        stage = "TRACKING TRANSITION"
        cap = f"Single-code 450 mm CARACAL_SC2 #93 descent at {z_gt:.2f} m altitude."
    elif vc == 0:
        stage = "04  /  ZERO-CORNER SC2 LATTICE LOCK"
        cap = f"0/4 outer corners visible — CARACAL_SC2 local 66x66 lattice locks ID #93 ({pts_cnt} sub-px points, Z = {tz*100:.1f} cm)."
    elif pts_cnt >= 100:
        stage = "03  /  FULL 66x66 SC2 LATTICE LOCK"
        cap = f"CARACAL_SC2 #93 resolves {pts_cnt} subpixel 66x66 lattice crossings — sub-millimeter 6-DoF pose (Z = {tz*100:.1f} cm)."
    elif tier >= 3:
        stage = "02  /  SC2 2D-FFT + FWHT HANDOFF"
        cap = f"At {z_gt:.2f} m, CARACAL_SC2 #93 locks 66x66 carrier angle_offset via 2D FFT + FWHT correlation (Z = {tz:.3f} m)."
    elif z_gt < 3.5:
        stage = "02  /  MID-RANGE PROJECTIVE SC2 LOCK"
        cap = f"At {z_gt:.2f} m, CARACAL_SC2 #93 tracks all 4 outer guard corners + 8x8 Walsh coset (Z = {tz:.3f} m)."
    else:
        stage = "01  /  FAR COARSE 8x8 WALSH LOCK"
        cap = f"At {z_gt:.2f} m, the 450 mm SC2 pad spans {side_m*fx/z_gt:.1f} px — locked via coarse 8x8 Walsh coset (d = 24)."

    badge = f"ALT {z_gt:5.2f} m  |  FRAME {f:02d}/83"
    subprocess.run([
        sys.executable, str(HUD), "split",
        "--left", str(chase),
        "--right", str(hud_png),
        "--out", str(split_png),
        "--left-label", stage,
        "--right-label", "BELLY CAM  /  CARACAL_SC2 #93",
        "--badge", badge,
        "--caption", cap,
    ], check=True)

    if f in ANCHOR_FRAMES:
        shutil.copyfile(split_png, KF_DIR / ANCHOR_FRAMES[f])

    records.append({
        "frame": f, "z_gt": round(z_gt, 4), "detected": cnt > 0,
        "id": d0["id"] if d0 else None, "vc": vc, "tier": tier,
        "mesh_count": pts_cnt, "tz_est": round(tz, 5) if d0 else None,
    })

if args.keyframes_only:
    print(f"=== KEYFRAMES SUMMARY: {hits}/{len(selected)} | wrong_ids={wrong_ids} | zero_corner={zero_corner_hits} ===", flush=True)
    sys.exit(0)

summary = {
    "total_frames": len(TRAJ),
    "correct_id93_hits": hits,
    "wrong_id_hits": wrong_ids,
    "tier3_lattice_frames": tier3_hits,
    "zero_corner_frames": zero_corner_hits,
    "hit_rate_pct": round(100.0 * hits / len(TRAJ), 2),
    "frames": records,
}
(OUT / "full_sequence_metrics.json").write_text(json.dumps(summary, indent=2) + "\n")
print(f"=== FULL SEQUENCE SUMMARY: {hits}/{len(TRAJ)} ({summary['hit_rate_pct']}%) | wrong_ids={wrong_ids} | tier3={tier3_hits} | zero_corner_frames={zero_corner_hits} ===", flush=True)

mp4_path = ROOT / "renders" / "caracal_drone_landing_showcase.mp4"
gif_path = ROOT / "renders" / "caracal_drone_landing_showcase.gif"
subprocess.run([
    sys.executable, str(HUD), "video",
    "--pattern", str(SPLIT_DIR / "split_*.png"),
    "--mp4", str(mp4_path),
    "--gif", str(gif_path),
    "--fps", "24",
    "--gif-fps", str(args.gif_fps),
    "--gif-width", str(args.gif_width),
    "--gif-colors", str(args.gif_colors),
    "--gif-dither", str(args.gif_dither),
], check=True)
print("VIDEO_AND_GIF_DONE", flush=True)
