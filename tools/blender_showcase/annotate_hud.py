#!/usr/bin/env python3
"""
Real Caracal v1.0 (CARACAL_1.0) Engineering HUD Annotator, Split-Screen Compositor,
Visual Code-Anatomy Explainer, and Video/GIF Encoder.
Strictly runs on CPU (PIL + libcaracal + ffmpeg), 100% genuine libcaracal 1.0 detections.
"""

import argparse
import glob
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from PIL import Image, ImageDraw, ImageFilter, ImageFont

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
ROOT = Path(os.environ.get("CARACAL_WORK_ROOT") or SCRIPT_DIR)
DETECT_BIN = Path(os.environ.get("CARACAL_DETECT_BIN") or (ROOT / "tools" / "detect_frame"))
TEX_DIR = Path(os.environ.get("CARACAL_TEXTURES_DIR") or (ROOT / "textures"))

FONT_MONO_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf"
FONT_MONO = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"
FONT_SANS_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
FONT_SANS = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"

_CARACAL_MOD = None


def _load_caracal_v1():
    global _CARACAL_MOD
    if _CARACAL_MOD is not None:
        return _CARACAL_MOD
    if not os.environ.get("CARACAL_LIBRARY"):
        for cand in (
            REPO_ROOT / "build" / "libcaracal.so",
            ROOT / "build" / "libcaracal.so",
        ):
            if cand.is_file():
                os.environ["CARACAL_LIBRARY"] = str(cand)
                break
    py_bind = REPO_ROOT / "bindings" / "python"
    if str(py_bind) not in sys.path:
        sys.path.insert(0, str(py_bind))
    import caracal as mod
    _CARACAL_MOD = mod
    return mod


def get_font(path: str, size: int) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(path, size)


def project_point(pt3, R, t, fx, fy, cx, cy):
    """Project 3D point in tag/board object frame (+x right, +y down, +z into tag) to image (u, v)."""
    X = t[0] + R[0] * pt3[0] + R[1] * pt3[1] + R[2] * pt3[2]
    Y = t[1] + R[3] * pt3[0] + R[4] * pt3[1] + R[5] * pt3[2]
    Z = t[2] + R[6] * pt3[0] + R[7] * pt3[1] + R[8] * pt3[2]
    if Z <= 1e-4:
        return None
    return (cx + fx * (X / Z), cy + fy * (Y / Z))


def draw_arrow_2x(draw: ImageDraw.ImageDraw, p0, p1, color, width=18, head_len=52):
    x0, y0 = p0
    x1, y1 = p1
    dx, dy = x1 - x0, y1 - y0
    L = math.hypot(dx, dy)
    if L < 2.0:
        return
    ux, uy = dx / L, dy / L
    px, py = -uy, ux
    hl = min(head_len, 0.46 * L)
    hw = 0.60 * hl
    sx1, sy1 = x1 - ux * (hl * 0.62), y1 - uy * (hl * 0.62)
    draw.line([(x0, y0), (sx1, sy1)], fill=color, width=width)
    r = width * 0.5
    draw.ellipse([x0 - r, y0 - r, x0 + r, y0 + r], fill=color)
    poly = [
        (x1, y1),
        (x1 - ux * hl + px * hw, y1 - uy * hl + py * hw),
        (x1 - ux * hl - px * hw, y1 - uy * hl - py * hw),
    ]
    draw.polygon(poly, fill=color)


def draw_pose_axes_2x(
    draw: ImageDraw.ImageDraw, R, t, fx, fy, cx, cy, axis_m, scale=2,
    label_axes=True, font=None, bold_factor=1.0
):
    eff_axis = min(axis_m, max(0.020, 0.21 * abs(t[2])))
    p_org = project_point((0.0, 0.0, 0.0), R, t, fx, fy, cx, cy)
    p_x = project_point((eff_axis, 0.0, 0.0), R, t, fx, fy, cx, cy)
    p_y = project_point((0.0, eff_axis, 0.0), R, t, fx, fy, cx, cy)
    p_z = project_point((0.0, 0.0, -eff_axis), R, t, fx, fy, cx, cy)
    if not (p_org and p_x and p_y and p_z):
        return
    o2 = (p_org[0] * scale, p_org[1] * scale)
    axes = [
        (p_x, (255, 64, 82, 255), "X"),
        (p_y, (0, 255, 110, 255), "Y"),
        (p_z, (0, 242, 255, 255), "Z"),
    ]
    # Heavy high-contrast shafts + 2px-GIF-equivalent dark outer halo
    w_in = max(14, int(round(22 * bold_factor)))
    w_out = w_in + max(18, int(round(22 * bold_factor)))
    hl_in = max(32, int(round(52 * bold_factor)))
    hl_out = hl_in + max(16, int(round(20 * bold_factor)))
    blk = (6, 10, 16, 255)
    for pt, col, lbl in axes:
        p2 = (pt[0] * scale, pt[1] * scale)
        draw_arrow_2x(draw, o2, p2, blk, width=w_out, head_len=hl_out)
        draw_arrow_2x(draw, o2, p2, col, width=w_in, head_len=hl_in)
        if label_axes and font is not None:
            dx, dy = p2[0] - o2[0], p2[1] - o2[1]
            L = max(1.0, math.hypot(dx, dy))
            lx = p2[0] + (dx / L) * (30 * bold_factor) - 14
            ly = p2[1] + (dy / L) * (30 * bold_factor) - 18
            for ox, oy in [(-5, 0), (5, 0), (0, -5), (0, 5), (-4, -4), (4, 4), (-4, 4), (4, -4)]:
                draw.text((lx + ox, ly + oy), lbl, fill=blk, font=font)
            draw.text((lx, ly), lbl, fill=col, font=font)
    r = max(14, int(round(18 * bold_factor)))
    draw.ellipse(
        [o2[0] - r, o2[1] - r, o2[0] + r, o2[1] + r],
        fill=(255, 255, 255, 255),
        outline=blk,
        width=max(7, int(round(8 * bold_factor))),
    )


def _expand_quad(pts, pad_px):
    """Push convex 4-point quad outward from its centroid by pad_px along vertex radials."""
    cx = sum(p[0] for p in pts) * 0.25
    cy = sum(p[1] for p in pts) * 0.25
    out = []
    for x, y in pts:
        dx, dy = x - cx, y - cy
        L = max(1e-6, math.hypot(dx, dy))
        out.append((x + dx / L * pad_px, y + dy / L * pad_px))
    return out


def _draw_thick_quad(vdraw, pts, col, w_inner, w_casing, max_coord):
    blk = (6, 10, 16, 255)
    # Pass 1: solid dark outer halo + round vertex caps
    for i in range(4):
        p_a, p_b = pts[i], pts[(i + 1) % 4]
        if max(abs(p_a[0]), abs(p_a[1]), abs(p_b[0]), abs(p_b[1])) < max_coord:
            vdraw.line([p_a, p_b], fill=blk, width=w_casing)
    rc = w_casing * 0.5
    for px, py in pts:
        if max(abs(px), abs(py)) < max_coord:
            vdraw.ellipse([px - rc, py - rc, px + rc, py + rc], fill=blk)
    # Pass 2: vivid high-contrast core stroke + round corner joins
    for i in range(4):
        p_a, p_b = pts[i], pts[(i + 1) % 4]
        if max(abs(p_a[0]), abs(p_a[1]), abs(p_b[0]), abs(p_b[1])) < max_coord:
            vdraw.line([p_a, p_b], fill=col, width=w_inner)
    ri = w_inner * 0.5
    for px, py in pts:
        if max(abs(px), abs(py)) < max_coord:
            vdraw.ellipse([px - ri, py - ri, px + ri, py + ri], fill=col)


def _draw_corner_brackets(vdraw, pts, col, arm_frac, w_inner, w_casing, max_coord, max_arm=None):
    """Draw 4 ultra-bold high-contrast corner reticle brackets (5-6 px core + 2 px dark halo in GIF)."""
    blk = (6, 10, 16, 255)
    segs = []
    for i in range(4):
        p = pts[i]
        p_prev = pts[(i - 1) % 4]
        p_next = pts[(i + 1) % 4]
        if max(abs(p[0]), abs(p[1])) >= max_coord:
            continue
        arms = []
        for q in (p_prev, p_next):
            dx, dy = q[0] - p[0], q[1] - p[1]
            L = max(1e-6, math.hypot(dx, dy))
            arm = L * arm_frac
            if max_arm is not None:
                arm = min(arm, max_arm)
            arms.append((p[0] + dx / L * arm, p[1] + dy / L * arm))
        segs.append((p, arms[0], arms[1]))
    rc = w_casing * 0.5
    for p, a0, a1 in segs:
        vdraw.line([a0, p], fill=blk, width=w_casing)
        vdraw.line([p, a1], fill=blk, width=w_casing)
        for pt in (p, a0, a1):
            vdraw.ellipse([pt[0] - rc, pt[1] - rc, pt[0] + rc, pt[1] + rc], fill=blk)
    ri = w_inner * 0.5
    for p, a0, a1 in segs:
        vdraw.line([a0, p], fill=col, width=w_inner)
        vdraw.line([p, a1], fill=col, width=w_inner)
        for pt in (p, a0, a1):
            vdraw.ellipse([pt[0] - ri, pt[1] - ri, pt[0] + ri, pt[1] + ri], fill=col)


def _draw_edge_ticks(vdraw, pts, col, tick_len, w_inner, w_casing, max_coord):
    """Draw 4 inward/outward midpoint cardinal lock ticks along the 4 edges of pts."""
    blk = (6, 10, 16, 255)
    cx = sum(p[0] for p in pts) * 0.25
    cy = sum(p[1] for p in pts) * 0.25
    ticks = []
    for i in range(4):
        pa, pb = pts[i], pts[(i + 1) % 4]
        mx, my = (pa[0] + pb[0]) * 0.5, (pa[1] + pb[1]) * 0.5
        if max(abs(mx), abs(my)) >= max_coord:
            continue
        dx, dy = cx - mx, cy - my
        L = max(1e-6, math.hypot(dx, dy))
        ux, uy = dx / L, dy / L
        p0 = (mx - ux * (tick_len * 0.35), my - uy * (tick_len * 0.35))
        p1 = (mx + ux * (tick_len * 0.65), my + uy * (tick_len * 0.65))
        ticks.append((p0, p1))
    rc = w_casing * 0.5
    for p0, p1 in ticks:
        vdraw.line([p0, p1], fill=blk, width=w_casing)
        for pt in (p0, p1):
            vdraw.ellipse([pt[0] - rc, pt[1] - rc, pt[0] + rc, pt[1] + rc], fill=blk)
    ri = w_inner * 0.5
    for p0, p1 in ticks:
        vdraw.line([p0, p1], fill=col, width=w_inner)
        for pt in (p0, p1):
            vdraw.ellipse([pt[0] - ri, pt[1] - ri, pt[0] + ri, pt[1] + ri], fill=col)


def _draw_scan_sweep(vdraw, pts, col, phase, w_core=28, w_casing=54):
    """Draw a bold, high-contrast animated optical scan beam (4-5 px core + 2 px dark halo in GIF)."""
    u = 0.08 + 0.84 * (0.5 - 0.5 * math.cos(phase * math.tau))
    p_left = (pts[0][0] * (1.0 - u) + pts[3][0] * u, pts[0][1] * (1.0 - u) + pts[3][1] * u)
    p_right = (pts[1][0] * (1.0 - u) + pts[2][0] * u, pts[1][1] * (1.0 - u) + pts[2][1] * u)
    L = math.hypot(p_right[0] - p_left[0], p_right[1] - p_left[1])
    if L < 24.0:
        return
    blk = (6, 10, 16, 255)
    vdraw.line([p_left, p_right], fill=blk, width=w_casing)
    vdraw.line([p_left, p_right], fill=col, width=w_core)
    vdraw.line([p_left, p_right], fill=(255, 255, 255, 255), width=max(8, w_core // 3))
    r_out = w_casing * 0.5 + 4
    r_in = w_core * 0.5 + 3
    for pt in (p_left, p_right):
        vdraw.ellipse([pt[0] - r_out, pt[1] - r_out, pt[0] + r_out, pt[1] + r_out], fill=blk)
        vdraw.ellipse([pt[0] - r_in, pt[1] - r_in, pt[0] + r_in, pt[1] + r_in], fill=col)
        vdraw.ellipse([pt[0] - 6, pt[1] - 6, pt[0] + 6, pt[1] + 6], fill=(255, 255, 255, 255))


def _point_in_convex_quad(px, py, quad):
    sign = 0
    for i in range(4):
        x1, y1 = quad[i]
        x2, y2 = quad[(i + 1) % 4]
        cross = (x2 - x1) * (py - y1) - (y2 - y1) * (px - x1)
        if abs(cross) < 1e-6:
            continue
        s = 1 if cross > 0 else -1
        if sign == 0:
            sign = s
        elif sign != s:
            return False
    return True


def _select_m3_visual_lattice(extracted_pts, side_m, W, H, pitch66_px, vis_c):
    """Build a crisp, uncluttered display sub-grid + active interior lock window purely from
    genuine libcaracal caracal_extract_points measurements on the 66x66 M3 lattice."""
    # Map each real interior point (exclude the 4 outer guard corners at +-5/11) to its integer (gx, gy) in 1..65
    grid_map = {}
    for ox, oy, ix, iy in extracted_pts:
        u = ox / side_m + 0.5
        v = oy / side_m + 0.5
        gx = int(round(u * 66.0))
        gy = int(round(v * 66.0))
        if 1 <= gx <= 65 and 1 <= gy <= 65:
            if abs(u * 66.0 - gx) < 0.08 and abs(v * 66.0 - gy) < 0.08:
                grid_map[(gx, gy)] = (ix, iy)

    if len(grid_map) < 9:
        return [], [], None

    # Keep displayed M3 sub-lattice clean and uncluttered (~110-220 px spacing in belly cam = ~32-65 px in GIF)
    if pitch66_px < 48.0:
        step = 6   # 10x10 macro-cell intersections
    else:
        step = 3   # 21x21 sub-lattice intersections

    nodes = {
        (gx, gy): xy
        for (gx, gy), xy in grid_map.items()
        if (gx % step == 0) and (gy % step == 0)
    }
    edges = []
    for (gx, gy), p_a in nodes.items():
        if (gx + step, gy) in nodes:
            edges.append((p_a, nodes[(gx + step, gy)]))
        if (gx, gy + step) in nodes:
            edges.append((p_a, nodes[(gx, gy + step)]))

    # When outer corners clip off-screen (vis_c == 0), locate a real 4-corner measured interior M3 window
    # cleanly visible inside the frame and clear of the top HUD cards.
    win_quad = None
    if vis_c == 0:
        span_cells = 3 * step  # 18 fine M3 cells (3x3 macro-cells, ~630 px square at 0.18 m)
        margin = 54.0
        hud_left_x, hud_left_y = W * 0.48, H * 0.25
        hud_right_x, hud_right_y = W * 0.48, H * 0.12
        best_score = -1e18
        for (gx, gy), p00 in nodes.items():
            p10 = nodes.get((gx + span_cells, gy))
            p11 = nodes.get((gx + span_cells, gy + span_cells))
            p01 = nodes.get((gx, gy + span_cells))
            if not (p10 and p11 and p01):
                continue
            q = [p00, p10, p11, p01]
            if not all(margin <= p[0] <= W - margin and margin <= p[1] <= H - margin for p in q):
                continue
            clear_hud = all(
                not (p[0] < hud_left_x and p[1] < hud_left_y)
                and not (p[0] > hud_right_x and p[1] < hud_right_y)
                for p in q
            )
            qx = sum(p[0] for p in q) * 0.25
            qy = sum(p[1] for p in q) * 0.25
            dist_c = math.hypot(qx - W * 0.52, qy - H * 0.60)
            score = (8000.0 if clear_hud else 0.0) - dist_c
            if score > best_score:
                best_score = score
                win_quad = q

    return list(nodes.values()), edges, win_quad


def classify_mode(meta: dict, override: str = ""):
    if override:
        return override, (0, 245, 255)
    cnt = meta["detection_count"]
    if cnt == 0:
        return "SEARCHING / NO LOCK", (255, 110, 95)

    d0 = meta["detections"][0]
    fam = d0["family"]
    vis_c = d0.get("visible_outer_corners", 4)
    tier = d0.get("tier", 1)
    pts_cnt = d0.get("extracted_points_count", d0.get("mesh_count", 0))

    if fam in ("CARACAL_M3", "CARACAL_M1"):
        tag = "M3" if fam == "CARACAL_M3" else "M1"
        if vis_c == 0:
            return f"{tag} ZERO-CORNER LATTICE ({pts_cnt} PTS)", (255, 224, 0)
        if pts_cnt >= 100:
            return f"{tag} 66x66 LATTICE LOCK ({pts_cnt} PTS)", (0, 255, 102)
        if tier >= 3:
            return f"{tag} 2D-FFT + FWHT LOCK", (0, 255, 102)
        return f"{tag} COARSE 8x8 WALSH LOCK", (0, 245, 255)

    saddles = d0.get("mesh_count", 0)
    if vis_c == 0 and saddles > 0:
        return f"ZERO-CORNER 4x4 WINDOW ({saddles} SADDLES)", (255, 224, 0)
    if fam == "CARACAL_ARRAY16":
        return f"ARRAY16 {saddles}-SADDLE LOCK", (0, 255, 140)
    if fam == "CARACAL_GRID" and saddles > 0:
        return f"GRID {saddles}-SADDLE MESH LOCK", (0, 255, 102)
    return "FAR COARSE 8x8 LOCK", (0, 245, 255)


# Exact 256-entry IEC 61966-2-1 sRGB -> linear MONO8 machine-vision sensor LUT (matches api.cpp mc.gamma = 1.0)
_SRGB_TO_MONO8 = bytes(
    int(round(255.0 * ((i / 255.0) / 12.92 if (i / 255.0) <= 0.04045 else (((i / 255.0) + 0.055) / 1.055) ** 2.4)))
    for i in range(256)
)


def run_detector_v1(
    image_path: str,
    profile: str = "m3",
    fx: float = 600.0,
    fy: float = 600.0,
    cx: float = -1.0,
    cy: float = -1.0,
    side_m: float = 0.42,
    multiple: int = 0,
    erasure_mask: str = "0",
) -> dict:
    """Run real compiled libcaracal 1.0 (CARACAL_1.0) detector + subpixel point extractor + multi-point pose."""
    caracal = _load_caracal_v1()
    prof_map = {
        "far": (caracal.FAR, "CARACAL_FAR"),
        "grid": (caracal.GRID, "CARACAL_GRID"),
        "array16": (caracal.ARRAY16, "CARACAL_ARRAY16"),
        "m1": (caracal.M1, "CARACAL_M1"),
        "m3": (caracal.M3, "CARACAL_M3"),
        "auto": (caracal.M3, "CARACAL_M3"),
    }
    if profile not in prof_map:
        raise ValueError(f"Unsupported CARACAL_1.0 profile: {profile}")
    prof_id, fam_name = prof_map[profile]

    im_srgb = Image.open(image_path).convert("L")
    # Convert rendered sRGB display PNG back to physical linear MONO8 radiance (api.cpp mc.gamma = 1.0)
    im_gray = im_srgb.point(_SRGB_TO_MONO8)
    W, H = im_gray.size
    eff_cx = cx if cx >= 0.0 else (W - 1) * 0.5
    eff_cy = cy if cy >= 0.0 else (H - 1) * 0.5

    det = caracal.Detector(W, H, profile=prof_id)
    det.config.side_m = side_m
    det.config.erasure_mask = int(erasure_mask, 0)
    det.config.detect_flags = caracal.POSE | caracal.REFINE | (caracal.MULTIPLE if multiple else 0)
    det.config.camera.fx = fx
    det.config.camera.fy = fy
    det.config.camera.cx = eff_cx
    det.config.camera.cy = eff_cy

    buf = bytearray(im_gray.tobytes())
    t0 = time.perf_counter()
    raw_hits = det.detect(buf, capacity=(16 if multiple else 1))
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    geo = caracal.Geometry(capacity=1)

    detections = []
    for h in raw_hits:
        corners = [float(h.corners[k]) for k in range(8)]
        vis_c = sum(
            1 for i in range(4)
            if 0.0 <= corners[2 * i] < W and 0.0 <= corners[2 * i + 1] < H
        )
        pts = det.points(buf, h)
        pts_list = [(float(p.obj_x), float(p.obj_y), float(p.img_x), float(p.img_y)) for p in pts]

        pose_valid = bool(h.pose_valid)
        rot = [float(h.rotation[k]) for k in range(9)]
        trans = [float(h.translation[k]) for k in range(3)]
        rms_px = float(h.reproj_err_px)

        # When >= 8 interior lattice points are measured (e.g. M3 66x66 close-range & zero-corner frames),
        # refine 6-DoF pose across the full measured subpixel lattice via real caracal_estimate_pose!
        if len(pts) >= 8:
            p_multi = geo.estimate_pose(det.config.camera, pts)
            pose_valid = True
            rot = [float(p_multi.pose.rotation[k]) for k in range(9)]
            trans = [float(p_multi.pose.translation[k]) for k in range(3)]
            rms_px = float(p_multi.reproj_err_px)

        mcount = int(h.mesh_count)
        mxy = [float(h.mesh_xy[k]) for k in range(2 * mcount)]

        detections.append({
            "id": int(h.id),
            "family": fam_name,
            "tier": int(h.tier),
            "pose_valid": pose_valid,
            "mirrored": int(h.mirrored),
            "inverted": int(h.inverted),
            "visible_outer_corners": vis_c,
            "mesh_count": mcount,
            "mesh_xy": mxy,
            "extracted_points_count": len(pts_list),
            "extracted_points": pts_list,
            "corners": corners,
            "rotation": rot,
            "translation": trans,
            "altitude_m": abs(trans[2]) if pose_valid else 0.0,
            "reproj_err_px": rms_px,
            "confidence": float(h.confidence),
            "vtc_bits": float(h.vtc_bits),
            "margin": float(h.margin),
        })

    return {
        "camera": {"fx": fx, "fy": fy, "cx": eff_cx, "cy": eff_cy, "width": W, "height": H},
        "elapsed_ms": round(elapsed_ms, 3),
        "detection_count": len(detections),
        "detections": detections,
    }


def render_hud_image(
    base_im: Image.Image,
    meta: dict,
    side_m: float = 0.42,
    title: str = "",
    mode_override: str = "",
    frame_idx: int = 0,
) -> Image.Image:
    base = base_im.convert("RGBA")
    W, H = base.size
    S = 2
    ui_scale = max(1.0, min(1.58, W / 840.0))

    # 2x supersampled vector overlay (ZERO Gaussian blur halos -> razor-sharp GIF palette!)
    # Note: 1 px in final 800x450 GIF = ~6.72 px in vec2x, so w_inner=32..40 & w_casing=58..70
    # renders as an unmistakable 4.8-6.0 px vivid core stroke + 2.0-2.2 px dark outer halo in the GIF!
    vec2x = Image.new("RGBA", (W * S, H * S), (0, 0, 0, 0))
    vdraw = ImageDraw.Draw(vec2x)

    cam = meta["camera"]
    fx, fy, cx, cy = cam["fx"], cam["fy"], cam["cx"], cam["cy"]

    f_tag = get_font(FONT_MONO_BOLD, int(21 * S * ui_scale))
    f_axis = get_font(FONT_MONO_BOLD, int(20 * S * ui_scale))

    pill_queue = []
    scan_phase = (frame_idx % 24) / 24.0
    blk = (6, 10, 16, 255)
    neon_lime = (0, 255, 102, 255)
    neon_cyan = (0, 245, 255, 255)
    neon_gold = (255, 224, 0, 255)

    max_coord = 14000 * S
    for d in meta["detections"]:
        c = d["corners"]
        pts1 = [(c[2 * i], c[2 * i + 1]) for i in range(4)]
        pts2 = [(p[0] * S, p[1] * S) for p in pts1]
        vis_c = d.get("visible_outer_corners", 4)
        tier = d.get("tier", 1)
        ext_pts = d.get("extracted_points", [])
        pts_cnt = d.get("extracted_points_count", len(ext_pts))
        tz = d["translation"][2] if d.get("pose_valid") else 1.0
        tag_span_1x = 0.25 * sum(
            math.hypot(pts1[(i + 1) % 4][0] - pts1[i][0], pts1[(i + 1) % 4][1] - pts1[i][1])
            for i in range(4)
        )
        pitch66_1x = (side_m / 66.0) * fx / max(0.05, abs(tz))

        if vis_c == 0:
            qcol = neon_gold
        elif tier >= 3 or pts_cnt >= 100:
            qcol = neon_lime
        else:
            qcol = neon_cyan

        # 1. Real measured M3 66x66 interior lattice sub-grid + close-up active lock window
        lat_nodes_1x, lat_edges_1x, win_quad_1x = _select_m3_visual_lattice(
            ext_pts, side_m, W, H, pitch66_1x, vis_c
        )

        if lat_edges_1x:
            lw_in = 14 if vis_c > 0 else 18
            lw_blk = lw_in + 16
            for pa, pb in lat_edges_1x:
                pa2, pb2 = (pa[0] * S, pa[1] * S), (pb[0] * S, pb[1] * S)
                vdraw.line([pa2, pb2], fill=blk, width=lw_blk)
            for pa, pb in lat_edges_1x:
                in_win = (
                    win_quad_1x is not None
                    and _point_in_convex_quad(pa[0], pa[1], win_quad_1x)
                    and _point_in_convex_quad(pb[0], pb[1], win_quad_1x)
                )
                pa2, pb2 = (pa[0] * S, pa[1] * S), (pb[0] * S, pb[1] * S)
                vdraw.line([pa2, pb2], fill=neon_gold if in_win else neon_lime, width=lw_in)

        # 2. Heavy 4-6px-GIF-equivalent Lock Reticle + Target Quad + Corner Ticks + Scan Beam
        if vis_c > 0:
            if tag_span_1x < 190.0:
                # High altitude (15 m -> ~2.2 m): tight high-contrast target quad around real detected tag
                # PLUS ultra-bold expanded lock reticle + cardinal ticks + thick animated scan sweep!
                tight2 = _expand_quad(pts2, pad_px=14 * S)
                _draw_thick_quad(vdraw, tight2, qcol, w_inner=28, w_casing=54, max_coord=max_coord)

                tcx = sum(p[0] for p in pts2) * 0.25
                tcy = sum(p[1] for p in pts2) * 0.25
                rad2 = max(tag_span_1x * 0.96, 150.0) * S
                ret2 = [
                    (tcx - rad2, tcy - rad2),
                    (tcx + rad2, tcy - rad2),
                    (tcx + rad2, tcy + rad2),
                    (tcx - rad2, tcy + rad2),
                ]
                _draw_corner_brackets(vdraw, ret2, qcol, arm_frac=0.34, w_inner=40, w_casing=68, max_coord=max_coord)
                _draw_edge_ticks(vdraw, ret2, qcol, tick_len=36 * S, w_inner=30, w_casing=56, max_coord=max_coord)
                _draw_scan_sweep(vdraw, ret2, qcol, scan_phase, w_core=28, w_casing=54)
                pill_queue.append((tcx - rad2, tcy - rad2 - 70 * S, f"LOCKED  M3 #{d['id']}", qcol))
            else:
                # Mid & close approach: thick 5px-GIF target quad + heavy 6px-GIF corner brackets + edge ticks + scan beam!
                outer2 = _expand_quad(pts2, pad_px=16 * S)
                _draw_thick_quad(vdraw, outer2, qcol, w_inner=34, w_casing=62, max_coord=max_coord)
                br2 = _expand_quad(pts2, pad_px=50 * S)
                _draw_corner_brackets(
                    vdraw, br2, qcol, arm_frac=0.26, w_inner=40, w_casing=68,
                    max_coord=max_coord, max_arm=170 * S
                )
                _draw_edge_ticks(vdraw, outer2, qcol, tick_len=34 * S, w_inner=28, w_casing=54, max_coord=max_coord)
                _draw_scan_sweep(vdraw, outer2, qcol, scan_phase, w_core=28, w_casing=54)

                for i, (px, py) in enumerate(outer2):
                    if 0 <= px <= W * S and 0 <= py <= H * S:
                        ccol = neon_gold if i == 0 else qcol
                        vdraw.ellipse([px - 26, py - 26, px + 26, py + 26], fill=blk)
                        vdraw.ellipse([px - 16, py - 16, px + 16, py + 16], fill=ccol)
                        vdraw.ellipse([px - 6, py - 6, px + 6, py + 6], fill=(255, 255, 255, 255))

                if tag_span_1x < 820.0:
                    tx, ty = outer2[0]
                    lbl = f"M3 #{d['id']}  66x66 LATTICE" if pts_cnt >= 100 else (f"M3 #{d['id']}  2D-FFT LOCK" if tier >= 3 else f"LOCKED  M3 #{d['id']}")
                    pill_queue.append((tx, ty - 68 * S, lbl, qcol))
        elif win_quad_1x is not None:
            # Zero-corner M3 66x66 local lattice touchdown lock: bold gold window reticle + scan beam!
            win2 = [(p[0] * S, p[1] * S) for p in win_quad_1x]
            _draw_thick_quad(vdraw, win2, neon_gold, w_inner=36, w_casing=64, max_coord=max_coord)
            br2 = _expand_quad(win2, pad_px=34 * S)
            _draw_corner_brackets(
                vdraw, br2, neon_gold, arm_frac=0.28, w_inner=42, w_casing=70,
                max_coord=max_coord, max_arm=155 * S
            )
            _draw_edge_ticks(vdraw, win2, neon_gold, tick_len=34 * S, w_inner=28, w_casing=54, max_coord=max_coord)
            _draw_scan_sweep(vdraw, win2, neon_gold, scan_phase, w_core=30, w_casing=56)
            # Bold gold perimeter border signaling 0/4 outer corners in view
            vdraw.rectangle([10, 10, W * S - 11, H * S - 11], outline=blk, width=28)
            vdraw.rectangle([10, 10, W * S - 11, H * S - 11], outline=neon_gold, width=16)

            top_cx = 0.5 * (win2[0][0] + win2[1][0])
            top_y = min(win2[0][1], win2[1][1]) - 74 * S
            lbl = f"M3 LATTICE  ID #{d['id']} (0/4 CORNERS)"
            tw_est = vdraw.textbbox((0, 0), lbl, font=f_tag)[2]
            pill_queue.append((top_cx - tw_est * 0.5, top_y, lbl, neon_gold))

        # 3. Crisp high-contrast M3 lattice intersection nodes
        if lat_nodes_1x:
            r_blk = 20 if vis_c > 0 else 24
            r_fill = 12 if vis_c > 0 else 15
            r_core = 5
            for sx1, sy1 in lat_nodes_1x:
                sx, sy = sx1 * S, sy1 * S
                if 0 <= sx <= W * S and 0 <= sy <= H * S:
                    in_win = win_quad_1x is not None and _point_in_convex_quad(sx1, sy1, win_quad_1x)
                    scol = neon_gold if in_win else neon_lime
                    vdraw.ellipse([sx - r_blk, sy - r_blk, sx + r_blk, sy + r_blk], fill=blk)
                    vdraw.ellipse([sx - r_fill, sy - r_fill, sx + r_fill, sy + r_fill], fill=scol)
                    vdraw.ellipse([sx - r_core, sy - r_core, sx + r_core, sy + r_core], fill=(255, 255, 255, 255))

    # Pass B: Heavy 3D Pose Axes (thick dark halo + vivid RGB arrows)
    for d in meta["detections"]:
        if d.get("pose_valid"):
            c = d["corners"]
            span = math.hypot(c[2] - c[0], c[3] - c[1])
            bf = 0.80 if span < 80 else (1.05 if span < 260 else 1.30)
            draw_pose_axes_2x(
                vdraw, d["rotation"], d["translation"], fx, fy, cx, cy,
                axis_m=side_m * 0.42, scale=S, label_axes=(span >= 95), font=f_axis, bold_factor=bf
            )

    # Pass C: Opaque High-Contrast Floating Lock Banners (never crossed by lines or HUD cards!)
    card_clear_x = int(500 * ui_scale) * S
    card_clear_y = int(245 * ui_scale) * S
    top_pill_clear_y = int(95 * ui_scale) * S
    for tx, ty, lbl, qcol in pill_queue:
        tb = vdraw.textbbox((0, 0), lbl, font=f_tag)
        tw = tb[2] - tb[0]
        th = tb[3] - tb[1]
        pad_x_p = 18 * S
        pad_y_p = 10 * S
        tx = max(24 * S, min(W * S - tw - pad_x_p * 2 - 24 * S, tx))
        ty = max(top_pill_clear_y, min(H * S - th - pad_y_p * 2 - 24 * S, ty))
        if tx < card_clear_x and ty < card_clear_y:
            ty = card_clear_y + 16 * S
        box_outer = [tx - pad_x_p - 6, ty - pad_y_p - 6, tx + tw + pad_x_p + 6, ty + th + pad_y_p + 6]
        box_inner = [tx - pad_x_p, ty - pad_y_p, tx + tw + pad_x_p, ty + th + pad_y_p]
        vdraw.rounded_rectangle(box_outer, radius=10 * S, fill=blk)
        vdraw.rounded_rectangle(box_inner, radius=8 * S, fill=(10, 15, 24, 255), outline=qcol, width=10)
        vdraw.text((tx, ty - tb[1]), lbl, fill=(255, 255, 255, 255), font=f_tag)

    vec_1x = vec2x.resize((W, H), Image.Resampling.LANCZOS)
    base = Image.alpha_composite(base, vec_1x)

    # Solid Opaque High-Contrast HUD Cards (100% opaque flat dark fill -> ZERO dither banding in GIF!)
    hud = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    hdraw = ImageDraw.Draw(hud)

    f_hdr = get_font(FONT_SANS_BOLD, max(17, int(round(19 * ui_scale))))
    f_mode = get_font(FONT_MONO_BOLD, max(16, int(round(17.5 * ui_scale))))
    f_kv = get_font(FONT_MONO_BOLD, max(15, int(round(17 * ui_scale))))

    mode_text, accent = classify_mode(meta, mode_override)
    accent_rgba = (accent[0], accent[1], accent[2], 255)
    card_bg = (10, 15, 24, 255)

    pad_x, pad_y = int(16 * ui_scale), int(11 * ui_scale)
    mb = hdraw.textbbox((0, 0), mode_text, font=f_mode)
    mw, mh = mb[2] - mb[0], mb[3] - mb[1]
    mx1 = W - int(18 * ui_scale)
    mx0 = mx1 - mw - 2 * pad_x - int(24 * ui_scale)
    my0 = int(18 * ui_scale)
    my1 = my0 + mh + 2 * pad_y
    hdraw.rounded_rectangle([mx0 - 3, my0 - 3, mx1 + 3, my1 + 3], radius=10, fill=blk)
    hdraw.rounded_rectangle([mx0, my0, mx1, my1], radius=8, fill=card_bg, outline=accent_rgba, width=4)
    dot_r = max(6, int(7 * ui_scale))
    dot_cx = mx0 + pad_x + dot_r
    dot_cy = (my0 + my1) // 2
    hdraw.ellipse([dot_cx - dot_r, dot_cy - dot_r, dot_cx + dot_r, dot_cy + dot_r], fill=accent_rgba)
    hdraw.text((dot_cx + dot_r + int(10 * ui_scale), my0 + pad_y - mb[1]), mode_text, fill=(255, 255, 255, 255), font=f_mode)

    rows = []
    if meta["detection_count"] > 0:
        d0 = meta["detections"][0]
        alt = d0["altitude_m"]
        alt_str = f"{alt:.2f} m" if alt >= 1.0 else f"{alt*100:.1f} cm"
        vc = d0["visible_outer_corners"]
        pts_cnt = d0.get("extracted_points_count", d0.get("mesh_count", 0))
        tier = d0.get("tier", 1)
        fam_short = d0["family"].replace("CARACAL_", "")
        rows.append(("MARKER", f"{fam_short} #{d0['id']} ({vc}/4 CORNERS)"))
        rows.append(("ALT Z ", alt_str))
        if pts_cnt >= 100:
            rows.append(("TIER 3", f"{pts_cnt} LATTICE PTS"))
        elif tier >= 3:
            rows.append(("TIER 3", "2D-FFT + FWHT LOCK"))
        else:
            rows.append(("TIER 1", "COARSE 8x8 WALSH"))
        rms_str = f"{d0['reproj_err_px']:.3f} px" if pts_cnt >= 4 else "d = 24 ORBIT"
        rows.append(("FIT   ", rms_str))
        bar_frac = 1.0 if (tier >= 3 or pts_cnt >= 100) else 0.72
    else:
        rows.append(("STATUS", "NO VALID CODE"))
        rows.append(("SCAN  ", f"{meta['elapsed_ms']:.1f} ms"))
        bar_frac = 0.0

    card_title = title if title else "CARACAL 1.0  LIVE"
    tb = hdraw.textbbox((0, 0), card_title, font=f_hdr)
    line_h = max(23, int(round(25 * ui_scale)))
    max_row_w = tb[2] - tb[0]
    for k, v in rows:
        rb = hdraw.textbbox((0, 0), f"{k}: {v}", font=f_kv)
        max_row_w = max(max_row_w, rb[2] - rb[0])

    cx0 = int(18 * ui_scale)
    cy0 = int(18 * ui_scale)
    card_w = min(max_row_w + int(38 * ui_scale), max(300, mx0 - cx0 - 14))
    card_h = int(44 * ui_scale) + len(rows) * line_h + int(22 * ui_scale)
    hdraw.rounded_rectangle([cx0 - 3, cy0 - 3, cx0 + card_w + 3, cy0 + card_h + 3], radius=10, fill=blk)
    hdraw.rounded_rectangle(
        [cx0, cy0, cx0 + card_w, cy0 + card_h],
        radius=8,
        fill=card_bg,
        outline=accent_rgba,
        width=4,
    )
    hdraw.rounded_rectangle([cx0, cy0, cx0 + 9, cy0 + card_h], radius=3, fill=accent_rgba)
    hdraw.text((cx0 + int(20 * ui_scale), cy0 + int(11 * ui_scale)), card_title, fill=accent_rgba, font=f_hdr)

    ry = cy0 + int(40 * ui_scale)
    for k, v in rows:
        hdraw.text((cx0 + int(20 * ui_scale), ry), f"{k}:", fill=(160, 198, 236, 255), font=f_kv)
        kw = hdraw.textbbox((0, 0), f"{k}: ", font=f_kv)[2]
        hdraw.text((cx0 + int(20 * ui_scale) + kw, ry), v, fill=(255, 255, 255, 255), font=f_kv)
        ry += line_h

    bar_x0 = cx0 + int(20 * ui_scale)
    bar_x1 = cx0 + card_w - int(18 * ui_scale)
    bar_y0 = cy0 + card_h - int(14 * ui_scale)
    bar_y1 = bar_y0 + 7
    if bar_x1 > bar_x0 + 20:
        hdraw.rounded_rectangle([bar_x0, bar_y0, bar_x1, bar_y1], radius=3, fill=(36, 50, 72, 255))
        fill_w = int((bar_x1 - bar_x0) * bar_frac)
        if fill_w > 2:
            hdraw.rounded_rectangle([bar_x0, bar_y0, bar_x0 + fill_w, bar_y1], radius=3, fill=accent_rgba)

    out = Image.alpha_composite(base, hud)
    return out.convert("RGB")


def cmd_hud(args):
    meta = run_detector_v1(
        image_path=args.image,
        profile=args.profile,
        fx=args.fx,
        fy=args.fy,
        cx=args.cx,
        cy=args.cy,
        side_m=args.side_m,
        multiple=1 if args.multiple else 0,
        erasure_mask=args.erasure_mask,
    )
    if args.save_json:
        Path(args.save_json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.save_json).write_text(json.dumps(meta, indent=2))
    im = Image.open(args.image)
    out_im = render_hud_image(
        im, meta, side_m=args.side_m, title=args.title,
        mode_override=args.mode_label, frame_idx=args.frame_idx
    )
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out_im.save(args.out)
    mode_txt, _ = classify_mode(meta, args.mode_label)
    print(f"[hud] {args.out} | detections={meta['detection_count']} | mode='{mode_txt}'")


def fit_contain(im: Image.Image, target_w: int, target_h: int, bg=(12, 17, 26)) -> tuple[Image.Image, tuple[int, int, int, int]]:
    im = im.convert("RGB")
    sw, sh = im.size
    scale = min(target_w / sw, target_h / sh)
    nw, nh = int(round(sw * scale)), int(round(sh * scale))
    im_r = im.resize((nw, nh), Image.Resampling.LANCZOS)
    pane = Image.new("RGB", (target_w, target_h), bg)
    ox = (target_w - nw) // 2
    oy = (target_h - nh) // 2
    pane.paste(im_r, (ox, oy))
    return pane, (ox, oy, nw, nh)


def cmd_split(args):
    W, H = args.width, args.height
    header_h = 56
    footer_h = 64 if args.caption else 18
    pane_w = (W - 36) // 2
    pane_h = H - header_h - footer_h - 12

    canvas = Image.new("RGB", (W, H), (10, 14, 22))
    draw = ImageDraw.Draw(canvas)

    left_im, _ = fit_contain(Image.open(args.left), pane_w, pane_h)
    right_im, _ = fit_contain(Image.open(args.right), pane_w, pane_h)

    lx, rx = 12, 24 + pane_w
    py = header_h
    canvas.paste(left_im, (lx, py))
    canvas.paste(right_im, (rx, py))

    draw.rectangle([lx - 2, py - 2, lx + pane_w + 1, py + pane_h + 1], outline=(58, 86, 122), width=4)
    draw.rectangle([rx - 2, py - 2, rx + pane_w + 1, py + pane_h + 1], outline=(0, 245, 255), width=4)

    f_hdr = get_font(FONT_SANS_BOLD, 24)
    f_tag = get_font(FONT_MONO_BOLD, 19)
    f_cap = get_font(FONT_SANS_BOLD, 20)

    draw.text((lx + 6, 13), args.left_label, fill=(240, 248, 255), font=f_hdr)
    draw.text((rx + 6, 13), args.right_label, fill=(0, 245, 255), font=f_hdr)

    if args.badge:
        bb = draw.textbbox((0, 0), args.badge, font=f_tag)
        bw = bb[2] - bb[0] + 28
        draw.rounded_rectangle([W - bw - 14, 10, W - 14, 46], radius=7, fill=(13, 22, 36), outline=(0, 245, 255), width=3)
        draw.text((W - bw, 16), args.badge, fill=(0, 255, 110), font=f_tag)

    if args.caption:
        cy0 = py + pane_h + 10
        draw.rounded_rectangle([12, cy0, W - 12, H - 10], radius=7, fill=(13, 19, 30), outline=(60, 88, 122), width=2)
        draw.text((26, cy0 + 13), args.caption, fill=(244, 249, 255), font=f_cap)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    canvas.save(args.out)
    print(f"[split] {args.out} ({W}x{H})")


# Exact 22-color flat/cel master palette matching rendered flat materials + pure vivid HUD accents
_CEL_PALETTE_22 = [
    (0, 0, 0),         # 0 reserved transparent
    (6, 10, 16),       # 1 dark halo / M3 black ink
    (10, 14, 22),      # 2 split canvas & HUD card bg
    (13, 22, 36),      # 3 badge bg
    (36, 44, 55),      # 4 drone obsidian / dark steel
    (64, 72, 82),      # 5 crisp drone cast shadow
    (81, 89, 99),      # 6 flat inner landing pad disc
    (100, 108, 117),   # 7 flat rooftop slate deck (left & right panes)
    (112, 134, 152),   # 8 translucent FoV cone over slate deck
    (135, 162, 192),   # 9 flat architectural sky
    (136, 144, 154),   # 10 single mid-gray AA / alloy
    (160, 198, 236),   # 11 HUD key label light blue
    (216, 222, 230),   # 12 M3 white print / chalk paint / drone white
    (248, 252, 255),   # 13 pure HUD white text & scan spine
    (0, 245, 255),     # 14 vivid electric cyan
    (0, 172, 192),     # 15 cyan AA
    (0, 255, 102),     # 16 vivid electric lime
    (0, 168, 70),      # 17 lime AA
    (255, 224, 0),     # 18 vivid signal gold (0-corner lock)
    (218, 168, 42),    # 19 helipad flat gold paint
    (255, 58, 78),     # 20 vivid crimson red (X pose axis & port LED)
    (240, 102, 34),    # 21 safety bollard & drone signal orange
]


def cmd_video(args):
    frames = sorted(glob.glob(args.pattern))
    if not frames:
        raise RuntimeError(f"No frames matched pattern: {args.pattern}")
    Path(args.mp4).parent.mkdir(parents=True, exist_ok=True)
    mp4_cmd = [
        "ffmpeg", "-loglevel", "error", "-y",
        "-framerate", str(args.fps),
        "-pattern_type", "glob",
        "-i", args.pattern,
        "-c:v", "libx264",
        "-preset", "slow",
        "-crf", "18",
        "-pix_fmt", "yuv420p",
        args.mp4,
    ]
    subprocess.run(mp4_cmd, check=True)
    print(f"[video] MP4 written: {args.mp4} ({len(frames)} frames @ {args.fps} fps)")

    if args.gif:
        import shutil
        import tempfile
        Path(args.gif).parent.mkdir(parents=True, exist_ok=True)
        dither = args.gif_dither
        scale_flags = "area"
        step = max(1, int(round(args.fps / max(1, min(args.fps, args.gif_fps)))))
        selected = frames[::step]
        if selected[-1] != frames[-1]:
            selected.append(frames[-1])
        with tempfile.TemporaryDirectory(prefix="caracal_gif_") as tmpd:
            tmp = Path(tmpd)
            for idx, src in enumerate(selected):
                os.symlink(os.path.abspath(src), tmp / f"seq_{idx:04d}.png")
            raw_gif = tmp / "raw.gif"
            if args.gif_colors <= 32:
                pal_im = Image.new("RGB", (16, 16), (0, 0, 0))
                px = pal_im.load()
                for i, c in enumerate(_CEL_PALETTE_22):
                    px[i % 16, i // 16] = c
                pal_png = tmp / "cel_palette.png"
                pal_im.save(pal_png)
                lavfi = (
                    f"[0:v]scale={args.gif_width}:-1:flags={scale_flags}[v];"
                    f"[v][1:v]paletteuse=dither={dither}:diff_mode=rectangle"
                )
                gif_cmd = [
                    "ffmpeg", "-loglevel", "error", "-y",
                    "-framerate", str(min(args.fps, args.gif_fps)),
                    "-i", str(tmp / "seq_%04d.png"),
                    "-i", str(pal_png),
                    "-lavfi", lavfi,
                    "-gifflags", "+transdiff",
                    str(raw_gif),
                ]
            else:
                vf = (
                    f"scale={args.gif_width}:-1:flags={scale_flags},"
                    f"split[s0][s1];"
                    f"[s0]palettegen=max_colors={args.gif_colors}:stats_mode=full[p];"
                    f"[s1][p]paletteuse=dither={dither}:diff_mode=rectangle"
                )
                gif_cmd = [
                    "ffmpeg", "-loglevel", "error", "-y",
                    "-framerate", str(min(args.fps, args.gif_fps)),
                    "-i", str(tmp / "seq_%04d.png"),
                    "-vf", vf,
                    "-gifflags", "+transdiff",
                    str(raw_gif),
                ]
            subprocess.run(gif_cmd, check=True)
            if shutil.which("convert"):
                subprocess.run([
                    "convert", str(raw_gif),
                    "-fuzz", "1.8%", "-layers", "OptimizeTransparency", "+map",
                    "(", "-clone", "-1", "-set", "delay", "90", ")", "-delete", "-2",
                    str(args.gif),
                ], check=True)
            else:
                shutil.copyfile(raw_gif, args.gif)
        print(f"[video] GIF written: {args.gif} ({len(selected)} frames, {Path(args.gif).stat().st_size} bytes)")


def main():
    ap = argparse.ArgumentParser(description="Caracal 1.0 Real-Detector HUD & Video/GIF Pipeline")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_hud = sub.add_parser("hud", help="Run real libcaracal 1.0 detector on a rendered frame and overlay HUD")
    p_hud.add_argument("--image", required=True)
    p_hud.add_argument("--out", required=True)
    p_hud.add_argument("--profile", default="m3", choices=["auto", "far", "grid", "array16", "m1", "m3"])
    p_hud.add_argument("--fx", type=float, default=600.0)
    p_hud.add_argument("--fy", type=float, default=600.0)
    p_hud.add_argument("--cx", type=float, default=-1.0)
    p_hud.add_argument("--cy", type=float, default=-1.0)
    p_hud.add_argument("--side-m", type=float, default=0.42)
    p_hud.add_argument("--multiple", action="store_true")
    p_hud.add_argument("--erasure-mask", default="0")
    p_hud.add_argument("--board-json", default="")
    p_hud.add_argument("--title", default="")
    p_hud.add_argument("--mode-label", default="")
    p_hud.add_argument("--save-json", default="")
    p_hud.add_argument("--frame-idx", type=int, default=0)
    p_hud.set_defaults(func=cmd_hud)

    p_sp = sub.add_parser("split", help="Compose [3rd-person 3D View | Live Belly-Cam + Caracal HUD] split-screen")
    p_sp.add_argument("--left", required=True)
    p_sp.add_argument("--right", required=True)
    p_sp.add_argument("--out", required=True)
    p_sp.add_argument("--width", type=int, default=1920)
    p_sp.add_argument("--height", type=int, default=1080)
    p_sp.add_argument("--left-label", default="3RD-PERSON BLENDER 3D SCENE")
    p_sp.add_argument("--right-label", default="LIVE DRONE BELLY-CAM  |  REAL CARACAL 1.0 HUD")
    p_sp.add_argument("--badge", default="")
    p_sp.add_argument("--caption", default="")
    p_sp.set_defaults(func=cmd_split)

    p_vid = sub.add_parser("video", help="Encode PNG frame glob to H.264 MP4 and 2-pass optimized GIF")
    p_vid.add_argument("--pattern", required=True, help="Quoted glob pattern e.g. '/path/frame_*.png'")
    p_vid.add_argument("--mp4", required=True)
    p_vid.add_argument("--gif", default="")
    p_vid.add_argument("--fps", type=int, default=24)
    p_vid.add_argument("--gif-fps", type=int, default=12)
    p_vid.add_argument("--gif-width", type=int, default=800)
    p_vid.add_argument("--gif-colors", type=int, default=22)
    p_vid.add_argument("--gif-dither", default="none")
    p_vid.set_defaults(func=cmd_video)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
