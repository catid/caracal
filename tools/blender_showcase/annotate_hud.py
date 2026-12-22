#!/usr/bin/env python3
"""
Real libcaracal Engineering HUD Annotator, Split-Screen Compositor,
Visual Code-Anatomy Explainer, and Video/GIF Encoder.
Strictly runs on CPU (PIL + numpy + ffmpeg), 100% genuine libcaracal detections.
"""

import argparse
import glob
import json
import math
import os
import subprocess
from pathlib import Path
from PIL import Image, ImageDraw, ImageFilter, ImageFont

ROOT = Path(os.environ.get("CARACAL_WORK_ROOT") or Path(__file__).resolve().parent)
DETECT_BIN = Path(os.environ.get("CARACAL_DETECT_BIN") or (ROOT / "tools" / "detect_frame"))
TEX_DIR = Path(os.environ.get("CARACAL_TEXTURES_DIR") or (ROOT / "textures"))

FONT_MONO_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf"
FONT_MONO = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"
FONT_SANS_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
FONT_SANS = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"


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


def draw_arrow_2x(draw: ImageDraw.ImageDraw, p0, p1, color, width=10, head_len=34):
    x0, y0 = p0
    x1, y1 = p1
    dx, dy = x1 - x0, y1 - y0
    L = math.hypot(dx, dy)
    if L < 2.0:
        return
    ux, uy = dx / L, dy / L
    px, py = -uy, ux
    hl = min(head_len, 0.44 * L)
    hw = 0.58 * hl
    # Stop shaft cleanly inside arrowhead base so thick shafts don't poke past the tip.
    sx1, sy1 = x1 - ux * (hl * 0.65), y1 - uy * (hl * 0.65)
    draw.line([(x0, y0), (sx1, sy1)], fill=color, width=width)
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
    # Clamp axis length to 28% of depth Z so close-up 0-corner shots keep arrowheads cleanly inside the frame!
    eff_axis = min(axis_m, max(0.02, 0.28 * abs(t[2])))
    p_org = project_point((0.0, 0.0, 0.0), R, t, fx, fy, cx, cy)
    p_x = project_point((eff_axis, 0.0, 0.0), R, t, fx, fy, cx, cy)
    p_y = project_point((0.0, eff_axis, 0.0), R, t, fx, fy, cx, cy)
    p_z = project_point((0.0, 0.0, -eff_axis), R, t, fx, fy, cx, cy)
    if not (p_org and p_x and p_y and p_z):
        return
    o2 = (p_org[0] * scale, p_org[1] * scale)
    axes = [
        (p_x, (255, 52, 74, 255), "X"),
        (p_y, (0, 255, 102, 255), "Y"),
        (p_z, (0, 232, 255, 255), "Z"),
    ]
    w_in = max(7, int(round(12 * bold_factor)))
    w_out = w_in + max(8, int(round(10 * bold_factor)))
    hl_in = max(20, int(round(36 * bold_factor)))
    hl_out = hl_in + max(8, int(round(10 * bold_factor)))
    for pt, col, lbl in axes:
        p2 = (pt[0] * scale, pt[1] * scale)
        draw_arrow_2x(draw, o2, p2, (8, 12, 18, 255), width=w_out, head_len=hl_out)
        draw_arrow_2x(draw, o2, p2, col, width=w_in, head_len=hl_in)
        if label_axes and font is not None:
            dx, dy = p2[0] - o2[0], p2[1] - o2[1]
            L = max(1.0, math.hypot(dx, dy))
            lx = p2[0] + (dx / L) * (24 * bold_factor) - 12
            ly = p2[1] + (dy / L) * (24 * bold_factor) - 15
            for ox, oy in [(-3, 0), (3, 0), (0, -3), (0, 3), (-2, -2), (2, 2), (-2, 2), (2, -2)]:
                draw.text((lx + ox, ly + oy), lbl, fill=(8, 12, 18, 255), font=font)
            draw.text((lx, ly), lbl, fill=col, font=font)
    r = max(8, int(round(12 * bold_factor)))
    draw.ellipse(
        [o2[0] - r, o2[1] - r, o2[0] + r, o2[1] + r],
        fill=(255, 255, 255, 255),
        outline=(8, 12, 18, 255),
        width=max(4, int(round(5 * bold_factor))),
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
    blk = (8, 12, 18, 255)
    # Pass 1: full black casing + round vertex caps so corners never notch
    for i in range(4):
        p_a, p_b = pts[i], pts[(i + 1) % 4]
        if max(abs(p_a[0]), abs(p_a[1]), abs(p_b[0]), abs(p_b[1])) < max_coord:
            vdraw.line([p_a, p_b], fill=blk, width=w_casing)
    rc = w_casing * 0.5
    for px, py in pts:
        if max(abs(px), abs(py)) < max_coord:
            vdraw.ellipse([px - rc, py - rc, px + rc, py + rc], fill=blk)
    # Pass 2: vivid neon core + round corner joins
    for i in range(4):
        p_a, p_b = pts[i], pts[(i + 1) % 4]
        if max(abs(p_a[0]), abs(p_a[1]), abs(p_b[0]), abs(p_b[1])) < max_coord:
            vdraw.line([p_a, p_b], fill=col, width=w_inner)
    ri = w_inner * 0.5
    for px, py in pts:
        if max(abs(px), abs(py)) < max_coord:
            vdraw.ellipse([px - ri, py - ri, px + ri, py + ri], fill=col)


def _draw_corner_brackets(vdraw, pts, col, arm_frac, w_inner, w_casing, max_coord, max_arm=None):
    """Draw 4 bold high-contrast corner reticle brackets aligned to quad edges."""
    blk = (8, 12, 18, 255)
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
    # Black casing first
    rc = w_casing * 0.5
    for p, a0, a1 in segs:
        vdraw.line([a0, p], fill=blk, width=w_casing)
        vdraw.line([p, a1], fill=blk, width=w_casing)
        for pt in (p, a0, a1):
            vdraw.ellipse([pt[0] - rc, pt[1] - rc, pt[0] + rc, pt[1] + rc], fill=blk)
    # Vivid inner stroke on top
    ri = w_inner * 0.5
    for p, a0, a1 in segs:
        vdraw.line([a0, p], fill=col, width=w_inner)
        vdraw.line([p, a1], fill=col, width=w_inner)
        for pt in (p, a0, a1):
            vdraw.ellipse([pt[0] - ri, pt[1] - ri, pt[0] + ri, pt[1] + ri], fill=col)


def _draw_scan_sweep(vdraw, pts, col, phase, w_core=10):
    """Draw a clean, GIF-friendly animated optical scan line sweeping across a quad (zero blur)."""
    # Smooth ping-pong sweep between 0.08 and 0.92 along the quad's top->bottom axis
    u = 0.08 + 0.84 * (0.5 - 0.5 * math.cos(phase * math.tau))
    p_left = (pts[0][0] * (1.0 - u) + pts[3][0] * u, pts[0][1] * (1.0 - u) + pts[3][1] * u)
    p_right = (pts[1][0] * (1.0 - u) + pts[2][0] * u, pts[1][1] * (1.0 - u) + pts[2][1] * u)
    L = math.hypot(p_right[0] - p_left[0], p_right[1] - p_left[1])
    if L < 16.0:
        return
    blk = (8, 12, 18, 255)
    vdraw.line([p_left, p_right], fill=blk, width=w_core + 10)
    vdraw.line([p_left, p_right], fill=col, width=w_core)
    vdraw.line([p_left, p_right], fill=(255, 255, 255, 255), width=max(3, w_core // 3))
    # Crisp end-cap ticks on left & right edges
    r = w_core + 3
    for pt in (p_left, p_right):
        vdraw.ellipse([pt[0] - r, pt[1] - r, pt[0] + r, pt[1] + r], fill=col, outline=blk, width=4)


def _find_best_4x4_window(R, t, fx, fy, cx, cy, side_m, W, H, mxy, mc):
    """Locate the most central fully-visible 4x4-cell interior window from real libcaracal pose,
    preferring windows cleanly clear of the top HUD cards."""
    best = None
    best_score = -1e18
    margin = 30.0
    hud_left_x, hud_left_y = W * 0.37, H * 0.21
    hud_right_x, hud_right_y = W * 0.55, H * 0.095
    cell = side_m / 11.0
    for r0 in range(5):
        for c0 in range(5):
            u0 = (-4.0 + c0) * cell
            u1 = (-4.0 + c0 + 4.0) * cell
            v0 = (-4.0 + r0) * cell
            v1 = (-4.0 + r0 + 4.0) * cell
            q = [
                project_point((u0, v0, 0.0), R, t, fx, fy, cx, cy),
                project_point((u1, v0, 0.0), R, t, fx, fy, cx, cy),
                project_point((u1, v1, 0.0), R, t, fx, fy, cx, cy),
                project_point((u0, v1, 0.0), R, t, fx, fy, cx, cy),
            ]
            if any(p is None for p in q):
                continue
            in_view = all(margin <= p[0] <= W - margin and margin <= p[1] <= H - margin for p in q)
            clear_hud = all(
                not (p[0] < hud_left_x and p[1] < hud_left_y)
                and not (p[0] > hud_right_x and p[1] < hud_right_y)
                for p in q
            )
            qx = sum(p[0] for p in q) * 0.25
            qy = sum(p[1] for p in q) * 0.25
            dist_c = math.hypot(qx - W * 0.52, qy - H * 0.58)
            xs = [p[0] for p in q]
            ys = [p[1] for p in q]
            xmin, xmax = min(xs), max(xs)
            ymin, ymax = min(ys), max(ys)
            inside = 0
            for i in range(mc):
                sx, sy = mxy[2 * i], mxy[2 * i + 1]
                if xmin <= sx <= xmax and ymin <= sy <= ymax:
                    inside += 1
            score = (
                (10000.0 if in_view else 0.0)
                + (5000.0 if clear_hud else 0.0)
                + inside * 120.0
                - dist_c
            )
            if score > best_score:
                best_score = score
                best = (q, (u0, u1, v0, v1))
    return best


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


def classify_mode(meta: dict, override: str = ""):
    if override:
        return override, (56, 210, 255)
    cnt = meta["detection_count"]
    if cnt == 0:
        return "SEARCHING / NO LOCK", (255, 110, 95)

    bp = meta.get("board_pose", {})
    if bp.get("valid"):
        prim = bp.get("primary_hits", 0)
        perim = bp.get("perimeter_hits", 0)
        saddles = bp.get("total_saddles", 0)
        dets = meta["detections"]
        if cnt >= 8 and prim == 0 and saddles >= 150:
            return f"MULTI-TILE FISHEYE LOCK ({saddles} SADDLES)", (57, 255, 136)
        if prim > 0 and perim == 0:
            vis_c = dets[0].get("visible_outer_corners", 4)
            if vis_c == 0:
                return "ZERO-CORNER 4x4 WINDOW LOCK", (255, 196, 45)
            if saddles == 0:
                return "FAR COARSE 8x8 PAD LOCK", (56, 210, 255)
            return f"PRIMARY 300mm GRID LOCK ({saddles} SADDLES)", (57, 255, 136)
        if prim > 0 and perim > 0:
            return f"DISJOINT MULTI-TILE LOCK (1+{perim} TILES)", (57, 255, 136)
        return f"PERIMETER 50mm MICRO-TILE LOCK ({perim} TILES)", (255, 206, 64)

    d0 = meta["detections"][0]
    fam = d0["family"]
    if d0.get("dpm"):
        dpm = d0["dpm"]
        if dpm.get("inverted"):
            return "D4x{+-1} CONTRAST-INVERTED DPM LOCK", (255, 188, 56)
        if dpm.get("mirrored"):
            return "D4x{+-1} MIRRORED DPM LOCK", (255, 188, 56)
        return "D4x{+-1} METALLIC DPM LOCK", (255, 188, 56)

    if meta.get("erasure_punctured_cells", 0) > 0:
        pcells = meta["erasure_punctured_cells"]
        return f"KNOWN-ERASURE LOGO LOCK ({pcells}-CELL PUNCTURE)", (185, 135, 255)

    vis_c = d0.get("visible_outer_corners", 4)
    saddles = d0.get("mesh_count", 0)
    if vis_c == 0 and saddles > 0:
        return f"ZERO-CORNER 4x4 WINDOW ({saddles} SADDLES)", (255, 212, 0)
    if fam == "CARACAL_ARRAY16":
        return f"ARRAY16 {saddles}-SADDLE LOCK", (0, 255, 140)
    if fam == "CARACAL_GRID":
        if saddles > 0:
            return f"GRID {saddles}-SADDLE MESH LOCK", (0, 255, 102)
        return "FAR COARSE 8x8 LOCK", (0, 240, 255)
    return "FAR COARSE 8x8 LOCK", (0, 240, 255)


def run_detector_cli(
    image_path: str,
    profile: str = "auto",
    fx: float = 600.0,
    fy: float = 600.0,
    cx: float = -1.0,
    cy: float = -1.0,
    side_m: float = 0.30,
    multiple: int = 0,
    erasure_mask: str = "0",
    board_json: str = "",
) -> dict:
    cmd = [
        str(DETECT_BIN),
        "--image", str(image_path),
        "--profile", profile,
        "--fx", str(fx),
        "--fy", str(fy),
        "--side-m", str(side_m),
        "--multiple", str(multiple),
        "--erasure-mask", str(erasure_mask),
    ]
    if cx >= 0:
        cmd += ["--cx", str(cx)]
    if cy >= 0:
        cmd += ["--cy", str(cy)]
    if board_json:
        cmd += ["--board-json", str(board_json)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return json.loads(res.stdout)


def render_hud_image(
    base_im: Image.Image,
    meta: dict,
    side_m: float = 0.30,
    title: str = "",
    mode_override: str = "",
    frame_idx: int = 0,
) -> Image.Image:
    base = base_im.convert("RGBA")
    W, H = base.size
    S = 2
    ui_scale = max(1.0, min(1.55, W / 860.0))

    # Crisp 2x supersampled high-contrast vector overlay (ZERO Gaussian blur halos -> tiny GIF palette!)
    # Strict z-order:
    #   Pass A: Saddle lattice mesh + Active lock frames/reticles/4x4 window + scan sweep + bold saddle targets
    #   Pass B: Heavy 3D Pose Axes (black casing + vivid RGB arrows)
    #   Pass C: Bold Opaque Floating Lock / ID Banners (never crossed by lines!)
    vec2x = Image.new("RGBA", (W * S, H * S), (0, 0, 0, 0))
    vdraw = ImageDraw.Draw(vec2x)

    cam = meta["camera"]
    fx, fy, cx, cy = cam["fx"], cam["fy"], cam["cx"], cam["cy"]

    # Subtle crisp optical center crosshair
    rcx, rcy = cx * S, cy * S
    rgap, rlen = int(16 * S * ui_scale), int(34 * S * ui_scale)
    rcol = (195, 232, 255, 95)
    vdraw.line([(rcx - rlen, rcy), (rcx - rgap, rcy)], fill=rcol, width=4)
    vdraw.line([(rcx + rgap, rcy), (rcx + rlen, rcy)], fill=rcol, width=4)
    vdraw.line([(rcx, rcy - rlen), (rcx, rcy - rgap)], fill=rcol, width=4)
    vdraw.line([(rcx, rcy + rgap), (rcx, rcy + rlen)], fill=rcol, width=4)

    f_tag = get_font(FONT_MONO_BOLD, int(19 * S * ui_scale))
    f_axis = get_font(FONT_MONO_BOLD, int(18 * S * ui_scale))

    many_tiles = len(meta["detections"]) > 10
    bp = meta.get("board_pose", {})
    pill_queue = []
    scan_phase = (frame_idx % 24) / 24.0
    total_saddles = sum(d.get("mesh_count", 0) for d in meta["detections"])
    blk = (8, 12, 18, 255)
    neon_lime = (0, 255, 102, 255)
    neon_cyan = (0, 240, 255, 255)
    neon_gold = (255, 212, 0, 255)

    # Pass A: High-contrast lock frames, far-range target reticle, lattice mesh, zero-corner 4x4 window, saddle rings
    max_coord = 12000 * S
    for idx, d in enumerate(meta["detections"]):
        c = d["corners"]
        pts1 = [(c[2 * i], c[2 * i + 1]) for i in range(4)]
        pts2 = [(p[0] * S, p[1] * S) for p in pts1]
        role = d.get("tile_role", "")
        is_primary = "primary" in role or (not role and idx == 0)
        vis_c = d.get("visible_outer_corners", 4)
        mc = d.get("mesh_count", 0)
        mxy = d.get("mesh_xy", [])
        tside = d.get("tile_side_m") or side_m
        tz = d["translation"][2] if d.get("pose_valid") else 1.0
        tag_span_1x = 0.25 * sum(
            math.hypot(pts1[(i + 1) % 4][0] - pts1[i][0], pts1[(i + 1) % 4][1] - pts1[i][1])
            for i in range(4)
        )
        pitch_1x = (tside / 11.0) * fx / max(0.05, abs(tz))

        if d.get("dpm"):
            qcol = neon_gold
        elif meta.get("erasure_punctured_cells", 0) > 0:
            qcol = (206, 145, 255, 255)
        elif vis_c == 0 and mc > 0:
            qcol = neon_gold
        elif mc > 0:
            qcol = neon_lime
        else:
            qcol = neon_cyan

        # 1. Zero-corner active 4x4 interior window highlight (signature close-up lock!)
        win_quad_1x = None
        if vis_c == 0 and mc > 0 and d.get("pose_valid") and d["family"] == "CARACAL_GRID":
            found = _find_best_4x4_window(
                d["rotation"], d["translation"], fx, fy, cx, cy, tside, W, H, mxy, mc
            )
            if found is not None:
                win_quad_1x, _ = found

        # 2. Interior X-saddle lattice mesh connecting genuine neighboring detected saddles
        if mc >= 4:
            pts_m = [(mxy[2 * i], mxy[2 * i + 1]) for i in range(mc)]
            d_lo, d_hi = 0.78 * pitch_1x, 1.22 * pitch_1x
            lw_in = max(6, min(14, int(round(pitch_1x * 0.095 * S))))
            lw_blk = lw_in + 8
            edges = []
            for i in range(mc):
                xi, yi = pts_m[i]
                for j in range(i + 1, mc):
                    xj, yj = pts_m[j]
                    dist = math.hypot(xj - xi, yj - yi)
                    if d_lo <= dist <= d_hi:
                        in_win = (
                            win_quad_1x is not None
                            and _point_in_convex_quad(xi, yi, win_quad_1x)
                            and _point_in_convex_quad(xj, yj, win_quad_1x)
                        )
                        edges.append(((xi * S, yi * S), (xj * S, yj * S), in_win))
            for pa, pb, _ in edges:
                vdraw.line([pa, pb], fill=blk, width=lw_blk)
            for pa, pb, in_win in edges:
                vdraw.line([pa, pb], fill=neon_gold if in_win else neon_lime, width=lw_in)

        # 3. Outer lock quad + expanded target reticle (far range) OR active 4x4 window (zero-corner)
        if vis_c > 0:
            if tag_span_1x < 160.0 and is_primary and not many_tiles:
                # Far range (15 m -> ~2.6 m): keep tight outward-offset quad so tiny tag stays crisp,
                # PLUS draw a BOLD expanded target reticle + corner brackets + scanning beam around it!
                tight2 = _expand_quad(pts2, pad_px=8 * S)
                _draw_thick_quad(vdraw, tight2, qcol, w_inner=10, w_casing=18, max_coord=max_coord)

                tcx = sum(p[0] for p in pts2) * 0.25
                tcy = sum(p[1] for p in pts2) * 0.25
                rad2 = max(tag_span_1x * 0.85, 118.0) * S
                ret2 = [
                    (tcx - rad2, tcy - rad2),
                    (tcx + rad2, tcy - rad2),
                    (tcx + rad2, tcy + rad2),
                    (tcx - rad2, tcy + rad2),
                ]
                _draw_corner_brackets(vdraw, ret2, qcol, arm_frac=0.34, w_inner=20, w_casing=34, max_coord=max_coord)
                # Four inward-pointing target crosshair ticks at reticle midpoints
                tick = 26 * S
                for p_a, p_b in [
                    ((tcx - rad2 - 6 * S, tcy), (tcx - rad2 + tick, tcy)),
                    ((tcx + rad2 + 6 * S, tcy), (tcx + rad2 - tick, tcy)),
                    ((tcx, tcy - rad2 - 6 * S), (tcx, tcy - rad2 + tick)),
                    ((tcx, tcy + rad2 + 6 * S), (tcx, tcy + rad2 - tick)),
                ]:
                    vdraw.line([p_a, p_b], fill=blk, width=22)
                    vdraw.line([p_a, p_b], fill=qcol, width=12)
                _draw_scan_sweep(vdraw, ret2, qcol, scan_phase, w_core=8)
                pill_queue.append((tcx - rad2, tcy - rad2 - 42 * S, f"LOCKED  ID #{d['id']}", qcol))
            else:
                # Mid & close range: bold outward-offset double-stroke lock frame + heavy corner brackets + scan sweep!
                pad2 = (14 if is_primary else 6) * S
                outer2 = _expand_quad(pts2, pad_px=pad2)
                w_in = 16 if is_primary else (6 if many_tiles else 10)
                w_cas = w_in + (14 if is_primary else 8)
                _draw_thick_quad(vdraw, outer2, qcol, w_inner=w_in, w_casing=w_cas, max_coord=max_coord)
                if is_primary and not many_tiles:
                    br2 = _expand_quad(pts2, pad_px=34 * S)
                    _draw_corner_brackets(
                        vdraw, br2, qcol, arm_frac=0.25, w_inner=24, w_casing=38,
                        max_coord=max_coord, max_arm=145 * S
                    )
                    _draw_scan_sweep(vdraw, pts2, qcol, scan_phase, w_core=10)
                # Prominent corner anchor dots
                for i, (px, py) in enumerate(outer2):
                    if 0 <= px <= W * S and 0 <= py <= H * S:
                        cr = 13 if is_primary else 7
                        ccol = neon_gold if i == 0 else qcol
                        vdraw.ellipse([px - cr, py - cr, px + cr, py + cr], fill=ccol, outline=blk, width=5)
                if (not many_tiles or is_primary) and tag_span_1x < 680.0:
                    tx, ty = outer2[0]
                    if 8 * S <= tx <= (W - 20) * S and 8 * S <= ty <= (H - 16) * S:
                        lbl = f"ID #{d['id']}  {mc}-SADDLE LOCK" if mc >= 20 else f"LOCKED  ID #{d['id']}"
                        pill_queue.append((tx, ty - 42 * S, lbl, qcol))
        elif win_quad_1x is not None:
            # Zero-corner 4x4 interior window lock: unmistakable bold amber-gold lock frame + scan sweep + edge alert!
            win2 = [(p[0] * S, p[1] * S) for p in win_quad_1x]
            _draw_thick_quad(vdraw, win2, neon_gold, w_inner=20, w_casing=34, max_coord=max_coord)
            br2 = _expand_quad(win2, pad_px=26 * S)
            _draw_corner_brackets(
                vdraw, br2, neon_gold, arm_frac=0.26, w_inner=26, w_casing=42,
                max_coord=max_coord, max_arm=130 * S
            )
            _draw_scan_sweep(vdraw, win2, neon_gold, scan_phase, w_core=12)
            # Crisp amber border framing viewport perimeter to signal 0/4 outer corners mode
            vdraw.rectangle([6, 6, W * S - 7, H * S - 7], outline=neon_gold, width=10)
            # Anchor floating window lock banner cleanly above top-center of active 4x4 window (or bottom if near HUD)
            top_cx = 0.5 * (win2[0][0] + win2[1][0])
            top_y = min(win2[0][1], win2[1][1]) - 54 * S
            lbl = f"4x4 WINDOW LOCK  ID #{d['id']} (0/4 CORNERS)"
            tw_est = vdraw.textbbox((0, 0), lbl, font=f_tag)[2]
            pill_queue.append((top_cx - tw_est * 0.5, top_y, lbl, neon_gold))

        # 4. Bold high-contrast interior X-saddle targets (crisp black outer ring + neon fill + white center)
        r_blk = max(11, min(28, int(round(pitch_1x * 0.21 * S))))
        if total_saddles > 120:
            r_blk = max(8, int(round(r_blk * 0.72)))
        r_fill = max(6, r_blk - 5)
        r_core = max(3, r_fill // 3)
        for i in range(mc):
            sx1, sy1 = mxy[2 * i], mxy[2 * i + 1]
            sx, sy = sx1 * S, sy1 * S
            if 0 <= sx <= W * S and 0 <= sy <= H * S:
                in_win = win_quad_1x is not None and _point_in_convex_quad(sx1, sy1, win_quad_1x)
                scol = neon_gold if in_win else neon_lime
                vdraw.ellipse([sx - r_blk, sy - r_blk, sx + r_blk, sy + r_blk], fill=blk)
                vdraw.ellipse([sx - r_fill, sy - r_fill, sx + r_fill, sy + r_fill], fill=scol)
                vdraw.ellipse([sx - r_core, sy - r_core, sx + r_core, sy + r_core], fill=(255, 255, 255, 255))

    # Pass B: Heavy 3D Pose Axes (thick black casing + bright RGB arrows)
    if bp.get("valid"):
        bside = bp.get("board_side_m", 0.50)
        draw_pose_axes_2x(
            vdraw, bp["rotation"], bp["translation"], fx, fy, cx, cy,
            axis_m=bside * 0.30, scale=S, label_axes=True, font=f_axis, bold_factor=1.0
        )
    else:
        for d in meta["detections"]:
            if d.get("pose_valid"):
                tside = d.get("tile_side_m") or side_m
                c = d["corners"]
                span = math.hypot(c[2] - c[0], c[3] - c[1])
                bf = 0.65 if span < 65 else (0.95 if span < 220 else 1.25)
                draw_pose_axes_2x(
                    vdraw, d["rotation"], d["translation"], fx, fy, cx, cy,
                    axis_m=tside * 0.42, scale=S, label_axes=(span >= 65), font=f_axis, bold_factor=bf
                )

    # Pass C: Opaque High-Contrast Floating Lock / ID Banners (never crossed by lines!)
    card_clear_x = int(465 * ui_scale) * S
    card_clear_y = int(225 * ui_scale) * S
    for tx, ty, lbl, qcol in pill_queue:
        tb = vdraw.textbbox((0, 0), lbl, font=f_tag)
        tw = tb[2] - tb[0]
        th = tb[3] - tb[1]
        pad_x_p = 14 * S
        pad_y_p = 8 * S
        tx = max(18 * S, min(W * S - tw - pad_x_p * 2 - 18 * S, tx))
        ty = max(18 * S, min(H * S - th - pad_y_p * 2 - 18 * S, ty))
        if tx < card_clear_x and ty < card_clear_y:
            ty = card_clear_y + 12 * S
        vdraw.rounded_rectangle(
            [tx - pad_x_p, ty - pad_y_p, tx + tw + pad_x_p, ty + th + pad_y_p],
            radius=8 * S,
            fill=(10, 14, 22, 255),
            outline=qcol,
            width=6,
        )
        vdraw.text((tx, ty - tb[1]), lbl, fill=(255, 255, 255, 255), font=f_tag)

    vec_1x = vec2x.resize((W, H), Image.Resampling.LANCZOS)
    base = Image.alpha_composite(base, vec_1x)

    # 3. Solid Opaque High-Contrast HUD Cards (100% opaque flat dark fill -> ZERO dither banding in GIF!)
    hud = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    hdraw = ImageDraw.Draw(hud)

    f_hdr = get_font(FONT_SANS_BOLD, max(16, int(round(18 * ui_scale))))
    f_mode = get_font(FONT_MONO_BOLD, max(15, int(round(17 * ui_scale))))
    f_kv = get_font(FONT_MONO_BOLD, max(15, int(round(16.5 * ui_scale))))
    f_kv_b = get_font(FONT_MONO_BOLD, max(15, int(round(16.5 * ui_scale))))

    mode_text, accent = classify_mode(meta, mode_override)
    accent_rgba = (accent[0], accent[1], accent[2], 255)
    card_bg = (12, 17, 26, 255)

    pad_x, pad_y = int(16 * ui_scale), int(11 * ui_scale)
    mb = hdraw.textbbox((0, 0), mode_text, font=f_mode)
    mw, mh = mb[2] - mb[0], mb[3] - mb[1]
    mx1 = W - int(16 * ui_scale)
    mx0 = mx1 - mw - 2 * pad_x - int(22 * ui_scale)
    my0 = int(16 * ui_scale)
    my1 = my0 + mh + 2 * pad_y
    hdraw.rounded_rectangle([mx0, my0, mx1, my1], radius=8, fill=card_bg, outline=accent_rgba, width=3)
    dot_r = max(6, int(6.5 * ui_scale))
    dot_cx = mx0 + pad_x + dot_r
    dot_cy = (my0 + my1) // 2
    hdraw.ellipse([dot_cx - dot_r, dot_cy - dot_r, dot_cx + dot_r, dot_cy + dot_r], fill=accent_rgba)
    hdraw.text((dot_cx + dot_r + int(9 * ui_scale), my0 + pad_y - mb[1]), mode_text, fill=(255, 255, 255, 255), font=f_mode)

    rows = []
    if bp.get("valid"):
        prim = bp["primary_hits"]
        perim = bp["perimeter_hits"]
        alt = bp["altitude_m"]
        alt_str = f"{alt:.2f} m" if alt >= 1.0 else f"{alt*100:.1f} cm"
        rows.append(("TILES ", f"{meta['detection_count']} ({prim}+{perim})"))
        rows.append(("ALT/Z ", alt_str))
        rows.append(("SADDLE", f"{bp['total_saddles']} X-MESH"))
        max_vtc = max((d["vtc_bits"] for d in meta["detections"]), default=0.0)
        rows.append(("VTC   ", f"{max_vtc:.1f} bits"))
        vtc_val = max_vtc
    elif meta["detection_count"] > 0:
        d0 = meta["detections"][0]
        alt = d0["altitude_m"]
        alt_str = f"{alt:.2f} m" if alt >= 1.0 else f"{alt*100:.1f} cm"
        vc = d0["visible_outer_corners"]
        id_str = f"#{d0['id']}  ({vc}/4 CORNERS)"
        if meta["detection_count"] > 1:
            id_str = f"{meta['detection_count']} TAGS (TOP #{d0['id']})"
        rows.append(("TAG ID", id_str))
        if d0["pose_valid"]:
            rows.append(("ALT   ", f"Z = {alt_str}"))
        saddle_str = f"{total_saddles} X-SADDLES" if total_saddles > 0 else "COARSE 8x8"
        rows.append(("LOCK  ", saddle_str))
        rows.append(("VTC   ", f"{d0['vtc_bits']:.1f} bits"))
        vtc_val = d0["vtc_bits"]
    else:
        rows.append(("STATUS", "NO VALID CODE"))
        rows.append(("SCAN  ", f"{meta['elapsed_ms']:.1f} ms"))
        vtc_val = 0.0

    card_title = title if title else "LIBCARACAL  LIVE"
    tb = hdraw.textbbox((0, 0), card_title, font=f_hdr)
    line_h = max(22, int(round(24 * ui_scale)))
    max_row_w = tb[2] - tb[0]
    for k, v in rows:
        rb = hdraw.textbbox((0, 0), f"{k}: {v}", font=f_kv_b)
        max_row_w = max(max_row_w, rb[2] - rb[0])

    cx0 = int(16 * ui_scale)
    cy0 = int(16 * ui_scale)
    card_w = min(max_row_w + int(34 * ui_scale), max(280, mx0 - cx0 - 12))
    card_h = int(42 * ui_scale) + len(rows) * line_h + int(20 * ui_scale)
    hdraw.rounded_rectangle(
        [cx0, cy0, cx0 + card_w, cy0 + card_h],
        radius=8,
        fill=card_bg,
        outline=accent_rgba,
        width=3,
    )
    hdraw.rounded_rectangle([cx0, cy0, cx0 + 8, cy0 + card_h], radius=3, fill=accent_rgba)
    hdraw.text((cx0 + int(18 * ui_scale), cy0 + int(10 * ui_scale)), card_title, fill=accent_rgba, font=f_hdr)

    ry = cy0 + int(38 * ui_scale)
    for k, v in rows:
        hdraw.text((cx0 + int(18 * ui_scale), ry), f"{k}:", fill=(155, 192, 228, 255), font=f_kv)
        kw = hdraw.textbbox((0, 0), f"{k}: ", font=f_kv)[2]
        hdraw.text((cx0 + int(18 * ui_scale) + kw, ry), v, fill=(255, 255, 255, 255), font=f_kv_b)
        ry += line_h

    bar_x0 = cx0 + int(18 * ui_scale)
    bar_x1 = cx0 + card_w - int(16 * ui_scale)
    bar_y0 = cy0 + card_h - int(13 * ui_scale)
    bar_y1 = bar_y0 + 6
    if bar_x1 > bar_x0 + 20:
        hdraw.rounded_rectangle([bar_x0, bar_y0, bar_x1, bar_y1], radius=3, fill=(38, 52, 74, 255))
        frac = max(0.0, min(1.0, vtc_val / 48.0))
        fill_w = int((bar_x1 - bar_x0) * frac)
        if fill_w > 2:
            hdraw.rounded_rectangle([bar_x0, bar_y0, bar_x0 + fill_w, bar_y1], radius=3, fill=accent_rgba)

    out = Image.alpha_composite(base, hud)
    return out.convert("RGB")


def cmd_hud(args):
    meta = run_detector_cli(
        image_path=args.image,
        profile=args.profile,
        fx=args.fx,
        fy=args.fy,
        cx=args.cx,
        cy=args.cy,
        side_m=args.side_m,
        multiple=1 if args.multiple else 0,
        erasure_mask=args.erasure_mask,
        board_json=args.board_json,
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


def fit_contain(im: Image.Image, target_w: int, target_h: int, bg=(15, 21, 32)) -> tuple[Image.Image, tuple[int, int, int, int]]:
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

    canvas = Image.new("RGB", (W, H), (11, 15, 23))
    draw = ImageDraw.Draw(canvas)

    # Never crop HUD telemetry cards: fit_contain preserves 100% of both frames!
    left_im, lbox = fit_contain(Image.open(args.left), pane_w, pane_h)
    right_im, rbox = fit_contain(Image.open(args.right), pane_w, pane_h)

    lx, rx = 12, 24 + pane_w
    py = header_h
    canvas.paste(left_im, (lx, py))
    canvas.paste(right_im, (rx, py))

    draw.rectangle([lx - 1, py - 1, lx + pane_w, py + pane_h], outline=(52, 76, 108), width=3)
    draw.rectangle([rx - 1, py - 1, rx + pane_w, py + pane_h], outline=(0, 240, 255), width=3)

    f_hdr = get_font(FONT_SANS_BOLD, 24)
    f_tag = get_font(FONT_MONO_BOLD, 19)
    f_cap = get_font(FONT_SANS_BOLD, 20)

    draw.text((lx + 6, 13), args.left_label, fill=(235, 245, 255), font=f_hdr)
    draw.text((rx + 6, 13), args.right_label, fill=(0, 240, 255), font=f_hdr)

    if args.badge:
        bb = draw.textbbox((0, 0), args.badge, font=f_tag)
        bw = bb[2] - bb[0] + 28
        draw.rounded_rectangle([W - bw - 14, 10, W - 14, 46], radius=7, fill=(14, 24, 38), outline=(0, 240, 255), width=2)
        draw.text((W - bw, 16), args.badge, fill=(0, 255, 136), font=f_tag)

    if args.caption:
        cy0 = py + pane_h + 10
        draw.rounded_rectangle([12, cy0, W - 12, H - 10], radius=7, fill=(14, 20, 32), outline=(56, 82, 114), width=2)
        draw.text((26, cy0 + 13), args.caption, fill=(242, 248, 255), font=f_cap)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    canvas.save(args.out)
    print(f"[split] {args.out} ({W}x{H})")


def cmd_explainer(args):
    """Generate 1920x1080 Visual Code-Anatomy Explainer Infographic directly from genuine Caracal textures."""
    W, H = 1920, 1080
    canvas = Image.new("RGBA", (W, H), (11, 15, 23, 255))
    draw = ImageDraw.Draw(canvas)

    f_title = get_font(FONT_SANS_BOLD, 30)
    f_sub = get_font(FONT_SANS, 18)
    f_card_t = get_font(FONT_SANS_BOLD, 20)
    f_mono_b = get_font(FONT_MONO_BOLD, 14)
    f_call = get_font(FONT_SANS, 13)
    f_body = get_font(FONT_SANS, 15)

    draw.rectangle([0, 0, W, 86], fill=(16, 23, 36, 255))
    draw.line([(0, 86), (W, 86)], fill=(56, 196, 255, 220), width=2)
    draw.text((32, 16), "CARACAL VISUAL FIDUCIAL ARCHITECTURE — WHY EACH CODE LOOKS THE WAY IT DOES", fill=(245, 250, 255), font=f_title)
    draw.text(
        (32, 54),
        "Multi-Scale Visual Fiducial Codes  |  0.20 us AVX-512BW FWHT  |  Zero False Accepts Across 8.70B Null Pixels",
        fill=(130, 215, 255),
        font=f_sub,
    )

    # Left Hero Panel: CSHC-16 4x4 Microcell Anatomy Zoom
    lx0, ly0, lx1, ly1 = 26, 106, 668, 1054
    draw.rounded_rectangle([lx0, ly0, lx1, ly1], radius=12, fill=(17, 24, 37, 255), outline=(64, 104, 148, 255), width=2)
    draw.text((lx0 + 22, ly0 + 18), "INSIDE ONE CSHC-16 CELL (4x4 MICROGRID)", fill=(72, 232, 168), font=f_card_t)
    draw.text((lx0 + 22, ly0 + 46), "Extracted directly from CARACAL_GRID ID #93 (50 px/microcell)", fill=(160, 185, 215), font=f_body)

    grid_im = Image.open(TEX_DIR / "caracal_grid_id93.png").convert("RGB")
    cell_crop = grid_im.crop((700, 700, 900, 900)).resize((304, 304), Image.Resampling.NEAREST)
    zx, zy = lx0 + 26, ly0 + 88
    canvas.paste(cell_crop, (zx, zy))

    mc = 76
    for k in range(5):
        draw.line([(zx + k * mc, zy), (zx + k * mc, zy + 304)], fill=(70, 95, 130, 185), width=2)
        draw.line([(zx, zy + k * mc), (zx + 304, zy + k * mc)], fill=(70, 95, 130, 185), width=2)

    # 4 fixed X-saddle corners (green), 2x2 coarse core (cyan), active minority rim pip (0,1) (amber)
    for cx_i, cy_i in [(0, 0), (3, 0), (0, 3), (3, 3)]:
        x0, y0 = zx + cx_i * mc + 3, zy + cy_i * mc + 3
        draw.rectangle([x0, y0, x0 + mc - 6, y0 + mc - 6], outline=(57, 255, 136, 255), width=4)
    draw.rectangle([zx + 1 * mc + 3, zy + 1 * mc + 3, zx + 3 * mc - 3, zy + 3 * mc - 3], outline=(56, 210, 255, 255), width=4)
    # Amber box around active 1-of-8 rim pip at (col=0, row=1)
    draw.rectangle([zx + 3, zy + 1 * mc + 3, zx + mc - 3, zy + 2 * mc - 3], outline=(255, 196, 56, 255), width=4)

    cy_call = zy + 2
    callouts = [
        ((57, 255, 136), "4 CORNER MICROCELLS", "Fixed X-saddle polarity\n(TL/BR=W, TR/BL=B) forms\n49 sub-px saddles in GRID\n& 225 in ARRAY16."),
        ((56, 210, 255), "2x2 COARSE CORE", "Dominates cell intensity\nunder blur -> converges to\n[64,12,d=24] FAR word at\n15-30 m distance!"),
        ((255, 196, 56), "8-RIM PIP RING", "1-of-8 minority pip encodes\n2 fine code planes + 1 sync\nbit for zero-corner 4x4\nwindow localization!"),
    ]
    for col, hd, desc in callouts:
        draw.rounded_rectangle([zx + 320, cy_call, lx1 - 18, cy_call + 96], radius=8, fill=(23, 33, 50, 255), outline=col, width=2)
        draw.text((zx + 332, cy_call + 8), hd, fill=col, font=f_mono_b)
        draw.multiline_text((zx + 332, cy_call + 28), desc, fill=(222, 234, 248), font=f_call, spacing=3)
        cy_call += 104

    by0 = zy + 326
    draw.line([(lx0 + 20, by0), (lx1 - 20, by0)], fill=(52, 78, 112), width=1)
    draw.text((lx0 + 22, by0 + 12), "OPTICAL LOW-PASS CONVERGENCE (WHY GRID WORKS AT FAR RANGE)", fill=(86, 214, 255), font=f_mono_b)

    g_sharp = grid_im.resize((156, 156), Image.Resampling.BOX)
    g_blur = grid_im.resize((66, 66), Image.Resampling.BOX).filter(ImageFilter.GaussianBlur(2.2)).resize((156, 156), Image.Resampling.BILINEAR)
    # 3rd thumbnail: exact 8x8 cell-averaged coarse quantization inside 12x12 FAR frame -> exact solid FAR #93!
    p8 = grid_im.crop((300, 300, 1900, 1900)).resize((8, 8), Image.Resampling.BOX).point(lambda x: 236 if x > 125 else 14)
    far12 = Image.new("RGB", (12, 12), (236, 236, 236))
    ImageDraw.Draw(far12).rectangle([1, 1, 10, 10], fill=(14, 14, 14))
    far12.paste(p8, (2, 2))
    g_coarse = far12.resize((156, 156), Image.Resampling.NEAREST)

    thumbs = [
        (g_sharp, "1. Sharp Close-Up", "49 X-saddles + pips\n(sub-mm 6-DoF)"),
        (g_blur, "2. Far Optical PSF", "Lens blur integrates\n13/16 core weight"),
        (g_coarse, "3. Coarse FWHT Read", "Matches solid FAR #93\n(d_0..d_270 = 24)"),
    ]
    tx = lx0 + 24
    for tim, tl, td in thumbs:
        canvas.paste(tim, (tx, by0 + 44))
        draw.rectangle([tx - 1, by0 + 43, tx + 156, by0 + 200], outline=(86, 214, 255), width=2)
        draw.text((tx, by0 + 208), tl, fill=(240, 248, 255), font=f_mono_b)
        draw.multiline_text((tx, by0 + 228), td, fill=(175, 198, 224), font=f_call, spacing=3)
        tx += 204

    draw.rounded_rectangle([lx0 + 20, by0 + 278, lx1 - 20, ly1 - 18], radius=8, fill=(22, 34, 52), outline=(72, 232, 168), width=1)
    draw.multiline_text(
        (lx0 + 32, by0 + 290),
        "Shared Coarse Algebra (Leader 0xe7c61ad554a79c18, Cyclic d = 24):\n"
        "• FAR & GRID share the exact same [64, 12] coarse Walsh coset.\n"
        "• 13/16 microcells per GRID cell match the coarse bit -> 30 m to 5 cm lock!\n"
        "• When all 4 outer corners clip off-screen, any 4x4 window locks 6-DoF pose.",
        fill=(225, 242, 255),
        font=f_call,
        spacing=6,
    )

    cards = [
        ("caracal_far_id42.png", "1. CARACAL_FAR (12x12)", (56, 210, 255),
         "Solid 8x8 Walsh-coset payload\nCyclic distance d = 24 (4,096 IDs)\nMax SNR at 10-30 m, 82 deg grazing\n& 12 px motion blur."),
        ("caracal_grid_id93.png", "2. CARACAL_GRID (11x11)", (57, 255, 136),
         "CSHC-16 8x8 + 1-cell border\n49 data-independent X-saddles\n[192,12] code locks on any 4x4\nwindow even with 0 outer corners!"),
        ("caracal_array16_id7.png", "3. CARACAL_ARRAY16 (16x16)", (82, 242, 195),
         "Frameless 64x64 microgrid sheet\n225 interior X-saddles (no border)\n338 signed 4x4 window states for\nclose-in robot / calibration tracking."),
        ("landing_pad_disjoint_500mm.png", "4. DISJOINT 500mm PAD", (130, 235, 105),
         "1x300mm + 64x50mm GRID tiles\nZERO recursive center-in-center\nnesting (non-overlapping disjoint tiling)\nContinuous multi-tile 6-DoF lock."),
        ("caracal_far_logo_erasure.png", "5. KNOWN-ERASURE LOGO", (196, 145, 255),
         "Center 4x4 (16-cell) emblem cutout\nerasure_mask = 0x00003c3c3c3c0000\nExact punctured FWHT retains\nresidual cyclic distance d_res = 12."),
        ("caracal_dpm_inverted_id17_albedo.png", "6. DPM D4x{+-1} METAL", (255, 192, 64),
         "Laser-etched dark anodized Al\n3,664-ID 16-state D4x{+-1} orbit\ncode (d = 24) invariant to contrast\ninversion, mirror & specular bands!"),
    ]

    gx0, gy0 = 688, 106
    cw, ch = 390, 464
    gap_x, gap_y = 17, 20

    for idx, (fname, ctitle, ccol, cdesc) in enumerate(cards):
        col = idx % 3
        row = idx // 3
        x0 = gx0 + col * (cw + gap_x)
        y0 = gy0 + row * (ch + gap_y)
        x1, y1 = x0 + cw, y0 + ch
        draw.rounded_rectangle([x0, y0, x1, y1], radius=12, fill=(17, 24, 37, 255), outline=ccol, width=2)
        draw.text((x0 + 18, y0 + 14), ctitle, fill=ccol, font=f_card_t)

        im_t = Image.open(TEX_DIR / fname).convert("RGB")
        tw, th = im_t.size
        sc = min(252 / tw, 252 / th)
        rw, rh = int(round(tw * sc)), int(round(th * sc))
        resample = Image.Resampling.NEAREST if "albedo" not in fname and "pad" not in fname else Image.Resampling.BOX
        im_disp = im_t.resize((rw, rh), resample)
        bx = x0 + (cw - rw) // 2
        by = y0 + 50 + (256 - rh) // 2
        draw.rectangle([bx - 4, by - 4, bx + rw + 4, by + rh + 4], fill=(236, 236, 236) if "dpm" not in fname else (46, 48, 52))
        canvas.paste(im_disp, (bx, by))

        draw.multiline_text((x0 + 18, y0 + 324), cdesc, fill=(224, 236, 248), font=f_body, spacing=5)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    canvas.convert("RGB").save(args.out)
    print(f"[explainer] {args.out} ({W}x{H})")


def cmd_video(args):
    frames = sorted(glob.glob(args.pattern))
    if not frames:
        raise RuntimeError(f"No frames matched pattern: {args.pattern}")
    Path(args.mp4).parent.mkdir(parents=True, exist_ok=True)
    mp4_cmd = [
        "ffmpeg", "-y",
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
            vf = (
                f"scale={args.gif_width}:-1:flags={scale_flags},"
                f"split[s0][s1];"
                f"[s0]palettegen=max_colors={args.gif_colors}:stats_mode=diff[p];"
                f"[s1][p]paletteuse=dither={dither}:diff_mode=rectangle"
            )
            gif_cmd = [
                "ffmpeg", "-y",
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
                    "-fuzz", "1.5%", "-layers", "OptimizeTransparency", "+map",
                    "(", "-clone", "-1", "-set", "delay", "90", ")", "-delete", "-2",
                    str(args.gif),
                ], check=True)
            else:
                shutil.copyfile(raw_gif, args.gif)
        print(f"[video] GIF written: {args.gif} ({len(selected)} frames)")


def main():
    ap = argparse.ArgumentParser(description="Caracal Real-Detector HUD & Visual Explainer Pipeline")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_hud = sub.add_parser("hud", help="Run real libcaracal detector on a rendered frame and overlay HUD")
    p_hud.add_argument("--image", required=True)
    p_hud.add_argument("--out", required=True)
    p_hud.add_argument("--profile", default="auto", choices=["auto", "far", "grid", "array16", "board", "dpm"])
    p_hud.add_argument("--fx", type=float, default=600.0)
    p_hud.add_argument("--fy", type=float, default=600.0)
    p_hud.add_argument("--cx", type=float, default=-1.0)
    p_hud.add_argument("--cy", type=float, default=-1.0)
    p_hud.add_argument("--side-m", type=float, default=0.30)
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
    p_sp.add_argument("--right-label", default="LIVE DRONE BELLY-CAM  |  REAL LIBCARACAL HUD")
    p_sp.add_argument("--badge", default="")
    p_sp.add_argument("--caption", default="")
    p_sp.set_defaults(func=cmd_split)

    p_ex = sub.add_parser("explainer", help="Generate 1920x1080 visual code-anatomy explainer infographic")
    p_ex.add_argument("--out", required=True)
    p_ex.set_defaults(func=cmd_explainer)

    p_vid = sub.add_parser("video", help="Encode PNG frame glob to H.264 MP4 and 2-pass optimized GIF")
    p_vid.add_argument("--pattern", required=True, help="Quoted glob pattern e.g. '/path/frame_*.png'")
    p_vid.add_argument("--mp4", required=True)
    p_vid.add_argument("--gif", default="")
    p_vid.add_argument("--fps", type=int, default=24)
    p_vid.add_argument("--gif-fps", type=int, default=12)
    p_vid.add_argument("--gif-width", type=int, default=800)
    p_vid.add_argument("--gif-colors", type=int, default=96)
    p_vid.add_argument("--gif-dither", default="none")
    p_vid.set_defaults(func=cmd_video)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
