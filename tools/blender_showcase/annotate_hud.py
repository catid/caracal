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
import subprocess
from pathlib import Path
from PIL import Image, ImageDraw, ImageFilter, ImageFont

ROOT = Path(__file__).resolve().parent
DETECT_BIN = ROOT / "tools" / "detect_frame"
TEX_DIR = ROOT / "textures"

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


def draw_arrow_2x(draw: ImageDraw.ImageDraw, p0, p1, color, width=5, head_len=18):
    x0, y0 = p0
    x1, y1 = p1
    dx, dy = x1 - x0, y1 - y0
    L = math.hypot(dx, dy)
    if L < 2.0:
        return
    draw.line([(x0, y0), (x1, y1)], fill=color, width=width)
    ux, uy = dx / L, dy / L
    px, py = -uy, ux
    hl = min(head_len, 0.42 * L)
    hw = 0.54 * hl
    poly = [
        (x1, y1),
        (x1 - ux * hl + px * hw, y1 - uy * hl + py * hw),
        (x1 - ux * hl - px * hw, y1 - uy * hl - py * hw),
    ]
    draw.polygon(poly, fill=color)


def draw_pose_axes_2x(draw: ImageDraw.ImageDraw, R, t, fx, fy, cx, cy, axis_m, scale=2, label_axes=True, font=None):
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
        (p_x, (255, 72, 88, 248), "X"),
        (p_y, (50, 238, 128, 248), "Y"),
        (p_z, (56, 178, 255, 252), "Z"),
    ]
    for pt, col, lbl in axes:
        p2 = (pt[0] * scale, pt[1] * scale)
        draw_arrow_2x(draw, o2, p2, (10, 14, 20, 215), width=8, head_len=22)
        draw_arrow_2x(draw, o2, p2, col, width=5, head_len=18)
        if label_axes and font is not None:
            dx, dy = p2[0] - o2[0], p2[1] - o2[1]
            L = max(1.0, math.hypot(dx, dy))
            lx = p2[0] + (dx / L) * 16 - 7
            ly = p2[1] + (dy / L) * 16 - 10
            draw.text((lx + 2, ly + 2), lbl, fill=(0, 0, 0, 225), font=font)
            draw.text((lx, ly), lbl, fill=col, font=font)
    r = 6
    draw.ellipse([o2[0] - r, o2[1] - r, o2[0] + r, o2[1] + r], fill=(255, 255, 255, 252), outline=(15, 20, 28, 245), width=2)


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
        return f"ZERO-CORNER 4x4 WINDOW LOCK ({saddles} SADDLES)", (255, 196, 45)
    if fam == "CARACAL_ARRAY16":
        return f"ARRAY16 {saddles}-SADDLE SHEET LOCK", (82, 242, 175)
    if fam == "CARACAL_GRID":
        if saddles > 0:
            return f"GRID {saddles}-SADDLE MESH LOCK", (57, 255, 136)
        return "FAR COARSE 8x8 LOCK (MICROGRID SUB-PX)", (56, 210, 255)
    return "FAR COARSE 8x8 LOCK (d=24 FWHT)", (56, 210, 255)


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
) -> Image.Image:
    base = base_im.convert("RGBA")
    W, H = base.size
    S = 2
    ui_scale = max(0.82, min(1.45, W / 960.0))

    # 1. Vibrant neon-green outer glow for interior X-saddle mesh_xy dots
    glow_layer = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    gdraw = ImageDraw.Draw(glow_layer)
    total_saddles = sum(d.get("mesh_count", 0) for d in meta["detections"])
    halo_r = 5.4 if W >= 960 else 4.6
    if total_saddles > 180:
        halo_r *= 0.78
    for d in meta["detections"]:
        mc = d.get("mesh_count", 0)
        mxy = d.get("mesh_xy", [])
        for i in range(mc):
            x, y = mxy[2 * i], mxy[2 * i + 1]
            if -5 <= x <= W + 5 and -5 <= y <= H + 5:
                gdraw.ellipse([x - halo_r, y - halo_r, x + halo_r, y + halo_r], fill=(25, 255, 115, 190))
    if total_saddles > 0:
        glow_layer = glow_layer.filter(ImageFilter.GaussianBlur(radius=2.8 if W >= 960 else 2.2))
        base = Image.alpha_composite(base, glow_layer)

    # 2. 2x Supersampled sharp vector overlay — strict 3-pass z-order:
    #    Pass A: Quads + Saddle cores -> Pass B: 3D Pose Axes -> Pass C: ID Pills (never crossed by lines!)
    vec2x = Image.new("RGBA", (W * S, H * S), (0, 0, 0, 0))
    vdraw = ImageDraw.Draw(vec2x)

    cam = meta["camera"]
    fx, fy, cx, cy = cam["fx"], cam["fy"], cam["cx"], cam["cy"]

    rcx, rcy = cx * S, cy * S
    rgap, rlen = int(12 * S * ui_scale), int(26 * S * ui_scale)
    rcol = (180, 225, 255, 58)
    vdraw.line([(rcx - rlen, rcy), (rcx - rgap, rcy)], fill=rcol, width=2)
    vdraw.line([(rcx + rgap, rcy), (rcx + rlen, rcy)], fill=rcol, width=2)
    vdraw.line([(rcx, rcy - rlen), (rcx, rcy - rgap)], fill=rcol, width=2)
    vdraw.line([(rcx, rcy + rgap), (rcx, rcy + rlen)], fill=rcol, width=2)

    f_tag = get_font(FONT_MONO_BOLD, int(13 * S * ui_scale))
    f_axis = get_font(FONT_MONO_BOLD, int(13 * S * ui_scale))

    many_tiles = len(meta["detections"]) > 10
    bp = meta.get("board_pose", {})
    pill_queue = []

    # Pass A: Bounding Quads & Glowing Saddle Cores
    for idx, d in enumerate(meta["detections"]):
        c = d["corners"]
        pts2 = [(c[2 * i] * S, c[2 * i + 1] * S) for i in range(4)]
        role = d.get("tile_role", "")
        is_primary = "primary" in role or (not role and idx == 0)

        if d.get("dpm"):
            qcol = (255, 188, 48, 235)
        elif meta.get("erasure_punctured_cells", 0) > 0:
            qcol = (196, 140, 255, 235)
        elif d["family"] == "CARACAL_ARRAY16":
            qcol = (72, 238, 190, 230)
        elif role and not is_primary:
            qcol = (56, 200, 255, 175)
        else:
            qcol = (45, 228, 255, 240)

        lw = 5 if is_primary else (3 if many_tiles else 4)
        for i in range(4):
            p_a, p_b = pts2[i], pts2[(i + 1) % 4]
            if max(abs(p_a[0]), abs(p_a[1]), abs(p_b[0]), abs(p_b[1])) < 12000 * S:
                vdraw.line([p_a, p_b], fill=(8, 14, 22, 185), width=lw + 3)
                vdraw.line([p_a, p_b], fill=qcol, width=lw)

        for i, (px, py) in enumerate(pts2):
            if 0 <= px <= W * S and 0 <= py <= H * S:
                cr = 6 if is_primary else 4
                ccol = (255, 215, 70, 250) if i == 0 else qcol
                vdraw.ellipse([px - cr, py - cr, px + cr, py + cr], fill=ccol, outline=(10, 14, 20, 230), width=2)

        mc = d.get("mesh_count", 0)
        mxy = d.get("mesh_xy", [])
        sr = (5.0 if W >= 960 else 4.4) if total_saddles <= 120 else 3.4
        for i in range(mc):
            sx, sy = mxy[2 * i] * S, mxy[2 * i + 1] * S
            if 0 <= sx <= W * S and 0 <= sy <= H * S:
                vdraw.ellipse(
                    [sx - sr, sy - sr, sx + sr, sy + sr],
                    fill=(85, 255, 145, 255),
                    outline=(8, 42, 20, 235),
                    width=2,
                )

        # Queue ID pill only if TL corner is visibly on-screen and outside the top-left HUD card zone!
        if (not many_tiles or is_primary) and d.get("visible_outer_corners", 4) > 0:
            tx, ty = pts2[0]
            if 8 * S <= tx <= (W - 20) * S and 8 * S <= ty <= (H - 16) * S:
                pill_queue.append((tx, ty - 24 * S, f"ID {d['id']}", qcol))

    # Pass B: 3D Pose Axes
    if bp.get("valid"):
        bside = bp.get("board_side_m", 0.50)
        draw_pose_axes_2x(vdraw, bp["rotation"], bp["translation"], fx, fy, cx, cy, axis_m=bside * 0.30, scale=S, label_axes=True, font=f_axis)
    else:
        for d in meta["detections"]:
            if d.get("pose_valid"):
                tside = d.get("tile_side_m") or side_m
                draw_pose_axes_2x(vdraw, d["rotation"], d["translation"], fx, fy, cx, cy, axis_m=tside * 0.40, scale=S, label_axes=True, font=f_axis)

    # Pass C: Floating ID Pills on top of all lines (never occluded or crossed!)
    card_clear_x = int(345 * ui_scale) * S
    card_clear_y = int(165 * ui_scale) * S
    for tx, ty, lbl, qcol in pill_queue:
        tx = max(16 * S, min((W - 95) * S, tx))
        ty = max(16 * S, min((H - 34) * S, ty))
        if tx < card_clear_x and ty < card_clear_y:
            ty = card_clear_y + 8 * S
        bbox = vdraw.textbbox((tx, ty), lbl, font=f_tag)
        pad = 6 * S
        vdraw.rounded_rectangle(
            [bbox[0] - pad, bbox[1] - pad // 2, bbox[2] + pad, bbox[3] + pad // 2],
            radius=5 * S,
            fill=(10, 16, 26, 238),
            outline=qcol,
            width=2,
        )
        vdraw.text((tx, ty), lbl, fill=(245, 250, 255, 255), font=f_tag)

    vec_1x = vec2x.resize((W, H), Image.Resampling.LANCZOS)
    base = Image.alpha_composite(base, vec_1x)

    # 3. Crisp Glassmorphic Engineering HUD Cards (1x native font hinting)
    hud = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    hdraw = ImageDraw.Draw(hud)

    f_hdr = get_font(FONT_SANS_BOLD, max(12, int(round(14 * ui_scale))))
    f_mode = get_font(FONT_MONO_BOLD, max(11, int(round(13 * ui_scale))))
    f_kv = get_font(FONT_MONO, max(11, int(round(12.5 * ui_scale))))
    f_kv_b = get_font(FONT_MONO_BOLD, max(11, int(round(12.5 * ui_scale))))

    mode_text, accent = classify_mode(meta, mode_override)
    accent_rgba = (accent[0], accent[1], accent[2], 245)

    pad_x, pad_y = int(12 * ui_scale), int(8 * ui_scale)
    mb = hdraw.textbbox((0, 0), mode_text, font=f_mode)
    mw, mh = mb[2] - mb[0], mb[3] - mb[1]
    mx1 = W - int(14 * ui_scale)
    mx0 = mx1 - mw - 2 * pad_x - int(16 * ui_scale)
    my0 = int(12 * ui_scale)
    my1 = my0 + mh + 2 * pad_y
    hdraw.rounded_rectangle([mx0, my0, mx1, my1], radius=7, fill=(10, 15, 24, 222), outline=accent_rgba, width=2)
    dot_r = max(4, int(4.5 * ui_scale))
    dot_cx = mx0 + pad_x + dot_r
    dot_cy = (my0 + my1) // 2
    hdraw.ellipse([dot_cx - dot_r, dot_cy - dot_r, dot_cx + dot_r, dot_cy + dot_r], fill=accent_rgba)
    hdraw.text((dot_cx + dot_r + int(7 * ui_scale), my0 + pad_y - mb[1]), mode_text, fill=(245, 250, 255, 255), font=f_mode)

    rows = []
    if bp.get("valid"):
        prim = bp["primary_hits"]
        perim = bp["perimeter_hits"]
        alt = bp["altitude_m"]
        rng = bp["range_m"]
        alt_str = f"{alt:.3f} m" if alt >= 1.0 else f"{alt*100:.1f} cm"
        rows.append(("FAMILY", "CARACAL_GRID (DISJOINT PAD)"))
        rows.append(("TILES ", f"{meta['detection_count']} ({prim}x300mm + {perim}x50mm)"))
        rows.append(("ALT/Z ", f"{alt_str}  (|t|={rng:.3f}m)"))
        rows.append(("SADDLE", f"{bp['total_saddles']} X-JUNCTIONS"))
        max_vtc = max((d["vtc_bits"] for d in meta["detections"]), default=0.0)
        rows.append(("VTC   ", f"{max_vtc:.1f} bits  [{meta['elapsed_ms']:.1f} ms]"))
        vtc_val = max_vtc
    elif meta["detection_count"] > 0:
        d0 = meta["detections"][0]
        fam = d0["family"]
        if d0.get("dpm"):
            pol = "INVERTED" if d0["dpm"]["inverted"] else "NORMAL"
            mir = " MIRROR" if d0["dpm"]["mirrored"] else ""
            fam_disp = f"DPM D4x{{+-1}} ({pol}{mir})"
        else:
            fam_disp = fam
        alt = d0["altitude_m"]
        rng = d0["range_m"]
        alt_str = f"{alt:.3f} m" if alt >= 1.0 else f"{alt*100:.1f} cm"
        rows.append(("FAMILY", fam_disp))
        id_str = f"#{d0['id']}  (CORNERS: {d0['visible_outer_corners']}/4)"
        if meta["detection_count"] > 1:
            id_str = f"{meta['detection_count']} TAGS (TOP #{d0['id']})"
        rows.append(("TAG ID", id_str))
        if d0["pose_valid"]:
            rows.append(("RANGE ", f"Z={alt_str}  (|t|={rng:.3f}m)"))
        rows.append(("SADDLE", f"{total_saddles} X-JUNCTIONS"))
        rows.append(("VTC   ", f"{d0['vtc_bits']:.1f} bits  [{meta['elapsed_ms']:.1f} ms]"))
        vtc_val = d0["vtc_bits"]
    else:
        rows.append(("STATUS", "NO VALID CARACAL CODE"))
        rows.append(("SCAN  ", f"{meta['elapsed_ms']:.1f} ms (0 FALSE ACCEPTS)"))
        vtc_val = 0.0

    card_title = title if title else "LIBCARACAL LIVE TELEMETRY"
    tb = hdraw.textbbox((0, 0), card_title, font=f_hdr)
    line_h = max(16, int(round(18 * ui_scale)))
    max_row_w = tb[2] - tb[0]
    for k, v in rows:
        rb = hdraw.textbbox((0, 0), f"{k}: {v}", font=f_kv_b)
        max_row_w = max(max_row_w, rb[2] - rb[0])

    cx0 = int(12 * ui_scale)
    cy0 = int(12 * ui_scale)
    card_w = min(max_row_w + int(26 * ui_scale), max(220, mx0 - cx0 - 10))
    card_h = int(34 * ui_scale) + len(rows) * line_h + int(16 * ui_scale)
    hdraw.rounded_rectangle(
        [cx0, cy0, cx0 + card_w, cy0 + card_h],
        radius=8,
        fill=(10, 15, 24, 218),
        outline=(70, 105, 145, 195),
        width=1,
    )
    hdraw.rounded_rectangle([cx0, cy0, cx0 + 4, cy0 + card_h], radius=2, fill=accent_rgba)
    hdraw.text((cx0 + int(12 * ui_scale), cy0 + int(7 * ui_scale)), card_title, fill=accent_rgba, font=f_hdr)

    ry = cy0 + int(28 * ui_scale)
    for k, v in rows:
        hdraw.text((cx0 + int(12 * ui_scale), ry), f"{k}:", fill=(145, 175, 210, 240), font=f_kv)
        kw = hdraw.textbbox((0, 0), f"{k}: ", font=f_kv)[2]
        hdraw.text((cx0 + int(12 * ui_scale) + kw, ry), v, fill=(240, 248, 255, 255), font=f_kv_b)
        ry += line_h

    bar_x0 = cx0 + int(12 * ui_scale)
    bar_x1 = cx0 + card_w - int(12 * ui_scale)
    bar_y0 = cy0 + card_h - int(9 * ui_scale)
    bar_y1 = bar_y0 + 4
    if bar_x1 > bar_x0 + 20:
        hdraw.rounded_rectangle([bar_x0, bar_y0, bar_x1, bar_y1], radius=2, fill=(35, 50, 70, 210))
        frac = max(0.0, min(1.0, vtc_val / 48.0))
        fill_w = int((bar_x1 - bar_x0) * frac)
        if fill_w > 2:
            hdraw.rounded_rectangle([bar_x0, bar_y0, bar_x0 + fill_w, bar_y1], radius=2, fill=accent_rgba)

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
    out_im = render_hud_image(im, meta, side_m=args.side_m, title=args.title, mode_override=args.mode_label)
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

    draw.rectangle([lx - 1, py - 1, lx + pane_w, py + pane_h], outline=(45, 66, 95), width=2)
    draw.rectangle([rx - 1, py - 1, rx + pane_w, py + pane_h], outline=(56, 200, 255), width=2)
    # Inner frame border tightly hugging each contained image
    draw.rectangle([lx + lbox[0] - 1, py + lbox[1] - 1, lx + lbox[0] + lbox[2], py + lbox[1] + lbox[3]], outline=(72, 102, 140), width=1)
    draw.rectangle([rx + rbox[0] - 1, py + rbox[1] - 1, rx + rbox[0] + rbox[2], py + rbox[1] + rbox[3]], outline=(72, 218, 255), width=1)

    f_hdr = get_font(FONT_SANS_BOLD, 20)
    f_tag = get_font(FONT_MONO_BOLD, 15)
    f_cap = get_font(FONT_SANS, 17)

    draw.text((lx + 6, 15), args.left_label, fill=(215, 230, 248), font=f_hdr)
    draw.text((rx + 6, 15), args.right_label, fill=(72, 224, 255), font=f_hdr)

    if args.badge:
        bb = draw.textbbox((0, 0), args.badge, font=f_tag)
        bw = bb[2] - bb[0] + 24
        draw.rounded_rectangle([W - bw - 14, 12, W - 14, 42], radius=6, fill=(20, 38, 56), outline=(72, 224, 255), width=1)
        draw.text((W - bw - 2, 18), args.badge, fill=(140, 255, 190), font=f_tag)

    if args.caption:
        cy0 = py + pane_h + 10
        draw.rounded_rectangle([12, cy0, W - 12, H - 10], radius=7, fill=(18, 25, 38), outline=(48, 70, 98), width=1)
        draw.text((26, cy0 + 12), args.caption, fill=(230, 240, 252), font=f_cap)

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
        Path(args.gif).parent.mkdir(parents=True, exist_ok=True)
        vf = f"fps={min(args.fps, args.gif_fps)},scale={args.gif_width}:-1:flags=lanczos,split[s0][s1];[s0]palettegen=max_colors=256:stats_mode=diff[p];[s1][p]paletteuse=dither=bayer:bayer_scale=5"
        gif_cmd = [
            "ffmpeg", "-y",
            "-framerate", str(args.fps),
            "-pattern_type", "glob",
            "-i", args.pattern,
            "-vf", vf,
            args.gif,
        ]
        subprocess.run(gif_cmd, check=True)
        print(f"[video] GIF written: {args.gif}")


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
    p_vid.add_argument("--gif-fps", type=int, default=15)
    p_vid.add_argument("--gif-width", type=int, default=960)
    p_vid.set_defaults(func=cmd_video)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
