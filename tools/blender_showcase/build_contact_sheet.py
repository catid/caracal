"""Build the nine-image showcase with python3 tools/blender_showcase/build_contact_sheet.py."""
import argparse
import json
import os
from pathlib import Path

from PIL import Image, ImageDraw, ImageFilter, ImageFont

ROOT = Path(os.environ.get('CARACAL_WORK_ROOT') or Path(__file__).resolve().parents[1])
STILLS = Path(os.environ.get('CARACAL_STILLS_DIR') or (ROOT / 'renders' / 'stills'))
DESCENT = ROOT / 'renders' / 'drone_landing'
FRAMES = Path(os.environ.get('CARACAL_FRAMES_DIR') or (DESCENT / 'keyframes'))
OUTPUT = Path(os.environ.get('CARACAL_CONTACT_SHEET_OUT') or (STILLS / '00_caracal_showcase_contact_sheet.png'))

BLUE, GREEN, GOLD = (76,219,255), (75,250,177), (255,191,76)
WHITE, MUTED, BG = (244,249,255), (178,203,223), (7,14,23)
GALLERY = [
    (STILLS/'01_caracal_far_grazing_tilt.png', 'FAR · Shelf marker at 76°', BLUE),
    (STILLS/'02_caracal_grid_zero_corner_occlusion.png', 'GRID · Four hidden corners', GREEN),
    (STILLS/'03_caracal_array16_frameless_closeup.png', 'ARRAY16 · Close view', GREEN),
    (STILLS/'04_caracal_dpm_brushed_metal_glare.png', 'FAR · Inverted mark on metal', GOLD),
    (STILLS/'05_caracal_fisheye_calibration_rig.png', 'GRID · Calibration board', GREEN),
    (STILLS/'06_caracal_logo_erasure_mask.png', 'FAR · Masked logo', (194,154,255)),
    (STILLS/'07_caracal_visual_anatomy_3d.png', 'GRID · One print at two scales', BLUE),
    (FRAMES/'kf_03_1p5m.png', 'SC2 · Descent at 1.50 m', BLUE),
    (FRAMES/'kf_05_0p18m.png', 'SC2 · Descent at 0.18 m', GOLD),
]
W, H = 2560, 1600
S = 3
TW, TH = 768, 432
GAP, ROW_GAP, LABEL = 24, 14, 46
LIMIT = 3*TW + 2*GAP
MARGIN = (W-LIMIT)//2
TOP = 80
FOOT = TOP + 3*(TH+LABEL) + 2*ROW_GAP


def metrics():
    """Check the summary against the saved libcaracal outputs before publication."""
    summary = json.loads((DESCENT/'full_sequence_metrics.json').read_text())
    rows = summary['frames']
    if len(rows) != 84 or summary['total_frames'] != len(rows):
        raise ValueError('Incomplete descent')
    hits = wrong = zero = 0
    for i, row in enumerate(rows):
        det = json.loads((DESCENT/'detections'/f'det_{i:04d}.json').read_text())
        detections = det['detections']
        if row['frame'] != i or len(detections) != det['detection_count']:
            raise ValueError(f'Frame index or count mismatch at {i}')
        if bool(detections) != row['detected']:
            raise ValueError(f'Detection mismatch at {i}')
        if not detections:
            continue
        first = detections[0]
        pts_cnt = first.get('extracted_points_count', first.get('mesh_count', 0))
        if (first['id'], first['visible_outer_corners'], pts_cnt) != (
                row['id'], row['vc'], row['mesh_count']):
            raise ValueError(f'Inconsistent lock data at {i}')
        valid = first['id'] == 93 and first['pose_valid'] and first['family'] == 'CARACAL_SC2'
        hits += valid
        wrong += sum(d['id'] != 93 for d in detections)
        zero += valid and row['vc'] == 0 and pts_cnt > 0
    rate = round(100*hits/len(rows), 2)
    if (hits, wrong, zero, rate) != (summary['correct_id93_hits'], summary['wrong_id_hits'],
                                     summary['zero_corner_frames'], summary['hit_rate_pct']):
        raise ValueError('Detector totals disagree with full_sequence_metrics.json')
    if (rows[42]['z_gt'], rows[83]['z_gt'], rows[83]['vc']) != (1.5, .18, 0):
        raise ValueError('The two keyframe captions no longer match this descent')
    return hits, len(rows), rate, wrong, zero


def pt(*values):
    return tuple(round(v*S) for v in values)


def font(size, style='Bold'):
    if style == 'Mono':
        file = '/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf'
    else:
        file = '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'
    return ImageFont.truetype(file, round(size*S))


def text(draw, x, y, label, face, color, end):
    u = x + face.getlength(label)/S
    if u > end:
        raise ValueError(f'Overflow at {u:.1f} > {end}: {label}')
    draw.text(pt(x,y),label,anchor='ls',font=face,fill=color)
    return u


def header():
    banner = Image.new('RGB', pt(LIMIT,TOP), BG)
    d = ImageDraw.Draw(banner)
    for i, color in enumerate((GREEN, BLUE, WHITE)):
        y = 27 + 12*i
        d.line([pt(2,y),pt(25,y+11),pt(48,y)], fill=color, width=S*3)
    d.line([pt(2,27),pt(25,16),pt(48,27)], fill=GREEN, width=S*3)
    d.line([pt(17,27),pt(25,23),pt(33,27),pt(25,31),pt(17,27)],fill=GOLD,width=S*2)
    x = 70
    for name, color in [('CARACAL   ',WHITE), ('Camera views and marker geometry',BLUE)]:
        x = text(d, x, 55, name, font(41.5), color, LIMIT)

    return banner.resize((LIMIT,TOP), Image.Resampling.LANCZOS)


def caption(index, title, accent):
    strip = Image.new('RGB',pt(TW,LABEL),(19,33,49))
    d = ImageDraw.Draw(strip)
    text(d,16,31,f'{index:02d}',font(23,'Mono'),accent,52)
    d.line([pt(60,11),pt(60,35)],fill=(79,104,125),width=S)
    text(d,77,33,title,font(27),WHITE,TW-15)

    return strip.resize((TW,LABEL),Image.Resampling.LANCZOS)


def footer(values):
    footer = Image.new('RGB',pt(LIMIT,H-FOOT),BG)
    d = ImageDraw.Draw(footer)
    d.ellipse(pt(1,16,27,42),outline=GREEN,width=2*S)
    d.line([pt(7,29),pt(12,34),pt(21,24)],fill=GREEN,width=round(2.5*S))
    if values is None:
        text(d,42,38,'Illustrations   /   Detector views appear in the insets. The descent shows a 450 mm SC2 marker, ID 93.',
             font(26),WHITE,LIMIT)
        return footer.resize((LIMIT,H-FOOT),Image.Resampling.LANCZOS)
    hits, total, rate, wrong, zero = values
    groups = [
        ('SC2 descent', WHITE),
        (f'{hits}/{total} hits  ·  {rate:g}%', GREEN),
        (f'{wrong} wrong IDs', GREEN),
        (f'{zero} zero-corner locks', GREEN),
        ('CPU-only Blender path tracing', MUTED),
    ]
    face = font(26)
    x = 42
    gap = (LIMIT-x-sum(face.getlength(label)/S for label,_ in groups))/(len(groups)-1)
    if gap < 50:
        raise ValueError('Footer too wide')
    for i,(label,color) in enumerate(groups):
        if i:
            d.line([pt(x+gap/2,18),pt(x+gap/2,40)],fill=(66,91,113),width=S)
            x += gap
        x = text(d,x,38,label,face,color,LIMIT)
    return footer.resize((LIMIT,H-FOOT),Image.Resampling.LANCZOS)


def build(illustrations=False):
    values = None if illustrations else metrics()
    sheet = Image.new('RGB', (W,H), BG)
    sheet.paste(header(), (MARGIN,0))
    for i, (source, label, accent) in enumerate(GALLERY):
        x = MARGIN + (i%3)*(TW+GAP)
        y = TOP + (i//3)*(TH+LABEL+ROW_GAP)
        with Image.open(source) as im:
            if im.size != (1920,1080):
                raise ValueError(f'Unexpected framing for {source.name}')
            thumb = im.convert('RGB').resize((TW,TH),Image.Resampling.LANCZOS)
        thumb = thumb.filter(ImageFilter.UnsharpMask(radius=.65,percent=38,threshold=4))
        sheet.paste(thumb,(x,y))
        sheet.paste(caption(i+1,label,accent),(x,y+TH))
    sheet.paste(footer(values),(MARGIN,FOOT))
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    sheet.save(OUTPUT)
    print(f'{OUTPUT}  {W} × {H}')
    if values:
        print(f'{values[0]}/{values[1]} hits, {values[3]} wrong IDs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--illustrations', action='store_true',
                        help='Compose saved illustrations without publishing sequence metrics')
    build(parser.parse_args().illustrations)
