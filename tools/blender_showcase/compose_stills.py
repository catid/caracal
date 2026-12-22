#!/usr/bin/env python3
"""Verify Standard renders with the original CLI, then compose the AgX plates.

python3 scenes/compose_stills.py [--scene 1..6|all] [--proof]
The original CLI HUD is archived in logs/stills-hud. The small PIP
reflows its telemetry outside the sensor area using those same detections,
so even the first row of calibration targets remains visible.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys

from PIL import Image, ImageDraw, ImageFont, ImageFilter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'tools'))
import annotate_hud as hud

OUT = ROOT/'renders'/'stills'
CYAN, GREEN, GOLD, VIOLET = (59,218,255),(73,246,166),(255,187,69),(193,148,255)
WHITE, PALE = (249,252,255),(206,222,235)
CARDS = [
    ('far',42,CYAN,'CARACAL_FAR — EXTREME GRAZING TILT & LONG RANGE',
     '12×12 Solid 8×8 Walsh Coset (d = 24)  ·  200/200 @ 82° Tilt (vs 36h11 163/200)  ·  0.20 µs AVX-512BW FWHT'),
    ('grid',93,GREEN,'CARACAL_GRID — ZERO-CORNER OCCLUSION LOCK',
     '11×11 CSHC-16 (49 Fixed Interior X-Saddles)  ·  200/200 on 0-Corner Crops  ·  Any 4×4 Interior Window Locks 6-DoF'),
    ('array16',7,GREEN,'CARACAL_ARRAY16 — FRAMELESS CLOSE-UP TRACKING',
     '16×16 Borderless 64×64 Microgrid (225 X-Saddles)  ·  Zero Frame Needed  ·  198–200/200 (2.0 m → 0.16 m)'),
    ('dpm',17,GOLD,'CARACAL_DPM — POLARITY-INVARIANT BRUSHED METAL',
     'D4 × {±1} 16-State Signed Orbit (3,664 IDs, d = 24)  ·  600/600 on Inverted Metal (AprilTag / Legacy: 0/600)'),
    ('board',None,GREEN,'CARACAL_CAL — 158° FISHEYE MULTI-CAMERA CALIBRATION',
     'C2 Seam-Linear Local X-Saddles (588 Crossings)  ·  80.3% Outer-20% 170° Recall (2.5× ChArUco)  ·  0 Wrong Labels'),
    ('far',77,VIOLET,'KNOWN-ERASURE LOGO MASK — SOFT ML PUNCTURED DECODE',
     'erasure_mask = 0x00003c3c3c3c0000 (16-Cell Cutout)  ·  Residual Cyclic d = 12  ·  180/180 Even at 82° Tilt')
]


def font(size,mono=False):
    return ImageFont.truetype(hud.FONT_MONO_BOLD if mono else hud.FONT_SANS_BOLD,size)


def within(rect,box):
    x,y,u,v = rect
    return x>=box[0] and y>=box[1] and u<=box[2] and v<=box[3]


def separate(a,b,pad=0):
    return (a[2]+pad<=b[0] or b[2]+pad<=a[0] or a[3]+pad<=b[1] or b[3]+pad<=a[1])


def write(draw,text,rect,color,size,mono=False,right=False):
    x,y,u,v = rect
    for px in range(size,11,-1):
        f = font(px,mono)
        l,t,r,b = draw.textbbox((0,0),text,font=f)
        if r-l<=u-x and b-t<=v-y:
            break
    origin = (u-r if right else x-l,(y+v-t-b)//2)
    bounds = draw.textbbox(origin,text,font=f)
    if not within(bounds,rect):
        raise ValueError((text,bounds,rect))
    draw.text(origin,text,font=f,fill=color)
    return bounds


def detect(i,data,out):
    profile,expected = CARDS[i-1][:2]
    path = out/'standard'/f'{i:02d}_standard.png'
    meta_file = out/'detections'/f'{i:02d}.json'
    # The stock CLI card assumes any board is the drone landing pad. Keep
    # that diagnostic in the logs and lay out the actual CAL metrics below.
    archive = ROOT/'logs'/'stills-hud'/out.name
    archive.mkdir(parents=True,exist_ok=True)
    command = [sys.executable,str(ROOT/'tools'/'annotate_hud.py'),'hud','--image',str(path),
               '--out',str(archive/f'{i:02d}.png'),'--save-json',str(meta_file),
               '--profile',profile,'--side-m',str(data['side_m']),
               '--fx',str(data['fx']),'--fy',str(data['fy'])]
    if i==5:
        command += ['--board-json',str(ROOT/'textures'/'cal_board_meta.json'),
                    '--mode-label','MULTI-TILE PINHOLE VIEW']
    if i==6:
        command += ['--erasure-mask','0x00003c3c3c3c0000']
    subprocess.run(command,check=True)
    meta = json.loads(meta_file.read_text())
    dets = meta['detections']
    ids = sorted(d['id'] for d in dets)
    total = sum(d['mesh_count'] for d in dets)
    if not dets or not all(d['pose_valid'] for d in dets):
        raise ValueError('No valid pose')
    first = dets[0]
    vc = first['visible_outer_corners']
    mode = hud.classify_mode(meta)[0]
    if i==5:
        if (ids!=list(range(2100,2112)) or total<300 or not meta['board_pose']['valid']):
            raise ValueError(f'Incomplete board {ids}, {total} saddles')
        mode = f'MULTI-TILE GRID LOCK ({len(ids)} TILES, {total} SADDLES)'
    elif ids!=[expected]:
        raise ValueError(f'Unexpected IDs {ids}')
    if i==1 and not (75<=data['standard']['tilt_deg']<=79 and first['range_m']>=10):
        raise ValueError('FAR range or angle')
    if i==2 and not (vc==0 and all(data['corner_blockers']) and total>=16
                     and data['standard']['location_m']==data['beauty']['location_m']
                     and data['standard']['rotation']==data['beauty']['rotation']):
        raise ValueError(f'GRID occlusion failed, vc={vc}, saddles={total}')
    if i==3 and (vc or not total):
        raise ValueError('Missing zero-corner ARRAY16 lock')
    if i==4 and not first['dpm']['inverted']:
        raise ValueError('DPM polarity')
    if i==6 and (meta['erasure_mask_u64']!=0x00003c3c3c3c0000 or meta['erasure_punctured_cells']!=16):
        raise ValueError('Erasure mask')
    image = Image.open(path).convert('RGB')
    if list(image.size)!=data['standard_size'] or meta['camera']['fx']!=data['fx']:
        raise ValueError('Inconsistent sensor calibration')
    row = dict(scene=i,file=data['name']+'.png',id=ids if i==5 else ids[0],lock_mode=mode,
               mesh_count=total,vtc_bits=max(d['vtc_bits'] for d in dets),
               vc=vc if i!=5 else [d['visible_outer_corners'] for d in dets],
               elapsed_ms=meta['elapsed_ms'],render_s=round(data['standard_s']+data['beauty_s'],3),
               standard_file=str(path.relative_to(out)),detection_file=str(meta_file.relative_to(out)),
               pip_file=f'pip/{i:02d}_pip.png',raw_file='raw/'+data['name']+'.png',
               range_m=(meta['board_pose'] if i==5 else first)['range_m'],render=data)
    if i==5:
        row['vtc_bits_by_id'] = {str(d['id']): d['vtc_bits'] for d in dets}
        row['mesh_count_by_id'] = {str(d['id']): d['mesh_count'] for d in dets}
    if i==4:
        row['dpm'] = first['dpm']
    if i==6:
        row['erasure_mask'] = f"0x{meta['erasure_mask_u64']:016x}"
    if i==2:
        # Match the RGB coefficients in detect_frame.cpp::read_png_gray.
        row['standard_max_DN'] = image.convert('L',(77/256,150/256,29/256,0)).getextrema()[1]
        if row['standard_max_DN']>=246:
            raise ValueError(f"GRID exposure reached {row['standard_max_DN']} DN")
    return row,meta,image


def viewport(image,meta,i,accent):
    # Supersample the native HUD vectors at the inset display scale.
    W,H,S = 420,315,3
    width,height = W*S,H*S
    scale = width/image.width
    base = image.resize((width,height),Image.Resampling.LANCZOS).convert('RGBA')
    glow = Image.new('RGBA',base.size)
    vec = Image.new('RGBA',base.size)
    gd,d = ImageDraw.Draw(glow),ImageDraw.Draw(vec)
    for det in meta['detections']:
        p = det['corners']
        quad = [(x*scale,y*scale) for x,y in zip(p[::2],p[1::2])]
        for color,w in [((5,14,22,189),S*3),((*accent,233),S*2)]:
            d.line(quad+quad[:1],fill=color,width=w if i!=5 else w//2,joint='curve')
        if det['visible_outer_corners']:
            for x,y in quad:
                r = S*(3 if i!=5 else 1.6)
                d.ellipse((x-r,y-r,x+r,y+r),fill=accent,outline=(6,20,33),width=2)
        xy = det['mesh_xy']
        for x,y in zip(xy[::2],xy[1::2]):
            x,y = x*scale,y*scale
            r = S*(1.46 if i==5 else 2.8)
            gd.ellipse((x-2*r,y-2*r,x+2*r,y+2*r),fill=(20,255,94,205))
            d.ellipse((x-r,y-r,x+r,y+r),fill=(69,255,122),outline=(2,66,26),width=2)
    pose = meta['board_pose'] if i==5 else meta['detections'][0]
    cam = meta['camera']
    # Limit projected axes to ~46 inset pixels even on the 404 mm lens.
    axis_m = 46 * pose['translation'][2] / (cam['fx']*scale/S)
    hud.draw_pose_axes_2x(d,pose['rotation'],pose['translation'],cam['fx'],cam['fy'],
                          cam['cx'],cam['cy'],axis_m,
                          scale=scale,label_axes=False)
    base = Image.alpha_composite(base,glow.filter(ImageFilter.GaussianBlur(1.5*S)))
    return Image.alpha_composite(base,vec).resize((W,H),Image.Resampling.LANCZOS)


def pip(image,meta,row,accent):
    i = row['scene']
    p = Image.new('RGBA',(440,420))
    d = ImageDraw.Draw(p)
    d.rounded_rectangle((0,0,439,419),15,fill=(6,16,27,231),outline=(*accent,215),width=2)
    d.ellipse((18,17,27,26),fill=accent)
    write(d,'libcaracal',(37,8,177,35),WHITE,19)
    ident = f"ID  {row['id']}" if i!=5 else f"{len(row['id'])} TILES   /   PINHOLE"
    write(d,ident,(180,8,420,35),accent,16,True,True)
    p.alpha_composite(viewport(image,meta,i,accent),(10,43))
    mode = row['lock_mode'].split(' (')[0]
    if i==1:
        mode = f"FAR LOCK   /   {row['render']['standard']['tilt_deg']:.1f}° GRAZING"
    if i==4:
        mode = 'D4 × {±1}   /   INVERTED DPM LOCK'
    if i==6:
        mode = 'KNOWN-ERASURE LOGO LOCK'
    write(d,mode,(17,365,422,386),accent,17,True)
    metric = f"{row['vtc_bits']:.1f} bits"
    if i==5:
        detail = f"{row['mesh_count']} X-saddles   /   max VTC {metric}"
    elif i in (2,3):
        detail = f"{row['vc']}/4 corners   /   {row['mesh_count']} X-saddles   /   {metric}"
    else:
        extra = '16-cell puncture' if i==6 else f"{meta['detections'][0]['range_m']:.3f} m"
        detail = f"{extra}   /   VTC {metric}"
    write(d,detail,(17,390,422,409),PALE,14,True)
    return p


def overlay(base,card,xy):
    x,y = xy
    mask = Image.new('L',base.size)
    mask.paste(card.getchannel('A'),(x,y))
    shadow = Image.new('RGBA',base.size,(0,4,10,0))
    sh = Image.new('L',base.size)
    sh.paste(mask.filter(ImageFilter.GaussianBlur(16)).point(lambda v:v*.69),(0,9))
    shadow.putalpha(sh)
    base.alpha_composite(shadow)
    soft = base.crop((x,y,x+card.width,y+card.height)).filter(ImageFilter.GaussianBlur(11))
    base.paste(soft,xy,card.getchannel('A'))
    base.alpha_composite(card,xy)


def compose(i,out,proof):
    info, = (out/'raw').glob(f'{i:02d}_*.json')
    data = json.loads(info.read_text())
    row,meta,image = detect(i,data,out)
    accent,title,subtitle = CARDS[i-1][2:]
    plate = Image.open(info.with_suffix('.png')).convert('RGBA')
    if proof:
        plate = plate.resize((1920,1080),Image.Resampling.LANCZOS)
    if plate.size!=(1920,1080) or (not proof and not 48<=data['samples']<=56):
        raise ValueError(f"Unexpected render format {plate.size}, {data['samples']} spp")
    inset = pip(image,meta,row,accent)
    inset.save(out/'pip'/f'{i:02d}_pip.png')
    width = min(1808,max(round(font(20,True).getlength(subtitle))+65,
                         round(font(32).getlength(title))+159))
    if i==5:
        width = 1300  # Keep clear of the secondary cylinder's lower leading edge.
    banner = Image.new('RGBA',(width,115))
    d = ImageDraw.Draw(banner)
    d.rounded_rectangle((0,0,width-1,114),13,fill=(6,15,26,222),outline=(*accent,182),width=2)
    d.rounded_rectangle((0,16,5,98),2,fill=accent)
    write(d,f'{i:02d} /',(30,17,108,56),accent,32,True)
    write(d,title,(124,17,width-28,56),WHITE,32)
    write(d,subtitle,(30,67,width-28,94),PALE,20,True)
    bounds = data['hero_bounds']
    if not within(bounds,(0,0,1920,1080)):
        raise ValueError(f'Print exceeds frame {bounds}')
    for card,x,y in [(banner,42,924),(inset,1440,38)]:
        region = (x,y,x+card.width,y+card.height)
        if not separate(bounds,region,10):
            raise ValueError(f'Print {bounds} under card {region}')
        overlay(plate,card,(x,y))
    plate.convert('RGB').save(out/row['file'])
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--scene',choices=['all',*'123456'],default='all')
    ap.add_argument('--proof',action='store_true')
    args = ap.parse_args()
    out = OUT/'proof' if args.proof else OUT
    for sub in ('pip','detections'):
        (out/sub).mkdir(parents=True,exist_ok=True)
    rows,failed = [],[]
    for i in (range(1,7) if args.scene=='all' else [int(args.scene)]):
        try:
            rows.append(compose(i,out,args.proof))
        except (ValueError, OSError, AssertionError, subprocess.CalledProcessError) as e:
            failed.append(f'{i:02d} {type(e).__name__} {e}')
    print('Scene | ID         | Lock mode                                      | mesh_count | vtc_bits | Render s')
    for row in rows:
        ident = '2100..2111' if row['scene']==5 and len(row['id'])==12 else str(row['id'])
        print(f"{row['scene']:5} | {ident:10} | {row['lock_mode']:46} | {row['mesh_count']:10} | "
              f"{row['vtc_bits']:8.2f} | {row['render_s']:8.2f}")
    if failed:
        raise SystemExit('\n'.join(failed))
    dest = out/'stills_verification.json'
    if args.scene!='all' and dest.exists():
        rows.extend(r for r in json.loads(dest.read_text())['stills'] if r['scene']!=int(args.scene))
        rows.sort(key=lambda r:r['scene'])
    result = {'verified':len(rows),'stills':rows,
              'render_s_total':round(sum(r['render_s'] for r in rows),3),
              'notes': ['Render seconds include the AgX and Standard passes.',
                        'For CAL, mesh_count is the sum across tiles and vtc_bits is the maximum.',
                        'vc counts projected corners in the Standard frame. GRID also has four physical ray tests.',
                        'Benchmark figures in the captions are supplied copy, independent of these detections.']}
    dest.write_text(json.dumps(result,indent=2)+'\n')
    if len(rows)==6:
        sheet = Image.new('RGB',(1944,1652),(8,16,24))
        for i,row in enumerate(rows):
            with Image.open(out/row['file']) as im:
                sheet.paste(im.resize((960,540),Image.Resampling.LANCZOS),
                            (8+(i%2)*968,8+(i//2)*548))
        sheet.save(out/'overview.jpg',quality=95,subsampling=0)


if __name__=='__main__':
    main()
