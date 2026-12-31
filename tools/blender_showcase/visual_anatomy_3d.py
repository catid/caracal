"""Explode one genuine GRID print, render in Blender, then typeset with Pillow.

From the project root with TMPDIR, XDG_CACHE_HOME and XDG_CONFIG_HOME set locally:
CUDA_VISIBLE_DEVICES="" HIP_VISIBLE_DEVICES="" taskset -c 76-91 blender -b -noaudio --factory-startup -P scenes/visual_anatomy_3d.py

Append -- --proof for a low-sample proof. To typeset an existing plate again,
run python3 scenes/visual_anatomy_3d.py --annotate [--proof].
"""
from array import array
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
PROOF = '--proof' in sys.argv
OUT = ROOT / 'renders' / 'stills'
if PROOF:
    OUT /= 'proof'
NAME = '07_caracal_visual_anatomy_3d'
PLATE = OUT / 'raw' / (NAME + '.png')
META = PLATE.with_suffix('.json')
ART = ROOT / 'textures' / 'caracal_grid_id93.png'
W, H = 1920, 1080
PITCH = .40 / 11
MID, TOP = .24, .48
SIGNS = (-1, 1)
CYAN, MINT, HONEY = (.015, .68, 1), (.006, 1, .35), (1, .39, .018)

if '--annotate' not in sys.argv:
    import bpy
    from bpy_extras.object_utils import world_to_camera_view
    from mathutils import Vector
    sys.path.insert(0, str(ROOT / 'scenes'))
    import common as c
    from common import box, cylinder, path, mat_anodized_metal as material, mat_emissive


def read_payload():
    """Raster origin is top left. Blender image pixels start at bottom left."""
    img = bpy.data.images.load(str(ART), check_existing=True)
    width, height = img.size
    if width != height or width % 44:
        raise ValueError('Expected 11 cells of 4 × 4 microcells per side')
    step = width // 44
    channels = img.channels
    # Acquire Blender's pixel buffer once for all 1,024 microcell reads.
    pixels = array('f', [0]) * (width * height * channels)
    img.pixels.foreach_get(pixels)
    # The 0.5 quiet zone and 1-cell border occupy six microcells on each side.
    def micro(x, y):
        u = (6 + x) * step + step // 2
        v = height - 1 - ((6 + y) * step + step // 2)
        return int(pixels[(v * width + u) * channels] > .5)

    bits = []
    for row in range(8):
        line = []
        for col in range(8):
            patch = [[micro(4*col+i, 4*row+j) for i in range(4)] for j in range(4)]
            core = {patch[j][i] for i in (1, 2) for j in (1, 2)}
            if len(core) != 1:
                raise ValueError(f'Inconsistent 2 × 2 core at {col}, {row}')
            bit = core.pop()  # caracal_ink 1 is exported as 236 DN, 0 as 14 DN.
            if sum(v == bit for strip in patch for v in strip) != 13:
                raise ValueError('Unexpected CSHC-16 weight')
            if [patch[j][i] for j in (0, 3) for i in (0, 3)] != [1, 0, 0, 1]:
                raise ValueError('Invalid saddle polarity')
            line.append(bit)
        bits.append(line)
    return bits


def sheet_xy(col, row):
    """Payload boundaries in cell units. Half-integers are tile centers."""
    return (col - 4) * PITCH, (4 - row) * PITCH


def bsdf(mat):
    return mat.node_tree.nodes['Principled BSDF']


def glass(name, tint, transmission, roughness, ior=1.48):
    mat = material(name, tint, roughness, 0)
    shader = bsdf(mat)
    shader.inputs['Transmission Weight'].default_value = transmission
    shader.inputs['IOR'].default_value = ior
    return mat


def lit(mat, color, strength):
    shader = bsdf(mat)
    shader.inputs['Emission Color'].default_value = (*color, 1)
    shader.inputs['Emission Strength'].default_value = strength
    mat.cycles.emission_sampling = 'NONE'
    return mat


def guide(name, color, intensity, tint=(1, 1, 1)):
    """Additive light in a transparent medium, including along grazing rays."""
    mat = mat_emissive(name, color, intensity)
    trans = c._node(mat, 'BsdfTransparent')
    trans.inputs['Color'].default_value = (*tint, 1)
    add = c._node(mat, 'AddShader')
    c._feed(mat, add.inputs[0], trans.outputs[0])
    c._feed(mat, add.inputs[1], mat.node_tree.nodes['Emission'].outputs[0])
    c._feed(mat, mat.node_tree.nodes['Material Output'].inputs['Surface'], add.outputs[0])
    return mat


def rail(name, half, z, radius, mat, xy=(0, 0), cut=.003):
    x, y = xy
    h, s = half, half - cut
    outline = [(-s,-h), (s,-h), (h,-s), (h,s), (s,h), (-s,h), (-h,s), (-h,-s)]
    return path(name, [(x+i, y+j, z) for i,j in outline], radius, mat, cyclic=True)


def stage(scene):
    # Anisotropic brushed slate. Evaluate both axes in metres to keep the grid
    # registered to the assembly even in the distance.
    slate = material('Stage | blackened slate', (.006, .014, .028), .54, .25)
    shader = bsdf(slate)
    shader.inputs['Specular IOR Level'].default_value = .13
    shader.inputs['Anisotropic'].default_value = .34
    pos = c._node(slate, 'NewGeometry').outputs['Position']
    grain = c._node(slate, 'VectorMath', operation='MULTIPLY')
    c._feed(slate, grain.inputs[0], pos)
    grain.inputs[1].default_value = (48, 3300, 1)
    c._bump(slate, shader, c._noise(slate, grain.outputs[0], 1, 2), .000027, .28)
    axes = c._node(slate, 'SeparateXYZ')
    c._feed(slate, axes.inputs[0], pos)
    d = [c._math(slate, 'PINGPONG', a, .025) for a in axes.outputs[:2]]
    lines = c._ramp(slate, c._math(slate, 'MINIMUM', *d), [(0, 1), (.00055, 0)])
    radius = c._node(slate, 'VectorMath', operation='LENGTH')
    c._feed(slate, radius.inputs[0], pos)
    fade = c._ramp(slate, radius.outputs['Value'], [(.28, .024), (.68, .011), (1.6, 0)])
    shader.inputs['Emission Color'].default_value = (*CYAN, 1)
    c._feed(slate, shader.inputs['Emission Strength'], c._math(slate, 'MULTIPLY', lines, fade))
    box('Stage | 50 mm pitch', (12, 12, .02), (0, 0, -.06), slate)

    scene.world.use_nodes = True
    env = scene.world.node_tree.nodes['Background']
    env.inputs[0].default_value = (.18, .29, .50, 1)
    env.inputs[1].default_value = .18
    az, el = map(math.radians, (38, 26.5))
    front = Vector((math.sin(az), -math.cos(az), 0))
    right = Vector((math.cos(az), math.sin(az), 0))
    aim = Vector((0, 0, MID))
    camera = scene.camera = c.place('85 mm | section view', bpy.data.cameras.new('Telephoto'),
                                   aim + 4.05*(math.cos(el)*front + math.sin(el)*c.Z_AXIS))
    c.set_pinhole_camera(camera, W, H, 85.0)
    c.look_at(camera, aim)
    camera.data.shift_x = .145
    camera.data.shift_y = .015

    def softbox(name, x, y, z, width, height, energy, color):
        lamp = bpy.data.lights.new(name, 'AREA')
        lamp.shape = 'RECTANGLE'
        lamp.size, lamp.size_y = width, height
        lamp.energy, lamp.color = energy, color
        obj = c.place(name, lamp, x*right + y*front + z*c.Z_AXIS)
        c.look_at(obj, aim)

    softbox('Key | silk', -.14, .50, 1.46, 1.28, .92, 32, (.90, .95, 1))
    softbox('Left | ice', -.65, -.36, .47, .24, .81, 6, (.04, .56, 1))
    softbox('Right | tungsten', .78, -.39, .41, .19, .79, 6, (1, .46, .12))

    # Strip cards in the reflection of the polished glass. Keep the key and
    # both rim lights responsible for all direct illumination.
    for x, width, color, strength in [(-.245, .098, (.33,.77,1), 1.18),
                                      (-.182, .008, (.68,.89,1), 1.2),
                                      (.260, .096, (1,.64,.23), .98)]:
        corners = [(x+u+.52*(z-.71))*right - .8*front + z*c.Z_AXIS
                   for u,z in [(-width/2,.44),(width/2,.44),(width/2,1),(-width/2,1)]]
        m = mat_emissive('Strip', color, strength)
        card = c.mesh('Reflection | strip', corners, [(0,1,2,3)], m)
        uv = card.data.uv_layers.new()
        for loop, pos in zip(uv.data, [(0,0),(1,0),(1,1),(0,1)]):
            loop.uv = pos
        uvx = c._node(m, 'SeparateXYZ')
        c._feed(m, uvx.inputs[0], c._node(m, 'TexCoord').outputs['UV'])
        falloff = c._ramp(m, uvx.outputs[0], [(0, .02), (.75, strength), (1, .06)])
        c._feed(m, m.node_tree.nodes['Emission'].inputs['Strength'], falloff)
        card.visible_camera = card.visible_diffuse = card.visible_shadow = False
        card.visible_transmission = False


def print_layer():
    plate = c.make_marker_plate('GRID 93', ART, .40, plate_thick=.012, border_margin=.020)
    for child in plate.children:
        if child.name.startswith(('Hex bolt','Hex drive','Washer')):
            child.scale.x = child.scale.y = 1.14
            if child.name.startswith('Washer'):
                lit(child.active_material, (.63,.76,.93), .28)
    # Complete the 0.4 mm bed up to the actual UV plane.
    stock = material('Print | stock', (.77, .8, .82), .69, .0)
    box('Print | carrier', (.40, .40, .00038), (0, 0, -.00021), stock, bevel=.00009)
    alloy = material('Deck | skimmed bevel', (.44, .56, .69), .23, .86)
    rail('Deck | milled reveal', .220, -.0089, .00057, alloy, cut=.0012)
    rail('Deck | chamfer', .2014, -.00025, .00053, alloy, cut=.001)
    lip = lit(material('Deck | diamond cut', (.52,.64,.79), .29,.8), (.27,.42,.6), .45)
    rail('Deck | polished lip', .220, -.0027, .00077, lip, cut=.0012)
    rim = mat_emissive('Deck | cool edge', (.29, .52, .78), .57)
    rail('Deck | edge', .218, -.00033, .00034, rim, cut=.0038)
    recess = material('Deck | bolt recess', (.003, .009, .015), .36, .4)
    for i in SIGNS:
        for j in SIGNS:
            cylinder('Turned recess', .008, .00015, (i*.21, j*.21, -.00031), recess, bevel=.00005)


def coarse_layer(bits):
    sapphire = glass('Smoked sapphire', (.28, .51, .68), .78, .06)
    box('02 | sapphire', (.42, .42, .008), (0, 0, MID), sapphire, bevel=.002)
    rail('02 | light guide', .2098, MID, .00091, mat_emissive('Ice fiber', CYAN, 1.7))
    rail('02 | inner edge', .201, MID+.0041, .00045, mat_emissive('Ice edge', CYAN, .75))
    tile = lit(glass('01 | cast acrylic', (.07, .60, .92), .65, .09),
               (.012, .51, 1), .47)
    face = lit(glass('01 | frost', (.29, .79, 1), .36, .21), (.38, .90, 1), .81)
    dark = material('00 | smoky quartz', (.009, .024, .047), .22, .41)
    bsdf(dark).inputs['Coat Weight'].default_value = .36
    for j, row in enumerate(bits):
        for i, bit in enumerate(row):
            height = .010 if bit else .003
            side = PITCH - .0028
            xy = sheet_xy(i+.5, j+.5)
            obj = box(f'Payload {j},{i} | {bit}', (side, side, height),
                      (*xy, MID+.004+height/2), tile if bit else dark, bevel=.0013)
            if bit:
                obj.data.materials.append(face)
                obj.data.polygons[1].material_index = 1
    rail('Payload | seating', 4*PITCH+.001, MID+.004, .00056,
         mat_emissive('Etched cradle', CYAN, .39), cut=.001)


def fine_layer():
    crystal = glass('AR crystal', (.69, .92, .91), .995, .035, 1.46)
    box('03 | crystal', (.42, .42, .006), (0, 0, TOP), crystal, bevel=.0017)
    rail('03 | polished edge', .2088, TOP+.002, .00074, mat_emissive('Crystal edge', (.38, 1, .86), 1.21))
    rail('03 | lower edge', .2096, TOP-.0015, .00044, mat_emissive('Crystal line', MINT, .52))
    etch = mat_emissive('Etch | fine', MINT, .38)
    z = TOP+.0032
    for i in range(9):
        for p, q in [((0,i),(8,i)), ((i,0),(i,8))]:
            c.tube('Saddle | etched line', (*sheet_xy(*p), z), (*sheet_xy(*q), z), .00044, etch)

    # A single extruded, concave cross per junction. Arms follow the two
    # printed cell boundaries, foreshortened into Xs in this view.
    stem = lit(material('Saddle | emerald', (.006,.14,.068), .2, .42), MINT, .14)
    cap = mat_emissive('Saddle | luminous facet', (.027, 1, .20), 2.15)
    l, r = .0104, .00195
    cross = [(-r,-l), (r,-l), (r,-r), (l,-r), (l,r), (r,r),
             (r,l), (-r,l), (-r,r), (-l,r), (-l,-r), (-r,-r)]
    for j in range(1, 8):
        for i in range(1, 8):
            obj = c.prism(f'Saddle {j},{i}', cross, .008,
                          (*sheet_xy(i,j), TOP+.007), stem, bevel=.00055)
            obj.data.materials.append(cap)
            obj.data.polygons[1].material_index = 1


def local_window():
    # Cells 2..5, inclusive (zero-based). Leave room for all five Xs along
    # each edge. The amber plumb lines register the exact four window corners.
    half = 2*PITCH
    gold = lit(material('Bezel | gold', (1,.37,.017), .2, .74), HONEY, .64)
    hot = mat_emissive('Bezel | gold fiber', (1,.44,.016), 2.03)
    shade = guide('Amber | window', HONEY, .043)
    absorb = c._node(shade, 'VolumeAbsorption')
    absorb.inputs['Color'].default_value = (1, .70, .10, 1)
    absorb.inputs['Density'].default_value = 63
    c._feed(shade, shade.node_tree.nodes['Material Output'].inputs['Volume'], absorb.outputs[0])
    box('Window | amber volume', (2*half, 2*half, .004), (0,0,TOP+.0053), shade)
    rail('Window | boundary', half, TOP+.004, .0007, hot, cut=.0008)
    rim = half+.016
    for sign in SIGNS:
        for x, y in [(sign, 0), (0, sign)]:
            size = (.004, 2*rim+.004, .005) if x else (2*rim-.004, .004, .005)
            box('Window | raised bezel', size, (x*rim, y*rim, TOP+.0056), gold, bevel=.00069)
    rail('Window | hot edge', rim, TOP+.008, .00112, hot)
    rays = guide('Window | rays', (1, .42, .025), .43, (1, .91, .77))
    for i in SIGNS:
        for j in SIGNS:
            xy = sheet_xy(4+2*i, 4+2*j)
            c.tube('Window | registration', (*xy, .0003), (*xy, TOP+.003), .00052, rays)
            cylinder('Window | terminus', .0018, .0006, (*xy, .00035), hot)
            path('Window | corner key', [(i*(rim-.017), j*rim, TOP+.009),
                                         (i*rim, j*rim, TOP+.009),
                                         (i*rim, j*(rim-.017), TOP+.009)], .00183, hot)


def registration():
    beam = guide('Plumb | cyan', CYAN, .43, (.76,.93,1))
    socket = mat_emissive('Plumb | pickup', (.17,.92,1), 2)
    for i in SIGNS:
        for j in SIGNS:
            x, y = i*.204, j*.204
            c.tube('Plumb | shaft', (x,y,.001), (x,y,TOP+.003), .00061, beam)
            for z in (.0004, MID+.004, TOP+.003):
                cylinder('Plumb | terminal', .0026, .0007, (x,y,z), socket)
    # Engraved quarter-cell graduations on the clear margins.
    marks = mat_emissive('Scale | platinum', (.48,.79,.91), .94)
    for z in (TOP+.0031, MID+.0041):
        for sign in SIGNS:
            for i in range(-16, 17):
                t = i*PITCH/4
                length = .010 if i % 4 == 0 else .0036
                p = sign*(.191-length/2)
                for x, y, w, h in [(p,t,length,.00085), (t,p,.00085,length)]:
                    box('Scale | 1 microcell', (w,h,.00015), (x,y,z), marks)


def render():
    if os.getenv('CUDA_VISIBLE_DEVICES') != '' or os.getenv('HIP_VISIBLE_DEVICES') != '':
        raise RuntimeError('GPU visibility must be disabled')
    if os.sched_getaffinity(0) != set(range(76, 92)):
        raise RuntimeError('Expected CPU affinity 76-91')
    scene = bpy.context.scene
    bpy.ops.object.select_all(action='SELECT')
    bpy.ops.object.delete()
    c.setup_cycles_cpu(scene, W, H, samples=8 if PROOF else 64, exposure=-.45, max_bounces=9)
    scene.cycles.transmission_bounces = 7
    scene.cycles.transparent_max_bounces = 16
    scene.cycles.caustics_refractive = scene.cycles.caustics_reflective = False
    scene.cycles.seed = 93
    stage(scene)
    bits = read_payload()
    print_layer()
    # Let the studio key reach the print through both illustrative layers.
    hardware = set(scene.objects)
    coarse_layer(bits)
    fine_layer()
    local_window()
    registration()
    for obj in set(scene.objects) - hardware:
        obj.visible_shadow = False
    bpy.context.view_layer.update()

    def project(p):
        v = world_to_camera_view(scene, scene.camera, Vector(p))
        return [v.x*W, (1-v.y)*H]

    targets = {}
    for key, xyz in [('fine', (.204,.204,TOP+.00335)), ('coarse', (.204,.204,MID+.00435)),
                     ('print', (.21,.21,.002888))]:
        targets[key] = dict(xyz_m=xyz, uv_px=project(xyz))
    beacons = [o for o in scene.objects if o.name.startswith('Saddle ') and ',' in o.name]
    tiles = [o for o in scene.objects if o.name.startswith('Payload ') and ',' in o.name]
    info = dict(texture=str(ART.relative_to(ROOT)), bits_top_down=bits,
                count_ones=sum(map(sum, bits)), pitch_m=PITCH, window_cells=[2, 5],
                tiles=len(tiles), saddles=len(beacons),
                resolution=[W,H], lens_mm=scene.camera.data.lens, samples=scene.cycles.samples,
                device=scene.cycles.device, threads=scene.render.threads, denoiser=scene.cycles.denoiser,
                camera_to_world=[list(row) for row in scene.camera.matrix_world],
                sensor_width_mm=scene.camera.data.sensor_width,
                shift=[scene.camera.data.shift_x,scene.camera.data.shift_y],
                origin='top left, pixels', targets=targets,
                print_corners_px=[project((x*.20,y*.20,0))
                                  for x,y in [(-1,1),(1,1),(1,-1),(-1,-1)]],
                tile_centers_px=[project((*sheet_xy(i+.5,j+.5),MID+.004+(.010 if bit else .003)))
                                 for j,row in enumerate(bits) for i,bit in enumerate(row)],
                saddle_centers_px=[project((*sheet_xy(i,j),TOP+.011))
                                   for j in range(1,8) for i in range(1,8)],
                left_edges=[project((-h,-h,z)) for h,z in [(.21,TOP),(.21,MID),(.22,0)]])
    if info['tiles'] != 64 or info['saddles'] != 49:
        raise ValueError(info)
    PLATE.parent.mkdir(parents=True, exist_ok=True)
    scene.render.filepath = str(PLATE)
    start = time.perf_counter()
    bpy.ops.render.render(write_still=True)
    info['render_s'] = round(time.perf_counter()-start, 3)
    META.write_text(json.dumps(info, indent=2) + '\n')
    print(NAME, info['render_s'], 's', targets, flush=True)


GREEN, BLUE, SILVER = (75, 250, 177), (76, 219, 255), (219, 231, 246)
AMBER, WHITE, BODY = (255, 191, 76), (247, 251, 255), (214, 228, 241)
CARDS = [
    ('fine', GREEN, 'LAYER 3 · FINE 49-SADDLE X-MESH & 4×4 WINDOW', [
        '49 data-independent CSHC-16 X-crossings (sub-px pose)',
        'Amber 4×4 local sync window: 50 signed states, d_sync=4',
        '200/200 on 0-corner crops · Zero outer border needed']),
    ('coarse', BLUE, 'LAYER 2 · COARSE 8×8 WALSH COSET PLANE', [
        'Optical PSF blur integrates 13/16 microcells per cell',
        'd = 24 across rotations · D4 × {±1} 3,664-ID orbit',
        '0.20 µs AVX-512BW / 2.23 µs ARM64 NEON 8 KiB FWHT']),
    ('print', SILVER, 'LAYER 1 · PHYSICAL 11×11 CSHC-16 PRINT', [
        'Real libcaracal caracal_ink(CARACAL_GRID, ID=93)',
        '1-cell border + 0.5-cell quiet zone · Zero nesting',
        'Continuous 15.0 m → 0.18 m lock on ONE single tag']),
]


def bloom(plate, corners):
    """Scatter saturated highlights above the deck. Preserve every print pixel."""
    from PIL import Image, ImageChops, ImageFilter, ImageOps
    r, g, b = plate.split()
    peak = ImageChops.lighter(ImageChops.lighter(r, g), b)
    low = ImageChops.darker(ImageChops.darker(r, g), b)
    chroma = ImageChops.subtract(peak, low)
    mask = ImageChops.multiply(peak.point(lambda x: max(0, (x-140)*2.65)),
                               chroma.point(lambda x: max(0, (x-20)*1.9)))
    light = Image.composite(plate, Image.new('RGB', plate.size), mask)
    lit_plate = plate
    for radius, weight in [(3, .37), (11, .42), (32, .31)]:
        mist = light.filter(ImageFilter.GaussianBlur(radius)).point(lambda x: x*weight)
        lit_plate = ImageChops.screen(lit_plate, mist)
    stop = math.floor(min(y for x,y in corners)) - 6
    mask = Image.new('L', plate.size)
    mask.paste(255, (0,0,W,stop-50))
    mask.paste(ImageOps.invert(Image.linear_gradient('L')).resize((W,50)), (0,stop-50))
    return Image.composite(lit_plate, plate, mask)


def annotate():
    from PIL import Image, ImageDraw, ImageFilter, ImageFont, ImageOps
    info = json.loads(META.read_text())
    with Image.open(PLATE) as raw:
        if raw.size != (W,H) or list(raw.size) != info['resolution']:
            raise ValueError('Projection and image size disagree')
        plate = raw.convert('RGB')
        base = bloom(plate, info['print_corners_px']).convert('RGBA')
    # Reduce the overlay only. Never resample the original path tracing plate.
    s = 3
    vectors = Image.new('RGBA', (s*W,s*H))
    draw = ImageDraw.Draw(vectors)
    glow = Image.new('RGBA', base.size)
    lights = ImageDraw.Draw(glow)

    def pt(*coords):
        return tuple(round(v*s) for v in coords)

    def stroke(points, color, w=1):
        draw.line([pt(*p) for p in points], fill=color, width=round(s*w), joint='curve')

    def line_text(x, y, runs, size, bold=False, limit=1865, mono=False):
        if mono:
            fname = '/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf'
        else:
            weight = 'Bold' if bold else 'Regular'
            fname = f'/usr/share/fonts/opentype/urw-base35/NimbusSans-{weight}.otf'
        font = ImageFont.truetype(fname, round(s*size))
        for text, color in runs:
            draw.text(pt(x,y), text, fill=color, font=font, anchor='ls')
            x += font.getlength(text)/s
        if x > limit:
            raise ValueError(f'Line overflow ({x} > {limit} px): {runs}')

    def panel(y, height, accent, badge=False):
        # Frosted backing with a cool upper bevel and a tinted hairline.
        x, width = 1200, 665
        bounds = pt(x, y, x+width, y+height)
        alpha = Image.new('L', (width*s,height*s))
        ImageDraw.Draw(alpha).rounded_rectangle((0,0,width*s-1,height*s-1), 16*s, fill=255)
        alpha = alpha.resize((width,height), Image.Resampling.LANCZOS)
        shadow = Image.new('L', base.size)
        shadow.paste(alpha, (x,y+9))
        base.paste((0,4,10,255), mask=shadow.filter(ImageFilter.GaussianBlur(15)).point(lambda p:p*.58))
        blurred = base.crop((x,y,x+width,y+height)).filter(ImageFilter.GaussianBlur(18))
        high = tuple(int(d+.064*v) for d,v in zip((18,30,44), accent))
        gradient = ImageOps.colorize(Image.linear_gradient('L'), high, (10,20,34))
        tint = gradient.resize((width,height)).convert('RGBA')
        base.paste(Image.blend(blurred,tint,.82), (x,y), alpha)
        draw.rounded_rectangle(bounds, 16*s, outline=(*accent,190 if badge else 104),
                               width=5 if badge else 4)

    # Three stacked outlines echo the physical assembly.
    for j, color in enumerate((SILVER, BLUE, GREEN)):
        y = 85 - j*17
        stroke([(57,y),(89,y+15),(121,y)], color, 3.4)
    stroke([(57,51),(89,36),(121,51)], GREEN, 3.4)
    stroke([(78,51),(89,46),(100,51),(89,56),(78,51)], AMBER, 2.5)
    line_text(149, 65, [('CARACAL_GRID ', WHITE), ('(#93)', BLUE),
                        (' — 3D ARCHITECTURAL ANATOMY', WHITE)], 42, True)
    line_text(150, 105, [('One Un-Nested Print · Unified Far Coarse FWHT + Close 49-Saddle 4×4 Window Lock',
                          (180,205,228))], 26)

    # Elevation ticks reference the left edge of each physical layer.
    levels = info['left_edges']
    stroke([(174,levels[0][1]),(174,levels[-1][1])], (152,194,223,92), 1)
    for i, (x,y) in enumerate(levels):
        color = CARDS[i][1]
        stroke([(166,y),(200,y)], color, 1.5)
        stroke([(200,y),(x-15,y)], (*color,99))
        stroke([(170,y+5),(178,y-5)], color, 1.5)
        line_text(62, y+6, [(f'{(2-i)*240:3} mm', color)], 18, mono=True)
        if i < 2:
            for k in range(1,12):
                v = y + k*(levels[i+1][1]-y)/12
                stroke([(174,v),(185 if k%3==0 else 180,v)], (156,194,218,115))

    previous = 115
    for key, accent, title, rows in CARDS:
        u, v = info['targets'][key]['uv_px']
        top = round(v)-108
        if not 960 < u < 1170 or top < previous+20:
            raise ValueError('Insufficient clearance for a horizontal leader')
        panel(top, 216, accent)
        previous = top+216
        stroke([(u,v),(1200,v)], (*accent,225), 1.6)
        stroke([(1200,v-22),(1200,v+22)], accent, 4)
        lights.ellipse((u-10,v-10,u+10,v+10), fill=(*accent,178))
        lights.line((1200,v-21,1200,v+21), fill=(*accent,148), width=6)
        draw.ellipse(pt(u-10,v-10,u+10,v+10), fill=(5,16,26,222), outline=accent, width=5)
        draw.ellipse(pt(u-5,v-5,u+5,v+5), fill=accent)
        draw.ellipse(pt(u-2,v-2,u+2,v+2), fill=WHITE)

        label, heading = title.split(' · ')
        runs = [(label+' · ', accent), (heading, WHITE)]
        if key == 'fine':
            runs = [runs[0], (heading.removesuffix('4×4 WINDOW'), WHITE), ('4×4 WINDOW', AMBER)]
        line_text(1230, top+46, runs, 24, True, limit=1840)
        stroke([(1230,top+69),(1835,top+69)], (*accent,72))
        for idx, text in enumerate(rows):
            runs = [(text, BODY)]
            if key == 'fine' and idx == 1:
                part, rest = text.split(': ')
                runs = [(part+': ', AMBER), (rest, BODY)]
            line_text(1230, top+107+idx*40, runs, 23, limit=1840)

    if previous > 921:
        raise ValueError('Print callout overlaps certification')
    panel(939, 105, GREEN, badge=True)
    shield = [(1252,963),(1276,972),(1275,991),(1272,1002),(1265,1011),
              (1252,1020),(1239,1011),(1232,1002),(1229,991),(1228,972),(1252,963)]
    draw.polygon([pt(*xy) for xy in shield], fill=(*GREEN,32))
    stroke(shield, GREEN, 2.9)
    stroke([(1240,990),(1249,999),(1265,981)], GREEN, 3.8)
    line_text(1301, 970, [('VTC MARGIN CERTIFIED', GREEN)], 22, True)
    line_text(1301, 998, [('· ', GREEN), ('0 / 120,000 H0 FALSE ACCEPTS (8.70B NULL PX)', WHITE)], 19, True)
    line_text(1301, 1024, [('· ', GREEN), ('0 WRONG IDS IN 65,400 TRIALS', WHITE)], 19, True)

    base.alpha_composite(glow.filter(ImageFilter.GaussianBlur(9)))
    base.alpha_composite(vectors.resize(base.size, Image.Resampling.LANCZOS))
    # The base bolt is close to the paper. Clip even the soft tail of its
    # callout halo at the projected print, including antialiased edge pixels.
    keep = Image.new('L', base.size)
    ImageDraw.Draw(keep).polygon([tuple(p) for p in info['print_corners_px']], fill=255)
    final = base.convert('RGB')
    final.paste(plate, mask=keep.filter(ImageFilter.MaxFilter(5)))
    final.save(OUT / (NAME+'.png'))
    print('Annotated', OUT / (NAME+'.png'))


if __name__ == '__main__':
    if '--annotate' in sys.argv:
        annotate()
    else:
        render()
        # Blender's bundled Python has no Pillow. Use the host interpreter
        # only for this post-pass, with the same file and CPU affinity.
        subprocess.run(['/usr/bin/python3', str(Path(__file__).resolve()), '--annotate']
                       + (['--proof'] if PROOF else []), check=True)
