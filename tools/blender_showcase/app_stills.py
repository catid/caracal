"""Six metre-scale Caracal application scenes for Blender 4.3.2.

From the repository root, set TMPDIR and XDG_CACHE_HOME to local scratch, then
CUDA_VISIBLE_DEVICES="" HIP_VISIBLE_DEVICES="" taskset -c 76-91 blender -b -noaudio --factory-startup -P scenes/app_stills.py -- --scene all --samples 48 --skip-existing
python3 scenes/compose_stills.py

--proof puts reduced beauty proofs and full-size detector views in a separate tree.
All cameras and lights are built once per pair. Only the illustrative FoV is
switched off for the optical view, which is rendered before the beauty.
"""
import argparse
import json
import math
import os
from pathlib import Path
import random
import sys
import time

import bpy
from mathutils import Vector, Quaternion
from bpy_extras.object_utils import world_to_camera_view

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scenes'))
import common as c
from common import box, prism, tube, cylinder, place, path, mesh, mat_anodized_metal as material

OUT = ROOT / 'renders' / 'stills'
D = math.radians
PI = math.pi
TAU = math.tau
SIGNS = (-1, 1)
NAMES = ['far_grazing_tilt', 'grid_zero_corner_occlusion', 'array16_frameless_closeup',
         'dpm_brushed_metal_glare', 'fisheye_calibration_rig', 'logo_erasure_mask']
PRINTS = ['far_id42', 'grid_id93', 'array16_id7', 'dpm_inverted_id17_albedo',
          'cal_board_grid', 'far_logo_erasure']
SIDES = [.45, .42, .50, .12, .32, .30]
WARM, COOL = (1, .61, .32), (.41, .74, 1)
CYAN = (.01, .71, 1)


def surface(m):
    return m.node_tree.nodes['Principled BSDF']


def brush(m, scale=7800, relief=0.000035):
    b = surface(m)
    b.inputs['Anisotropic'].default_value = .46
    vec = c._node(m, 'VectorMath', operation='MULTIPLY')
    c._feed(m, vec.inputs[0], c._node(m, 'TexCoord').outputs['Object'])
    vec.inputs[1].default_value = (scale/95, scale, scale)
    grain = c._noise(m, vec.outputs[0], 1.0, 1.8)
    c._bump(m, b, grain, relief, .33)
    return m


def stipple(m, scale, relief, strength=.32):
    xyz = c._node(m,'TexCoord').outputs['Object']
    c._bump(m,surface(m),c._noise(m,xyz,scale,2.4),relief,strength)
    return m


def palette():
    global black, rubber, iron, steel, bright, gold, alloy, pearl, blue, yellow, orange
    global led, ember, white, glass, graphite, font
    font = bpy.data.fonts.load('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf')
    black = stipple(material('Black oxide', (.011, .016, .023), .36, .57),920,.00016)
    rubber = stipple(material('Nitrile', (.009, .012, .017), .59, 0),730,.0005)
    iron = material('Gunmetal', (.075, .098, .13), .33, .78)
    graphite = brush(material('Brushed titanium', (.14, .175, .215), .35, .8))
    steel = material('Turned stainless', (.51, .59, .64), .24, .94)
    bright = material('Cut edge', (.81, .84, .89), .155, .96)
    gold = material('Gold plated contacts', (.95, .525, .125), .23, .91)
    alloy = brush(material('Satin aluminium', (.43, .49, .55), .39, .78))
    pearl = stipple(material('Powder coat', (.76, .81, .83), .32, .23),935,.00012)
    blue = material('Rack blue', (.012, .083, .315), .31, .42)
    yellow = stipple(material('Safety yellow', (.99, .56, .009), .39, .14),670,.00022)
    orange = material('Signal vermilion', (1, .115, .008), .31, .16)
    led = c.mat_emissive('Ready', CYAN, 5)
    ember = c.mat_emissive('Standby', (1, .16, .008), 5)
    white = c.mat_emissive('Diffuser', (.79, .9, 1), 5)
    glass = material('AR coated sapphire', (.006, .027, .059), .105, .56)
    surface(glass).inputs['Coat Weight'].default_value = 1.


def group(name, p, parent=None, yaw=0, vertical=False):
    o = place(name, None, p, parent)
    o.rotation_euler = (PI/2 if vertical else 0, 0, D(yaw))
    return o


def label(text, size, p, mat, parent=None, angle=0, vertical=False):
    f = bpy.data.curves.new('Silkscreen', 'FONT')
    f.font = font
    f.body = text
    f.align_x = f.align_y = 'CENTER'
    f.size = size
    f.space_character = 1.09
    o = place('Legend | '+text, f, p, parent, mat)
    o.rotation_euler = (PI/2 if vertical else 0, 0, D(angle))
    return o


def chamfer(name, size, xyz, cut, mat, root=None, bevel=.001):
    w, h, t = size
    x, y = w/2, h/2
    points = [(-x+cut,-y), (x-cut,-y), (x,-y+cut), (x,y-cut),
              (x-cut,y), (-x+cut,y), (-x,y-cut), (-x,-y+cut)]
    return prism(name, points, t, xyz, mat, root, bevel)


def lathe(name, rings, p, mat, parent=None, n=64, arc=(0, TAU)):
    # Cross-section in (radius, height). Also used for real countersinks.
    a, b = arc
    closed = b-a == TAU
    count = n if closed else n+1
    pts = [(r*math.cos(a+(b-a)*i/n), r*math.sin(a+(b-a)*i/n), z)
           for r,z in rings for i in range(count)]
    faces = []
    for j in range(len(rings)-1):
        for i in range(n):
            k, l = j*count+i, j*count+(i+1)%count
            faces.append((k, l, l+count, k+count))
    o = mesh(name, pts, faces, mat, p, parent)
    for f in o.data.polygons:
        f.use_smooth = True
    return o


def ring(r, width, z, m, parent=None, xy=(0,0), arc=(0,TAU), n=128):
    return lathe('Inlay', [(r,0), (r-width,0)], (*xy,z), m, parent, n, arc)


def screw(p, r, parent=None, face=False, cap=None):
    cap = cap or steel
    mount = group('Socket head', p, parent, vertical=face)
    cylinder('Counterbore', 1.32*r, .16*r, (0,0,.05*r), black, mount, .07*r)
    cylinder('Cap', r, .52*r, (0,0,.34*r), cap, mount, .11*r)
    cylinder('Hex lip', .535*r, .025*r, (0,0,.60*r), bright, mount, sides=6)
    cylinder('Drive', .475*r, .032*r, (0,0,.612*r), rubber, mount, sides=6)


def socket(p, r, parent, pins=5):
    g = group('Circular connector', p, parent)
    for rad, z, h, m, n in [(1.24,.12,.24,black,48), (1.14,.3,.27,steel,6),
                             (.97,.5,.28,iron,48), (.94,.69,.14,bright,48),
                             (.85,.765,.032,black,48)]:
        cylinder('Coupler', rad*r, h*r, (0,0,z*r), m, g, .026*r, n)
    for j in range(pins):
        a = TAU*j/pins
        cylinder('Pin', r*.095, r*.15, (r*.5*math.cos(a), r*.5*math.sin(a), r*.83),
                 gold, g, r*.04, 16)
    return g


def artwork(m, index, mask=False):
    suffix = 'dpm_inverted_id17' if mask else PRINTS[index-1]
    file = (c.TEXTURES / f'caracal_{suffix}.png').resolve(strict=True)
    assert file.parent == c.TEXTURES
    t = c._node(m, 'TexImage', interpolation='Closest', extension='EXTEND')
    t.image = bpy.data.images.load(str(file), check_existing=True)
    if mask:
        t.image.colorspace_settings.name = 'Non-Color'
    return t.outputs['Color']


def print_mat(i):
    m = material('Caracal | '+PRINTS[i-1], (1,1,1), .81, 0)
    b = surface(m)
    b.inputs['Specular IOR Level'].default_value = .11
    c._feed(m, b.inputs['Base Color'], artwork(m, i))
    if i == 4:
        brush(m, 9300, .000045)
        mask = artwork(m, i, True)
        c._feed(m, b.inputs['Roughness'], c._ramp(m, mask, [(0,.48), (1,.22)]))
        c._feed(m, b.inputs['Metallic'], c._ramp(m, mask, [(0,.45), (1,.82)]))
        bump = c._node(m, 'Bump', invert=True)
        c._feed(m, bump.inputs['Height'], mask)
        c._feed(m, bump.inputs['Normal'], b.inputs['Normal'].links[0].from_socket)
        bump.inputs['Distance'].default_value = .000019
        bump.inputs['Strength'].default_value = .35
        c._feed(m, b.inputs['Normal'], bump.outputs['Normal'])
    return m


def print_plane(i, parent):
    x = SIDES[i-1]/2
    y = .12 if i == 5 else x
    o = mesh(PRINTS[i-1], [(-x,-y,0), (x,-y,0), (x,y,0), (-x,y,0)],
             [(0,1,2,3)], print_mat(i), parent=parent)
    uv = o.data.uv_layers.new()
    for loop, xy in zip(uv.data, [(0,0), (1,0), (1,1), (0,1)]):
        loop.uv = xy
    return o


def environment(rgb, strength):
    w = bpy.context.scene.world = bpy.data.worlds.new('Ambient bounce')
    w.use_nodes = True
    bg = w.node_tree.nodes['Background']
    bg.inputs['Color'].default_value = (*rgb, 1)
    bg.inputs['Strength'].default_value = strength


def area(p, aim, power, w, h, color=(1,1,1), roll=0):
    l = bpy.data.lights.new('Softbox', 'AREA')
    l.shape = 'RECTANGLE'
    l.size, l.size_y = w, h
    l.energy, l.color = power, color
    light = place('Softbox', l, p)
    c.look_at(light, aim, roll_deg=roll)
    return light


def sun(direction, power, angle=1):
    l = bpy.data.lights.new('Afternoon', 'SUN')
    l.angle, l.energy, l.color = D(angle), power, (1, .755, .48)
    c.look_at(place('Sun', l, direction), (0,0,0))


def camera(p, aim, lens, roll=0, focus=None, fstop=6):
    cam = place('Optics', bpy.data.cameras.new('Optics'), p)
    c.set_pinhole_camera(cam, 1920, 1080, lens)
    c.look_at(cam, aim, roll_deg=roll)
    if focus is not None:
        dof = cam.data.dof
        dof.use_dof = True
        dof.focus_distance = (Vector(p)-Vector(focus)).length
        dof.aperture_fstop = fstop
        dof.aperture_blades = 9
    return cam


def sensor(p, aim, f=600, roll=0, res=(640,480)):
    return camera(p, aim, 32*f/res[0], roll), res, f


def floor(z=0):
    m = c.mat_concrete_rooftop()
    rough = c._noise(m, c._node(m, 'NewGeometry').outputs['Position'], 2.5)
    c._feed(m, surface(m).inputs['Roughness'], c._ramp(m, rough, [(.22,.24), (.68,.59)]))
    box('Polished concrete', (80,80,.1), (0,0,z-.05), m)


def amr(p):
    g = group('Autonomous shuttle', p, yaw=-17)
    for s in SIGNS:
        for t in SIGNS:
            axle = group('Drive', (s*.635,t*.53,.205), g, yaw=90*s, vertical=True)
            for r, z, h, m in [(.205,0,.165,rubber), (.144,.087,.015,steel),
                               (.114,.096,.016,iron), (.056,.11,.02,orange)]:
                cylinder('Wheel', r,h, (0,0,z),m,axle,.006,40)
    for z,h,w,d,col in [(.255,.18,1.32,1.71,black),(.38,.13,1.5,1.84,orange),
                        (.475,.07,1.51,1.85,rubber),(.675,.33,1.48,1.82,pearl),
                        (.85,.055,1.39,1.69,iron),(.902,.07,1.32,1.64,black)]:
        chamfer('Impact shell', (w,d,h), (0,0,z), .21, col, g, .018)
    front = group('Nose', (0,-.911,.69), g, vertical=True)
    box('Recessed scanner', (.75,.182,.03), (0,0,.002), black, front,.015)
    for s in SIGNS:
        box('Headlamp', (.17,.045,.018), (s*.42,.025,.017), led, front,.008)
        for z in (-.062,.062):
            screw((s*.343,z,.018),.014,front)
        for j in range(4):
            box('Rangefinder',(.042,.037,.016),(s*(.297+j*.065),-.211,.024),
                iron,front,.006)
        box('Service hatch',(.412,.313,.021),(s*.418,.294,.975),graphite,g,.01)
        cylinder('Stereo lens', .059,.018, (s*.18,0,.021),glass,front,.005)
        ring(.059,.007,.031,steel,front,(s*.18,0))
        for j in range(5):
            box('Skid',(.076,1.31,.035),(j*.112*s,0,.952),iron,g,.01)
        box('Side skirt',(.02,.68,.185),(s*.744,.05,.637),iron,g,.01)
        for j in range(8):
            box('Vent',(.02,.037,.123),(s*.748,.27-j*.064,.64),black,g,.006)
        cylinder('Stop button',.065,.069,(s*.563,-.63,.943),orange,g,.012)
    label('AMR   07', .052,(0,0,.019),pearl,front)
    for z,r,h,m in [(1,.14,.15,steel),(1.078,.203,.055,black),(1.166,.182,.132,glass),
                    (1.231,.187,.015,led),(1.27,.185,.063,pearl),(1.313,.096,.026,black)]:
        cylinder('LiDAR',r,h,(0,-.446,z),m,g,.006,48)


def warehouse():
    environment((.56,.74,1), .26)
    floor()
    paint = c.mat_concrete_rooftop((1,.58,.012))
    for x in (-1.36, 1.04):
        box('Safety line',(.092,43,.001),(x,12,.0001),paint)
        box('Edge line',(.016,43,.001),(x+.092,12,.0001),paint)
    for j in range(19):
        box('Travel lane',(.06,.63,.001),(-.16,j*2,.0001),pearl)
    amr((-.23,9.5,0))
    kraft = []
    for i in range(5):
        f = .38+i*.157
        m = material('Corrugated kraft',(.53*f,.287*f,.119*f),.81,.02)
        c._bump(m, surface(m), c._noise(m,c._node(m,'TexCoord').outputs['Object'],155), .002,.24)
        kraft.append(m)
    wood = material('Pine', (.53,.32,.161), .7, 0)
    tape = material('Packing tape',(.71,.48,.26),.35,0)
    rng = random.Random(42)
    # Reuse detailed pallet stacks on both sides of the aisle.
    stacks = []
    for variant in range(4):
        lib = bpy.data.collections.new('Palletized freight')
        def part(name, size, pos, m, bevel=0):
            o = box(name,size,pos,m,bevel=bevel)
            bpy.context.scene.collection.objects.unlink(o)
            lib.objects.link(o)
        for y in (-.45,0,.45):
            part('Bearer',(1.06,.093,.09),(0,y,.05),wood,.004)
        for j in range(6):
            part('Deck board',(.151,1.085,.032),(j*.177-.4425,0,.106),wood,.003)
        rows = 1+variant%2
        cols = 1+variant//2
        h = 1.07/rows
        for j in range(rows):
            for k in range(cols):
                w = 1.02/cols
                y = (k+.5)*w-.51
                z = .122+h*(j+.5)
                part('Carton',(.968,w-.012,h-.006),(0,y,z),rng.choice(kraft),.01)
                part('Tape',(.971,.061,h-.004),(0,y,z),tape)
                for t in SIGNS:
                    part('Fold',(.001,.007,h-.042),(-.4847,y+t*w*.47,z),kraft[0])
                    for yy in (.016,.053):
                        part('Upright',(.002,.007,.046),(-.485,y-w*.32+yy,z-h*.33),black)
                part('Shipping label',(.002,.14,.091),(-.485,y+w*.25,z+h*.21),pearl)
                for q in range(11):
                    part('Waybill',(.002,rng.uniform(.002,.009),.041),
                         (-.487,y+w*.25+(q-5)*.010,z+h*.214),black)
        stacks.append(lib)
    for s in SIGNS:
        x = 1.57 if s==1 else -1.945
        for bay in range(-1,13):
            y = bay*2.48
            box('Rack post',(.135,.122,7.21),(x,y,3.6),blue,bevel=.009)
            box('Guard',(.23,.25,.63),(x,y,.325),yellow,bevel=.03)
            box('Foot',(.3,.313,.047),(x,y,.024),iron,bevel=.01)
            for dz in (.43,.52):
                box('Reflector',(.004,.222,.036),(x-s*.116,y,dz),black)
            if bay < 5:
                for j in range(31):
                    box('Slot',(.003,.034,.065),(x-s*.068,y,.82+j*.134),black)
            for tier in range(5):
                z = .18 + tier*1.48
                box('Crossmember',(.135,2.39,.142),(x,y+1.24,z),orange,bevel=.007)
                box('Flange',(.153,2.39,.019),(x,y+1.24,z+.057),orange,bevel=.004)
                if bay < 6:
                    box('Locking tab',(.02,.117,.221),(x-s*.079,y,z),orange,bevel=.003)
                    for offset in (-.064,.064):
                        tube('Rivet',(x-s*.089,y,z+offset),(x-s*.1,y,z+offset),.015,steel)
                box('Shelf',(1.26,2.37,.045),(x+s*.61,y+1.24,z+.038),iron)
                for dy in (.655,1.825):
                    if rng.random() < .085:
                        continue
                    o = group('Load',(x+s*.607,y+dy,z+.071),yaw=(180 if s<0 else 0)+rng.uniform(-1,1))
                    o.instance_type = 'COLLECTION'
                    o.instance_collection = rng.choice(stacks)
                    box('Bin location',(.005,.21,.088),(x-s*.069,y+dy,z),pearl)
    # High glazings with real sun slots, cross beams and mullions.
    for j in range(-1,9):
        y = 4.2*j
        box('Roof',(12,2.72,.13),(0,y,8.3),iron)
        box('Truss',(9,.16,.31),(0,y-1.44,8.01),steel)
        for x in range(-4,5,2):
            box('Skylight rail',(.051,4.25,.1),(x,y,8.22),iron)
        box('Luminaire',(1.41,.195,.061),(0,y-1.44,7.8),white)
        area((0,y,7.62), (0,y,0), 200, 2.1,.6, (.67,.806,1))
    box('End wall',(14,.22,9),(0,32,4.5),iron)
    for j in range(38):
        box('Shutter',(3.2,.08,.154),(0,31.8,j*.163),alloy)
    for s in SIGNS:
        box('Dock shelter',(.261,.28,6),(s*1.573,31.62,3),rubber,bevel=.03)
        for j in range(4):
            box('Door glazing',(.687,.05,.688),(s*1.019,31.72,2.1+j*.859),white)
        cylinder('Bollard',.089,1.35,(s*1.311,31,.675),yellow,bevel=.024)
    box('Receiving plate',(1.36,.06,.624),(0,31.718,3.325),iron)
    label('07',.637,(0,31.68,3.325),pearl,vertical=True)
    for j in range(3):
        box('Buffer',(3.02,.158,.086),(0,31.71,.16+j*.13),rubber,bevel=.016)
    tag = group('Bay A07',(1.35,0,2.4),yaw=-90,vertical=True)
    box('Steel spine',(.588,4.77,.087),(0,0,-.087),alloy,tag,.014)
    for s in SIGNS:
        box('Channel',(.031,4.72,.018),(.26*s,0,-.044),iron,tag,.006)
        box('U bracket',(.314,.081,.093),(0,.401*s,-.163),blue,tag)
    box('Rebate',(.522,.523,.042),(0,0,-.0212),black,tag,.011)
    for s in SIGNS:
        for t in SIGNS:
            screw((s*.24,t*.24,0),.009,tag,cap=bright)
    box('Bin placard',(.468,.21,.006),(0,-.39,-.039),yellow,tag)
    label('A–07',.159,(0,-.39,-.035),black,tag)
    box('Status strip',(.46,.012,.009),(0,.286,-.036),led,tag)
    target = print_plane(1,tag)
    sun((-.134,-.627,1), 18, 1.05)
    area((-.93,-.85,3.97), tag.location, 120, 2.3, 1.1, (.97,.95,.89))
    area((-.32,8,4.5),(-.23,9.5,0),275,2.3,1.4,COOL)
    # A light aerosol picks out the shafts through the high roof.
    m = bpy.data.materials.new('Warehouse dust')
    m.use_nodes = True
    out = m.node_tree.nodes['Material Output']
    m.node_tree.nodes.remove(surface(m))
    vol = c._node(m, 'VolumeScatter')
    vol.inputs['Density'].default_value = .0038
    vol.inputs['Anisotropy'].default_value = .34
    c._feed(m, out.inputs['Volume'], vol.outputs[0])
    box('Air',(6,39,9),(0,12,4.3),m)
    beauty = camera((0,-5.4,2.38),(1.405,4.6,1.699),56,focus=tag.location,fstop=9)
    # Independent long-lens aisle camera, 10.58 m slant range at 76 degrees.
    check = sensor((-1.21,-10.2,1.34),tag.location,10100,res=(800,600))
    return target, beauty, check, -.58, -1.04


def hazard(parent, x, y, z, n, pitch=.052):
    box('Hazard field',((n+1)*pitch,.049,.002),(x,y,z),black,parent,.0008)
    for j in range(n):
        prism('Safety flash',[(-.023,-.023),(.003,-.023),(.023,.023),(-.003,.023)],
              .0007,(x+(j-(n-1)/2)*pitch,y,z+.0012),yellow,parent)


def dock():
    environment((.49,.65,.86),.34)
    floor(-.417)
    frame = group('Kinematic docking wall',(0,0,0),vertical=True)
    box('Bulkhead',(3,1.76,.09),(0,.415,-.119),black,frame,.023)
    for i in range(-3,4):
        x = i*.462
        box('Armour',(.451,1.3,.043),(x,.25,-.058),graphite,frame,.009)
        for s in SIGNS:
            for y in (-.361,.29,.481):
                screw((x+s*.193,y,-.036),.01,frame)
    chamfer('Recess',(.662,.655,.031),(0,0,-.025),.055,iron,frame,.006)
    chamfer('Printer bed',(.478,.47,.009),(0,0,-.0047),.014,alloy,frame,.002)
    for s in SIGNS:
        for t in SIGNS:
            screw((s*.222,t*.219,-.0001),.008,frame)
        hazard(frame,0,s*.362,-.035,16)
        box('Status well',(.45,.044,.024),(0,s*.278,.001),black,frame,.007)
        box('Guide lamp',(.412,.012,.011),(0,s*.278,.014),led,frame,.004)
        for x in (-.27,.27):
            screw((x,s*.267,-.009),.012,frame)
        area((0,-.044,s*.278),(0,0,s*.308),1,.38,.02,CYAN)
        for j in range(3):
            socket((s*.447,.242-j*.138,-.034),.047,frame,5+j)
        for j in range(2):
            x = s*(.573+j*.062)
            tube('Manifold',(x,-.015,-.24),(x,-.015,.277),.022,steel)
            for y in (-.18,.17,.24):
                cylinder('Ferrule',.029,.034,(x,-.015,y),gold,bevel=.002,sides=8)
            path('Pneumatic hose',[(x,-.015,.265),(x,-.015,.311),
                 (x+.021*s,-.015,.335),(x+.095*s,-.015,.346),(x+.13*s,-.01,.46)],
                 .014,blue if j else orange)
    target = print_plane(2,frame)

    # Both vertical guards extend past the tag. Their rear edges occlude
    # different parts of the plate even with the full film gate selected.
    crate = group('Flight case',(-.332,-.289,-.056),yaw=-5)
    ochre = stipple(material('Impact nylon',(.75,.173,.009),.48,.05),640,.00066,.5)
    for z,h,m in [(-.061,.6,ochre),(.235,.024,rubber),(.287,.093,ochre)]:
        box('Crate shell',(.407,.292,h),(0,0,z),m,crate,.02 if h>.04 else .006)
    for s in SIGNS:
        for j in range(3):
            box('Rib',(.023,.054,.501),(s*.208,-.093+j*.093,-.056),ochre,crate,.009)
        for z in (.212,-.303):
            box('Corner protector',(.086,.324,.049),(s*.17,0,z),iron,crate,.009)
            screw((s*.17,-.163,z),.009,crate,True)
        box('Buckle',(.061,.029,.112),(s*.123,-.163,.212),black,crate,.009)
        box('Latch',(.039,.03,.074),(s*.123,-.18,.224),steel,crate,.005)
        tube('Latch pin',(s*.123-.03,-.194,.196),(s*.123+.03,-.194,.196),.006,bright,crate)
        box('Stacking foot',(.064,.217,.022),(s*.126,0,.342),black,crate,.007)
    box('Recess',(.296,.01,.193),(0,-.146,-.011),black,crate,.005)
    label('AX / 24',.038,(.053,-.152,.037),pearl,crate,vertical=True)
    label('PAYLOAD   18 KG',.014,(.053,-.152,-.021),yellow,crate,vertical=True)
    for j in range(25):
        box('Inventory',(.0015*(1+j%3),.001,.022),(-.013+.0056*j,-.152,-.063),pearl,crate)
    for j in range(6):
        box('Injection rib',(.028,.013,.091),(.144-.066*j,-.147,.14),ochre,crate,.006)
    for j in range(4):
        box('Flute',(.041,.027,.195),(-.122+j*.082,-.149,-.219),ochre,crate,.009)

    # The vertical bumper and lower crash beam are rigidly connected.
    bumper = group('Dock bumper',(.225,-.231,0),yaw=4)
    box('Bumper spine',(.173,.161,.675),(0,0,-.082),iron,bumper,.026)
    box('Elastomer bumper',(.071,.148,.538),(-.075,0,-.004),rubber,bumper,.024)
    for z in (-.225,.214):
        box('Impact stop',(.213,.21,.085),(-.007,0,z),yellow,bumper,.021)
        box('Grip',(.165,.014,.045),(0,-.103,z),black,bumper,.006)
        for x in (-.057,.057):
            screw((x,-.11,z),.012,bumper,True)
    for j in range(9):
        box('Bellows',(.084,.16,.024),(-.072,0,.144-.036*j),black,bumper,.01)
    box('Cladding',(.123,.059,.347),(.031,-.082,0),graphite,bumper,.019)
    box('Sensor window',(.077,.026,.264),(.027,-.108,0),glass,bumper,.013)
    for z in (-.074,.074):
        lens = group('Proximity',(.027,-.122,z),bumper,vertical=True)
        cylinder('Stop',.028,.007,(0,0,0),black,lens,.002)
        ring(.023,.002,.004,led,lens)
        cylinder('Lens',.017,.009,(0,0,.001),glass,lens,.003)
    box('Robot',(.52,.25,.373),(.341,0,-.22),pearl,bumper,.042)
    box('Skirt',(.531,.271,.072),(.341,0,-.112),black,bumper,.017)
    box('Crash beam',(.56,.108,.135),(.133,-.096,-.238),iron,bumper,.026)
    face = group('Bumper plate',(.146,-.15,-.232),bumper,vertical=True)
    hazard(face,0,0,0,7)
    for x in (-.235,.235):
        screw((x,0,.001),.017,face)
    for j in range(9):
        box('Power vents',(.018,.011,.06),(.174+j*.032,-.127,-.152),iron,bumper,.005)
    for z in (-.019,.018):
        box('Link',(.023,.005,.004),(.027,-.123,z),led,bumper,.0014)
    manifold = group('Robot service panel',(.21,-.139,-.078),bumper,vertical=True)
    chamfer('Bus',(.171,.103,.036),(0,0,0),.013,graphite,manifold,.004)
    for s in SIGNS:
        socket((s*.04,0,.018),.027,manifold,5 if s<0 else 8)
    box('Toe',(.343,.112,.055),(-.162,-.033,-.167),rubber,bumper,.018)
    area((-.087,-.84,.23),(0,0,0), 10,.32,.52,(.94,.97,1))
    area((-.75,-.4,.67),(-.26,-.09,0), 25,.55,.28,WARM)
    area((.64,-.25,.6),(.21,-.17,0), 34,.62,.19,COOL)
    area((0,-.45,-.295),(0,0,0), 1.8,.22,.12,COOL)
    p, aim = (-.07,-1.25,.115), (.045,0,-.014)
    return (target, camera(p,aim,25.5,-4,(0,0,0),7),
            sensor(p,aim,2220,-4,(800,600)), -1.09, -1.83)


def breadboard(z, spacing=.032, nx=32, ny=21, clear=0):
    # Tile the actual annular hole profile into one mesh, with cut walls
    # below the work surface and separate materials for the machined lips.
    verts, faces, slots = [], [], []
    r = spacing*.106
    for i in range(-nx,nx+1):
        for j in range(-ny,ny+1):
            x,y = i*spacing, j*spacing
            base = len(verts)
            if max(abs(x),abs(y)) < clear:
                verts.extend((x+a*spacing/2,y+b*spacing/2,0) for a,b in
                             [(-1,-1),(1,-1),(1,1),(-1,1)])
                faces.append(tuple(range(base,base+4)))
                slots.append(0)
                continue
            for k in range(16):
                a,b = math.cos(k*PI/8), math.sin(k*PI/8)
                for R,h in [(spacing*.5/max(abs(a),abs(b)),0),(r,0),(.74*r,-.24*r),
                            (.7*r,-1.6*r)]:
                    verts.append((x+a*R,y+b*R,h))
                p,q = base+4*k,base+4*((k+1)%16)
                for layer in range(3):
                    faces.append(tuple(v+layer for v in (p,q,q+1,p+1)))
                    slots.append(layer)
    top = mesh('Optical table',verts,faces,material('Black anodic coating',
               (.017,.024,.039),.48,.81),(0,0,z))
    top.data.materials.append(alloy)
    top.data.materials.append(black)
    top.data.polygons.foreach_set('material_index', slots)
    box('Plenum',((nx*2+1)*spacing,(ny*2+1)*spacing,.061),(0,0,z-.036),rubber,bevel=.003)


def drone(p, scale, yaw, parked=False):
    o = c.build_quadcopter()
    o.location, o.scale, o.rotation_euler.z = p, (scale,)*3, D(yaw)
    if parked:
        for obj in o.children_recursive:
            if 'exposure arc' in obj.name:
                obj.hide_render = True
            if 'swept blade' in obj.name:
                surface(obj.active_material).inputs['Alpha'].default_value = 1
    return o


def lab():
    environment((.27,.41,.62),.55)
    for s in SIGNS:
        box('Side wall',(.06,4,2.7),(s*1.78,0,.58),black)
        for i in range(6):
            box('Panel seam',(.021,.022,2.7),(s*1.745,1.1-i*.451,.58),graphite)
    for i in range(-12,13):
        x = i*.39
        box('Clean room',(.385,.06,2.7),(x,1.39,.58),graphite,bevel=.009)
        box('Instrument',(.29,.14,.41),(x,1.34,.27),black,bevel=.018)
        box('Light slit',(.011,.02,1.81),(x+.19,1.34,.6),white)
        for j in range(6):
            box('PLC',(.021,.02,.008),(x-.097+j*.036,1.261,.42),
                (led,white,ember)[(i+j)%3])
    for z in (.071,.116,.503):
        box('Linear rail',(6,.058,.039),(0,.62,z),alloy,bevel=.004)
        box('V slot',(6,.008,.012),(0,.591,z),black)
    for s in SIGNS:
        for x in (.476,.536):
            box('Gantry',(.046,.1,.88),(s*x,.51,.394),graphite,bevel=.004)
            box('Runner',(.013,.012,.88),(s*x,.456,.394),bright)
        for z in (.021,.115,.526):
            box('Clamp',(.179,.192,.04),(s*.506,.51,z),iron,bevel=.007)
            box('Indicator',(.095,.009,.006),(s*.506,.412,z),led)
    for x in (-.94,0,.94):
        box('Troffer',(.727,1.3,.062),(x,.26,1.01),iron,bevel=.008)
        for i in range(4):
            box('Louver',(.15,1.25,.016),(x-.26+i*.175,.26,.974),white)


def hover():
    lab()
    breadboard(-.0004,clear=.25)
    target = print_plane(3,None)
    for s in SIGNS:
        box('Datum',( .003,.513,.0005),(s*.256,0,0),steel)
        box('Datum',(.513,.003,.0005),(0,s*.256,0),steel)
        for j in range(51):
            box('Vernier',(.007 if j%5 else .015,.0008,.0005),
                (s*.269,(j-25)*.01,0),pearl)
        for t in SIGNS:
            screw((s*.287,t*.287,0),.006)
    p = (.0,.008,.25)
    drone(p,.68,10)
    check = sensor(p,(p[0],p[1],0),600,10)
    q = check[0].rotation_quaternion
    corners = [Vector(p)+q@Vector((x*.25/600,y*.25/600,-.2497))
               for x,y in [(-320,-240),(320,-240),(320,240),(-320,240)]]
    assert all(max(abs(v.x),abs(v.y))<.25 for v in corners)
    shell = c.mat_fov_frustum()
    shell.node_tree.nodes['Emission'].inputs['Strength'].default_value = .105
    ray = c.mat_emissive('Optical cone',CYAN,2.8)
    props = [mesh('FoV',[p]+corners,[(0,k+1,(k+1)%4+1) for k in range(4)],shell),
             path('Footprint',corners,.00071,ray,cyclic=True)]
    for v in corners:
        props.append(tube('Chief ray',p,v,.00049,ray))
    for o in props:
        o['guide'] = True
        o.visible_shadow = o.visible_glossy = o.visible_diffuse = False
    area((-.45,-.4,.724),(0,0,0),16,.75,.55,(.94,.96,1))
    area((.046,.54,.669),(0,0,.24),14,.64,.21,COOL)
    area((.76,-.14,.33),(0,0,.25),9,.14,.6,WARM)
    area((-.58,.4,.296),(0,0,.12),9,.43,.1,CYAN)
    return (target,camera((.512,-1.052,.64),(.047,.017,.071),29,focus=(0,0,.1),fstop=9),
            check,-1.06,-2.39)


def mill(part, tool):
    cut = part.modifiers.new('Mill', 'BOOLEAN')
    cut.operation, cut.solver, cut.object = 'DIFFERENCE', 'EXACT', tool
    part.modifiers.move(len(part.modifiers)-1,0)
    tool.hide_render = True
    tool.display_type = 'WIRE'


def avionics():
    environment((.73,.84,1),.43)
    slate = material('Studio slate',(.027,.035,.046),.53,.13)
    pos = c._node(slate,'NewGeometry').outputs['Position']
    pores = c._noise(slate,pos,790,3)
    c._bump(slate,surface(slate),pores,.00035,.53)
    c._feed(slate, surface(slate).inputs['Roughness'], c._ramp(slate,
            c._noise(slate,pos,17),[(.2,.29),(.8,.54)]))
    box('Product table',(2,2,.05),(0,0,-.078),slate)
    anodic = brush(material('Hardcoat',(.046,.055,.074),.188,.82),5500,.000074)
    for z,h,w,d,m in [(-.049,.008,.26,.18,anodic),(-.043,.004,.24,.16,steel),
                      (-.029,.027,.232,.152,black),(-.0152,.003,.243,.162,rubber),
                      (-.013,.001,.244,.164,bright)]:
        chamfer('RFI shell',(w,d,h),(0,0,z),.014,m,bevel=.00085 if h>.002 else .0003)
    for j in range(6):
        chamfer('Heat sink',(.241,.158,.0022),(0,0,-.04+.0042*j),.014,graphite,bevel=.0005)
    lid = chamfer('Milled lid',(.244,.164,.0125),(0,0,-.00628),.014,anodic,bevel=.00084)
    target = print_plane(4,group('Direct marking',(-.011,0,0)))
    for mat in (target.active_material,anodic):
        surface(mat).inputs['Coat Weight'].default_value = .24
        surface(mat).inputs['Coat Roughness'].default_value = .128
    for s in SIGNS:
        for t in SIGNS:
            x,y = s*.104, t*.065
            mill(lid,cylinder('Seat mill',.007,.01,(x,y,-.0007),None,sides=64))
            cylinder('Washer',.006,.0008,(x,y,-.0053),iron,bevel=.0002,sides=64)
            cap = cylinder('M4 stainless',.004,.004,(x,y,-.0029),steel,bevel=.00032,sides=64)
            mill(cap,cylinder('Hex broach',.001733,.004,(x,y,-.001),None,sides=6))
            for i in range(36):
                a = i*TAU/36
                cylinder('Knurl',.000098,.00228,(x+.003983*math.cos(a),y+.003983*math.sin(a),
                         -.00263),iron,sides=6)
            ring(.0082,.00028,.00001,alloy,xy=(x,y))
        for j in range(3):
            x = -.09 if s<0 else .082
            y = -.033+j*.033
            w = .021 if s<0 else .043
            mill(lid, chamfer('End mill',(w,.027,.009),(x,y,0),.005,None,bevel=0))
            chamfer('Relief',(w-.002,.025,.00038),(x,y,-.00439),.004,iron,bevel=.00013)
            for k in range(4):
                box('Cooling flute',(w-.009,.0024,.0019),(x,y-.0075+.005*k,-.00329),
                    anodic,bevel=.00072)
    label('A E R O     /     R X   –   1 7', .007,(.003,-.071,0),alloy)
    label('P/N   61–4702      •      REV   C', .0046,(-.048,.071,0),alloy)
    for j in range(23):
        box('Laser registry',(.00053,.004 if j%5==0 else .002,.00002),
            (.045+.0018*j,-.071,0),orange if j<4 else steel)
    front = group('Interface plate',(0,-.079,-.029),vertical=True)
    for j,x in enumerate((-.072,-.034,.056,.089)):
        box('Flange',(.03,.024,.003),(x,0,.002),anodic,front,.001)
        socket((x,0,.004),.0087,front,6+j)
        for s in SIGNS:
            screw((x+s*.012,s*.009,.004),.0016,front)
    box('Rear I/O',(.054,.022,.007),(.013,0,.002),steel,front,.0016)
    chamfer('Insulation',(.041,.013,.003),(.013,0,.006),.003,rubber,front,.0006)
    for j in range(10):
        for t in SIGNS:
            cylinder('Bus',.00063,.002,(.013+.0036*(j-4.5),t*.002,.008),gold,front,.00019,16)
    for x in (-.011,.037):
        screw((x,0,.006),.002,front)
    # A narrow strip traverses the specular reflection direction of the
    # product lens. The detector views the same BRDF from higher up.
    area((-.285,-.096,.25),(0,0,-.02),6,.33,.109,(1,.465,.16),-18)
    area((-.122,.209,.209),(0,0,0),2.4,.34,.011,(.52,.87,1),31)
    area((.247,.063,.073),(0,0,-.026),2.8,.27,.043,COOL)
    area((.075,-.275,.116),(0,0,-.028),1.9,.27,.085,(1,.85,.65))
    area((0,.012,.46),(0,0,0),2.5,.44,.34)
    center = target.parent.location
    beauty = camera((.251,-.429,.457),(.034,0,-.046),45.7,-5,center,18)
    return target,beauty,sensor((-.04,-.077,.253),center,600,-12), -1.51, -1.76


def cylinder_target(p):
    g = group('Rotary validation target',p)
    cylinder('Spindle',.034,.008,(0,0,.004),black,g,.002,80)
    cylinder('Mandrel',.0275,.143,(0,0,.08),alloy,g,.0013,128)
    for z,m in [(.018,steel),(.023,led),(.138,iron),(.146,bright)]:
        cylinder('Collar',.0278,.002,(0,0,z),m,g,.0004,96)
    cylinder('Recess',.021,.001,(0,0,.1518),iron,g,.0004)
    screw((0,0,.1525),.004,g)
    # The developed print is 68 mm square, covering a 142 degree arc.
    verts, faces = [], []
    for j in range(97):
        a = (j/96-.5)*.068/.0275-.89
        for z in (.046,.114):
            verts.append((.02756*math.sin(a),-.02756*math.cos(a),z))
        if j:
            i = 2*j
            faces.append((i-2,i,i+1,i-1))
    sleeve = mesh('GRID 93 | curved sleeve',verts,faces,print_mat(2),parent=g)
    uv = sleeve.data.uv_layers.new()
    for i,loop in enumerate(sleeve.data.loops):
        v = loop.vertex_index
        uv.data[i].uv = (v//2/96,v%2)
    for f in sleeve.data.polygons:
        f.use_smooth = True


def stereo(p, yaw):
    root = group('Stereo rig',p,yaw=yaw)
    box('Shoe',(.188,.096,.016),(0,0,.008),iron,root,.005)
    cylinder('Column',.023,.091,(0,0,.057),steel,root,.002)
    cylinder('Pivot',.036,.024,(0,0,.099),black,root,.003)
    box('Vision chassis',(.229,.066,.078),(0,0,.147),graphite,root,.009)
    face = group('Stereo baseline',(0,-.033,.147),root,vertical=True)
    chamfer('Faceplate',(.225,.074,.006),(0,0,0),.009,black,face,.002)
    label('STEREO',.009,(0,0,.0032),pearl,face)
    box('Power',(.022,.003,.003),(0,-.019,.004),led,face,.001)
    for s in SIGNS:
        for t in SIGNS:
            screw((s*.101,t*.027,.003),.003,face)
        for r,z,h,m in [(.034,.007,.008,iron),(.03,.016,.013,steel),
                        (.029,.03,.024,black),(.0294,.025,.002,orange),
                        (.026,.042,.004,graphite),(.022,.044,.002,glass)]:
            cylinder('Lens barrel',r,h,(s*.066,0,z),m,face,.00086,64)
        for j in range(5):
            ring(.020-.002*j,.0008,.0451,iron,face,(s*.066,0))
        for x in (-.004,.004):
            cylinder('Coated objective',.008,.001,(s*.066+x,.003,.045),glass,face,.00032)


def calibration():
    lab()
    breadboard(0,.025,28,24)
    g = group('Four by three rail mount',(0,0,.229),vertical=True)
    box('Calibration substrate',(.345,.266,.011),(0,0,-.00565),iron,g,.004)
    box('Machined rim',(.329,.249,.003),(0,0,-.00155),alloy,g,.001)
    target = print_plane(5,g)
    for s in SIGNS:
        for t in SIGNS:
            screw((s*.166,t*.126,0),.0034,g)
        x = s*.187
        box('Fork',(.019,.036,.236),(x,.009,.133),graphite,bevel=.004)
        box('Clamp',(.051,.061,.032),(x,.009,.039),iron,bevel=.005)
        tube('Axle',(s*.171,.006,.229),(s*.213,.006,.229),.014,steel)
        tube('Knob',(s*.196,.006,.229),(s*.21,.006,.229),.024,black,sides=32)
        for j in range(3):
            box('Translation slide',(.48,.018,.018),(0,.007+.02*(j-1),.012),alloy,bevel=.002)
    cylinder('Spindle riser',.023,.071,(.224,-.061,.0355),iron,bevel=.003)
    cylinder_target((.224,-.061,.071))
    stereo((.464,.021,0),-54)
    stereo((-.388,-.036,0),51)
    area((-.181,-.352,.469),(0,0,.22),5,.452,.316)
    area((.401,-.298,.55),(.15,0,.22),7,.23,.48,COOL)
    area((.12,.429,.536),(.15,0,.093),21,.76,.19,(.69,.89,1))
    area((-.495,.155,.22),(0,0,.18),5,.28,.24,WARM)
    beauty = camera((.044,-.26,.219),(.077,0,.211),16,3)
    cam = beauty.data
    cam.type = 'PANO'
    cam.panorama_type = 'FISHEYE_EQUISOLID'
    cam.fisheye_lens,cam.fisheye_fov,cam.sensor_width = 9.,D(158),32.
    check = sensor((.015,-.311,.249),g.location,720,3,(960,720))
    return target,beauty,check,-.88,-1.9


def charging():
    environment((.37,.526,.86),.395)
    sun((-.64,.82,.7), 3.36, 2)
    floor(-.071)
    road = c.mat_concrete_rooftop((.93,.472,.026))
    for s in SIGNS:
        for j in range(2):
            box('Apron lines',(.05 if j else .016,4,.0006),(s*(.82+.061*j),0,-.071),road)
        for i in range(18):
            box('Landing zone',(.063,.024,.0005),(-1.26+i*.15,s*.599,-.071),road)
    drone((-.595,.066,-.071+.055*.93),.93,-15,True)
    for z,w,h,m,ch in [(-.064,.73,.014,rubber,.112),(-.052,.758,.016,iron,.124),
                        (-.043,.747,.005,led,.117),(-.025,.744,.033,graphite,.116),
                        (-.008,.709,.005,steel,.097),(-.005,.7,.009,black,.094)]:
        chamfer('Inductive charger',(w,w,h),(0,0,z),ch,m,bevel=min(h*.32,.006))
    basalt = stipple(material('Matte ceramic',(.019,.027,.036),.52,.32),1200,.00024)
    cylinder('Ferrite bed',.304,.003,(0,0,-.0019),basalt,bevel=.001,sides=192)
    led.node_tree.nodes['Emission'].inputs['Color'].default_value = (.001,.46,1,1)
    for r,w,m in [(.302,.003,alloy),(.295,.007,black),(.273,.003,steel),
                  (.255,.006,black),(.245,.002,led),(.235,.014,alloy)]:
        ring(r,w,-.00012,m,n=192)
    for i in range(12):
        a = TAU*i/12
        arc = (a+.018,a+PI/6-.018)
        ring(.287,.009,.0001,led,arc=arc,n=28)
        ring(.262,.003,.0001,led,arc=arc,n=28)
        for j in range(9):
            b = a+j*PI/54
            ring(.271,.005 if j else .009,.0001,bright if j==0 else steel,arc=(b,b+.006),n=3)
        area((.278*math.cos(a),.278*math.sin(a),.016),
             (.268*math.cos(a),.268*math.sin(a),0),.093,.134,.01,(.004,.52,1))
    chamfer('Square gasket',(.329,.329,.001),(0,0,-.00025),.01,black,bevel=.0002)
    chamfer('Satin bezel',(.319,.319,.0008),(0,0,-.00003),.007,alloy,bevel=.00018)
    g = group('Logo pad',(0,0,.00041))
    target = print_plane(6,g)
    for i in range(4):
        bracket = group('Charging contacts',(0,0,0),yaw=i*90)
        for s in SIGNS:
            screw((.202,s*.202,0),.005,bracket)
            screw((s*.232,-.319,0),.006,bracket)
            chamfer('Contact tray',(.13,.034,.005),(s*.128,-.325,.001),.006,graphite,bracket)
            for j in range(2):
                box('Collector',(.113,.009,.004),(s*.128,-.332+j*.014,.005),
                    gold,bracket,.0017)
        for j in range(3):
            strip = box('Approach guide',(.008,.037,.001),(.235+j*.01,-.255+j*.01,.0001),
                        yellow if j==0 else steel,bracket)
            strip.rotation_euler.z = D(45)
        label(['DOCK  07','48 V   •   DC','CARACAL','48 V   •   DC'][i],.013,
              (0,-.326,.0002),pearl,bracket)
        for j in range(3):
            prism('Index',[(-.014,0),(.014,0),(0,.011)],.00032,
                  (0,-.207+j*.013,.00009),led if j==2 else steel,bracket)
    area((.52,.23,.78),(0,0,0),26,.66,.18,COOL)
    area((-.69,-.45,.56),(-.492,.124,0),13,.48,.32,WARM)
    return (target, camera((.685,-1.064,1.489),(-.102,-.036,.003),42,2,(0,0,0),7),
            sensor((.093,-.162,.651),g.location,600,5),-.84,-1.74)


SCENES = [warehouse,dock,hover,avionics,calibration,charging]


def project_print(obj, cam, scene):
    """Perimeter samples on the final gate, in pixels, for compositor clearance."""
    points = []
    inv = cam.matrix_world.inverted()
    v = [obj.matrix_world @ x.co for x in obj.data.vertices]
    for a,b in zip(v,v[1:]+v[:1]):
        for k in range(41):
            w = a.lerp(b,k/41)
            if cam.data.type == 'PANO':
                x,y,z = inv @ w
                r = math.hypot(x,y)
                angle = math.atan2(r,-z)
                assert 2*angle < cam.data.fisheye_fov
                f = cam.data.fisheye_lens*3360/cam.data.sensor_width
                scale = 2*f*math.sin(angle/2)/max(r,1e-8)
                points.append((960+x*scale,540-y*scale))
            else:
                u,vv,_ = world_to_camera_view(scene,cam,w)
                points.append((u*1920,1080-vv*1080))
    x,y = zip(*points)
    return [round(f,2) for f in (min(x),min(y),max(x),max(y))]


def occluders(obj, camera):
    scene = bpy.context.scene
    dg = bpy.context.evaluated_depsgraph_get()
    def test(local):
        p = obj.matrix_world @ local
        vec = p-camera.location
        hit, _, _, _, blocker, _ = scene.ray_cast(dg,camera.location,vec.normalized(),
                                                 distance=vec.length-.0001)
        return blocker.name if hit else None
    blocked = [test(v.co) for v in obj.data.vertices]
    assert all(blocked), blocked
    for i in range(-5,6):
        for j in range(-5,6):
            assert not test(Vector((.42*i/22,.42*j/22,0))), 'Interior occluded'
    return blocked


def render(scene, cam, size, path_out, samples, exposure, hero=False):
    scene.camera = cam
    c.setup_cycles_cpu(scene,*size,samples,'AgX' if hero else 'Standard',exposure,4)
    scene.cycles.volume_bounces = 0
    scene.cycles.pixel_filter_type = 'BLACKMAN_HARRIS'
    scene.cycles.filter_width = 1.22 if hero else 1.38
    if hero:
        scene.view_settings.look = 'AgX - Medium High Contrast'
    r = scene.render
    r.use_border = r.use_crop_to_border = False
    if cam.data.type == 'PANO':
        # Equisolid image diameter is 22.9 mm on the 32 mm gate. Use the
        # central 4/7 of that gate, rendered directly at final pixel pitch.
        w,h = size
        r.resolution_x, r.resolution_y = (7*w//4, 7*h//4)
        r.use_border = r.use_crop_to_border = True
        for dim,N,L in [('x',r.resolution_x,w),('y',r.resolution_y,h)]:
            origin = (N-L)//2
            setattr(r,'border_min_'+dim,(origin+.02)/N)
            setattr(r,'border_max_'+dim,(origin+L+.02)/N)
    for o in scene.objects:
        if o.get('guide'):
            o.hide_render = not hero
    tmp = path_out.with_suffix('.part.png')
    r.filepath = str(tmp)
    start = time.monotonic()
    bpy.ops.render.render(write_still=True)
    tmp.replace(path_out)
    return round(time.monotonic()-start,3)


def build(i, args):
    out = OUT / 'proof' if args.proof else OUT
    for sub in ('raw','standard'):
        (out/sub).mkdir(parents=True,exist_ok=True)
    name = f'{i:02d}_caracal_{NAMES[i-1]}'
    hero = out/'raw'/(name+'.png')
    check = out/'standard'/f'{i:02d}_standard.png'
    log = hero.with_suffix('.json')
    samples = 6 if args.proof else args.samples
    if args.skip_existing and all(f.is_file() and f.stat().st_size for f in (hero,check,log)):
        if json.loads(log.read_text())['samples'] == samples:
            print('Skipping',name,flush=True)
            return
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    c.setup_cycles_cpu(scene,1920,1080,samples,'AgX')
    palette()
    target, beauty, (cam,res,f), exp, ev = SCENES[i-1]()
    bpy.context.view_layer.update()
    center = target.matrix_world.translation
    normal = target.matrix_world.to_quaternion() @ c.Z_AXIS
    data = dict(scene=i,name=name,texture=PRINTS[i-1],side_m=SIDES[i-1],fx=f,fy=f,
                samples=samples,standard_size=res,standard_samples=16 if args.proof else 32,
                hero_exposure=exp,standard_exposure=ev,hero_bounds=project_print(target,beauty,scene))
    for role,eye in [('beauty',beauty),('standard',cam)]:
        v = eye.location-center
        data[role] = dict(location_m=list(eye.location),rotation=list(eye.rotation_quaternion),
                          range_m=v.length,tilt_deg=math.degrees(v.angle(normal)),
                          projection=eye.data.type,lens_mm=eye.data.lens)
    if i==2:
        data['corner_blockers'] = occluders(target,cam)
        data['clear_patch_cells'] = [5,5]
    if i==5:
        data['beauty'].update(projection=beauty.data.panorama_type,lens_mm=beauty.data.fisheye_lens,
                              sensor_mm=32,fov_deg=158,film_gate_crop=4/7)
    print('Framing',name,data['hero_bounds'],flush=True)
    data['standard_s'] = render(scene,cam,res,check,data['standard_samples'],ev)
    data['beauty_s'] = render(scene,beauty,(960,540) if args.proof else (1920,1080),
                              hero,samples,exp,True)
    log.with_suffix('.json.tmp').write_text(json.dumps(data,indent=2)+'\n')
    log.with_suffix('.json.tmp').replace(log)
    print('Completed',name,data['standard_s'],data['beauty_s'],flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--scene',default='all',choices=list('123456')+['all'])
    ap.add_argument('--samples',type=int,default=48,choices=range(48,57))
    ap.add_argument('--skip-existing',action='store_true')
    ap.add_argument('--proof',action='store_true')
    args = ap.parse_args(sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else [])
    if (os.sched_getaffinity(0) != set(range(76,92)) or
            any(os.getenv(x) != '' for x in ('CUDA_VISIBLE_DEVICES','HIP_VISIBLE_DEVICES'))):
        raise RuntimeError('Use the CPU launch line in the module docstring.')
    for i in range(1,7) if args.scene=='all' else [int(args.scene)]:
        build(i,args)


if __name__ == '__main__':
    main()
