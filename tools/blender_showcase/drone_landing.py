"""Single 420 mm CARACAL_GRID landing approach. Run with Blender 4.3.2 -P."""
import argparse
import json
import math
import os
from pathlib import Path
import sys
import time

import bpy
from mathutils import Vector

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as c

ROOT = Path(os.environ.get('CARACAL_WORK_ROOT') or Path(__file__).resolve().parents[1])
OUTPUT = ROOT / 'renders' / 'drone_landing'
BELLY = (1320, 1328, 24.0)
CHASE = (942, 948, 38.0)
SIDE = 0.42
ANCHORS = {0: 15.0, 20: 5.0, 42: 1.5, 64: 0.40, 83: 0.18}


def daylight(scene, artwork):
    """Clean flat daylight sky + directional sun for crisp shadows and GIF-friendly flat surfaces."""
    world = scene.world = bpy.data.worlds.new('Flat stylized daylight')
    world.use_nodes = True
    bg = world.node_tree.nodes['Background']
    bg.inputs['Strength'].default_value = 1.0

    # Solid crisp sky blue for camera rays, neutral cool ambient fill for diffuse illumination.
    # Avoids noisy Nishita dust/cloud gradients that bloat GIF palettes and dither patterns.
    ray = world.node_tree.nodes.new('ShaderNodeLightPath')
    mix = world.node_tree.nodes.new('ShaderNodeMixRGB')
    mix.inputs[1].default_value = (0.31, 0.34, 0.38, 1.0)   # clean uniform sky fill
    mix.inputs[2].default_value = (0.38, 0.60, 0.86, 1.0)   # crisp flat daylight sky
    world.node_tree.links.new(ray.outputs['Is Camera Ray'], mix.inputs[0])
    world.node_tree.links.new(mix.outputs[0], bg.inputs['Color'])

    sun_elev = math.radians(48)
    sun_rot = math.radians(125)
    # Give the roof crisp drone cast shadows for instant altitude depth,
    # while keeping the optical print unshadowed and cleanly below 246 DN.
    for label, shadow in [('Roof sunlight', True), ('Print sunlight', False)]:
        light = bpy.data.lights.new(label, 'SUN')
        light.energy = 2.42
        light.angle = math.radians(1.0)
        light.color = (1.0, 0.98, 0.95)
        light.use_shadow = shadow
        sun = c.place(label, light, (math.sin(sun_rot), math.cos(sun_rot),
                                    math.tan(sun_elev)))
        c.look_at(sun, (0, 0, 0))
        receivers = bpy.data.collections.new(label)
        receivers.objects.link(artwork)
        receivers.collection_objects[0].light_linking.link_state = 'EXCLUDE' if shadow else 'INCLUDE'
        sun.light_linking.receiver_collection = receivers


def smoothstep(a, b, x):
    u = min(1.0, max(0.0, (x-a)/(b-a)))
    return u*u*(3-2*u)


def altitude(frame):
    """Shape-preserving piecewise cubic in log metres (PCHIP)."""
    if frame in ANCHORS:
        return ANCHORS[frame]
    t = list(ANCHORS)
    y = [math.log(z) for z in ANCHORS.values()]
    h = [b-a for a,b in zip(t, t[1:])]
    d = [(b-a)/step for a,b,step in zip(y, y[1:], h)]
    # One-sided quadratic endpoint slopes. The five anchors are monotone.
    slopes = [((2*h[0]+h[1])*d[0]-h[0]*d[1])/(h[0]+h[1])]
    for i in range(1, len(d)):
        w1, w2 = 2*h[i]+h[i-1], h[i]+2*h[i-1]
        slopes.append((w1+w2)/(w1/d[i-1]+w2/d[i]))
    slopes.append(((2*h[-1]+h[-2])*d[-1]-h[-1]*d[-2])/(h[-1]+h[-2]))
    j = next(i for i in range(len(h)) if frame < t[i+1])
    u = (frame-t[j])/h[j]
    return math.exp(y[j] + u*u*(3-2*u)*(y[j+1]-y[j])
                    + h[j]*u*(1-u)*((1-u)*slopes[j]-u*slopes[j+1]))


def trajectory(intrinsics):
    fx, fy, cx, cy = intrinsics
    rows = []
    for f in range(84):
        z = altitude(f)
        sway = smoothstep(0.60, 2.4, z)
        rows.append(dict(frame=f, z_m=z, x_m=z*0.005*sway*math.sin(0.165*f),
                         y_m=z*0.004*sway*math.sin(0.104*f),
                         yaw_deg=5.0+3.0*smoothstep(0, 83, f),
                         roll_deg=0.29*sway*math.sin(0.137*f),
                         pitch_deg=0.21*sway*math.sin(0.19*f),
                         fx=fx, fy=fy, cx=cx, cy=cy, side_m=SIDE))
    return rows


def move_drone(scene, drone, row):
    scene.frame_set(row['frame'])
    drone.location = row['x_m'], row['y_m'], row['z_m']
    drone.rotation_euler = tuple(math.radians(row[a+'_deg']) for a in ('roll','pitch','yaw'))


def camera(name, spec, parent=None):
    obj = c.place(name, bpy.data.cameras.new(name), (0,0,0), parent)
    return obj, c.set_pinhole_camera(obj, *spec)


def stripe_ring(radius, width, count, duty, mat, z=-0.0044):
    """Flat, segmented road paint cleanly above the landing disc (zero z-fighting)."""
    verts, faces = [], []
    segments = max(6, 192//count)
    for k in range(count):
        base = len(verts)
        for i in range(segments+1):
            a = math.tau*(k+duty*(i/segments-0.5))/count
            for r in (radius-width/2, radius+width/2):
                verts.append((r*math.cos(a), r*math.sin(a), z))
            j = base+2*i
            if i:
                faces.append((j-2,j-1,j+1,j))
    return c.mesh('Paint | approach', verts, faces, mat)


def helipad():
    """Clean flat-shaded matte rooftop helipad with crisp solid geometric markings (zero noise)."""
    deck = c.mat_flat_matte('Deck | flat slate', (0.145, 0.172, 0.210))
    pad_disc = c.mat_flat_matte('Deck | inner pad', (0.092, 0.112, 0.142))
    gold = c.mat_flat_matte('Paint | flat gold', (0.88, 0.58, 0.04))
    chalk = c.mat_flat_matte('Paint | flat chalk', (0.66, 0.71, 0.77))
    c.box('Roof | reinforced deck', (30,30,0.44), (0,0,-0.225), deck, bevel=0.04)
    # Clean darker matte circular landing pad disc cleanly beneath the flat road paint (top = -0.0048).
    c.cylinder('Deck | landing circle', 2.40, 0.0002, (0,0,-0.0049), pad_disc, sides=96)
    stripe_ring(2.10, 0.13, 1, 1, gold, z=-0.0044)
    stripe_ring(1.15, 0.058, 24, 0.58, chalk, z=-0.0044)
    stripe_ring(2.26, 0.028, 4, 0.83, gold, z=-0.0044)
    for i in range(4):
        quadrant = c.place('Paint | quadrant', None, (0,0,-0.0043))
        quadrant.rotation_euler.z = i*math.pi/2
        # Stenciled corner brackets stay outside the square mounting plate.
        for start, extent, width, paint in [(0.312,0.147,0.032,gold), (0.39,0.084,0.015,chalk)]:
            a, b, d = start, start-extent, start-width
            c.mesh('Paint | corner', [(b,d,0), (d,d,0), (d,b,0), (a,b,0), (a,a,0), (b,a,0)],
                   [(0,1,2,3,4,5)], paint, parent=quadrant)
        for y in (1.37, 1.62):
            c.mesh('Paint | inward arrow', [(-0.29,y+0.21,0), (-0.29,y+0.116,0),
                   (0,y,0), (0.29,y+0.116,0), (0.29,y+0.21,0), (0,y+0.094,0)],
                   [(0,1,2,3,4,5)], chalk, parent=quadrant)
        for j in (-1,0,1):
            c.box('Paint | index', (0.059, 0.26 if j==0 else 0.15, 0.0002),
                  (j*0.115,2.37,0), gold, quadrant)
        for j in range(10):
            c.box('Paint | safety lane', (0.34,0.047,0.0002), (3.94+0.65*j,0,0), chalk, quadrant)
        for sign in (-1,1):
            c.box('Paint | offset line', (6.74,0.035,0.0002), (6.98,sign*0.86,0), gold, quadrant)
    return deck


def perimeter(deck, steel, dark):
    orange = c.mat_flat_matte('Safety | flat orange', (0.94,0.22,0.02))
    white = c.mat_flat_matte('Safety | flat reflector', (0.80,0.84,0.88))
    amber = c.mat_emissive('Safety | beacon', (1.0,0.34,0.02), 2.2)
    parapet = c.mat_flat_matte('Roof | flat parapet', (0.22,0.25,0.30))
    for i, degrees in enumerate((40,156,210,330, 15,54,99,143,190,240,285,310)):
        angle = math.radians(degrees)
        p = c.place('Safety | perimeter', None, (3.2*math.cos(angle), 3.2*math.sin(angle), -0.005))
        c.cylinder('Beacon | base', 0.11, 0.026, (0,0,0.013), dark, p, 0.005, 8)
        if i<4:
            c.cylinder('Bollard | shaft', 0.065, 0.53, (0,0,0.29), orange, p, 0.01)
            for z in (0.22,0.41):
                c.cylinder('Bollard | tape', 0.066, 0.075, (0,0,z), white, p)
            z = 0.56
        else:
            z = 0.064
        c.cylinder('Beacon | shroud', 0.082, 0.064, (0,0,z-0.011), steel, p, 0.005)
        c.cylinder('Beacon | Fresnel', 0.064, 0.053, (0,0,z+0.039), amber, p, 0.009)
        c.cylinder('Beacon | crown', 0.048, 0.006, (0,0,z+0.066), dark, p)
    for i in range(4):
        wall = c.place('Wing', None, (0,0,0))
        wall.rotation_euler.z = i*math.pi/2
        if i == 2:
            # Low drain-side upstand, clear of the near edge at 15 m.
            wall.location.y = -0.24
            wall.scale.z = 0.39
        c.box('Parapet', (22.16,0.16,0.69), (0,11,0.34), parapet, wall, 0.014)
        c.box('Parapet | coping', (22.19,0.20,0.043), (0,11,0.70), steel, wall, 0.007)
        for x in range(-10,11,4):
            c.box('Parapet | buttress', (0.22,0.21,0.67), (x,10.85,0.33), parapet, wall, 0.012)


def plant(steel, dark):
    """Clean stylized flat rooftop mechanical housings (no high-frequency aliasing louvers)."""
    zinc = c.mat_flat_matte('Enamel | flat cooling', (0.38,0.43,0.49))
    blue = c.mat_flat_matte('PV | flat silicon', (0.045,0.11,0.22))
    for x,y in [(-6,12.54),(-2.8,12.54),(2,12.54),(5.2,12.54),(-12.55,4),(-12.55,-2)]:
        unit = c.place('Chiller', None, (x,y,0))
        if x < -11:
            unit.rotation_euler.z = math.pi/2
        c.box('Chiller | curb', (2.46,1.38,0.18), (0,0,0.09), dark, unit, 0.03)
        c.box('Chiller | housing', (2.58,1.59,1.18), (0,0,0.74), zinc, unit, 0.04)
        c.box('Chiller | lid', (2.65,1.65,0.065), (0,0,1.35), steel, unit, 0.016)
        for u in (-0.63,0.63):
            c.cylinder('Chiller | grille', 0.52, 0.026, (u,0,1.39), dark, unit)
            c.cylinder('Chiller | motor', 0.11, 0.055, (u,0,1.42), steel, unit)
    for i in range(6):
        for x in (11.98,13.78):
            p = c.place('Photovoltaic array', None, (x,-6.8+i*2.72,0.52))
            p.rotation_euler.y = 0.31
            c.box('PV | frame', (1.65,2.45,0.085), (0,0,0), steel, p, 0.012)
            c.box('PV | cell', (1.56,2.36,0.015), (0,0,0.05), blue, p)


def skyline(steel, dark):
    """Minimalist flat-shaded architectural skyline silhouettes (zero window noise)."""
    import random
    rng = random.Random(93)
    tones = []
    for name, col in [
        ('City | slate A', (0.32, 0.41, 0.52)),
        ('City | slate B', (0.38, 0.47, 0.59)),
        ('City | slate C', (0.28, 0.36, 0.47)),
    ]:
        m = c.mat_flat_matte(name, col)
        bsdf = m.node_tree.nodes['Principled BSDF']
        bsdf.inputs['Emission Color'].default_value = (*col, 1.0)
        bsdf.inputs['Emission Strength'].default_value = 0.14
        tones.append(m)
    cap_mat = c.mat_flat_matte('City | cap', (0.46,0.54,0.64))
    c.box('City | foundation', (29.64,29.64,78), (0,0,-39.36), tones[2])
    c.box('City | ground', (470,470,0.25), (0,0,-78), tones[2])
    for i in range(-4,5):
        for j in range(-4,5):
            if i==j==0:
                continue
            px, py = i*29+rng.uniform(-2,2), j*29+rng.uniform(-2,2)
            w, d = rng.uniform(14,21), rng.uniform(13,21)
            top = rng.uniform(-32,-8) if max(abs(i),abs(j)) < 2 else rng.uniform(-20,22)
            wall = tones[(abs(i*3 + j*5)) % len(tones)]
            tower = c.place('City | tower', None, (px,py,top))
            c.box('City | offices', (w,d,top+79), (0,0,-(top+79)/2), wall, tower)
            c.box('City | roof', (w+0.2,d+0.2,0.4), (0,0,0), cap_mat, tower)
            c.box('City | lift', (w*0.38,d*0.32,2.4), (0.8,0,1.2), wall, tower)


def build_roof():
    steel = c.mat_flat_matte('Roof | flat steel', (0.36,0.41,0.47))
    dark = c.mat_flat_matte('Roof | flat graphite', (0.065,0.078,0.095))
    deck = helipad()
    perimeter(deck, steel, dark)
    plant(steel, dark)
    skyline(steel, dark)
    plate = c.make_marker_plate('GRID 93', c.TEXTURES/'caracal_grid_id93.png', SIDE, flat=True)
    return next(o for o in plate.children if o.name.endswith('artwork'))


def footprint(drone, intrinsics):
    """Intersect the four sensor *edges*, half a pixel past the corner centers."""
    fx, fy, _, _ = intrinsics
    half_x, half_y = BELLY[0]/(2*fx), BELLY[1]/(2*fy)
    rotation = drone.rotation_euler.to_matrix()
    p = drone.location
    corners = []
    for sx,sy in [(-1,-1), (1,-1), (1,1), (-1,1)]:
        ray = rotation @ Vector((sx*half_x, sy*half_y, -1))
        corners.append(p + ray*((0.002-p.z)/ray.z))
    return corners


class Frustum:
    """Reusable camera-only geometry. Never lights, reflects in or shadows the pad."""
    def __init__(self):
        # The first frame_set evaluates every curve before update() runs.
        # Start with distinct points so Cycles never sees zero-length paths.
        origin = (0,0,1)
        base = [(-1,-1,0), (1,-1,0), (1,1,0), (-1,1,0)]
        wire = c.mat_emissive('FoV | edge', (0.0,0.85,1.0), 2.8)
        self.rays = [c.path('FoV | ray', [origin, p], 0.001, wire) for p in base]
        self.outline = c.path('FoV | ground', base, 0.001, wire, cyclic=True)
        self.shell = c.mesh('FoV | projection', [origin, *base],
                            [(0,1+i,1+(i+1)%4) for i in range(4)], c.mat_fov_frustum())
        self.objects = [self.shell, self.outline, *self.rays]
        for obj in self.objects:
            obj.visible_shadow = obj.visible_glossy = obj.visible_diffuse = False
            obj.visible_transmission = obj.visible_volume_scatter = False

    def show(self, visible):
        for obj in self.objects:
            obj.hide_render = not visible

    def update(self, center, corners):
        radius = 0.0012 + 0.0028*center.z
        self.outline.data.bevel_depth = radius*1.35
        for v, pos in zip(self.shell.data.vertices, [center, *corners]):
            v.co = pos
        self.shell.data.update()
        for i, ray in enumerate(self.rays):
            ray.data.bevel_depth = radius
            p, q = ray.data.splines[0].points
            p.co = (*center, 1)
            q.co = (*corners[i], 1)
            self.outline.data.splines[0].points[i].co = q.co


def track(camera_obj, drone, corners, frame):
    """Dolly along a smooth orbit. Fit the perspective bounds, including depth."""
    z = drone.location.z
    orbit = 10 - 33*smoothstep(0,36,frame) + 56*smoothstep(36,83,frame)
    az = math.radians(orbit)
    el = math.radians(7 + 20*smoothstep(0, 25, 83-frame) + 16*smoothstep(44, 20, frame) + 5*smoothstep(20, 0, frame))
    back = Vector((math.sin(az)*math.cos(el), -math.cos(az)*math.cos(el), math.sin(el)))
    right = Vector((math.cos(az), math.sin(az), 0))
    up = back.cross(right)
    focus = Vector((0,0,(0.33-0.105*smoothstep(3, 10, z))*z + 0.055))
    bounds = list(corners)
    rotation = drone.rotation_euler.to_matrix()
    for sx in (-1,1):
        for sy in (-1,1):
            bounds.append(Vector((sx*0.232,sy*0.232,0)))
            for i in range(24):
                a = math.tau*i/24
                tip = (sx*0.17+0.125*math.cos(a), sy*0.17+0.125*math.sin(a), 0.11)
                bounds.append(drone.location + rotation @ Vector(tip))
    bounds.append(drone.location + rotation @ Vector((0,0,0.15)))

    # Solve |u| <= half sensor at each depth. Smooth the max to avoid a
    # visible kink when a different corner or rotor becomes limiting.
    w, h, lens = CHASE
    # Let the rotors approach the frame edges in the final close-up.
    tan_x = (0.91 + 0.045*smoothstep(65, 83, frame))*16/lens
    lengths = []
    for point in bounds:
        p = point-focus
        lengths.extend([back.dot(p)+abs(right.dot(p))/tan_x,
                        back.dot(p)+abs(up.dot(p))*w/(h*tan_x)])
    peak = max(lengths)
    distance = peak*(sum((max(0,d)/peak)**52 for d in lengths))**(1/52)
    camera_obj.location = focus + back*distance
    c.look_at(camera_obj, focus)
    # Keep background crisp (zero DoF bokeh blur) for sharp stylized shading & tiny GIF palettes.
    camera_obj.data.dof.use_dof = False


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=('keyframes','full'), default='keyframes')
    parser.add_argument('--start', type=int, default=0, help='First full-sequence frame (inclusive)')
    parser.add_argument('--end', type=int, default=83, help='Last full-sequence frame (inclusive)')
    parser.add_argument('--samples', type=int, help='Override both cameras (defaults 28 chase, 20 belly)')
    parser.add_argument('--skip-existing', action='store_true')
    args = parser.parse_args(argv)
    if not 0 <= args.start <= args.end < 84:
        parser.error('Expected 0 <= start <= end <= 83')
    if args.samples is not None and args.samples <= 0:
        parser.error('Samples must be positive')
    return args


def save_json(filename, data):
    temp = filename.with_suffix('.json.tmp')
    temp.write_text(json.dumps(data, indent=2)+'\n')
    temp.replace(filename)


def render_view(scene, cam, filename, samples, belly):
    spec = BELLY if belly else CHASE
    c.setup_cycles_cpu(scene, *spec[:2], samples=samples,
                       view_transform='Standard',
                       exposure=0.0 if belly else 0.05,
                       max_bounces=2,
                       diffuse_bounces=1,
                       glossy_bounces=0 if belly else 1)
    scene.camera = cam
    # Only complete files are visible to an interrupted run's --skip-existing.
    tmp = filename.with_suffix('.part.png')
    scene.render.filepath = str(tmp)
    start = time.perf_counter()
    bpy.ops.render.render(write_still=True)
    tmp.replace(filename)
    elapsed = time.perf_counter()-start
    print(f'{filename.name}  {samples} spp  {elapsed:.3f} s', flush=True)
    return dict(samples=samples, seconds=round(elapsed, 6))


def main(args):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    c.setup_cycles_cpu(scene, *BELLY[:2], samples=10, max_bounces=2)
    scene.frame_start, scene.frame_end = 0, 83
    scene.render.fps = 24
    for f, name in zip(ANCHORS, ('kf_01_15m', 'kf_02_5m', 'kf_03_1p5m', 'kf_04_0p40m', 'kf_05_0p18m')):
        scene.timeline_markers.new(name, frame=f)
    frames = list(ANCHORS) if args.mode == 'keyframes' else range(args.start, args.end+1)
    for folder in ('belly','third_person','timings'):
        (OUTPUT/folder).mkdir(parents=True, exist_ok=True)

    drone = c.build_quadcopter(flat=True)
    belly, calibration = camera('Belly | calibrated', BELLY, drone)
    chase, _ = camera('Chase | 38 mm', CHASE)
    rows = trajectory(calibration)
    save_json(OUTPUT/'trajectory.json', rows)
    cone = None
    for frame in frames:
        paths = {view: OUTPUT/view/f'{view}_{frame:04d}.png' for view in ('belly','third_person')}
        pending = [view for view,file in paths.items() if not (args.skip_existing and file.is_file())]
        if not pending:
            print(f'Skipping frame {frame:04d} (both views present)')
            continue
        if cone is None:
            daylight(scene, build_roof())
            cone = Frustum()
        move_drone(scene, drone, rows[frame])
        corners = footprint(drone, calibration)
        track(chase, drone, corners, frame)
        cone.update(drone.location, corners)
        timing = OUTPUT/'timings'/f'{frame:04d}.json'
        stats = json.loads(timing.read_text()) if timing.exists() else {}
        for view in pending:
            is_belly = view == 'belly'
            cone.show(not is_belly)
            samples = args.samples or (10 if is_belly else 12)
            stats[view] = render_view(scene, belly if is_belly else chase, paths[view], samples, is_belly)
            save_json(timing, stats)
    print('Landing render complete', flush=True)


if __name__ == '__main__':
    main(parse_args(sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else []))
