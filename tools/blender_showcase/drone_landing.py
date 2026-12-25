"""Single 450 mm CARACAL_SC2 (500 mm pad) multi-scale landing approach (CPU-only flat/cel Cycles)."""
import argparse
import json
import math
import os
from pathlib import Path
import sys
import time

import bpy
from mathutils import Vector

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))
import common as c

ROOT = Path(os.environ.get('CARACAL_WORK_ROOT') or SCRIPT_DIR.parent)
OUTPUT = ROOT / 'renders' / 'drone_landing'
BELLY = (1320, 1328, 24.0)
CHASE = (942, 948, 38.0)
SIDE = 0.45
ANCHORS = {0: 15.0, 20: 5.0, 42: 1.5, 64: 0.40, 83: 0.18}


def ensure_m3_texture() -> Path:
    """Ensure the exact 2640x2640 CARACAL_SC2 ID #93 print texture exists via libcaracal 1.0."""
    tex_dir = Path(os.environ.get('CARACAL_TEXTURES_DIR') or c.TEXTURES)
    tex_dir.mkdir(parents=True, exist_ok=True)
    tex_path = tex_dir / 'caracal_sc2_id93.png'
    if tex_path.is_file():
        return tex_path
    py_bind = REPO_ROOT / 'bindings' / 'python'
    if str(py_bind) not in sys.path:
        sys.path.insert(0, str(py_bind))
    import caracal
    # 2640 = 66 * 40 aligns every M3 fine cell and pip boundary to exact integer pixels (quiet=0.0).
    raw = bytes(caracal.render(caracal.SC2, 93, pixels=2640, quiet=0.0))
    img = bpy.data.images.new('caracal_sc2_id93_gen', width=2640, height=2640, alpha=False)
    # Write lossless PNG directly via zlib/struct so Blender's bundled Python needs zero external PIL.
    import struct
    import zlib
    rows = []
    for y in range(2640):
        rows.append(b'\x00' + raw[y * 2640:(y + 1) * 2640])
    def chunk(tag, data):
        return struct.pack('>I', len(data)) + tag + data + struct.pack('>I', zlib.crc32(tag + data) & 0xffffffff)
    ihdr = struct.pack('>IIBBBBB', 2640, 2640, 8, 0, 0, 0, 0)
    png_bytes = b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', ihdr) + chunk(b'IDAT', zlib.compress(b''.join(rows), 6)) + chunk(b'IEND', b'')
    tex_path.write_bytes(png_bytes)
    bpy.data.images.remove(img)
    return tex_path


def daylight(scene):
    """Zero-noise flat daylight sky (camera rays only) + crisp directional sun for clean cel shadows."""
    world = scene.world = bpy.data.worlds.new('Flat cel daylight')
    world.use_nodes = True
    bg = world.node_tree.nodes['Background']
    bg.inputs['Strength'].default_value = 1.0

    # Zero diffuse sky rays -> zero Monte Carlo hemisphere noise across flat polygons!
    ray = world.node_tree.nodes.new('ShaderNodeLightPath')
    mix = world.node_tree.nodes.new('ShaderNodeMixRGB')
    mix.inputs[1].default_value = (0.0, 0.0, 0.0, 1.0)       # 0 diffuse sky noise
    mix.inputs[2].default_value = (0.24, 0.36, 0.52, 1.0)    # clean flat architectural sky
    world.node_tree.links.new(ray.outputs['Is Camera Ray'], mix.inputs[0])
    world.node_tree.links.new(mix.outputs[0], bg.inputs['Color'])

    sun_elev = math.radians(50)
    sun_rot = math.radians(128)
    light = bpy.data.lights.new('Crisp cel sunlight', 'SUN')
    light.energy = 2.05
    light.angle = 0.0  # Razor-sharp deterministic shadow edge (0 penumbra noise -> tiny GIF delta)
    light.color = (1.0, 0.99, 0.97)
    light.use_shadow = True
    sun = c.place('Crisp cel sunlight', light, (math.sin(sun_rot), math.cos(sun_rot), math.tan(sun_elev)))
    c.look_at(sun, (0, 0, 0))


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
        sway = smoothstep(0.55, 2.4, z)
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
    """Flat, segmented geometric pad paint cleanly above the landing disc."""
    verts, faces = [], []
    segments = max(8, 192//count)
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
    """Minimalist flat-shaded rooftop landing deck with zero peripheral noise or gravel dithering."""
    deck = c.mat_flat_matte('Deck | flat slate', (0.158, 0.186, 0.224))
    pad_disc = c.mat_flat_matte('Deck | inner pad', (0.102, 0.124, 0.156))
    gold = c.mat_flat_matte('Paint | flat gold', (0.90, 0.64, 0.08))
    chalk = c.mat_flat_matte('Paint | flat chalk', (0.72, 0.77, 0.83))

    # Wide uniform flat ground plane so orbiting chase camera sees a clean horizon with zero background clutter.
    c.box('Roof | flat ground', (420, 420, 0.44), (0, 0, -0.225), deck)
    c.cylinder('Deck | landing circle', 2.25, 0.0002, (0, 0, -0.0049), pad_disc, sides=96)
    stripe_ring(2.05, 0.11, 1, 1.0, gold, z=-0.0044)
    stripe_ring(1.12, 0.052, 12, 0.55, chalk, z=-0.0044)

    for i in range(4):
        quadrant = c.place('Paint | quadrant', None, (0, 0, -0.0043))
        quadrant.rotation_euler.z = i * math.pi / 2
        # Crisp stenciled corner L-brackets outside the 500 mm square mounting plate
        a, b, d = 0.355, 0.355 - 0.150, 0.355 - 0.034
        c.mesh('Paint | corner', [(b,d,0), (d,d,0), (d,b,0), (a,b,0), (a,a,0), (b,a,0)],
               [(0,1,2,3,4,5)], gold, parent=quadrant)
        # Single clean approach chevron per cardinal axis
        y = 1.46
        c.mesh('Paint | inward arrow', [(-0.26,y+0.19,0), (-0.26,y+0.10,0),
               (0,y,0), (0.26,y+0.10,0), (0.26,y+0.19,0), (0,y+0.09,0)],
               [(0,1,2,3,4,5)], chalk, parent=quadrant)
    return deck


def perimeter(steel, dark):
    """Four clean flat safety bollards around the pad circle for 3D depth perception."""
    orange = c.mat_flat_matte('Safety | flat orange', (0.94, 0.28, 0.04))
    white = c.mat_flat_matte('Safety | flat reflector', (0.86, 0.90, 0.94))
    amber = c.mat_emissive('Safety | beacon', (1.0, 0.52, 0.05), 1.0)
    for degrees in (45, 135, 225, 315):
        angle = math.radians(degrees)
        p = c.place('Safety | bollard', None, (2.85*math.cos(angle), 2.85*math.sin(angle), -0.005))
        c.cylinder('Beacon | base', 0.10, 0.024, (0,0,0.012), dark, p, sides=16)
        c.cylinder('Bollard | shaft', 0.058, 0.46, (0,0,0.25), orange, p, sides=20)
        for z in (0.19, 0.35):
            c.cylinder('Bollard | tape', 0.059, 0.065, (0,0,z), white, p, sides=20)
        c.cylinder('Beacon | shroud', 0.070, 0.050, (0,0,0.49), steel, p, sides=20)
        c.cylinder('Beacon | lamp', 0.055, 0.044, (0,0,0.535), amber, p, sides=20)


def build_roof():
    steel = c.mat_flat_matte('Roof | flat steel', (0.40, 0.46, 0.53))
    dark = c.mat_flat_matte('Roof | flat graphite', (0.070, 0.085, 0.106))
    helipad()
    perimeter(steel, dark)
    tex_path = ensure_m3_texture()
    c.make_marker_plate('SC2 93', tex_path, SIDE, border_margin=0.025, flat=True)


def footprint(drone, intrinsics):
    """Intersect the four sensor edges, half a pixel past the corner centers."""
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
    """High-contrast 3D camera scan cone (never shadows or lights the marker pad)."""
    def __init__(self):
        origin = (0,0,1)
        base = [(-1,-1,0), (1,-1,0), (1,1,0), (-1,1,0)]
        wire = c.mat_emissive('FoV | edge', (0.0, 0.96, 1.0), 1.0)
        self.rays = [c.path('FoV | ray', [origin, p], 0.002, wire) for p in base]
        self.outline = c.path('FoV | ground', base, 0.003, wire, cyclic=True)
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
        radius = 0.0024 + 0.0048*center.z
        self.outline.data.bevel_depth = radius*1.65
        for v, pos in zip(self.shell.data.vertices, [center, *corners]):
            v.co = pos
        self.shell.data.update()
        for i, ray in enumerate(self.rays):
            ray.data.bevel_depth = radius*1.15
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
            bounds.append(Vector((sx*0.250,sy*0.250,0)))
            for i in range(24):
                a = math.tau*i/24
                tip = (sx*0.17+0.125*math.cos(a), sy*0.17+0.125*math.sin(a), 0.11)
                bounds.append(drone.location + rotation @ Vector(tip))
    bounds.append(drone.location + rotation @ Vector((0,0,0.15)))

    w, h, lens = CHASE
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
    camera_obj.data.dof.use_dof = False


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=('keyframes','full'), default='keyframes')
    parser.add_argument('--start', type=int, default=0, help='First full-sequence frame (inclusive)')
    parser.add_argument('--end', type=int, default=83, help='Last full-sequence frame (inclusive)')
    parser.add_argument('--samples', type=int, help='Override both cameras (defaults 16 CPU AA samples)')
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
    c.setup_flat_cycles_cpu(scene, *spec[:2], samples=samples, exposure=0.0)
    scene.camera = cam
    tmp = filename.with_suffix('.part.png')
    scene.render.filepath = str(tmp)
    start = time.perf_counter()
    bpy.ops.render.render(write_still=True)
    tmp.replace(filename)
    elapsed = time.perf_counter()-start
    print(f'{filename.name}  {samples} spp (CPU flat)  {elapsed:.3f} s', flush=True)
    return dict(samples=samples, seconds=round(elapsed, 6))


def main(args):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    c.setup_flat_cycles_cpu(scene, *BELLY[:2], samples=16)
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
            build_roof()
            daylight(scene)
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
            z_cur = rows[frame]['z_m']
            # High-altitude belly frames span ~30-90 px across 66x66 M3 fine cells: use 96 stratified
            # primary AA rays (<0.4s at 0 bounces) so subpixel optical integration is completely alias-free.
            default_spp = (96 if z_cur > 2.5 else (32 if z_cur > 0.9 else 16)) if is_belly else 16
            samples = args.samples or default_spp
            stats[view] = render_view(scene, belly if is_belly else chase, paths[view], samples, is_belly)
            save_json(timing, stats)
    print('Landing render complete', flush=True)


if __name__ == '__main__':
    main(parse_args(sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else []))
