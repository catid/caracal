"""Metre-scale geometry and path tracing materials for the Caracal scenes (Blender 4.3+)."""
import math
import os
from pathlib import Path

import bpy
from mathutils import Quaternion, Vector

TEXTURES = Path(os.environ.get("CARACAL_TEXTURES_DIR") or (Path(__file__).resolve().parents[1] / "textures"))
Z_AXIS = Vector((0, 0, 1))
TAU = math.tau


def setup_cycles_cpu(scene, width, height, samples=32, view_transform='Standard',
                     exposure=0.0, max_bounces=6, diffuse_bounces=None, glossy_bounces=None,
                     denoise=True):
    scene.render.engine = 'CYCLES'
    bpy.context.preferences.addons['cycles'].preferences.compute_device_type = 'NONE'
    scene.cycles.device = 'CPU'
    scene.render.threads_mode = 'FIXED'
    scene.render.threads = int(os.environ.get('CARACAL_BLENDER_THREADS', '16'))
    scene.cycles.use_denoising = denoise
    if denoise:
        scene.cycles.denoiser = 'OPENIMAGEDENOISE'
        scene.cycles.denoising_use_gpu = False
        scene.cycles.denoising_input_passes = 'RGB_ALBEDO_NORMAL'
    scene.cycles.samples = samples
    scene.cycles.use_adaptive_sampling = False
    scene.cycles.max_bounces = max_bounces
    scene.cycles.diffuse_bounces = min(2, max_bounces) if diffuse_bounces is None else diffuse_bounces
    scene.cycles.glossy_bounces = min(3, max_bounces) if glossy_bounces is None else glossy_bounces
    scene.cycles.transmission_bounces = min(2, max_bounces)
    scene.cycles.transparent_max_bounces = 6
    scene.cycles.sample_clamp_indirect = 3.0
    scene.render.resolution_x = width
    scene.render.resolution_y = height
    scene.render.resolution_percentage = 100
    scene.render.pixel_aspect_x = scene.render.pixel_aspect_y = 1.0
    scene.render.image_settings.file_format = 'PNG'
    scene.render.image_settings.color_mode = 'RGB'
    scene.render.image_settings.color_depth = '8'
    scene.view_settings.view_transform = view_transform
    scene.view_settings.look = 'None'
    scene.view_settings.exposure = exposure
    scene.view_settings.gamma = 1.0


def setup_flat_cycles_cpu(scene, width, height, samples=16, exposure=0.0):
    """Zero-bounce, zero-noise deterministic CPU path tracing setup for crisp flat/cel GIF compression."""
    setup_cycles_cpu(
        scene, width, height,
        samples=samples,
        view_transform='Standard',
        exposure=exposure,
        max_bounces=0,
        diffuse_bounces=0,
        glossy_bounces=0,
        denoise=False,
    )
    scene.cycles.transmission_bounces = 0
    scene.cycles.volume_bounces = 0
    scene.cycles.filter_width = 1.15


def set_pinhole_camera(cam_obj, width, height, lens_mm, sensor_width=32.0):
    cam = cam_obj.data
    cam.type = 'PERSP'
    cam.sensor_fit = 'HORIZONTAL'
    cam.sensor_width = sensor_width
    cam.lens = lens_mm
    cam.shift_x = cam.shift_y = 0.0
    cam.dof.use_dof = False
    cam.clip_start = 0.003
    cam.clip_end = 600
    f = width * lens_mm / sensor_width
    return f, f, (width - 1) * 0.5, (height - 1) * 0.5


def look_at(obj, target_pt, up_axis='Y', roll_deg=0.0):
    """Point local -Z at a target in the object's parent coordinates."""
    aim = (Vector(target_pt) - obj.location).to_track_quat('-Z', up_axis)
    obj.rotation_mode = 'QUATERNION'
    obj.rotation_quaternion = aim @ Quaternion(Z_AXIS, math.radians(roll_deg))


# Geometry is made at its final size so that bevels, bump and Object coordinates
# are in metres, even on thin plates. No active-object or selection dependency.
def place(name, data, location, parent=None, mat=None):
    obj = bpy.data.objects.new(name, data)
    bpy.context.scene.collection.objects.link(obj)
    obj.parent = parent
    obj.location = location
    if mat is not None:
        data.materials.append(mat)
    return obj


def mesh(name, verts, faces, mat, location=(0, 0, 0), parent=None, bevel=0):
    data = bpy.data.meshes.new(name)
    data.from_pydata(verts, [], faces)
    data.update()
    obj = place(name, data, location, parent, mat)
    if bevel:
        mod = obj.modifiers.new('Machined edge', 'BEVEL')
        mod.segments = 3
        mod.width = bevel
        mod.harden_normals = True
        obj.modifiers.new('Face normals', 'WEIGHTED_NORMAL')
    return obj


def prism(name, outline, depth, location, mat, parent=None, bevel=0):
    """Extrude a counterclockwise XY outline, centered vertically."""
    n = len(outline)
    verts = [(x, y, z) for z in (-depth/2, depth/2) for x, y in outline]
    faces = [tuple(reversed(range(n))), tuple(range(n, 2*n))]
    faces += [(i, (i+1) % n, n+(i+1) % n, n+i) for i in range(n)]
    return mesh(name, verts, faces, mat, location, parent, bevel)


def box(name, size, location, mat, parent=None, bevel=0):
    x, y, z = size
    return prism(name, [(-x/2, -y/2), (x/2, -y/2), (x/2, y/2), (-x/2, y/2)],
                 z, location, mat, parent, bevel)


def cylinder(name, radius, depth, location, mat, parent=None, bevel=0, sides=32):
    pts = [(radius*math.cos(TAU*i/sides), radius*math.sin(TAU*i/sides)) for i in range(sides)]
    obj = prism(name, pts, depth, location, mat, parent, bevel)
    if sides > 8:
        for face in list(obj.data.polygons)[2:]:
            face.use_smooth = True
    return obj


def tube(name, start, end, radius, mat, parent=None, sides=16):
    v = Vector(end) - Vector(start)
    obj = cylinder(name, radius, v.length, Vector(start) + v/2, mat, parent, sides=sides)
    obj.rotation_mode = 'QUATERNION'
    obj.rotation_quaternion = Z_AXIS.rotation_difference(v.normalized())
    return obj


def path(name, points, radius, mat, parent=None, cyclic=False):
    data = bpy.data.curves.new(name, 'CURVE')
    data.dimensions = '3D'
    data.bevel_depth = radius
    data.bevel_resolution = 2
    data.use_fill_caps = True
    spline = data.splines.new('POLY')
    spline.points.add(len(points) - 1)
    for p, xyz in zip(spline.points, points):
        p.co = (*xyz, 1)
    spline.use_cyclic_u = cyclic
    return place(name, data, (0, 0, 0), parent, mat)


def _node(mat, kind, **properties):
    n = mat.node_tree.nodes.new('ShaderNode' + kind)
    for k, v in properties.items():
        setattr(n, k, v)
    return n


def _feed(mat, socket, value):
    if isinstance(value, bpy.types.NodeSocket):
        mat.node_tree.links.new(value, socket)
    else:
        socket.default_value = value


def _math(mat, op, *values):
    n = _node(mat, 'Math', operation=op)
    for i, value in enumerate(values):
        _feed(mat, n.inputs[i], value)
    return n.outputs[0]


def _mix(mat, factor, a, b, mode='MIX'):
    n = _node(mat, 'MixRGB', blend_type=mode)
    for index, value in enumerate((factor, a, b)):
        _feed(mat, n.inputs[index], value)
    return n.outputs[0]


def _ramp(mat, fac, stops):
    n = _node(mat, 'ValToRGB')
    _feed(mat, n.inputs[0], fac)
    elements = n.color_ramp.elements
    elements.remove(elements[1])
    for i, (pos, val) in enumerate(stops):
        e = elements.new(pos) if i else elements[0]
        e.position = pos
        e.color = (*val, 1) if isinstance(val, tuple) else (val, val, val, 1)
    return n.outputs[0]


def _noise(mat, vector, scale, detail=3.0):
    n = _node(mat, 'TexNoise')
    _feed(mat, n.inputs['Vector'], vector)
    n.inputs['Scale'].default_value = scale
    n.inputs['Detail'].default_value = detail
    n.inputs['Roughness'].default_value = 0.66
    return n.outputs['Fac']


def _bump(mat, bsdf, height, distance, strength):
    n = _node(mat, 'Bump')
    _feed(mat, n.inputs['Height'], height)
    n.inputs['Distance'].default_value = distance
    n.inputs['Strength'].default_value = strength
    _feed(mat, bsdf.inputs['Normal'], n.outputs['Normal'])


def mat_anodized_metal(name, base_color, roughness=0.32, metallic=0.88):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes['Principled BSDF']
    bsdf.inputs['Base Color'].default_value = (*base_color[:3], 1.0)
    bsdf.inputs['Roughness'].default_value = roughness
    bsdf.inputs['Metallic'].default_value = metallic
    return mat


def mat_flat_matte(name, base_color, ambient=0.58, direct=0.44):
    """Deterministic zero-noise flat/cel material: constant ambient Emission + pure Lambertian Sun step.
    Produces 100% uniform solid RGB fills across flat polygons (zero dithering, tiny GIF palettes)."""
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    mat.node_tree.nodes.clear()
    col = (*base_color[:3], 1.0)
    em = _node(mat, 'Emission')
    em.inputs['Color'].default_value = col
    em.inputs['Strength'].default_value = ambient
    diff = _node(mat, 'BsdfDiffuse')
    diff.inputs['Color'].default_value = tuple(c * direct for c in base_color[:3]) + (1.0,)
    diff.inputs['Roughness'].default_value = 0.0
    add = _node(mat, 'AddShader')
    _feed(mat, add.inputs[0], em.outputs[0])
    _feed(mat, add.inputs[1], diff.outputs[0])
    _feed(mat, _node(mat, 'OutputMaterial').inputs['Surface'], add.outputs[0])
    mat.cycles.emission_sampling = 'NONE'
    return mat


def mat_flat_translucent(name, base_color, alpha=0.20):
    """Deterministic noise-free translucent flat shader (zero Russian-roulette alpha speckle)."""
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    mat.node_tree.nodes.clear()
    trans = _node(mat, 'BsdfTransparent')
    trans.inputs['Color'].default_value = (1.0, 1.0, 1.0, 1.0)
    em = _node(mat, 'Emission')
    em.inputs['Color'].default_value = (*base_color[:3], 1.0)
    em.inputs['Strength'].default_value = 1.0
    mix = _node(mat, 'MixShader')
    mix.inputs['Fac'].default_value = alpha
    _feed(mat, mix.inputs[1], trans.outputs[0])
    _feed(mat, mix.inputs[2], em.outputs[0])
    _feed(mat, _node(mat, 'OutputMaterial').inputs['Surface'], mix.outputs[0])
    mat.cycles.emission_sampling = 'NONE'
    return mat


def mat_flat_rotor_disc(alpha=0.18):
    """Uniform clean flat translucent rotor disc (no radial noise ramp for crisp GIF compression)."""
    return mat_flat_translucent('Rotor | flat disc', (0.09, 0.12, 0.16), alpha=alpha)


def make_marker_plate(name, tex_path, side_m, location=(0, 0, 0), plate_thick=0.004,
                      border_margin=0.022, roughness=0.78, flat=False):
    """Return the assembly root. Its origin is the printed surface center."""
    tex_path = Path(tex_path).resolve(strict=True)
    allowed_dir = Path(os.environ.get("CARACAL_TEXTURES_DIR") or TEXTURES).resolve()
    if not tex_path.is_relative_to(allowed_dir):
        raise ValueError('Use original Caracal textures from the project textures directory')
    root = place(name, None, location)
    if flat:
        dark = mat_flat_matte(name+' | gunmetal', (0.065, 0.082, 0.105))
        steel = mat_flat_matte(name+' | stainless', (0.48, 0.53, 0.59))
        rubber = mat_flat_matte(name+' | gasket', (0.030, 0.035, 0.042))
        apron = mat_emissive(name+' | quiet apron', (0.83, 0.83, 0.83), 0.95)
    else:
        dark = mat_anodized_metal(name+' | gunmetal', (0.085, 0.109, 0.135))
        steel = mat_anodized_metal(name+' | stainless', (0.55, 0.61, 0.66), 0.25, 0.94)
        rubber = mat_anodized_metal(name+' | gasket', (0.022, 0.025, 0.028), 0.8, 0.0)
        apron = None
    width = side_m + 2*border_margin
    top = -0.0004
    box(name+' | deck', (width, width, plate_thick), (0, 0, top-plate_thick/2),
        dark, root, 0 if flat else min(0.00125, plate_thick/3))
    if apron is not None:
        # Crisp white quiet-zone apron inside the bolted rim (matches 500 mm landing pad SVG)
        aw = side_m + border_margin * 0.95
        mesh(name+' | apron', [(-aw/2,-aw/2,-0.00015), (aw/2,-aw/2,-0.00015),
                               (aw/2,aw/2,-0.00015), (-aw/2,aw/2,-0.00015)],
             [(0,1,2,3)], apron, parent=root)
    box(name+' | seal', (width-0.004, width-0.004, 0.0007),
        (0, 0, top-plate_thick-0.00035), rubber, root, 0 if flat else 0.00022)
    offset = (side_m+border_margin)/2
    r = min(0.005, border_margin*0.24)
    for x in (-offset, offset):
        for y in (-offset, offset):
            cylinder('Washer', r*1.38, r*0.16, (x,y,top+r*0.08), steel, root, 0 if flat else r*0.04)
            cylinder('Hex bolt', r, r*0.52, (x,y,top+r*0.42), steel, root, 0 if flat else r*0.065, 6)
            cylinder('Hex drive', r*0.45, r*0.01, (x,y,top+r*0.68), dark, root, sides=6)

    if flat:
        # Unshadowed uniform matte print reflectance (~12 DN black, ~230 DN white < 246 DN glare gate)
        # sampled through real 3D pinhole perspective & 16-spp spatial anti-aliasing.
        mat = bpy.data.materials.new(name+' | flat matte print')
        mat.use_nodes = True
        mat.node_tree.nodes.clear()
        tex_node = _node(mat, 'TexImage')
        tex_node.image = bpy.data.images.load(str(tex_path), check_existing=True)
        tex_node.interpolation = 'Closest'
        tex_node.extension = 'EXTEND'
        em = _node(mat, 'Emission')
        em.inputs['Strength'].default_value = 0.95
        _feed(mat, em.inputs['Color'], tex_node.outputs['Color'])
        _feed(mat, _node(mat, 'OutputMaterial').inputs['Surface'], em.outputs[0])
        mat.cycles.emission_sampling = 'NONE'
    else:
        mat = mat_anodized_metal(name+' | matte print', (1,1,1), roughness, 0)
        bsdf = mat.node_tree.nodes['Principled BSDF']
        bsdf.inputs['Specular IOR Level'].default_value = 0.18
        tex_node = _node(mat, 'TexImage')
        tex_node.image = bpy.data.images.load(str(tex_path), check_existing=True)
        tex_node.interpolation = 'Closest'
        tex_node.extension = 'EXTEND'
        _feed(mat, bsdf.inputs['Base Color'], tex_node.outputs['Color'])

    h = side_m/2
    plane = mesh(name+' | artwork', [(-h,-h,0), (h,-h,0), (h,h,0), (-h,h,0)],
                 [(0,1,2,3)], mat, parent=root)
    uv = plane.data.uv_layers.new()
    for loop, xy in zip(uv.data, [(0,0), (1,0), (1,1), (0,1)]):
        loop.uv = xy
    return root


def mat_concrete_rooftop(paint=None):
    """Broom-finished concrete. World-space pores continue through the worn paint."""
    mat = mat_anodized_metal('Deck | cement' if paint is None else 'Deck | road paint',
                            (0.3, 0.3, 0.3), 0.83, 0)
    bsdf = mat.node_tree.nodes['Principled BSDF']
    xyz = _node(mat, 'NewGeometry').outputs['Position']
    stains = _noise(mat, xyz, 0.78, 5)
    grain = _noise(mat, xyz, 38)
    sand = _noise(mat, xyz, 420, 2)
    chips = _node(mat, 'TexVoronoi')
    chips.inputs['Scale'].default_value = 110
    _feed(mat, chips.inputs['Vector'], xyz)
    pits = _ramp(mat, chips.outputs['Distance'], [(0.09, 0.05), (0.29, 0.75), (0.64, 1.0)])

    def op(fn, a, b):
        return _math(mat, fn, a, b)

    # 2.8 m panels with a shallow saw cut and a darker damp edge.
    axes = _node(mat, 'SeparateXYZ')
    _feed(mat, axes.inputs[0], xyz)
    cuts = [op('PINGPONG', op('ADD', axis, 1.4), 1.4) for axis in axes.outputs[:2]]
    joints = _ramp(mat, op('MINIMUM', *cuts), [(0.003, 0.12), (0.006, 0.72), (0.04, 1)])
    mottling = op('ADD', op('MULTIPLY', stains, 0.67), op('MULTIPLY', grain, 0.33))
    color = _ramp(mat, mottling, [(0.23, (0.095, 0.103, 0.114)),
                                  (0.50, (0.29, 0.30, 0.305)),
                                  (0.78, (0.48, 0.465, 0.43))])
    if paint is not None:
        wear = op('ADD', op('MULTIPLY', grain, 0.6), op('MULTIPLY', sand, 0.4))
        color = _mix(mat, _ramp(mat, wear, [(0.34, 0.04), (0.47, 0.94)]), color, (*paint, 1))
    flecks = op('MULTIPLY', sand, pits)
    color = _mix(mat, 0.54, color, flecks, 'MULTIPLY')
    _feed(mat, bsdf.inputs['Base Color'], _mix(mat, 1, color, joints, 'MULTIPLY'))
    height = op('ADD', op('MULTIPLY', flecks, 0.52), joints)
    _bump(mat, bsdf, height, 0.002, 0.54)
    return mat


def mat_carbon_fiber():
    """2/2 twill. Stagger the over/under pattern one tow per row."""
    mat = mat_anodized_metal('Aerospace | 2x2 twill', (0.03, 0.04, 0.05), 0.38, 0.41)
    bsdf = mat.node_tree.nodes['Principled BSDF']
    sep = _node(mat, 'SeparateXYZ')
    _feed(mat, sep.inputs[0], _node(mat, 'TexCoord').outputs['Object'])
    def op(fn, *args):
        return _math(mat, fn, *args)

    x, y, z = [op('MULTIPLY', a, 540.0) for a in sep.outputs]
    warp, weft = op('ADD', x, z), op('SUBTRACT', y, z)
    course = op('ADD', op('FLOOR', warp), op('FLOOR', weft))
    over = op('LESS_THAN', op('FLOORED_MODULO', course, 4), 2)
    angle_offset = _mix(mat, over, warp, weft)
    dome = op('SINE', op('MULTIPLY', op('FRACT', angle_offset), math.pi))
    weave = _mix(mat, over, (0.018, 0.026, 0.037, 1), (0.083, 0.104, 0.126, 1))
    _feed(mat, bsdf.inputs['Base Color'], _mix(mat, 0.69, weave, dome, 'MULTIPLY'))
    _feed(mat, bsdf.inputs['Roughness'], _ramp(mat, dome, [(0, 0.51), (1, 0.28)]))
    _bump(mat, bsdf, dome, 0.00016, 0.6)
    bsdf.inputs['Coat Weight'].default_value = 0.44
    bsdf.inputs['Coat Roughness'].default_value = 0.19
    return mat


def mat_emissive(name, color, strength=8.0):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    mat.node_tree.nodes.clear()
    emission = _node(mat, 'Emission')
    emission.inputs['Color'].default_value = (*color[:3], 1)
    emission.inputs['Strength'].default_value = strength
    _feed(mat, _node(mat, 'OutputMaterial').inputs['Surface'], emission.outputs[0])
    # Small indicator lamps and visualization geometry are not area lights.
    mat.cycles.emission_sampling = 'NONE'
    return mat


def mat_rotor_blur():
    """An integrated shutter arc with an annular highlight on the blade tips."""
    mat = mat_anodized_metal('Rotor | shutter', (0.038, 0.056, 0.074), 0.28, 0.46)
    bsdf = mat.node_tree.nodes['Principled BSDF']
    coord = _node(mat, 'TexCoord').outputs['Generated']
    dist = _node(mat, 'VectorMath', operation='DISTANCE')
    xy = _node(mat, 'VectorMath', operation='MULTIPLY')
    _feed(mat, xy.inputs[0], coord)
    xy.inputs[1].default_value = (1, 1, 0)
    _feed(mat, dist.inputs[0], xy.outputs[0])
    dist.inputs[1].default_value = (0.5, 0.5, 0)
    r = _math(mat, 'MULTIPLY', dist.outputs['Value'], 2.0)
    alpha = _ramp(mat, r, [(0, 0.66), (0.2, 0.38), (0.68, 0.24), (0.87, 0.16),
                           (0.93, 0.34), (0.96, 0.22), (0.985, 0.44), (1, 0.0)])
    _feed(mat, bsdf.inputs['Alpha'], alpha)
    color = _ramp(mat, r, [(0.89, (0.025,0.035,0.055)), (0.925, (0.82,0.85,0.87)),
                           (0.955, (0.2,0.23,0.27)), (1, (0.62,0.66,0.68))])
    _feed(mat, bsdf.inputs['Base Color'], color)
    return mat


def mat_fov_frustum():
    """Faint cyan on a transparent surface with no refractive distortion."""
    mat = mat_emissive('FoV | shell', (0.0, 0.90, 1.0), 0.068)
    trans = _node(mat, 'BsdfTransparent')
    trans.inputs['Color'].default_value = (0.93, 0.985, 1.0, 1)
    add = _node(mat, 'AddShader')
    _feed(mat, add.inputs[0], trans.outputs[0])
    _feed(mat, add.inputs[1], mat.node_tree.nodes['Emission'].outputs[0])
    _feed(mat, mat.node_tree.nodes['Material Output'].inputs['Surface'], add.outputs[0])
    return mat


def _gimbal(root, black, titanium, steel, cyan, flat=False):
    # Lens front vertex and optical origin coincide. All barrel parts are at z >= 0.
    if flat:
        glass = mat_flat_matte('Sapphire | flat lens', (0.03, 0.12, 0.24))
    else:
        glass = mat_anodized_metal('Sapphire | AR', (0.007, 0.046, 0.114), 0.07, 0.48)
        surface = glass.node_tree.nodes['Principled BSDF']
        surface.inputs['Coat Weight'].default_value = 1
        surface.inputs['Coat Roughness'].default_value = 0.052
        surface.inputs['IOR'].default_value = 1.76
    cylinder('Azimuth bearing', 0.022, 0.008, (0,0,0.037), titanium, root, 0 if flat else 0.001)
    box('Camera | yoke', (0.063,0.028,0.006), (0,0,0.034), black, root, 0 if flat else 0.002)
    box('Camera | sensor', (0.045,0.043,0.022), (0,0,0.019), black, root, 0 if flat else 0.005)
    for sign in (-1, 1):
        x = sign*0.0285
        box('Camera | fork', (0.005,0.02,0.02), (x,0,0.025), titanium, root, 0 if flat else 0.002)
        tube('Camera | pitch servo', (sign*0.021,0,0.019), (sign*0.034,0,0.019), 0.011, black, root)
        tube('Camera | pivot', (sign*0.034,0,0.019), (sign*0.035,0,0.019), 0.006, steel, root)
    for label, r, z, h, mat in [('Helicoid', 0.020, 0.004, 0.008, black),
                                ('Focus ring', 0.0203, 0.005, 0.001, titanium),
                                ('Sapphire ring', 0.018, 0.0015, 0.003, glass),
                                ('Retainer', 0.015, 0.0008, 0.001, steel),
                                ('Objective', 0.014, 0.0, 0.002, glass)]:
        cylinder(label, r, h, (0,0,z+h/2), mat, root, 0 if flat else 0.00032, 32 if flat else 48)
    box('Gimbal | ready', (0.009,0.001,0.002), (0,-0.0216,0.021), cyan, root, 0 if flat else 0.0004)


def _rotor(mount, direction, angle_offset, black, titanium, copper, steel, blur, blade, lamp, flat=False):
    """Motor stack relative to the 65 mm arm axis."""
    b = lambda w: 0 if flat else w
    cylinder('Motor | cradle', 0.024, 0.021, (0,0,0), black, mount, b(0.003))
    cylinder('Motor | navigation band', 0.0238, 0.004, (0,0,-0.006), lamp, mount, b(0.0006))
    cylinder('Motor | isolator', 0.017, 0.005, (0,0,0.012), steel, mount, b(0.0007))
    cylinder('Motor | stator', 0.0188, 0.01, (0,0,0.019), copper, mount, b(0.001))
    if not flat:
        for i in range(12):
            a = i*TAU/12
            cylinder('Motor | copper windings', 0.0028, 0.009,
                     (0.017*math.cos(a), 0.017*math.sin(a), 0.019), copper, mount, 0.001, 12)
    cylinder('Motor | bell', 0.022, 0.014, (0,0,0.030), titanium, mount, b(0.0014))
    if not flat:
        for i in range(8):
            a = i*TAU/8
            box('Motor | cooling slot', (0.005,0.001,0.005),
                (0.022*math.sin(a),-0.022*math.cos(a),0.031), black, mount,
                0.00045).rotation_euler.z = a
    cylinder('Motor | flange', 0.0224, 0.001, (0,0,0.025), steel, mount)
    cylinder('Motor | recess', 0.015, 0.002, (0,0,0.037), black, mount)
    rotor = place('Propeller | shaft', None, (0,0,0.043), mount)
    # Counter-rotating diagonals at just over 5,000 rpm at 24 fps.
    rotor.driver_add('rotation_euler', 2).driver.expression = f'{angle_offset} + frame * {direction*22.39}'
    cylinder('Propeller | spinner', 0.012, 0.013, (0,0,0), black, rotor, b(0.002))
    cylinder('Propeller | lock nut', 0.006, 0.005, (0,0,0.007), steel, rotor, b(0.00065), 6)
    outline = [(0.007,-0.005), (0.027,-0.012), (0.060,-0.013), (0.108,-0.003),
               (0.123,0.013), (0.119,0.017), (0.075,0.009), (0.042,0.011), (0.007,0.005)]
    if direction < 0:
        outline = [(x, -y) for x, y in reversed(outline)]
    for a in (0, math.pi):
        foil = prism('Propeller | swept blade', outline, 0.0013, (0,0,0), blade, rotor)
        foil.rotation_euler = (direction*0.14, 0, a)
        foil.visible_shadow = False
    disc = [(0.125*math.cos(i*TAU/64), 0.125*math.sin(i*TAU/64), 0) for i in range(64)]
    shutter = mesh('Propeller | exposure arc', disc, [tuple(range(64))], blur, parent=rotor)
    shutter.visible_shadow = False


def build_quadcopter(name_prefix="Drone", flat=False):
    """-Y forward, +Z up. The returned local frame is the belly pinhole frame."""
    root = place(name_prefix, None, (0,0,0))
    root.empty_display_size = 0.04
    b = lambda w: 0 if flat else w
    if flat:
        composite = mat_flat_matte('Drone | flat charcoal', (0.095, 0.118, 0.148))
        black = mat_flat_matte('Drone | flat obsidian', (0.048, 0.060, 0.078))
        ti = mat_flat_matte('Drone | flat titanium', (0.32, 0.37, 0.44))
        steel = mat_flat_matte('Drone | flat alloy', (0.64, 0.70, 0.77))
        copper = mat_flat_matte('Drone | flat copper', (0.88, 0.38, 0.10))
        pearl = mat_flat_matte('Drone | flat ice white', (0.88, 0.92, 0.96))
        amber = mat_flat_matte('Drone | flat signal orange', (0.98, 0.34, 0.04))
        red = mat_emissive('Port', (1.0, 0.16, 0.14), 1.0)
        green = mat_emissive('Starboard', (0.05, 1.0, 0.38), 1.0)
        cyan = mat_emissive('CAN | status', (0.0, 0.92, 1.0), 1.0)
        blur = mat_flat_rotor_disc(alpha=0.16)
        blade = mat_flat_translucent('Rotor | flat blade', (0.08, 0.10, 0.14), alpha=0.45)
    else:
        composite = mat_carbon_fiber()
        black = mat_anodized_metal('Obsidian | matte Al', (0.021,0.029,0.041), 0.46, 0.71)
        ti = mat_anodized_metal('Smoked titanium', (0.185,0.215,0.26), 0.28, 0.92)
        steel = mat_anodized_metal('Turned alloy', (0.61,0.67,0.73), 0.23, 0.93)
        copper = mat_anodized_metal('Wound copper', (0.9,0.265,0.066), 0.27, 0.82)
        pearl = mat_anodized_metal('Ceramic | ice', (0.74,0.808,0.86), 0.24, 0.26)
        amber = mat_anodized_metal('Signal orange', (0.98,0.138,0.008), 0.33, 0.22)
        red = mat_emissive('Port', (1.0,0.006,0.002), 4.5)
        green = mat_emissive('Starboard', (0.002,1.0,0.035), 3.5)
        cyan = mat_emissive('CAN | status', (0.005,0.68,1), 2.3)
        blur = mat_rotor_blur()
        blade = mat_anodized_metal('Rotor | trailing edge', (0.04,0.051,0.072), 0.34, 0.35)
        blade.node_tree.nodes['Principled BSDF'].inputs['Alpha'].default_value = 0.41

    _gimbal(root, black, ti, steel, cyan, flat=flat)
    hull = [(-0.039,-0.104), (0.039,-0.104), (0.067,-0.063), (0.061,0.071),
            (0.041,0.101), (-0.041,0.101), (-0.061,0.071), (-0.067,-0.063)]
    prism('Chassis | keel', hull, 0.014, (0,0,0.047), composite, root, b(0.004))
    prism('Chassis | avionics', [(x*0.94,y*0.98) for x,y in hull],
          0.029, (0,0,0.065), black, root, b(0.006))
    prism('Chassis | reveal', hull, 0.004, (0,0,0.079), amber, root, b(0.001))
    prism('Chassis | deck', hull, 0.007, (0,0,0.084), composite, root, b(0.002))
    hood = [(-0.034,-0.107), (0.034,-0.107), (0.065,-0.056), (0.052,0.023),
            (0.041,0.04), (-0.041,0.04), (-0.052,0.023), (-0.065,-0.056)]
    prism('Canopy | chamfer', hood, 0.026, (0,0,0.096), pearl, root, b(0.008))
    box('Canopy | wind tunnel', (0.047,0.084,0.008), (0,-0.042,0.108),
        composite, root, b(0.0035))
    if not flat:
        for i in range(5):
            box('Canopy | vent', (0.035,0.005,0.003), (0,-0.067+i*0.011,0.112),
                ti, root, 0.001).rotation_euler.x = 0.28
    box('Nose | recessed strip', (0.071,0.008,0.017), (0,-0.101,0.064), ti, root, b(0.003))
    for i in range(4):
        box('Nose | telemetry', (0.006,0.001,0.0035), (-0.015+i*0.01,-0.105,0.064),
            cyan, root, b(0.0004))
    box('LiPo | cassette', (0.093,0.087,0.036), (0,0.067,0.102), black, root, b(0.006))
    for y in (0.042,0.091):
        box('LiPo | strap', (0.095,0.013,0.037), (0,y,0.103), composite, root, b(0.002))
    path('LiPo | supply', [(0.03,0.108,0.104), (0.031,0.119,0.096),
                          (0.025,0.119,0.075), (0.015,0.093,0.066)], 0.003, amber, root)
    cylinder('GNSS | mast', 0.005, 0.03, (0,0.008,0.126), ti, root, b(0.0008))
    cylinder('GNSS | base', 0.021, 0.006, (0,0.008,0.14), black, root, b(0.001))
    cylinder('GNSS | radome', 0.0205, 0.008, (0,0.008,0.146), pearl, root, b(0.0035))
    for sx in (-1, 1):
        led = red if sx > 0 else green
        for sy in (-1, 1):
            def arm(t):
                return (sx*t, sy*t, 0.065)
            tube('Boom | composite', arm(0.039), arm(0.17), 0.0135, composite, root, 20 if flat else 32)
            tube('Boom | boot', arm(0.052), arm(0.075), 0.016, ti, root, 16 if flat else 24)
            tube('Boom | collar', arm(0.075), arm(0.079), 0.0161, amber, root, 16 if flat else 24)
            tube('Boom | clamp', arm(0.14), arm(0.164), 0.0157, black, root, 16 if flat else 24)
            tube('Boom | nav', arm(0.138), arm(0.143), 0.0159, led, root, 16 if flat else 24)
            mount = place('Nacelle', None, arm(0.17), root)
            _rotor(mount, sx*sy, sx+0.37*sy, black, ti, copper, steel, blur, blade, led, flat=flat)
            box('Position lamp', (0.017,0.005,0.006), (sx*0.027,sy*0.104,0.064),
                led, root, b(0.002))
            tube('Gear | strut', (sx*0.071,sy*0.071,0.059),
                 (sx*0.145,sy*0.098,-0.048), 0.0058, composite, root)
            tube('Gear | socket', (sx*0.071,sy*0.071,0.059),
                 (sx*0.087,sy*0.077,0.036), 0.0084, ti, root)
            tube('Gear | rubber', (sx*0.145,sy*0.078,-0.048),
                 (sx*0.145,sy*0.115,-0.048), 0.007, black, root)
        if not flat:
            for y in (-0.09, -0.055, -0.018):
                cylinder('Canopy | Torx', 0.0026, 0.001, (sx*0.036,y,0.109), ti, root, 0.00025, 8)
            for j in range(5):
                box('CAN | cooling', (0.0035,0.012,0.012), (sx*0.059,0.013+j*0.016,0.065),
                    ti, root, 0.0012).rotation_euler.x = -0.28
        skid = [(sx*0.145,y,z) for y,z in [(-0.163,-0.026), (-0.146,-0.042),
                (-0.129,-0.048), (0.129,-0.048), (0.146,-0.042), (0.163,-0.026)]]
        path('Gear | swept runner', skid, 0.0053, composite, root)
        for tip, near in ((0,1),(-1,-2)):
            tube('Gear | toe', Vector(skid[tip]).lerp(Vector(skid[near]), -0.03), Vector(skid[tip]).lerp(Vector(skid[near]), 0.42),
                 0.0055, amber, root)
    return root
