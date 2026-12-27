"""Runs inside Blender:  blender -b -P dense/render/scene.py -- job.json
Reads the job that shots.py or quick.py wrote (meshes, places, camera, light, samples) and makes the picture."""
import bpy, json, math, os, sys, time
import numpy as np
from mathutils import Matrix, Vector
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import materials as MT


def load(job):
    MT.IMAGES.update(job.get('images', {}))
    root = bpy.data.objects.new('machine', None); bpy.context.collection.objects.link(root)
    data = []
    for i, d in enumerate(job['meshes']):
        z = np.load(d['file']); V, F, C = z['V'], z['F'], z['C']
        me = bpy.data.meshes.new('m%d' % i); n = len(F)
        me.vertices.add(len(V)); me.vertices.foreach_set('co', V.ravel()); me.loops.add(n * 3); me.loops.foreach_set('vertex_index', F.ravel())
        me.polygons.add(n); me.polygons.foreach_set('loop_start', np.arange(0, n * 3, 3, dtype=np.int32)); me.polygons.foreach_set('loop_total', np.full(n, 3, np.int32))
        me.materials.append(MT.get(d['material']))
        if C.any(): me.materials.append(MT.get(d['material'], True)); me.polygons.foreach_set('material_index', C.astype(np.int32))
        me.update(calc_edges=True); me.polygons.foreach_set('use_smooth', np.ones(n, bool)); me.set_sharp_from_angle(angle=math.radians(job.get('sharp', 28)))
        data.append(me)
    for t in job['inst'] + job.get('props', []):
        d = job['meshes'][t['mesh']]; o = bpy.data.objects.new(t['name'], data[t['mesh']]); bpy.context.collection.objects.link(o)
        if not t['name'].startswith('prop/'): o.parent = root
        o.matrix_local = Matrix(np.array(t['m']).reshape(4, 4).tolist())
        o['lathe'] = float(1.0 if d['lathe'] > .30 else 0.0); o['lathe_axis'] = d['axis']; o['lathe_org'] = d['org']; o['seed'] = float(t['seed']); o['temp'] = float(t.get('temp', 0.0))
    root.matrix_world = Matrix(job.get('pose', np.eye(4).tolist())); return root


def softbox(name, pos, aim, w, h, power, col=(1, 1, 1), edge=.35, spread=180):
    """a real soft box: bright in the middle, falling off to the cloth's edge"""
    L = bpy.data.lights.new(name, 'AREA'); L.shape = 'RECTANGLE'; L.size, L.size_y = w, h; L.energy = power; L.spread = math.radians(spread)
    L.use_nodes = True; q = MT.G(L.node_tree); e = L.node_tree.nodes['Emission']
    uv = q.n('ShaderNodeNewGeometry').outputs['Parametric']; s = q.sep(uv)
    x = q.m('ABSOLUTE', q.sub(s[0], .5)); y = q.m('ABSOLUTE', q.sub(s[1], .5))
    f = q.mul(q.ramp(x, .5, .5 - edge), q.ramp(y, .5, .5 - edge)); q.put(e.inputs['Strength'], q.add(q.mul(f, 1.15), .12)); q.put(e.inputs['Color'], col)
    o = bpy.data.objects.new(name, L); bpy.context.collection.objects.link(o); o.location = pos
    o.rotation_euler = (Vector(aim) - Vector(pos)).to_track_quat('-Z', 'Y').to_euler(); return o


def flag(name, pos, aim, w, h):
    """black cloth: gives metal its dark edges"""
    me = bpy.data.meshes.new(name); me.from_pydata([(-w/2, -h/2, 0), (w/2, -h/2, 0), (w/2, h/2, 0), (-w/2, h/2, 0)], [], [(0, 1, 2, 3)])
    m = bpy.data.materials.get('flag') or bpy.data.materials.new('flag'); m.use_nodes = True; b = m.node_tree.nodes['Principled BSDF']
    b.inputs['Base Color'].default_value = (.004, .004, .004, 1); b.inputs['Roughness'].default_value = .9; b.inputs['Specular IOR Level'].default_value = 0; me.materials.append(m)
    o = bpy.data.objects.new(name, me); bpy.context.collection.objects.link(o); o.location = pos; o.rotation_euler = (Vector(aim) - Vector(pos)).to_track_quat('-Z', 'Y').to_euler()
    o.visible_camera = False; return o


def world(strength):
    """the room beyond the lamps: nearly dark, a little warm below, a little cool above, never one flat grey"""
    w = bpy.data.worlds.new('room'); bpy.context.scene.world = w; w.use_nodes = True; q = MT.G(w.node_tree); b = w.node_tree.nodes['Background']
    d = q.n('ShaderNodeTexCoord').outputs['Generated']; z = q.sep(d)[2]
    n = q.ramp(q.noise(2.2, d, detail=3), .38, .68)
    c = q.mix(q.ramp(z, -.3, .7), (.055, .046, .040), (.040, .048, .060)); c = q.mix(n, c, (.16, .155, .15)); q.put(b.inputs[0], c); q.put(b.inputs[1], strength)


def camera(job):
    c = job['cam']; cam = bpy.data.cameras.new('cam'); o = bpy.data.objects.new('cam', cam); bpy.context.collection.objects.link(o)
    t = Vector(c['target']); p = Vector(c['pos']); o.location = p; q = (t - p).to_track_quat('-Z', 'Y'); o.rotation_euler = q.to_euler()
    if c.get('roll'): o.rotation_euler = (q @ Matrix.Rotation(math.radians(c['roll']), 3, 'Z').to_quaternion()).to_euler()
    # one unit is a millimetre, so lens and sensor are given a thousand times larger and the f-number stays true
    cam.sensor_width = 36.0 * 1000; cam.lens = c.get('lens', 90.0) * 1000; cam.clip_start = 5; cam.clip_end = 20000
    cam.shift_x, cam.shift_y = c.get('shift', (0, 0))
    if c.get('fstop'):
        cam.dof.use_dof = True; cam.dof.aperture_fstop = c['fstop']; cam.dof.aperture_blades = 9; cam.dof.aperture_rotation = .3
        fp = Vector(c['focus']) if 'focus' in c else t; cam.dof.focus_distance = max(1.0, (fp - p).dot((t - p).normalized()))
    bpy.context.scene.camera = o; return o


def level_frame(c):
    """right, forward, up seen from the camera, turned level"""
    cam = bpy.context.scene.camera; f = (c - cam.location); f.z = 0; f = f.normalized() if f.length > 1e-3 else Vector((0, 1, 0)); return Vector((f.y, -f.x, 0)), f, Vector((0, 0, 1))


def solid(name, mesh, mat, loc, rz=0.0, tilt=0.0):
    mesh.materials.append(mat); o = bpy.data.objects.new(name, mesh); bpy.context.collection.objects.link(o); o.location = loc; o.rotation_euler = (tilt, 0, rz); return o


def boxmesh(w, d, h):
    import bmesh
    b = bmesh.new(); bmesh.ops.create_cube(b, size=1.0); bmesh.ops.scale(b, vec=(w, d, h), verts=b.verts); bmesh.ops.translate(b, vec=(0, 0, h / 2), verts=b.verts); bmesh.ops.bevel(b, geom=b.edges[:], offset=min(w, d, h) * .06, segments=2, affect='EDGES')
    me = bpy.data.meshes.new('box'); b.to_mesh(me); b.free(); return me


def cylmesh(r, h, n=48):
    import bmesh
    b = bmesh.new(); bmesh.ops.create_cone(b, cap_ends=True, segments=n, radius1=r, radius2=r, depth=h); bmesh.ops.translate(b, vec=(0, 0, h / 2), verts=b.verts); me = bpy.data.meshes.new('cyl'); b.to_mesh(me); b.free()
    me.polygons.foreach_set('use_smooth', np.ones(len(me.polygons), bool)); me.set_sharp_from_angle(angle=.6); return me


def ground(job):
    g = job.get('ground')
    if not g: return
    kind = g.get('kind', 'granite'); e = g.get('edge')
    if e:                                                                   # a plate with an end: its far edge, broken and ground, lies behind the machine
        c = Vector(job['light']['at']); r, f, u = level_frame(c); w, d, h = e.get('w', 630.0), e.get('d', 400.0), e.get('h', 80.0); t = math.radians(e.get('turn', 9)); f2 = f * math.cos(t) + r * math.sin(t)
        p = Vector((c.x, c.y, 0)) + f2 * (e.get('back', 120.0) - d / 2) + r * e.get('side', 0.0); import bmesh
        b = bmesh.new(); bmesh.ops.create_cube(b, size=1.0); bmesh.ops.scale(b, vec=(w, d, h), verts=b.verts); bmesh.ops.translate(b, vec=(0, 0, -h / 2), verts=b.verts); bmesh.ops.bevel(b, geom=b.edges[:], offset=e.get('bevel', 2.5), segments=3, affect='EDGES'); me = bpy.data.meshes.new('plate'); b.to_mesh(me); b.free()
        solid('plate', me, getattr(MT, kind)(), (p.x, p.y, g['z']), math.atan2(f2.y, f2.x) - math.pi / 2)
        s = 2500.0; me = bpy.data.meshes.new('below'); me.from_pydata([(-s, -s, 0), (s, -s, 0), (s, s, 0), (-s, s, 0)], [], [(0, 1, 2, 3)]); solid('below', me, MT.paper(), (0, 0, g['z'] - e.get('drop', 240.0))); return
    s = 2500.0; me = bpy.data.meshes.new('plate'); me.from_pydata([(-s, -s, 0), (s, -s, 0), (s, s, 0), (-s, s, 0)], [], [(0, 1, 2, 3)])
    solid('plate', me, getattr(MT, kind)(), (g.get('dx', 0), g.get('dy', 0), g['z']), g.get('rot', .5))


def backdrop(job):
    """the shop behind the machine, far out of focus: boxes of parts, a bin, a roll, a wall with a window's light on it"""
    b = job.get('shop')
    if not b: return
    L = job['light']; c = Vector(L['at']); r, f, u = level_frame(c); z0 = job['ground']['z']; rg = np.random.default_rng(b.get('seed', 3)); P = lambda x, y, z=0: Vector((c.x, c.y, z0)) + r * x + f * y + u * z
    rot = math.atan2(f.y, f.x) - math.pi / 2; M = MT.plain
    pal = [M('card', (.36, .235, .125), .8), M('card2', (.30, .19, .10), .8), M('bin_yellow', (.62, .36, .02), .35), M('bin_blue', (.025, .085, .30), .35), M('boxgreen', (.02, .12, .06), .6), M('white', (.62, .62, .59), .6), M('grey', (.22, .23, .24), .5), M('red', (.38, .025, .015), .4), M('steel', (.5, .5, .49), .3, 1.0), M('black', (.02, .02, .022), .4)]
    wall = boxmesh(6000, 20, 2600); solid('wall', wall, M('wallpaint', (.34, .335, .31), .8), P(0, b.get('wall', 1500), -300), rot)
    solid('shelf', boxmesh(3000, 260, 24), M('wood', (.30, .17, .08), .5), P(0, b.get('wall', 1500) - 200, 330), rot)
    d0 = b.get('near', 330)
    for row, (y, n, sc) in enumerate(((d0, 7, .8), (d0 + 260, 9, 1.2), (d0 + 600, 10, 1.7))):
        for i in range(n):
            x = (i + .5 - n / 2) * 210 * sc * .8 + rg.uniform(-40, 40); w, d, h = rg.uniform(50, 150) * sc, rg.uniform(60, 120) * sc, rg.uniform(35, 150) * sc; m = pal[rg.integers(len(pal))]
            if abs(x) < b.get('gap', 0) and row == 0: continue
            if rg.random() < .28: solid('p', cylmesh(w * .32, h), m, P(x, y, 0), 0)
            else: solid('p', boxmesh(w, d, h), m, P(x, y, 0), rot + rg.uniform(-.5, .5))
    for i in range(12):
        h = rg.uniform(90, 260); solid('p', boxmesh(rg.uniform(90, 230), 160, h), pal[rg.integers(len(pal))], P((i - 5.5) * 250 + rg.uniform(-40, 40), b.get('wall', 1500) - 200, 354), rot + rg.uniform(-.1, .1))
    k = b.get('power', 1.0); softbox('room1', P(-500, 500, 1300), P(0, 1100, 100), 900, 700, 9e6 * k, (1, .97, .92)); softbox('room2', P(900, 700, 1200), P(300, 1300, 200), 600, 600, 4e6 * k, (.92, .96, 1))


def lights(job):
    L = job['light']; c = Vector(L.get('at', (0, 0, 30))); R = L.get('R', 50.0); k = L.get('gain', 1.0) * R * R
    # directions are given in the camera's frame turned level, so that the light belongs to the picture
    r, f, u = level_frame(c)
    P = lambda x, y, z: c + r * x * R + f * y * R + u * z * R
    for i, b in enumerate(L['boxes']):
        softbox('box%d' % i, P(*b['pos']), P(*b.get('aim', (0, 0, 0))), b['w'] * R, b['h'] * R, b['power'] * k * 420, b.get('col', (1, 1, 1)), b.get('edge', .35), b.get('spread', 180))
    for i, b in enumerate(L.get('flags', [])): flag('flag%d' % i, P(*b['pos']), P(*b.get('aim', (0, 0, 0))), b['w'] * R, b['h'] * R)
    world(L.get('room', .35))


def settings(job):
    s = bpy.context.scene; s.render.engine = 'CYCLES'; c = s.cycles; c.device = 'CPU'
    s.render.threads_mode = 'FIXED'; s.render.threads = job.get('threads', 2)
    c.samples = job['spp']; c.use_adaptive_sampling = True; c.adaptive_threshold = job.get('noise', .02); c.adaptive_min_samples = min(job.get('minspp', 16), job['spp'])
    c.use_denoising = True; c.denoiser = 'OPENIMAGEDENOISE'; c.denoising_input_passes = 'RGB_ALBEDO_NORMAL'; c.denoising_prefilter = job.get('prefilter', 'ACCURATE'); c.denoising_quality = job.get('dn', 'HIGH')
    c.max_bounces = job.get('bounces', 8); c.diffuse_bounces = 3; c.glossy_bounces = job.get('bounces', 8); c.transmission_bounces = 4; c.transparent_max_bounces = 4
    c.caustics_reflective = True; c.caustics_refractive = False; c.sample_clamp_indirect = 6.0; c.sample_clamp_direct = 0; c.blur_glossy = .5; c.light_sampling_threshold = 0.0; c.seed = 7
    r = s.render; r.resolution_x = job['w']; r.resolution_y = job['h']; r.resolution_percentage = 100; r.film_transparent = False; r.use_persistent_data = False; c.pixel_filter_type = 'BLACKMAN_HARRIS'; c.filter_width = 1.5
    if job.get('crop'): x0, x1, y0, y1 = job['crop']; r.use_border = True; r.use_crop_to_border = True; r.border_min_x, r.border_max_x, r.border_min_y, r.border_max_y = x0, x1, y0, y1
    v = s.view_settings; s.display_settings.display_device = 'sRGB'; v.view_transform = job.get('view', 'AgX'); v.look = job.get('look', 'AgX - Medium High Contrast') if v.view_transform == 'AgX' else 'None'; v.exposure = job.get('exposure', 0.0); v.gamma = 1
    r.image_settings.file_format = 'PNG'; r.image_settings.color_mode = 'RGB'; r.image_settings.color_depth = '8'; r.filepath = job['out']
    g = job.get('glare', .0)
    if g:                                                         # a lens is glass: bright spots bleed a little
        s.use_nodes = True; t = s.node_tree; t.nodes.clear(); a = t.nodes.new('CompositorNodeRLayers'); b = t.nodes.new('CompositorNodeGlare'); c = t.nodes.new('CompositorNodeComposite'); m = t.nodes.new('CompositorNodeMixRGB')
        b.glare_type = 'FOG_GLOW'; b.quality = 'HIGH'; b.threshold = 1.2; b.size = 7; b.mix = 1.0; m.blend_type = 'ADD'; m.inputs[0].default_value = g
        t.links.new(a.outputs[0], b.inputs[0]); t.links.new(a.outputs[0], m.inputs[1]); t.links.new(b.outputs[0], m.inputs[2]); t.links.new(m.outputs[0], c.inputs[0])


def main():
    job = json.load(open(sys.argv[sys.argv.index('--') + 1])); t = time.time()
    bpy.ops.wm.read_factory_settings(use_empty=True)
    MT.BEVEL_SAMPLES = job.get('bevel', 4); MT.AO = job.get('ao', True); MT.HEAT = job.get('heat')
    if job.get('draft'):
        def flat(key, cut=False): p = dict(MT.D); p.update(MT.T.get(key, {})); return MT.plain('d_' + key + str(cut), (.5, .5, .5) if cut else p['base'], p['rough'], p['metal'])
        MT.get = flat
    root = load(job); camera(job); ground(job); backdrop(job); lights(job); settings(job); t1 = time.time()
    if job.get('blend'): bpy.ops.wm.save_as_mainfile(filepath=job['blend'])
    bpy.ops.render.render(write_still=True)
    print('PICTURE %s  build %.0f s  render %.0f s' % (job['out'], t1 - t, time.time() - t1))


if __name__ == '__main__': main()
