"""The second set of pictures: the whole leg, the knee at work, the machine pulled apart, four close-ups.
  python dense/render/more_shots.py NAME [NAME ...] [--px 1000] [--spp 64] [--threads 3] [--out x.png] [--crop x0,x1,y0,y1] [--draft]
  python dense/render/more_shots.py film LOOP [--px 1120] [--spp 28] [--frames 0,6,12]     the frames of a loop -> build/film/LOOP/000.png ..., what is there already is kept
  python dense/render/more_shots.py cut_film                                                puts the loops together -> renders/film.mp4 and film.webm
writes renders/NAME.png. `list` prints the names. The same file runs inside Blender (it builds the sets there) and uses materials.py and scene.py as they are."""
import json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
try: import bpy
except ImportError: bpy = None

LEAN = 35.0                                                            # degrees the thigh leans forward on the stand: as much as the knee is bent, so the shin is upright and the sole flat on the floor
HIP = (0.0, -330.0, 30.0)


# ======================================================================================================== inside Blender: the sets
if bpy:
    import scene as SC, materials as MT
    from mathutils import Matrix, Vector

    def epoxy_floor():
        """grey floor paint in a test bay: rolled on by hand, worn dull where people walk, chipped down to pale concrete, black heel marks, swept dust"""
        m = bpy.data.materials.new('epoxy_floor'); m.use_nodes = True; q = MT.G(m.node_tree); b = m.node_tree.nodes['Principled BSDF']; P = q.n('ShaderNodeTexCoord').outputs['Object']
        big = q.noise(.0022, P, detail=6, rough=.6); mid = q.noise(.02, P, detail=6, rough=.65); fine = q.noise(.45, P, detail=5, rough=.7)
        col = q.mix(q.ramp(big, .3, .7), (.120, .126, .124), (.175, .178, .170)); col = q.mix(q.ramp(mid, .35, .75, 0, .5), col, (.095, .096, .092)); col = q.mix(q.ramp(fine, .45, .8, 0, .35), col, (.24, .235, .22))
        R = q.add(q.ramp(big, .3, .7, .30, .52), q.mul(q.sub(mid, .5), .35))
        chip = q.ramp(q.add(q.mul(q.noise(.035, P, detail=8, rough=.72), .75), q.mul(q.noise(.004, q.v('ADD', P, (900., 0, 0)), detail=2), .25)), .600, .612); col = q.mix(chip, col, q.mix(fine, (.27, .255, .225), (.42, .40, .36))); R = q.add(R, q.mul(chip, .4))
        x, y, z = q.sep(q.v('ADD', P, q.v('SCALE', q.v('SUBTRACT', q.noise(.008, P, color=True, detail=1), (.5, .5, .5)), scale=60.0)))
        for ang, sc, sd in ((.4, .035, 0.0), (1.9, .028, 7.0), (2.6, .05, 3.0)):          # heel and trolley marks: long thin noise, kept only in places
            u = q.add(q.mul(x, math.cos(ang)), q.mul(y, math.sin(ang))); v = q.sub(q.mul(y, math.cos(ang)), q.mul(x, math.sin(ang)))
            s = q.mul(q.ramp(q.noise(1.0, q.xyz(q.mul(u, .004), q.mul(v, sc), sd), detail=3, rough=.6), .64, .70), q.ramp(q.noise(.25, P, detail=3), .4, .6)); col = q.mix(q.mul(s, .75), col, (.018, .018, .018)); R = q.add(R, q.mul(s, .08))
        n = q.v('SUBTRACT', q.noise(.12, P, detail=4, color=True), (.5, .5, .5)); n2 = q.v('SUBTRACT', q.noise(1.6, P, detail=2, color=True), (.5, .5, .5))
        bm = q.n('ShaderNodeBump'); bm.inputs['Distance'].default_value = .5; q.put(bm.inputs['Height'], q.sub(0.0, chip)); q.put(bm.inputs['Normal'], q.v('NORMALIZE', q.v('ADD', q.v('ADD', q.n('ShaderNodeNewGeometry').outputs['Normal'], q.v('SCALE', n, scale=.035)), q.v('SCALE', n2, scale=.06))))
        q.put(b.inputs['Base Color'], col); q.put(b.inputs['Roughness'], q.m('MINIMUM', R, .95)); q.put(b.inputs['Normal'], bm.outputs[0]); return m

    def worn(name, base, under, rough=.42, metal=0.0, under_metal=0.0, sc=.05, amount=.62, bevel=1.2):
        """paint on steel with rubbed edges, runs and dirt; under is what shows where it went"""
        m = bpy.data.materials.get(name)
        if m: return m
        m = bpy.data.materials.new(name); m.use_nodes = True; q = MT.G(m.node_tree); b = m.node_tree.nodes['Principled BSDF']; P = q.n('ShaderNodeTexCoord').outputs['Object']
        bv = q.n('ShaderNodeBevel', samples=4); bv.inputs['Radius'].default_value = bevel; N = bv.outputs[0]; geo = q.n('ShaderNodeNewGeometry').outputs['Normal']
        n1 = q.noise(sc, P, detail=8, rough=.7); edge = q.mul(q.ramp(q.v('DOT_PRODUCT', N, geo), .99, .85), q.ramp(q.noise(sc * 2.5, P, detail=5, rough=.7), .4, .6)); gone = q.m('MAXIMUM', edge, q.ramp(n1, amount, amount + .015))
        col = q.mix(q.ramp(q.noise(sc * .4, P, detail=5), .3, .75), base, tuple(c * .62 for c in base)); col = q.mix(gone, col, under); R = q.add(rough, q.mul(q.sub(n1, .5), .5))
        c = q.v('SUBTRACT', q.noise(.55, P, detail=3, color=True), (.5, .5, .5)); q.put(b.inputs['Normal'], q.v('NORMALIZE', q.v('ADD', N, q.v('SCALE', c, scale=.10))))
        q.put(b.inputs['Base Color'], col); q.put(b.inputs['Roughness'], q.m('MAXIMUM', R, .12)); q.put(b.inputs['Metallic'], q.mix(gone, metal, under_metal, 'FLOAT')); return m

    def put(o, parent=None, M=None):
        if parent is not None: o.parent = parent
        if M is not None: o.matrix_local = M
        return o
    def box(w, d, h, mat, at, rz=0.0, tilt=0.0, name='set', centre=False):
        me = SC.boxmesh(w, d, h)
        if centre: me.transform(Matrix.Translation((0, 0, -h / 2)))
        return SC.solid(name, me, mat, at, rz, tilt)
    def rod(a, b, r, mat, name='set', n=48):
        a, b = Vector(a), Vector(b); o = SC.solid(name, SC.cylmesh(r, (b - a).length, n), mat, a); o.rotation_euler = (b - a).to_track_quat('Z', 'Y').to_euler(); return o
    def hexbolt(p, d, m, mat, washer=None, twist=0.0):
        """hexagon head on a washer: size m (thread), head standing along d"""
        p, d = Vector(p), Vector(d).normalized(); q = d.to_track_quat('Z', 'Y') @ Matrix.Rotation(twist, 3, 'Z').to_quaternion(); w = SC.solid('washer', SC.cylmesh(m * 1.02, m * .17, 48), washer or mat, p); w.rotation_euler = q.to_euler()
        import bmesh
        b = bmesh.new(); bmesh.ops.create_cone(b, cap_ends=True, segments=6, radius1=m * .92, radius2=m * .92, depth=m * .64); bmesh.ops.translate(b, vec=(0, 0, m * .32), verts=b.verts); bmesh.ops.bevel(b, geom=[e for e in b.edges], offset=m * .05, segments=2, affect='EDGES')
        me = bpy.data.meshes.new('hex'); b.to_mesh(me); b.free(); o = SC.solid('hex', me, mat, p + d * m * .17); o.rotation_euler = q.to_euler(); return [w, o]
    def cable(pts, r, mat, name='cable'):
        """a rubber cable through points, smooth"""
        cu = bpy.data.curves.new(name, 'CURVE'); cu.dimensions = '3D'; cu.bevel_depth = r; cu.bevel_resolution = 8; cu.resolution_u = 24; s = cu.splines.new('NURBS'); s.points.add(len(pts) - 1); s.use_endpoint_u = True; s.order_u = 4
        for p, v in zip(s.points, pts): p.co = (*v, 1)
        cu.materials.append(mat); o = bpy.data.objects.new(name, cu); bpy.context.collection.objects.link(o); return o
    def glow(name, col, power):
        m = bpy.data.materials.new(name); m.use_nodes = True; b = m.node_tree.nodes['Principled BSDF']; b.inputs['Base Color'].default_value = (0, 0, 0, 1); b.inputs['Emission Color'].default_value = (*col, 1); b.inputs['Emission Strength'].default_value = power; return m

    def bay(job):
        """a test bay: worn floor, a steel post on a foot plate that carries the leg by its hip ring, the shop behind"""
        s = job['set']; z0 = s['floor']; pose = Matrix(np.array(job['pose']).tolist()); c = Vector(job['light']['at']); r, f, u = SC.level_frame(c); rot = math.atan2(f.y, f.x) - math.pi / 2; M = MT.plain; rg = np.random.default_rng(s.get('seed', 4))
        Q = lambda x, y, z=0.0: Vector((c.x, c.y, z0)) + r * x + f * y + u * z       # x right, y away, from the middle of the leg, z over the floor
        s_ = 7000.0; me = bpy.data.meshes.new('floor'); me.from_pydata([(-s_, -s_, 0), (s_, -s_, 0), (s_, s_, 0), (-s_, s_, 0)], [], [(0, 1, 2, 3)]); SC.solid('floor', me, epoxy_floor(), (0, 0, z0), .3)
        paint = worn('post_paint', (.016, .022, .030), (.10, .08, .065), .38, 0, .6, .02, .70, 2.0); steel = worn('stand_steel', (.36, .355, .345), (.13, .085, .06), .34, 1.0, .3, .035, .66, .8); zinc = worn('zinc', (.58, .57, .53), (.36, .35, .33), .30, 1.0, 1.0, .08, .7, .3); black = worn('cable_rubber', (.016, .016, .017), (.05, .05, .048), .5, 0, 0, .04, .62, .1); tape = worn('tape', (.60, .37, .02), (.14, .135, .12), .45, 0, 0, .03, .60, .1)
        # the stand: a shaft through the hip bearing with a cap on the coupling ring, held in a split block, on a square post
        H = pose @ Vector(HIP); X = (pose.to_3x3() @ Vector((1, 0, 0))).normalized(); Y = Vector((0, 1, 0))
        rod(H + X * 31.2, H + X * 41.0, 36.5, steel, 'cap', 128); rod(H + X * 41.0, H + X * 44.0, 20.0, steel, 'cap_step', 96); hexbolt(H + X * 44.0, X, 14, zinc, zinc, .4)
        up = X.cross(Y).normalized()
        for i in range(12): a = math.radians(15 + 30 * i); o_ = H + X * 41.0 + (Y * math.cos(a) + up * math.sin(a)) * 31.0; rod(o_, o_ + X * 6.5, 2.0, zinc, 'stud', 24); hexbolt(o_, X, 4, zinc, zinc, rg.uniform(0, 1))      # nuts on the hip ring's own bolts, which come through the plate
        rod(H - X * 300, H + X * 31.3, 21.7, steel, 'shaft', 128); rod(H - X * 40.0, H - X * 28.0, 30.0, steel, 'collar', 96)
        B = H - X * 262.0; ax = Matrix((X, Y, up)).transposed()                  # split clamp block round the shaft
        for sg in (1, -1):
            o = box(62, 92, 38.5, steel, (0, 0, 0), name='block', centre=True); o.matrix_world = Matrix.Translation(B + up * sg * 20.5) @ ax.to_4x4()
        for sx in (-18, 18):
            for sy in (-34, 34): hexbolt(B + X * sx + Y * sy + up * 39.7, up, 8, zinc, zinc, rg.uniform(0, 1))
        px = H.x - 330.0; o = box(80, 80, H.z - z0 + 170, paint, (px, H.y, z0 + 15), name='post')
        cheek = 12; o = box(150, cheek, 150, steel, (px + 62, H.y - 40 - cheek / 2, B.z - 75), name='cheek'); o = box(150, cheek, 150, steel, (px + 62, H.y + 40 + cheek / 2 + 6, B.z - 75), name='cheek')
        for yy, dd in ((H.y - 40 - cheek, -1), (H.y + 46 + cheek, 1)):
            for dx, dz in ((-24, -52), (24, -52), (-24, 52), (24, 52)): hexbolt((px + dx, yy, B.z + dz), (0, dd, 0), 10, zinc, zinc, rg.uniform(0, 1))
            for dx, dz in ((75, 26), (105, -30)): hexbolt((px + dx, yy, B.z + dz), (0, dd, 0), 8, zinc, zinc, rg.uniform(0, 1))
        box(300, 300, 15, paint, (px - 20, H.y, z0), name='foot_plate')
        for dx in (-140, 100):
            for dy in (-120, 120): hexbolt((px + dx + 10, H.y + dy, z0 + 15), (0, 0, 1), 14, zinc, zinc, rg.uniform(0, 1)); rod((px + dx + 10, H.y + dy, z0 + 15), (px + dx + 10, H.y + dy, z0 + 37), 6.8, zinc)
        for a in (-1, 1):                                                          # welded gussets
            g = bpy.data.meshes.new('gusset'); g.from_pydata([(40, -4, 0), (115, -4, 0), (40, -4, 110), (40, 4, 0), (115, 4, 0), (40, 4, 110)], [], [(0, 1, 2), (5, 4, 3), (0, 3, 4, 1), (1, 4, 5, 2), (2, 5, 3, 0)]); SC.solid('gusset', g, paint, (px, H.y + a * 22, z0 + 15))
        # supply cable down the post, tied, and across the floor
        k = H.y + 52; zt = H.z - z0; cable([(px + 10, k, z0 + zt + 60), (px + 16, k + 3, z0 + zt - 40), (px - 14, k + 2, z0 + zt - 220), (px + 12, k + 4, z0 + 260), (px + 2, k + 6, z0 + 110), (px + 6, k + 60, z0 + 24), (px + 60, k + 170, z0 + 5.5), (px - 120, k + 330, z0 + 5.5), (px - 420, k + 260, z0 + 5.5), (px - 900, k + 420, z0 + 5.5)], 4.6, black)
        for z in (zt - 130, 300): box(3.5, 5, 6, black, (px + 1, k + 2, z0 + z), name='tie')
        # lines of tape on the floor
        o = box(1800, 50, .25, tape, (H.x + 100, H.y - 380, z0 + .02), .06, name='tape'); o = box(50, 1800, .25, tape, (H.x + 505, H.y - 700, z0 + .03), .05, name='tape')
        hx = [(H.x + 60, H.y + 170, z0 + 2.6), (H.x - 45, H.y + 205, z0 + 2.6), (H.x - 62, H.y + 209, z0 + 2.6), (H.x - 66, H.y + 192, z0 + 2.6), (H.x - 70, H.y + 172, z0 + 2.6)]; cable(hx, 2.5, zinc, 'hexkey')
        shop(job, Q, rot, rg, f, r)

    def shop(job, Q, rot, rg, f, r):
        """what stands behind in a real test bay, true sizes: bench with vice and screen, a drawer cabinet, shelving with bins, a window, tubes under the ceiling, a lamp with its cloth"""
        M = MT.plain; s = job['set']; D = s.get('far', 2600.0); wood = M('w_wood', (.33, .20, .10), .5); grey = M('w_grey', (.17, .18, .185), .45); red = M('w_red', (.36, .022, .014), .3); dark = M('w_dark', (.02, .021, .024), .4); white = M('w_white', (.60, .60, .57), .6); st = M('w_steel', (.55, .55, .54), .28, 1.0); blue = M('w_blue', (.02, .07, .26), .35); yel = M('w_yel', (.60, .34, .02), .35); card = M('w_card', (.36, .235, .125), .8); green = M('w_green', (.03, .13, .08), .45)
        B = lambda w, d, h, m, x, y, z=0.0, a=0.0: box(w, d, h, m, Q(x, y, z), rot + a, name='shop')
        B(9000, 60, 3200, M('w_wall', (.36, .355, .33), .85), 0, D + 900); B(9000, 20, 1100, M('w_wall_low', (.10, .135, .13), .5), 0, D + 855)
        # bench
        bx = s.get('bench_x', 350); B(1900, 720, 42, wood, bx, D + 420, 860)
        for x in (-900, -300, 300, 900): B(50, 620, 860, grey, bx + x, D + 420)
        B(560, 560, 640, red, bx - 580, D + 420, 190)
        for i in range(4): B(530, 12, 6, dark, bx - 580, D + 134, 330 + i * 130); B(300, 24, 16, st, bx - 580, D + 128, 270 + i * 130)
        B(150, 190, 120, blue, bx - 700, D + 250, 902, .2); B(170, 60, 60, st, bx - 700, D + 170, 985, .2); rod(Q(bx - 700, D + 80, 940), Q(bx - 700, D + 160, 940), 12, st)
        B(560, 30, 340, dark, bx + 180, D + 520, 1010, -.12); B(530, 4, 310, glow('screen', (.35, .55, .75), 2.2), bx + 178, D + 502, 1025, -.12); B(220, 160, 110, dark, bx + 180, D + 540, 902)
        for i in range(9):
            w, h = rg.uniform(60, 190), rg.uniform(50, 210); m = [card, yel, blue, dark, green, white, grey][rg.integers(7)]; B(w, rg.uniform(80, 190), h, m, bx + rg.uniform(-420, 900), D + rg.uniform(180, 600), 902, rg.uniform(-.5, .5))
        for i in range(4): rod(Q(bx + 560 + 70 * i, D + 200 + 30 * i, 902), Q(bx + 560 + 70 * i, D + 200 + 30 * i, 902 + rg.uniform(90, 230)), rg.uniform(18, 40), [st, white, red, yel][i])
        for i in range(11): x = bx - 850 + 160 * i; rod(Q(x, D + 830, 1420), Q(x + rg.uniform(-8, 8), D + 830, 1420 + rg.uniform(120, 330)), rg.uniform(7, 16), [st, red, dark, yel][rg.integers(4)])
        B(1500, 560, 20, grey, bx + 300, D + 420, 250)
        for i in range(8): B(rg.uniform(110, 190), 300, rg.uniform(120, 330), [yel, card, blue, white, red, card, green, yel][i], bx - 260 + 165 * i, D + 330, 270, rg.uniform(-.2, .2))
        # shelving to the left, cabinet to the right
        for sx in s.get('shelves', (-1750,)):
            for x in (-520, 520):
                for y in (0, 420): B(42, 42, 2100, blue, sx + x, D + 300 + y)
            for k in range(5):
                B(1080, 460, 34, grey, sx, D + 510, 140 + k * 440)
                for i in range(6): B(rg.uniform(110, 165), 330, rg.uniform(110, 300), [card, yel, blue, card, grey, white, red][rg.integers(7)], sx - 430 + 172 * i, D + 500, 174 + k * 440, rg.uniform(-.06, .06))
        B(760, 480, 1500, green, bx + 1500, D + 380); [B(700, 8, 8, dark, bx + 1500, D + 134, 160 + 220 * i) for i in range(6)]
        # window with bars, tubes, a lamp with white cloth
        wx = s.get('window_x', -300); W = glow('window', (.80, .90, 1.0), s.get('window', 5.0)); [B(500, 6, 900, W, wx + 540 * i, D + 864, 1500) for i in range(3)]; [B(500, 14, 26, white, wx + 540 * i, D + 856, 1930) for i in range(3)]
        T_ = glow('tube', (1, .95, .86), 16.0); [B(1250, 60, 40, T_, -1300 + 1700 * i, D - 100, 2500) for i in range(3)]
        lx = s.get('lamp_x'); 
        if lx is not None:
            rod(Q(lx, 900, 0), Q(lx, 900, 1500), 14, dark); o = B(620, 40, 620, glow('cloth', (1, .96, .90), 3.0), lx, 880, 900, .5); B(660, 60, 14, dark, lx, 890, 1520, .5); B(660, 60, 14, dark, lx, 890, 886, .5)
        # drums, a trolley nearer by, a stool
        rod(Q(-900, D - 500, 0), Q(-900, D - 500, 880), 285, blue); rod(Q(-900, D - 500, 300), Q(-900, D - 500, 312), 292, blue); rod(Q(-900, D - 500, 590), Q(-900, D - 500, 602), 292, blue)
        tx = s.get('trolley_x', 850); [B(620, 420, 26, grey, tx, D - 700, h, .3) for h in (170, 480, 800)]; [rod(Q(tx + a, D - 700 + b, 60), Q(tx + a, D - 700 + b, 900), 13, st) for a in (-280, 280) for b in (-190, 190)]
        for i in range(5): B(rg.uniform(70, 200), rg.uniform(80, 200), rg.uniform(50, 160), [yel, card, dark, blue, st][i], tx + rg.uniform(-220, 220), D - 700 + rg.uniform(-120, 120), [196, 506, 826][i % 3], rg.uniform(-.6, .6))
        k = s.get('power', 1.0); SC.softbox('room1', Q(-1500, D - 600, 2450), Q(-300, D + 700, 700), 1500, 1200, 9e7 * k, (.95, .98, 1)); SC.softbox('room2', Q(1300, D - 900, 2450), Q(900, D + 600, 700), 1500, 1200, 7e7 * k, (1, .95, .88))

    def dark(job):
        """a black studio: cloth far behind that is only just there, no floor"""
        c = Vector(job['light']['at']); r, f, u = SC.level_frame(c); R = job['light']['R']; m = bpy.data.materials.new('velvet'); m.use_nodes = True; b = m.node_tree.nodes['Principled BSDF']; q = MT.G(m.node_tree)
        P = q.n('ShaderNodeTexCoord').outputs['Object']; q.put(b.inputs['Base Color'], q.mix(q.ramp(q.noise(.004, P, detail=5), .3, .7), (.004, .0042, .005), (.011, .0112, .012))); b.inputs['Roughness'].default_value = .95; b.inputs['Specular IOR Level'].default_value = .1
        o = box(R * 14, 20, R * 10, m, c + f * R * 4.5 - u * R * 5, math.atan2(f.y, f.x) - math.pi / 2, name='cloth')

    def calm(job):
        """cut faces a third darker and without feed lines that would run on from part to part"""
        c = job.get('cutface')
        if c:
            old = MT.cut_look
            def look_(key, p): q = old(key, p); q.update(base=tuple(x * c['tone'] for x in q['base']), slope=q['slope'] * c['lines'], rough=max(q['rough'], .36)); return q
            MT.cut_look = look_

    def weights(job):
        """two iron discs of 10 kg, 230 mm across and 35 thick, lying on the thigh, held by a lashing strap"""
        import bmesh
        pose = Matrix(np.array(job['pose']).tolist()); y = job['weights']; iron = worn('iron', (.030, .031, .033), (.13, .105, .085), .46, 0, .4, .06, .64, 1.0); web = worn('strap', (.50, .20, .015), (.30, .13, .02), .75, 0, 0, .2, .70, .1)
        prof = [(15, 0), (108, 0), (115, 3), (115, 32), (112, 35), (99, 35), (96, 29), (46, 26), (43, 35), (17, 35), (15, 33)]; n = 144
        for k in range(2):
            b = bmesh.new(); rows = [[b.verts.new((r * math.cos(t), r * math.sin(t), h)) for t in (2 * math.pi * i / n for i in range(n))] for r, h in prof]
            for p, q in zip(rows, rows[1:] + rows[:1]): [b.faces.new((p[i], p[(i + 1) % n], q[(i + 1) % n], q[i])) for i in range(n)]
            me = bpy.data.meshes.new('disc'); b.to_mesh(me); b.free(); me.polygons.foreach_set('use_smooth', np.ones(len(me.polygons), bool)); me.set_sharp_from_angle(angle=.5); o = SC.solid('disc', me, iron, (0, 0, 0)); o.matrix_world = pose @ Matrix.Translation((30.5 + 35.4 * k, y + 1.5 * k, 30 + 2 * k)) @ Matrix.Rotation(math.pi / 2, 4, 'Y')
        ring = [(103, -84), (103.5, 30), (103, 146), (66, 148), (30, 146.5), (-31, 62), (-32, 30), (-31, -2), (30, -86.5), (66, -86)]; me = bpy.data.meshes.new('strap'); W = 19; V = [(a, y + sg * W, c) for a, c in ring for sg in (-1, 1)]; m_ = len(ring)
        me.from_pydata(V, [], [(2 * i, 2 * i + 1, 2 * ((i + 1) % m_) + 1, 2 * ((i + 1) % m_)) for i in range(m_)]); o = SC.solid('strap', me, web, (0, 0, 0)); q = o.modifiers.new('t', 'SOLIDIFY'); q.thickness = 2.2; o.matrix_world = pose
        bk = SC.boxmesh(26, 52, 14); o = SC.solid('buckle', bk, worn('zinc', (.58, .57, .53), (.36, .35, .33), .30, 1.0, 1.0, .08, .7, .3), (0, 0, 0)); o.matrix_world = pose @ Matrix.Translation((85, y, 150)) @ Matrix.Rotation(0, 4, 'Y')

    def driver(job):
        """a hexagon screwdriver, 2.5 mm across flats, 185 mm long, lying on the bench: something a hand knows"""
        import bmesh
        x, y, z, a = job['driver']; prof = [(0, 0), (6.0, 0), (9.5, 1.6), (11.6, 5), (12.4, 14), (11.8, 30), (11.2, 48), (11.9, 66), (12.2, 78), (10.6, 86), (8.6, 91), (8.8, 96), (9.6, 99), (9.4, 103), (7.0, 106), (5.2, 107)]; n = 72; b = bmesh.new(); rows = []
        for r, h in prof:
            rows.append([b.verts.new(((r - (.9 * max(0, math.cos(6 * t)) ** 3 if 8 < h < 82 else 0)) * math.cos(t), (r - (.9 * max(0, math.cos(6 * t)) ** 3 if 8 < h < 82 else 0)) * math.sin(t), h)) for t in (2 * math.pi * i / n for i in range(n))] if r else None)
        c = b.verts.new((0, 0, 0)); [b.faces.new((c, rows[1][(i + 1) % n], rows[1][i])) for i in range(n)]
        for p, q in zip(rows[1:], rows[2:]): [b.faces.new((p[i], p[(i + 1) % n], q[(i + 1) % n], q[i])) for i in range(n)]
        b.faces.new(rows[-1]); me = bpy.data.meshes.new('handle'); b.to_mesh(me); b.free(); me.polygons.foreach_set('use_smooth', np.ones(len(me.polygons), bool)); me.set_sharp_from_angle(angle=.7)
        red = worn('driver_red', (.33, .018, .012), (.10, .02, .015), .30, 0, 0, .10, .72, .3); black = worn('driver_black', (.018, .018, .019), (.05, .05, .05), .55, 0, 0, .3, .70, .3); st = worn('driver_steel', (.60, .59, .57), (.40, .39, .37), .20, 1.0, 1.0, .3, .66, .1)
        e = bpy.data.objects.new('driver', None); bpy.context.collection.objects.link(e); parts = [SC.solid('handle', me, red, (0, 0, 0)), SC.solid('collar', SC.cylmesh(9.75, 3.0, 72), black, (0, 0, 97.5)), SC.solid('band', SC.cylmesh(12.55, 6.0, 72), black, (0, 0, 11.0)), SC.solid('blade', SC.cylmesh(1.443, 80, 6), st, (0, 0, 105))]
        for o in parts: o.parent = e
        d = Vector((math.cos(math.radians(a)), math.sin(math.radians(a)), math.asin((12.55 - 1.4) / 171) * -1.0)).normalized(); e.rotation_euler = d.to_track_quat('Z', 'Y').to_euler(); e.location = (x, y, z + 12.6)

    def inside():
        job = json.load(open(sys.argv[sys.argv.index('--') + 1])); t = time.time(); bpy.ops.wm.read_factory_settings(use_empty=True); MT.BEVEL_SAMPLES = job.get('bevel', 3); MT.AO = job.get('ao', True)
        if job.get('draft'):
            def flat(key, cut=False): p = dict(MT.D); p.update(MT.T.get(key, {})); return MT.plain('d_' + key + str(cut), (.5, .5, .5) if cut else p['base'], p['rough'], p['metal'])
            MT.get = flat
        [MT.T[k].update({a: tuple(x) if isinstance(x, list) else x for a, x in v.items()}) for k, v in job.get('skin', {}).items()]; calm(job); SC.load(job); SC.camera(job).data.sensor_fit = 'HORIZONTAL'; kind = job['set']['kind']; bpy.context.view_layer.update()
        if kind == 'bay': bay(job)
        elif kind == 'dark': dark(job)
        else: SC.ground(job); SC.backdrop(job)
        if job.get('driver'): driver(job)
        if job.get('weights') is not None: weights(job)
        SC.lights(job); SC.settings(job); t1 = time.time()
        for s in job.get('lamps', []): SC.softbox('extra', s['pos'], s['aim'], s['w'], s['h'], s['power'], s.get('col', (1, 1, 1)))
        bpy.ops.render.render(write_still=True); print('PICTURE %s  build %.0f s  render %.0f s' % (job['out'], t1 - t, time.time() - t1))
    if __name__ == '__main__': inside(); sys.exit(0)

# ======================================================================================================== outside: what stands where
import argparse, fnmatch, subprocess
import prep
from quick import look
from shots import film, REPO, OUT
ACT = ['stator_core', 'winding', 'rotor', 'stage_one', 'stage_two', 'output', 'gear_housing', 'motor_housing', 'board', 'wiring']
LEGS = ['thigh', 'thigh_fit', 'shin', 'shin_fit', 'foot']; ALL = ACT + LEGS


def M4(r3, t=(0, 0, 0)): m = np.eye(4); m[:3, :3] = r3; m[:3, 3] = t; return m
def turn(ax, d):
    c, s = math.cos(math.radians(d)), math.sin(math.radians(d)); return M4({'x': [[1, 0, 0], [0, c, -s], [0, s, c]], 'y': [[c, 0, s], [0, 1, 0], [-s, 0, c]], 'z': [[c, -s, 0], [s, c, 0], [0, 0, 1]]}[ax])
UPRIGHT = M4(np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]], float))                                       # machine -y is up, its axis runs level, away from the camera
STAND = turn('y', -LEAN) @ UPRIGHT                                                                      # the thigh leans forward: the knee goes to the front
LEVEL = M4(np.array([[0, 0, 1], [-1, 0, 0], [0, -1, 0]], float))                                        # the axis lies along the picture, output to the right, -y up
TIP = turn('x', 180)                                                                                    # rear side up

# exploded: how far each group is moved along the axis, mm; first match wins (sub/part)
APART = [('motor_housing/rear*', -156), ('motor_housing/cover_screw*', -170), ('motor_housing/cover*', -156), ('motor_housing/plate*', -176), ('motor_housing/data_plate', -176), ('motor_housing/vent*', -162), ('motor_housing/ground*', -170), ('motor_housing/hot*', -156), ('motor_housing/*', -52), ('board/*', -106),
         ('stator_core/*', -33), ('winding/*', -22), ('rotor/tube*', 0), ('rotor/*', 18),
         ('stage_one/*baffle*', 88), ('stage_one/ring1*', 38), ('stage_one/cup*', 38), ('stage_one/magnet*', 38), ('stage_one/carrier_front*', 74), ('stage_one/pin_cap*', 74), ('stage_one/*', 58),
         ('stage_two/sun2*', 96), ('stage_two/ring2*', 106), ('stage_two/dust*', 106), ('stage_two/*', 138),
         ('gear_housing/*', 178), ('output/bearing_outer*', 202), ('output/taper*', 202), ('output/filling*', 202), ('output/crossed*', 212), ('output/roller*', 212), ('output/bearing_inner*', 223), ('output/seal*', 238), ('output/garter*', 238), ('output/bearing_keeper*', 238), ('output/bearing_seal*', 238), ('output/keeper*', 250), ('output/jack_hole*', 250), ('output/shank*', 284), ('output/flange_screw', 280), ('output/*', 266)]
CRUMBS = ['*locker*', '*_lock', '*witness*', '*sealant*', '*grease*', '*oil_film*', '*glue*', '*paste*', '*paint*', '*retainer_bead*', '*_dam', '*adhesive*', '*dust*', '*lug_retainer*', '*seal_cord*', '*cord_joint*', '*potting*']      # what only exists between two parts does not float in the air when they are apart
SOFT = dict(boxes=[dict(pos=(-3.2, .8, 3.4), w=3.6, h=2.4, power=1.2, col=(.97, .985, 1.0)), dict(pos=(3.6, 1.4, 1.8), w=.7, h=3.4, power=.50, col=(1, .95, .88)), dict(pos=(.4, 2.8, 4.6), w=3.6, h=.8, power=.6, col=(1, .98, .95)), dict(pos=(1.0, -4.6, 2.4), w=1.8, h=1.2, power=.16, col=(1, .97, .93))],
            flags=[dict(pos=(-2.6, -2.6, .9), w=1.3, h=2.4), dict(pos=(3.0, -1.9, 1.2), w=1.2, h=2.2)], room=.5)
NOON = dict(boxes=[dict(pos=(-1.6, -4.4, 1.6), w=2.0, h=1.6, power=.22, col=(1, .98, .95)), dict(pos=(-3.2, -.4, 3.2), w=2.0, h=1.8, power=2.1, col=(.97, .985, 1.0)), dict(pos=(.6, 1.8, 4.6), w=3.6, h=.8, power=.85, col=(1, .975, .94)), dict(pos=(3.8, 1.6, 1.4), w=.8, h=3.0, power=.55, col=(1, .94, .86))], flags=[], room=.42)
LONG = dict(boxes=[dict(pos=(2.0, -1.8, -2.4), w=1.8, h=.8, power=.20, col=(1, .95, .88), edge=.5), dict(pos=(-.2, .5, 2.6), w=5.2, h=.55, power=1.0, col=(1, .985, .96), edge=.25), dict(pos=(2.7, -3.0, 1.3), w=.9, h=1.6, power=.26, col=(.90, .95, 1.0), edge=.5), dict(pos=(3.2, 1.6, .3), w=.35, h=1.8, power=.22, col=(1, .93, .84))], flags=[], room=.10)
RAKE = dict(boxes=[dict(pos=(-4.0, -.6, 2.6), w=2.6, h=2.2, power=1.0, col=(.97, .985, 1.0)), dict(pos=(4.0, .4, 1.6), w=.8, h=2.6, power=.40, col=(1, .94, .86)), dict(pos=(-1.2, 4.2, 3.0), w=1.4, h=1.0, power=.30, col=(1, .98, .95)), dict(pos=(1.2, -4.4, 3.6), w=1.8, h=1.2, power=.22, col=(1, .97, .93))], flags=[], room=.45)
SIDE = dict(boxes=[dict(pos=(-4.2, .2, 1.5), w=1.4, h=1.6, power=1.5, col=(.97, .985, 1.0)), dict(pos=(1.0, 3.6, 2.2), w=2.4, h=.8, power=.45, col=(1, .97, .92)), dict(pos=(3.8, -1.2, 1.8), w=.7, h=2.0, power=.22, col=(1, .94, .86))], flags=[], room=.35)
CARD = dict(boxes=[dict(pos=(.4, -2.0, 3.8), w=2.4, h=1.4, power=.35, col=(1, .98, .95)), dict(pos=(-3.2, -2.2, 2.4), w=2.2, h=2.0, power=.9, col=(.97, .985, 1.0)), dict(pos=(-1.6, -3.6, -.4), w=2.6, h=1.1, power=.40, col=(1, .98, .95)), dict(pos=(3.8, -.4, 1.8), w=.8, h=2.6, power=.45, col=(1, .94, .86)), dict(pos=(-.6, 3.8, 3.0), w=2.0, h=1.0, power=.35, col=(1, .98, .95))], flags=[], room=.6)
GEAR_TURN = -30.0                                                       # brings one planet to the far side of the picture
POLAR = lambda r, a, z: (r * math.cos(math.radians(a)), r * math.sin(math.radians(a)), z)
HATCH = [('thigh_fit/%s' % n, ((28.1, 0, 16.2), 'y', 32.0)) for n in ('hatch*', 'hinge_leaf_lid', 'hinge_rivet', 'latch_stud', 'latch_pin', 'latch_spring', 'latch_ring')]
SHUT = [(q, (a, b, -114.0)) for q, (a, b, _) in HATCH]
FAR = dict(rubber_black=dict(dust=1.1, smudge=.25, base=(.026, .025, .024)), alu_blasted=dict(dust=.45, smudge=.12), alu_turned=dict(rough=.30))      # seen from a metre away the cutter marks are smaller than a dot of the picture: they turn into a duller skin
WEDGE = lambda a, b: dict(a0=a, a1=b)
CLEAN = {k: dict(smudge=.02, var=.03) for k in ('steel_ground', 'steel_gear', 'steel_turned', 'steel_bright', 'steel_stainless', 'alu_machined', 'alu_turned')} | dict(alu_anodised_black=dict(smudge=.04, var=.05, edge=.18, dust=.08))      # wiped before it was photographed: no water marks at this scale
TOP = lambda z: dict(a0=0, a1=359.99, z0=z, z1=400)
SHOTS = {
 'leg': dict(say='the leg on its test stand, knee bent 35 degrees, sole flat on the floor', subs=ALL, bend=35, pose=STAND, az=150, el=3, lens=65, at_world=(22, 30, -166), width=462, fstop=2.2, aspect=.80, light=dict(NOON, R=330), set=dict(kind='bay', seed=4, bench_x=-250, lamp_x=-820, trolley_x=700, power=.55), exposure=.6, floor_gap=.02, swing=HATCH, skin=FAR),
 'leg_whole': dict(say='the whole leg on its test stand', subs=ALL, bend=35, pose=STAND, az=146, el=5, lens=85, fill=.95, fstop=2.2, aspect=.72, light=NOON, set=dict(kind='bay', seed=4, bench_x=-250, lamp_x=-820, trolley_x=700, power=.55), exposure=.6, floor_gap=.02, swing=HATCH, skin=FAR),
 'knee_at_work': dict(say='the knee holds twenty kilograms: two iron discs strapped on the thigh, sole on the floor', subs=ALL, bend=58, pose=turn('y', -58) @ UPRIGHT, weights=-178.0, az=150, el=4, lens=70, at_world=(-62, 30, -113), width=820, fstop=2.8, aspect=1.0, light=dict(NOON, R=330), set=dict(kind='bay', seed=4, bench_x=-300, trolley_x=900, lamp_x=-700, power=.6), exposure=.6, floor_gap=.02, skin=FAR, swing=SHUT),
 'exploded': dict(say='the actuator drawn apart along its axis in true order', subs=ACT, hide=['wiring/*'] + CRUMBS, hide_mat=['threadlock*', 'glue', 'grease', 'oil_film', 'torque_stripe', 'resin'], apart=APART, pose=LEVEL, az=47, el=15, lens=100, fill=.97, fstop=22, aspect=1.9, light=LONG, set=dict(kind='dark'), exposure=1.0, skin=CLEAN),
 'two_machines': dict(say='the knee and a smaller elbow, both from the same files, a 2.5 mm screwdriver between them', subs=ACT, bare=dict(subs=['wiring'], r=41.8, z=64.5), pose=np.eye(4), second=dict(root='dense/out_other', at=(98, 34, 0), turn=-16), driver=(20, -78, 24), az=12, el=25, lens=85, fill=.90, fstop=8, aspect=1.5, light=dict(SOFT, R=85), set=dict(kind='bench'), shop=dict(seed=9), exposure=.45),
 'close_coils': dict(say='coils from the rear: wire over wire, a brazed joint in its sleeve, links under their lacing', subs=['stator_core', 'winding', 'rotor'], hide=['stator_core/bore_scratch', 'stator_core/rub_mark', 'winding/*film*', 'winding/*insul*', 'winding/*cover*', 'winding/*shield*', 'winding/*sheet*'], pose=turn('z', -56) @ TIP, az=0, el=57, lens=150, at=POLAR(33.0, 34, 11.5), width=32, fstop=40, light=dict(SOFT, R=38), set=dict(kind='bench'), shop=dict(seed=5), skin=CLEAN | dict(copper_enamel=dict(vary=.42, var=.09)), exposure=.2),
 'close_gears': dict(say='the second gear stage in mesh, front plate of the carrier taken off', subs=['stage_two', 'gear_housing'], pose=turn('z', GEAR_TURN), az=-14, el=52, lens=150, at=POLAR(17, 90 - GEAR_TURN, 48), width=30, fstop=32, light=dict(RAKE, R=30), set=dict(kind='bench'), shop=dict(seed=6), skin=CLEAN, exposure=.5,
                      cut=[('stage_two/carrier2*', TOP(40.0)), ('stage_two/pin2*', TOP(49.4)), ('stage_two/grease_in_pin', TOP(38.0)), ('stage_two/planet2_washer', TOP(47.0)), ('stage_two/grease_washer*', TOP(38.0)), ('stage_two/grease_needle_end', TOP(38.0))]),
 'close_board': dict(say='the drive board, rear side up', subs=['board', 'motor_housing'], hide=['motor_housing/rear*', 'motor_housing/cover*', 'motor_housing/plate*', 'motor_housing/data_plate', 'motor_housing/vent*', 'motor_housing/*ground*', 'motor_housing/hot*', 'motor_housing/insul*'], pose=TIP, az=0, el=66, lens=150, at=(-19, -1, 6.6), width=28, fstop=40, light=dict(SIDE, R=28), set=dict(kind='bench'), shop=dict(seed=7), skin=CLEAN, exposure=.5),
 'close_bearing': dict(say='the crossed roller bearing: outer ring, housing and seal cut back, rollers standing in the inner ring, each turned against the next', subs=['output', 'gear_housing', 'stage_two'], hide=['output/jack_hole*', 'output/keeper_thread*', 'output/keeper_sealant', 'output/witness*', 'output/*grease*', 'output/retainer_bead', 'output/shank_dowel', 'gear_housing/thigh_dowel', 'gear_housing/*grease*', 'stage_two/planet*', 'stage_two/needle*', 'stage_two/*grease*', 'stage_two/oil*'], pose=np.eye(4), az=52, el=20, lens=150, at=POLAR(28.0, -17, 54.9), width=14, fstop=70,
                       light=dict(CARD, R=22), set=dict(kind='bench'), shop=dict(seed=8), skin=CLEAN, exposure=.0, cutface=dict(tone=.62, lines=.12), modes=[('output/garter*', 'yes'), ('output/roller_spacer*', 'yes'), ('stage_two/*', 'yes')], missing=[('output/roller_spacer*', -17.0)],
                       cut=[('output/bearing_outer*', WEDGE(-88, -3)), ('output/roller_spacer*', dict(WEDGE(-88, -4), r0=27.35)), ('output/bearing_keeper', WEDGE(-88, 0)), ('output/keeper_screw', WEDGE(-88, 0)), ('output/filling*', WEDGE(-88, -3)), ('output/taper*', WEDGE(-88, -3)), ('output/plug_mark', WEDGE(-88, -3)),
                            ('output/garter*', WEDGE(-88, -15)), ('output/seal_*', WEDGE(-88, -10)), ('output/bearing_seal*', WEDGE(-88, -6)), ('output/rear_grease*', WEDGE(-88, -3)), ('output/*', None), ('gear_housing/*', WEDGE(-88, 0)), ('stage_two/ring2*', WEDGE(-88, 0)), ('stage_two/*', None)]),
}


def remode(fs, modes, work):
    """the builders say of each part whether a cut goes through it; a section picture may need another answer (a garter spring that ends at the cut)"""
    out = []
    for f in fs:
        d = os.path.dirname(f); sub = os.path.basename(d); J = json.load(open(f)); J.setdefault('sub', sub)
        for p in J['parts']: p['mesh'] = os.path.join(d, p['mesh']); p['cut'] = next((m for q, m in modes if fnmatch.fnmatch(sub + '/' + p['name'], q)), p.get('cut', 'yes'))
        g = os.path.join(work, 'manifests', sub); os.makedirs(g, exist_ok=True); g = os.path.join(g, 'manifest.json'); json.dump(J, open(g, 'w')); out.append(g)
    return out


def shot(name, a, extra=None):
    s = dict(SHOTS[name]); s.update(extra or {}); t = time.time(); have = {os.path.basename(os.path.dirname(f)): f for f in prep.manifests(None, s.get('root'))}; fs = [have[w] for w in s['subs'] if w in have]; miss = [w for w in s['subs'] if w not in have]; miss and print('not there yet:', ', '.join(miss))
    for k in ('az', 'el', 'width', 'fstop', 'exposure'):
        if getattr(a, k) is not None: s[k] = getattr(a, k)
    if a.at: s['at'] = [float(x) for x in a.at.split(',')]
    if s.get('hide_mat'):                                                  # paint, locker, glue and grease break when a machine is opened: they do not hang in the air
        s['hide'] = list(s.get('hide') or []) + ['%s/%s' % (os.path.basename(os.path.dirname(f)), p['name']) for f in fs for p in json.load(open(f))['parts'] if any(fnmatch.fnmatch(p['material'], m) for m in s['hide_mat'])]
    work = os.path.join(prep.CACHE, 'more_%s_%d' % (name, os.getpid())); fs = remode(fs, s['modes'], work) if s.get('modes') else fs; j = prep.build(fs, work, cut=s.get('cut'), hide=s.get('hide'), only=s.get('only'), bend=s.get('bend', 0.0), bare=s.get('bare'), keep=s.get('keep')); pose = np.asarray(s['pose'])
    if s.get('second'):                                                    # another machine, from the same files and another design, beside the first
        q = s['second']; k = prep.build(prep.manifests(s['subs'], os.path.join(REPO, q['root'])), os.path.join(work, 'second'), hide=s.get('hide'), bare=s.get('bare')); n0 = len(j['meshes']); j['meshes'] += k['meshes']
        for i in k['inst']: i['mesh'] += n0; i['m'] = (M4(turn('z', q.get('turn', 0))[:3, :3], q['at']) @ np.array(i['m']).reshape(4, 4)).flatten().tolist(); j['inst'].append(i)
    for pat, ang in s.get('missing', []):                                  # one piece of a row is left out: the one nearest to this angle
        far = lambda i: abs((math.degrees(math.atan2(*(np.load(j['meshes'][i['mesh']]['file'])['V'] @ np.array(i['m']).reshape(4, 4)[:3, :3].T + np.array(i['m']).reshape(4, 4)[:3, 3]).mean(0)[1::-1])) - ang + 180) % 360 - 180); j['inst'].remove(min((i for i in j['inst'] if fnmatch.fnmatch(i['name'], pat)), key=far))
    lo, hi = np.full(3, 1e9), np.full(3, -1e9); pts = []; cache = {}
    for i in j['inst']:
        full = i['name'].rsplit('.', 1)[0]; M = np.array(i['m']).reshape(4, 4)
        for pat, (p0, ax, dg) in s.get('swing', []):                           # a door stands further open
            if fnmatch.fnmatch(full, pat): M = M4(np.eye(3), p0) @ turn(ax, dg) @ M4(np.eye(3), [-x for x in p0]) @ M; break
        if s.get('apart'): M = turn('z', 0) @ M; M[2, 3] += next((d for p, d in s['apart'] if fnmatch.fnmatch(full, p)), 0)
        i['m'] = M.flatten().tolist(); f = j['meshes'][i['mesh']]['file']
        if f not in cache: V = np.load(f)['V']; cache[f] = V[::max(1, len(V) // 300)]
        W = cache[f] @ (pose @ M)[:3, :3].T + (pose @ M)[:3, 3]; lo = np.minimum(lo, W.min(0)); hi = np.maximum(hi, W.max(0)); pts.append(W[::max(1, len(W) // 40)])
    if s.get('driver'): x, y, g = s['driver']; pts.append(np.array([[x + math.cos(math.radians(g)) * q, y + math.sin(math.radians(g)) * q, lo[2] + dz] for q in (0, 100, 186) for dz in (-4, 25)]))      # the tool belongs in the frame too
    if 'at_world' in s: s['at'] = np.linalg.inv(pose)[:3, :3] @ (np.array(s['at_world'], float) - pose[:3, 3])                 # measured from the middle of the knee: x to the front, y along its axis, z up
    pts = np.vstack(pts); w, h = a.px, int(round(a.px / s.get('aspect', 1.0) / 2) * 2); at = (pose @ np.array([*s['at'], 1.0]))[:3] if 'at' in s else None
    if 'width' in s:
        e, z = math.radians(s['el']), math.radians(s['az']); d = np.array([math.sin(z) * math.cos(e), -math.cos(z) * math.cos(e), math.sin(e)]); dist = s['width'] * s['lens'] / 36.0; p, c = (at + d * dist).tolist(), at.tolist()
    else:                                                                  # aim so that the thing stands in the middle of the picture as the lens sees it, not in the middle of its box
        c = (lo + hi) / 2; e, z = math.radians(s['el']), math.radians(s['az']); r_ = np.array([math.cos(z), math.sin(z), 0]); d = np.array([math.sin(z) * math.cos(e), -math.cos(z) * math.cos(e), math.sin(e)]); u_ = np.cross(d, r_)
        for _ in range(6):
            p, c, dist = look(lo, hi, s['az'], s['el'], s['lens'], s['fill'], aspect=w / h, at=c, pts=pts); q = pts - np.array(p); dep = -(q @ d); X, Y = q @ r_ / dep, q @ u_ / dep; c = np.array(c) + r_ * (X.max() + X.min()) / 2 * dist + u_ * (Y.max() + Y.min()) / 2 * dist
    if s.get('hold'):                                                       # a film: camera, lamps and floor of the first frame stay for all
        f = s['hold']
        if os.path.exists(f): p, c, lo, hi = (np.array(x) for x in json.load(open(f)))
        else: json.dump([np.asarray(x, float).tolist() for x in (p, c, lo, hi)], open(f, 'w'))
    cam = dict(pos=[float(x) for x in p], target=[float(x) for x in c], lens=s['lens'], fstop=s['fstop'], roll=s.get('roll', 0), shift=s.get('shift', (0, 0)))
    if 'focus' in s: cam['focus'] = (pose @ np.array([*s['focus'], 1.0]))[:3].tolist()
    L = dict(s['light']); L['at'] = list(at) if ('width' in s) else ((lo + hi) / 2).tolist(); L.setdefault('R', float(np.linalg.norm(hi - lo) / 2)); L['gain'] = s.get('gain', 1.0)
    out = os.path.abspath(a.out) if a.out else os.path.join(OUT, name + '.png'); os.makedirs(os.path.dirname(out), exist_ok=True); st = dict(s['set'], floor=s.get('floor_z', float(lo[2]) - s.get('floor_gap', .01)))
    s.get('driver') and j.update(driver=[*s['driver'][:2], float(lo[2]), s['driver'][2]]); j.update(cutface=s.get('cutface'), weights=s.get('weights'), skin=s.get('skin', {}), pose=pose.tolist(), cam=cam, light=L, set=st, ground=dict(z=float(lo[2]) - .01, kind=s.get('floor', 'bench'), rot=.5, edge=s.get('edge')), shop=s.get('shop'), w=w, h=h, spp=a.spp, noise=a.noise, bounces=s.get('bounces', 8), bevel=s.get('bevel', 3), ao=s.get('ao', True), threads=a.threads, out=out, glare=s.get('glare', .05), exposure=s.get('exposure', 0.0), look=s.get('look', 'AgX - Medium High Contrast'))
    if a.draft: j.update(draft=1, bevel=0)
    if a.crop: j['crop'] = [float(x) for x in a.crop.split(',')]
    if a.look: import preview; preview.cast(j, out); subprocess.run(['rm', '-rf', work]); return                  # shapes and framing in seconds, without Blender
    f = os.path.join(work, 'job.json'); json.dump(j, open(f, 'w')); env = dict(os.environ); env.pop('OMP_NUM_THREADS', None); sys.path.insert(0, os.path.dirname(HERE)); import slot; slot._held or slot.take('render')
    q = subprocess.run(['nice', '-n', '3', 'blender', '-b', '--factory-startup', '-noaudio', '-P', os.path.abspath(__file__), '--', f], capture_output=True, text=True, env=env); good = [l for l in q.stdout.splitlines() if 'PICTURE' in l or 'unknown' in l]; print('\n'.join(good))
    if not any('PICTURE' in l for l in good): print(q.stdout[-2500:], q.stderr[-3500:]); sys.exit(1)
    s.get('film', 1.0) and film(out, s.get('film', 1.0)); subprocess.run(['rm', '-rf', work]); print('%s: %s in %.0f s, %d pieces' % (name, out, time.time() - t, len(j['inst'])), flush=True)


# ======================================================================================================== the film
FILM = os.path.join(REPO, 'build', 'film'); MOTION = os.path.join(REPO, 'page', 'data', 'motion.json')
SWING = 30.0                                                           # on film the thigh leans further forward, so that the shin can swing back under it and stay clear of the post
def stride(i, n, kind='walk'):
    """knee angle in degrees at frame i of n over one measured stride"""
    c = json.load(open(MOTION))['cycles'][kind]; k = np.degrees(c['joints']['knee_r']); return float(np.interp(i / n, np.append(c['phase'], 1.0), np.append(k, k[0])))
def ease(i, n, top):
    """there and back: frames 0..n-1 of the way there; the film plays them forward and then backward, so it closes on itself"""
    return -top * math.cos(math.pi * i / (n - 1)) / 2
def loops():
    import shots
    lean = turn('y', -SWING) @ UPRIGHT; shut = [('thigh_fit/%s' % n, ((28.1, 0, 16.2), 'y', -114.0)) for n in ('hatch*', 'hinge_leaf_lid', 'hinge_rivet', 'latch_stud', 'latch_pin', 'latch_spring', 'latch_ring')]
    seen = [x for x in ALL if x not in ('stator_core', 'winding', 'stage_one')]                          # what the closed machine hides is not loaded
    leg = dict(SHOTS['leg'], subs=seen, pose=lean, swing=shut, floor_z=-455.0, film=0, bounces=5, bevel=2, ao=False)
    cut = dict(shots.SHOTS['cutaway'], subs=ACT, pose=np.eye(4), set=dict(kind='bench'), aspect=16 / 9, modes=[('output/shank_dowel', 'keep'), ('output/*', 'yes'), ('stage_*', 'yes'), ('rotor/*', 'yes')], film=0, fill=.88, bounces=6, bevel=2, ao=False, moves=(.24, .76, .08, 1.0))
    return dict(walk=(26, dict(leg, at=(-55, 122, 30), width=1160, moves=(.16, .79, .0, .79), aspect=16 / 9, el=4, az=152, light=dict(NOON, R=400)), lambda i, n: stride(i, n)),
                knee=(35, dict(SHOTS['leg'], subs=seen, pose=lean, swing=shut, floor_z=-455.0, film=0, at_world=(4, 48, -12), width=300, aspect=16 / 9, el=2, bounces=5, bevel=2, ao=False), lambda i, n: 12 + ease(i, n, 46.0)),
                cut=(47, cut, lambda i, n: ease(i, n, 180.0 / MOTOR_RATIO())))     # the motor makes half a turn
def MOTOR_RATIO(): return prep.gears()['motor']
def frames(a):
    for name in a.name[1:]:
        n, s, angle = loops()[name]; frozen = os.path.join(FILM, 'parts'); s = dict(s, root=frozen) if os.path.isdir(frozen) else s      # all frames from one state of the parts;
        d = os.path.join(FILM, name); os.makedirs(d, exist_ok=True); SHOTS['film_' + name] = s
        for i in ([int(x) for x in a.frames.split(',')] if a.frames else range(n)):
            out = os.path.join(d, '%03d.png' % i)
            if a.look: out = 'look_%s_%03d.png' % (name, i)
            elif os.path.exists(out): continue
            first = os.path.join(d, '000.png'); win = s.get('moves') if i and not a.look else None      # only the window in which something moves is rendered; the rest is the first frame
            a.out = out if not win else out + '.part.png'; a.crop = ','.join(map(str, win)) if win else None; shot('film_' + name, a, dict(bend=angle(i, n), hold=os.path.join(d, 'hold.json')))
            if win:
                import cv2
                F, P = cv2.imread(first).astype(np.float32), cv2.imread(a.out).astype(np.float32); H, W = F.shape[:2]; x0, y0 = int(round(win[0] * W)), int(round((1 - win[3]) * H)); ph, pw = P.shape[:2]; x0, y0 = min(x0, W - pw), min(y0, H - ph); fe = 14
                X, Y = np.arange(pw), np.arange(ph); m = np.minimum.outer(np.clip(np.minimum(Y if y0 > 0 else np.full(ph, 99), ph - 1 - Y if y0 + ph < H else np.full(ph, 99)) / fe, 0, 1), np.clip(np.minimum(X if x0 > 0 else np.full(pw, 99), pw - 1 - X if x0 + pw < W else np.full(pw, 99)) / fe, 0, 1))[..., None]
                F[y0:y0 + ph, x0:x0 + pw] = F[y0:y0 + ph, x0:x0 + pw] * (1 - m) + P * m; cv2.imwrite(out, F.round().astype(np.uint8)); os.remove(a.out)



# loop, times, frames of one round, window at the start and at the end: middle x, y and width as shares of the picture
BACK = lambda n: [0, 0] + list(range(n)) + [n - 1, n - 1] + list(range(n - 2, 0, -1))      # out and back with a short rest at each end
CUT = [('cut', 1, BACK, (.50, .50, .98), (.50, .49, .90)), ('cut', 1, BACK, (.64, .40, .52), (.61, .43, .46)), ('cut', 1, BACK, (.36, .66, .50), (.41, .62, .56)), ('cut', 1, BACK, (.56, .48, .62), (.62, .42, .50)), ('knee', 1, BACK, (.50, .50, .98), (.50, .50, .92))]
def cut_film(size=(960, 540), fps=24, crf=17):
    """loops put behind each other, a slow drift of the window, grain that moves; H.264 and a small webm"""
    import cv2
    w, h = size; tmp = os.path.join(FILM, 'cut.mkv'); pipe = subprocess.Popen(['ffmpeg', '-y', '-v', 'error', '-f', 'rawvideo', '-pix_fmt', 'bgr24', '-s', '%dx%d' % size, '-r', str(fps), '-i', '-', '-c:v', 'ffv1', tmp], stdin=subprocess.PIPE); rg = np.random.default_rng(3); k = 0
    for name, times, order, a, b in CUT:
        n = loops()[name][0]; have = [i for i in range(n) if os.path.exists(os.path.join(FILM, name, '%03d.png' % i))]; src = {i: cv2.imread(os.path.join(FILM, name, '%03d.png' % i)).astype(np.float32) for i in have}; src = [src[min(have, key=lambda q: abs(q - i))] for i in range(n)]; seq = order(n) * times
        for q, i in enumerate(seq):
            t = q / (len(seq) - 1); t = t * t * (3 - 2 * t); cx, cy, ww = (x + (y - x) * t for x, y in zip(a, b)); im = src[i]; H, W = im.shape[:2]; z = w / (ww * W); wh = h / (z * H); cx = min(max(cx, ww / 2), 1 - ww / 2); cy = min(max(cy, wh / 2), 1 - wh / 2)
            M = np.array([[z, 0, w / 2 - z * cx * W], [0, z, h / 2 - z * cy * H]]); f = cv2.warpAffine(im, M, size, flags=cv2.INTER_LANCZOS4 if z > .8 else cv2.INTER_AREA, borderMode=cv2.BORDER_REFLECT)
            f = f + rg.normal(size=(h, w, 1)) * 1.7; pipe.stdin.write(np.clip(f, 0, 255).astype(np.uint8).tobytes()); k += 1
    pipe.stdin.close(); assert pipe.wait() == 0
    subprocess.run(['ffmpeg', '-y', '-v', 'error', '-i', tmp, '-c:v', 'libx264', '-preset', 'slow', '-crf', str(crf), '-pix_fmt', 'yuv420p', '-movflags', '+faststart', os.path.join(OUT, 'film.mp4')], check=True)
    subprocess.run(['ffmpeg', '-y', '-v', 'error', '-i', tmp, '-c:v', 'libvpx-vp9', '-crf', '38', '-b:v', '0', '-pix_fmt', 'yuv420p', os.path.join(OUT, 'film.webm')], check=True); print('film: %d frames, %.1f s' % (k, k / fps))


def main():
    a = argparse.ArgumentParser(usage=__doc__); g = a.add_argument
    g('name', nargs='+'); g('--px', type=int, default=1000); g('--spp', type=int, default=64); g('--noise', type=float, default=.03); g('--threads', type=int, default=3); g('--out'); g('--crop'); g('--draft', action='store_true'); g('--at'); g('--frames'); g('--look', action='store_true')
    for k in ('az', 'el', 'width', 'fstop', 'exposure'): g('--' + k, type=float)
    a = a.parse_args()
    if a.name == ['list']: print('\n'.join('%-14s %s' % (k, v['say']) for k, v in SHOTS.items())); return
    if a.name[0] == 'film': return frames(a)
    if a.name[0] == 'cut_film': return cut_film()
    for n in a.name: shot(n, a)


if __name__ == '__main__': main()
