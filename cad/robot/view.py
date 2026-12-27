"""blender -b -P view.py -- WORK OUTPREFIX --shots stand:tq,squat:knee,stride:side --size 900x1200
Clay-with-materials look at the links, before or after the atlas. Poses from motion.json when present."""
import bpy, sys, json, math, argparse
import numpy as np
from pathlib import Path
from mathutils import Matrix, Vector
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]
ap = argparse.ArgumentParser(); ap.add_argument("work"); ap.add_argument("out")
ap.add_argument("--shots", default="stand:tq", help="pose:view,pose:view"); ap.add_argument("--size", default="900x1200")
ap.add_argument("--spp", type=int, default=40); ap.add_argument("--glb"); ap.add_argument("--bg", default="paper"); ap.add_argument("--alpha", action="store_true")
A = ap.parse_args(sys.argv[sys.argv.index("--") + 1:])
bpy.ops.wm.read_factory_settings(use_empty=True); sc = bpy.context.scene
C = Matrix(((1, 0, 0, 0), (0, 0, -1, 0), (0, 1, 0, 0), (0, 0, 0, 1)))      # y up -> blender z up


def mat(name, col, metal, rough, coat=0):
    m = bpy.data.materials.new(name); m.use_nodes = True; b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = (*col, 1); b.inputs["Metallic"].default_value = metal
    b.inputs["Roughness"].default_value = rough; b.inputs["Coat Weight"].default_value = coat
    return m


PAL = json.load(open(HERE / "palette.json"))
MATS = [mat(k, [((c / 255 + .055) / 1.055) ** 2.4 if c > 10 else c / 255 / 12.92 for c in v["rgb"]], v["metal"], v["rough"], v.get("coat", 0)) for k, v in PAL.items()]
POSES = {"stand": {}, "squat": dict(hip=100, knee=118, ankle=25, lean=32, arm=62, elbow=38), "stride": dict(hip=28, knee=8, ankle=2, hip_r=-12, knee_r=38, ankle_r=-6, lean=4, arm=-20, arm_r=24, elbow=30),
         "swing": dict(hip=26, knee=65, ankle=3, hip_r=-2, knee_r=6, lean=4, arm=-16, arm_r=20, elbow=34)}
def place(pose):
    p = POSES[pose]
    R = lambda d: Matrix.Rotation(math.radians(d), 4, "X"); Tm = lambda *v: Matrix.Translation(v)
    q = lambda n, s: p.get(n + ("_r" if s == "r" and n + "_r" in p else ""), 0)
    W = {}
    for s in "lr":
        x = .1 if s == "l" else -.1; m = Matrix.Scale(-1, 4, (1, 0, 0)) if s == "r" else Matrix()
        hip = Tm(x, 0, 0) @ R(-q("hip", s)); kn = hip @ Tm(0, -.35, 0) @ R(q("knee", s)); an = kn @ Tm(0, -.35, 0) @ R(-q("ankle", s))
        W["thigh_" + s] = hip @ m; W["knee_unit_" + s] = hip @ Tm(0, -.35, 0) @ m; W["shank_" + s] = kn @ m; W["foot_" + s] = an @ m
        th = math.radians(q("ankle", s))
        for r_, pin in (("rod_a", (.049, -.128, -.048)), ("rod_b", (-.045, -.188, -.046))):
            v = Vector((0, 0, -.034)); d = R(-q("ankle", s)) @ v - v; W[r_ + "_" + s] = kn @ m @ Tm(*(Vector(pin) + d))
        to = Tm(0, .09, 0) @ R(p.get("lean", 0)); W["torso"] = to
        sh = to @ Tm(.185 if s == "l" else -.185, .315, 0) @ R(-q("arm", s) - p.get("lean", 0) * (0 if pose != "squat" else 1)); el = sh @ Tm(0, -.215, 0) @ R(-q("elbow", s))
        W["upper_arm_" + s] = sh @ m; W["forearm_" + s] = el @ m; W["hand_" + s] = el @ Tm(0, -.205, 0) @ m
    W["pelvis"] = Matrix(); W["head"] = W["torso"] @ Tm(0, .375, 0) @ R(-p.get("lean", 0) * .8)
    low = min((W["foot_" + s] @ Vector((0, -.07, z))).y for s in "lr" for z in (-.06, .13)); LIFT = Tm(0, -low, 0)
    return W, LIFT


DATA = {}; OBJ = {}
W, LIFT = place('stand')
for n, M in W.items():
    base = n[:-2] if n[-2:] in ("_l", "_r") else n
    if base not in DATA:
        f = Path(A.work) / f"{base}.npz"
        if not f.exists(): continue
        d = np.load(f); me = bpy.data.meshes.new(base); me.from_pydata((d["V"] / 1000).tolist(), [], d["F"].tolist())
        for m in MATS: me.materials.append(m)
        me.polygons.foreach_set("material_index", d["M"].astype(np.int32)); me.polygons.foreach_set("use_smooth", np.ones(len(d["F"]), bool))
        me.normals_split_custom_set(d["N"].reshape(-1, 3).tolist()); DATA[base] = me
    o = bpy.data.objects.new(n, DATA[base]); sc.collection.objects.link(o); OBJ[n] = o

bpy.ops.mesh.primitive_plane_add(size=30); fl = bpy.context.object; fl.data.materials.append(mat("floor", (.80, .78, .73), 0, .9))
if A.alpha: fl.is_shadow_catcher = True; sc.render.film_transparent = True
w = bpy.data.worlds.new("w"); sc.world = w; w.use_nodes = True; w.node_tree.nodes["Background"].inputs[0].default_value = (.86, .85, .82, 1); w.node_tree.nodes["Background"].inputs[1].default_value = .45


def area(loc, tgt, size, e, sy=None):
    l = bpy.data.lights.new("a", "AREA"); l.size = size; l.energy = e
    if sy: l.shape = "RECTANGLE"; l.size_y = sy
    o = bpy.data.objects.new("a", l); sc.collection.objects.link(o); o.location = loc; o.rotation_euler = (Vector(tgt) - Vector(loc)).to_track_quat("-Z", "Y").to_euler()


area((-1.7, -2.3, 2.7), (0, 0, .8), .9, 62); area((2.6, -.4, 1.5), (0, 0, .7), .5, 20, 2.2); area((.8, 2.4, 2.2), (0, 0, .9), 1.2, 45)
V = {"tq": ((1.75, -3.6, 1.15), (0, 0, .70), 1.62), "front": ((0, -4, .9), (0, 0, .72), 1.6), "side": ((4, 0, .9), (0, 0, .72), 1.6), "back": ((-1.9, 3.5, 1.2), (0, 0, .72), 1.6),
     "knee": ((1.5, -1.5, .62), (.09, 0, .45), .42), "top": ((1.0, -1.7, 1.75), (0, 0, 1.16), .72), "in": ((-1.2, -1.6, .55), (.09, 0, .42), .5), "foot": ((1.0, -1.1, .35), (.1, -.03, .09), .3), "hand": ((1.3, -1.2, .8), (.2, 0, .68), .34)}
W_, H_ = map(int, A.size.split("x")); cam = bpy.data.objects.new("c", bpy.data.cameras.new("c")); sc.collection.objects.link(cam); sc.camera = cam; cam.data.sensor_fit = "VERTICAL"
sc.render.resolution_x, sc.render.resolution_y = W_, H_; sc.render.engine = "CYCLES"; sc.cycles.samples = A.spp; sc.cycles.use_denoising = True
sc.render.threads_mode = "FIXED"; sc.render.threads = 2; sc.view_settings.view_transform = "AgX"; sc.view_settings.look = "AgX - Medium High Contrast"
sc.cycles.max_bounces = 5; sc.render.use_persistent_data = True
for shot in A.shots.split(","):
    pose, view = shot.split(":"); W, LIFT = place(pose)
    for n, o in OBJ.items(): o.matrix_world = C @ LIFT @ W[n]
    loc, tgt, fr = V[view]; k = 0
    if view in ("knee", "in", "foot", "top", "hand"):                      # close views follow the link they look at
        link = {"knee": "shank_l", "in": "shank_l", "foot": "foot_l", "top": "torso", "hand": "hand_l"}[view]; base, bl = place("stand")
        d = (C @ LIFT @ W[link]).translation - (C @ bl @ base[link]).translation; loc = Vector(loc) + d; tgt = Vector(tgt) + d
    cam.location = loc; cam.rotation_euler = (Vector(tgt) - Vector(loc)).to_track_quat("-Z", "Y").to_euler()
    cam.data.angle = 2 * math.atan(fr / 2 / (Vector(tgt) - Vector(loc)).length)
    sc.render.filepath = f"{A.out}_{pose}_{view}.png"; bpy.ops.render.render(write_still=True)
