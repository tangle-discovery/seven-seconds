"""Two textures: one for the whole robot, one five times as dense for the knee's socket. Three steps for each, each its own process:
  python atlas.py unwrap WORK SHEET        chart and pack every link's visible surface (screws of a kind share one chart)
  blender -b -P atlas.py -- WORK SHEET     Cycles: open-sky occlusion, crevices, sharp edges, into one mask image
  python atlas.py paint WORK SHEET SIZE    material, casting grain, wear, oil and dust from those masks -> webp
"""
import sys, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
SHEETS = dict(robot=["thigh", "knee_unit", "shank", "rod_a", "rod_b", "foot", "pelvis", "torso", "head", "upper_arm", "forearm", "hand"],
              knee=["socket", "socket_cut", "hub", "seat_screws", "hub_screws", "lead_free", "lead_in"])
BESIDE = dict(socket=[("thigh", 350.), ("shank", 0.), ("hub", 0.)], hub=[("thigh", 350.), ("shank", 0.), ("socket", 0.)], lead_in=[("knee_unit", 0.)])      # what throws shade on a piece while it is baked, and how far up it is moved
DENS = dict(knee_unit=1.35, thigh=1.1, shank=1.1, torso=1.0, head=1.25, foot=.95, pelvis=.85, rod_a=.6, rod_b=.6, upper_arm=.95, forearm=.9, hand=.95,
            socket=1.2, socket_cut=1.1, hub=1.3, seat_screws=.8, hub_screws=.8, lead_free=.55, lead_in=.55)      # texel density by link
SIZE = 1024


def loops(d):
    L = np.concatenate([np.round(d["V"][d["F"]].reshape(-1, 3), 3), np.round(d["N"].reshape(-1, 3), 2)], 1); return L


def unwrap(W, sheet):
    import xatlas
    ORDER = SHEETS[sheet]
    at = xatlas.Atlas(); D = {n: dict(np.load(W / f"{n}.npz")) for n in ORDER}; jobs = []
    for i, n in enumerate(ORDER):
        d = D[n]; s = d["S"] >= 0; big = np.flatnonzero(~s); d["UV"] = np.zeros((len(d["F"]), 3, 2))
        if not len(big): continue                                                  # nothing but screws
        V = d["V"] * DENS[n] + [i * 1000, 0, 0]; at.add_mesh(V.astype(np.float32), d["F"][big].astype(np.uint32)); jobs.append((n, big))
    # one screw of each kind: 22 triangles in a fixed order, so every other screw can borrow its place
    kinds = {}
    for n in ORDER:
        d = D[n]
        for k in np.unique(d["S"][d["S"] >= 0]):
            t = np.flatnonzero(d["S"] == k)
            if len(t) not in kinds: kinds[len(t)] = (n, t)
    for c, (n, t) in kinds.items():
        V = D[n]["V"][D[n]["F"][t]].reshape(-1, 3); v0 = V.mean(0); r = np.linalg.norm(V - v0, axis=1).max(); u, i = np.unique(np.round((V - v0) / r * 11, 3), axis=0, return_inverse=True)
        at.add_mesh(u.astype(np.float32), i.reshape(-1, 3).astype(np.uint32)); jobs.append((c, t))
    co = xatlas.ChartOptions(); co.max_iterations = 2; co.normal_deviation_weight = 1.6; co.max_cost = 2.4; po = xatlas.PackOptions(); po.resolution = SIZE; po.padding = 3; po.bilinear = True; po.rotate_charts = True; po.bruteForce = False
    at.generate(co, po, False); print("first pack", at.width, at.height, "charts", at.chart_count, "sheets", at.atlas_count, "density", at.texels_per_unit)
    if at.atlas_count > 1: raise SystemExit("does not fit one sheet")
    side = max(at.width, at.height)
    share = {}
    for i, (key, t) in enumerate(jobs):
        vm, idx, uv = at[i]; uv = uv * [at.width, at.height] / side
        if isinstance(key, str): D[key]["UV"][t] = uv[idx]
        else: share[key] = uv[idx]
    for n in ORDER:
        d = D[n]
        for k in np.unique(d["S"][d["S"] >= 0]): t = np.flatnonzero(d["S"] == k); d["UV"][t] = share[len(t)]
        np.savez_compressed(W / f"{n}.npz", **d)
    print("sheet use", round(float(at.utilization) if not hasattr(at.utilization, "__len__") else float(at.utilization[0]), 3))


def bake(W, sheet):
    import bpy
    ORDER = SHEETS[sheet]
    bpy.ops.wm.read_factory_settings(use_empty=True); sc = bpy.context.scene; V, F, UV, S, o = [], [], [], [], 0; seen_screw = set()
    for i, n in enumerate(ORDER):
        d = np.load(W / f"{n}.npz"); V.append(d["V"] / 100 + [(i % 4) * 20, 0, (i // 4) * 20]); F.append(d["F"] + o); UV.append(d["UV"]); S.append(d["S"]); o += len(d["V"])
    V, F, UV, S = np.concatenate(V), np.concatenate(F), np.concatenate(UV), np.concatenate(S)
    # screws share a chart: bake only the first of each kind, keep the rest as shadow casters on a second object
    link = np.concatenate([np.full(len(np.load(W / f"{n}.npz")["F"]), i) for i, n in enumerate(ORDER)]); main = S < 0; key = link * 100000 + S
    for k in np.unique(key[~main]):
        t = np.flatnonzero(key == k)
        if len(t) not in seen_screw: seen_screw.add(len(t)); main[t] = True

    def obj(name, sel):
        me = bpy.data.meshes.new(name); me.from_pydata(V.tolist(), [], F[sel].tolist()); u = me.uv_layers.new(name="a"); u.data.foreach_set("uv", (UV[sel].reshape(-1, 2) * [1, -1] + [0, 1]).ravel())
        ob = bpy.data.objects.new(name, me); sc.collection.objects.link(ob); return ob
    ob = obj("robot", main); obj("screws", ~main)
    for i, n in enumerate(ORDER):                                                   # neighbours, there only to cast shade
        for k, up in BESIDE.get(n, ()):
            d = np.load(W / f"{k}.npz"); me = bpy.data.meshes.new(k); me.from_pydata(((d["V"] + [0, up, 0]) / 100 + [(i % 4) * 20, 0, (i // 4) * 20]).tolist(), [], d["F"].tolist()); sc.collection.objects.link(bpy.data.objects.new(k, me))
    m = bpy.data.materials.new("bake"); m.use_nodes = True; nt = m.node_tree; nt.nodes.clear(); N = nt.nodes.new; out = N("ShaderNodeOutputMaterial"); em = N("ShaderNodeEmission"); cb = N("ShaderNodeCombineColor")
    for ch, dist, inside in (("Red", .75, False), ("Green", .09, False), ("Blue", .055, True)):      # units of 100 mm: sky within 75 mm, crevices within 9, edges within 5.5
        a = N("ShaderNodeAmbientOcclusion"); a.samples = 24; a.inside = inside; a.inputs["Distance"].default_value = dist; nt.links.new(a.outputs["AO"], cb.inputs[ch])
    nt.links.new(cb.outputs[0], em.inputs[0]); nt.links.new(em.outputs[0], out.inputs[0]); im = bpy.data.images.new("masks", SIZE, SIZE, float_buffer=True, is_data=True); im.colorspace_settings.name = "Non-Color"
    t = N("ShaderNodeTexImage"); t.image = im; nt.nodes.active = t; ob.data.materials.append(m); sc.render.engine = "CYCLES"; sc.cycles.samples = 6; sc.render.threads_mode = "FIXED"; sc.render.threads = 2; sc.cycles.use_denoising = False
    bpy.context.view_layer.objects.active = ob; ob.select_set(True); sc.render.bake.margin = 3; sc.render.bake.margin_type = "EXTEND"; bpy.ops.object.bake(type="EMIT")
    a = np.empty(SIZE * SIZE * 4, np.float32); im.pixels.foreach_get(a); np.save(W / f"masks_{sheet}.npy", a.reshape(SIZE, SIZE, 4)[::-1, :, :3].astype(np.float16)); print("masks baked")


if __name__ == "__main__":
    if "--" in sys.argv: bake(Path(sys.argv[sys.argv.index("--") + 1]), sys.argv[sys.argv.index("--") + 2])
    elif sys.argv[1] == "unwrap": unwrap(Path(sys.argv[2]), sys.argv[3])
    else:
        sys.path.insert(0, str(HERE)); import paint; paint.main(Path(sys.argv[2]), int(sys.argv[4]) if len(sys.argv) > 4 else SIZE, sys.argv[3])
