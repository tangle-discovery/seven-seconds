"""Write robot.glb and robot.json: a joint tree, one mesh for each casting, right limbs mirrored
from the left by a node with negative x scale (same buffer, half the bytes)."""
import json, struct
import numpy as np

# name, parent, position in the parent's joint frame (m), mesh, mirrored
SHADOW = dict(thigh=150, socket=70, socket_cut=30, knee_unit=60, shank=190, foot=90, pelvis=220, torso=420, head=230, upper_arm=130, forearm=90, hand=150)      # triangles that only cast shadows


def tree(J):
    m = lambda k: J[k] / 1000; T = []
    T += [("pelvis", None, (0, m("ankle_h") + m("shank") + m("thigh"), 0), "pelvis", 0), ("torso", "pelvis", (0, m("waist"), 0), "torso", 0), ("head", "torso", (0, m("neck"), 0), "head", 0)]
    for s, k in (("l", 1), ("r", -1)):
        r = k < 0
        T += [(f"thigh_{s}", "pelvis", (k * m("hip_half"), 0, 0), "thigh", r), (f"knee_unit_{s}", f"thigh_{s}", (0, -m("thigh"), 0), "knee_unit", r),
              (f"shank_{s}", f"thigh_{s}", (0, -m("thigh"), 0), "shank", r), *[(f"{n}_{s}", f"thigh_{s}", (0, -m("thigh"), 0), n, r) for n in ("socket", "socket_cut", "seat_screws", "lead_free", "lead_in", "glow", "glow_cut")],
              (f"hub_{s}", f"shank_{s}", (0, 0, 0), "hub", r), (f"hub_screws_{s}", f"shank_{s}", (0, 0, 0), "hub_screws", r),
              (f"foot_{s}", f"shank_{s}", (0, -m("shank"), 0), "foot", r),
              (f"rod_a_{s}", f"shank_{s}", (k * .049, -.128, -.048), "rod_a", r), (f"rod_b_{s}", f"shank_{s}", (-k * .045, -.188, -.046), "rod_b", r),
              (f"upper_arm_{s}", "torso", (k * m("shoulder_x"), m("shoulder_y"), 0), "upper_arm", r), (f"forearm_{s}", f"upper_arm_{s}", (k * m("elbow_out"), -m("upper_arm"), 0), "forearm", r),
              (f"hand_{s}", f"forearm_{s}", (k * m("wrist_out"), -m("forearm"), 0), "hand", r)]
    return T


def srgb(c): c = np.asarray(c, float) / 255; return np.where(c > .04045, ((c + .055) / 1.055) ** 2.4, c / 12.92).tolist()


def weld(V, N, UV, F):
    """loops -> unique (position, normal, uv) vertices, already quantised"""
    A = np.concatenate([V, N] + ([UV] if UV is not None else []), 1); u, i = np.unique(A, axis=0, return_inverse=True)
    return u, i.reshape(-1, 3)


def coarse(V, F, target):
    """shadow stand-in: cluster vertices on a grid until few triangles are left"""
    lo, hi = 2., 80.
    for _ in range(14):
        c = (lo + hi) / 2; k = np.floor((V - V.min(0)) / c + .5).astype(int); _, i = np.unique(k, axis=0, return_inverse=True); i = i.ravel(); T = i[F]; T = T[(T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 0] != T[:, 2])]
        s = np.sort(T, 1); _, j = np.unique(s, axis=0, return_index=True); T = T[j]; lo, hi = (c, hi) if len(T) > target else (lo, c)
    n = np.bincount(i); P = np.stack([np.bincount(i, V[:, a]) / n for a in range(3)], 1); return P, T


class Writer:
    def __init__(s, meshopt=False): s.bin = bytearray(); s.g = dict(asset=dict(version="2.0", generator="cad/robot/glb.py"), scene=0, scenes=[dict(nodes=[])], nodes=[], meshes=[], accessors=[], bufferViews=[], materials=[]); s.mo = meshopt; s.fallback = 0; s.ext = {"KHR_mesh_quantization"}

    def view(s, data, target=None, stride=None, comp=None):
        while len(s.bin) % 4: s.bin.append(0)
        v = dict(buffer=0, byteOffset=len(s.bin), byteLength=len(data))
        if comp:                                           # EXT_meshopt_compression, no uncompressed copy
            v = dict(buffer=1, byteOffset=s.fallback, byteLength=comp["raw"], extensions=dict(EXT_meshopt_compression=dict(buffer=0, byteOffset=len(s.bin), byteLength=len(data), byteStride=comp["stride"], count=comp["count"], mode=comp["mode"])))
            s.fallback += (comp["raw"] + 3) // 4 * 4
        if stride: v["byteStride"] = stride
        if target: v["target"] = target
        s.bin += data; s.g["bufferViews"].append(v); return len(s.g["bufferViews"]) - 1

    def acc(s, **k): s.g["accessors"].append(k); return len(s.g["accessors"]) - 1

    def attr(s, A, ctype, typ, stride, normalized=False, minmax=False):
        raw = np.ascontiguousarray(A).tobytes(); n = len(A)
        if s.mo:
            import meshoptimizer as mo
            v = s.view(mo.encode_vertex_buffer(np.frombuffer(raw, np.uint8).reshape(n, stride), n, stride), 34962, stride, dict(raw=len(raw), stride=stride, count=n, mode="ATTRIBUTES"))
        else: v = s.view(raw, 34962, stride)
        k = dict(bufferView=v, componentType=ctype, count=n, type=typ)
        if normalized: k["normalized"] = True
        if minmax: k["min"], k["max"] = A[:, :3].min(0).tolist(), A[:, :3].max(0).tolist()
        return s.acc(**k)

    def index(s, F, nv):
        I = F.ravel()
        if s.mo:
            import meshoptimizer as mo
            v = s.view(mo.encode_index_buffer(I.astype(np.uint32), len(I), nv), 34963, None, dict(raw=len(I) * 2, stride=2, count=len(I), mode="TRIANGLES"))
        else: v = s.view(I.astype(np.uint16).tobytes(), 34963)
        return s.acc(bufferView=v, componentType=5123, count=len(I), type="SCALAR")

    def order(s, I, W):
        """vertices in the order the triangles meet them: smaller, and kinder to the card"""
        import meshoptimizer as mo
        n = len(I) * 3; I = np.ascontiguousarray(I, np.uint32).ravel().copy(); J_ = np.zeros_like(I); mo.optimize_vertex_cache(J_, I, n, len(W))
        u, first = np.unique(J_, return_index=True); o = u[np.argsort(first)]; rm = np.zeros(len(W), int); rm[o] = np.arange(len(o)); return rm[J_].reshape(-1, 3), W[o]

    def mesh(s, name, V, F, N, M, UV, matmap):
        """V in mm. returns mesh id and the dequantising scale and shift, in metres"""
        lo, hi = V.min(0), V.max(0); c = (lo + hi) / 2; sc = (hi - lo).max() / 2 / 32760
        N_ = N; N = np.tile([0, 1., 0], (len(F), 3, 1)) if N is None else N
        q = np.round((V - c) / sc)[F.ravel()]; n = np.round(N.reshape(-1, 3) * 127)
        uv = None if UV is None else np.round(np.clip(UV.reshape(-1, 2), 0, 1) * 65535)
        prims = []; lm = np.repeat(np.array([matmap[m] for m in M]), 3)
        for m in np.unique(lm):
            k = lm == m; W, I = weld(q[k], n[k], None if uv is None else uv[k], None)
            I = I[(I[:, 0] != I[:, 1]) & (I[:, 1] != I[:, 2]) & (I[:, 0] != I[:, 2])]
            if s.mo: I, W = s.order(I, W)
            assert len(W) < 65536
            P = np.zeros((len(W), 4), np.int16); P[:, :3] = W[:, :3]
            if N_ is None: prims.append(dict(attributes=dict(POSITION=s.attr(P, 5122, "VEC3", 8, minmax=True)), indices=s.index(I, len(W)), material=int(m))); continue
            Nq = np.zeros((len(W), 4), np.int8); Nq[:, :3] = W[:, 3:6]
            at = dict(POSITION=s.attr(P, 5122, "VEC3", 8, minmax=True), NORMAL=s.attr(Nq, 5120, "VEC3", 4, True))
            if uv is not None: at["TEXCOORD_0"] = s.attr(W[:, 6:8].astype(np.uint16), 5123, "VEC2", 4, True)
            prims.append(dict(attributes=at, indices=s.index(I, len(W)), material=int(m)))
        s.g["meshes"].append(dict(name=name, primitives=prims)); return len(s.g["meshes"]) - 1, sc / 1000, c / 1000

    def image(s, data, mime):
        v = s.view(data); s.g.setdefault("images", []).append(dict(bufferView=v, mimeType=mime)); s.g.setdefault("samplers", [dict(magFilter=9729, minFilter=9987, wrapS=33071, wrapT=33071)])
        tx = dict(sampler=0)
        if mime == "image/webp": tx["extensions"] = dict(EXT_texture_webp=dict(source=len(s.g["images"]) - 1)); s.ext.add("EXT_texture_webp")
        else: tx["source"] = len(s.g["images"]) - 1
        s.g.setdefault("textures", []).append(tx); return len(s.g["textures"]) - 1

    def save(s, path):
        if s.mo: s.ext.add("EXT_meshopt_compression")
        s.g["extensionsUsed"] = sorted(s.ext); s.g["extensionsRequired"] = sorted(s.ext)
        while len(s.bin) % 4: s.bin.append(0)
        s.g["buffers"] = [dict(byteLength=len(s.bin))]
        if s.mo: s.g["buffers"].append(dict(byteLength=s.fallback, extensions=dict(EXT_meshopt_compression=dict(fallback=True))))
        j = json.dumps(s.g, separators=(",", ":")).encode(); j += b" " * (-len(j) % 4)
        out = struct.pack("<III", 0x46546C67, 2, 12 + 8 + len(j) + 8 + len(s.bin)) + struct.pack("<II", len(j), 0x4E4F534A) + j + struct.pack("<II", len(s.bin), 0x004E4942) + bytes(s.bin)
        open(path, "wb").write(out); return len(out)


def write(path, npz, J, pal, UV=None, tex=None, meshopt=False, glow=None):
    w = Writer(meshopt); names = list(pal)
    if tex is None:
        for k, v in pal.items(): w.g["materials"].append(dict(name=k, pbrMetallicRoughness=dict(baseColorFactor=srgb(v["rgb"]) + [1], metallicFactor=v["metal"], roughnessFactor=v["rough"])))
        matmap = {i: i for i in range(len(names))}
    else:
        from atlas import SHEETS
        for t in tex: b = w.image(*tex[t]["base"]); o = w.image(*tex[t]["orm"]); w.g["materials"].append(dict(name=t, pbrMetallicRoughness=dict(baseColorTexture=dict(index=b), metallicRoughnessTexture=dict(index=o)), occlusionTexture=dict(index=o)))
        w.g["materials"].append(dict(name="glass", pbrMetallicRoughness=dict(baseColorFactor=srgb(pal["glass"]["rgb"]) + [1], metallicFactor=0, roughnessFactor=pal["glass"]["rough"])))
        matmap = {i: len(tex) for i, n in enumerate(names) if n == "glass"}; sheet = {n: i for i, t in enumerate(tex) for n in SHEETS[t]}
    M = {k: w.mesh(k, d["V"], d["F"], d["N"], d["M"], None if UV is None else UV[k], matmap if tex is None else {i: matmap.get(i, sheet[k]) for i in range(len(names))}) for k, d in npz.items()}
    glow = glow or (lambda f: (np.eye(3), np.array([[0, 1, 2]]), np.zeros(3))); glow_n = {}; w.g["materials"].append(dict(name="glow", doubleSided=True, pbrMetallicRoughness=dict(baseColorFactor=[0, 0, 0, 1], metallicFactor=0, roughnessFactor=1)))
    gm = len(w.g["materials"]) - 1
    for name, front in (("glow", False), ("glow_cut", True)):
        V, F, B = glow(front); glow_n[name] = len(F); lo, hi = V.min(0), V.max(0); c = (lo + hi) / 2; sc = (hi - lo).max() / 2 / 32760; A = np.concatenate([np.round((V - c) / sc), np.round(B[:, None] * [255, 255, 255, 0] + [0, 0, 0, 255])], 1); I, A = w.order(F, A) if w.mo else (F, A); q = np.zeros((len(A), 4), np.int16); q[:, :3] = A[:, :3]
        w.g["meshes"].append(dict(name=name, primitives=[dict(attributes=dict(POSITION=w.attr(q, 5122, "VEC3", 8, minmax=True), COLOR_0=w.attr(A[:, 3:].astype(np.uint8), 5121, "VEC4", 4, True)), indices=w.index(I, len(A)), material=gm)])); M[name] = (len(w.g["meshes"]) - 1, sc / 1000, c / 1000)
    w.g["materials"].append(dict(name="shadow", pbrMetallicRoughness=dict(baseColorFactor=[0, 0, 0, 1])))
    sh = {k: coarse(d["V"], d["F"], SHADOW[k]) for k, d in npz.items() if k in SHADOW}; SM = {k: w.mesh(k + "_shadow", V, F, None, np.zeros(len(F), int), None, {0: len(w.g["materials"]) - 1}) for k, (V, F) in sh.items()}
    ids = {}; T = tree(J); tris = shadow = 0
    for name, par, pos, mesh, mir in T:
        i = len(w.g["nodes"]); ids[name] = i; w.g["nodes"].append(dict(name=name, translation=list(pos), children=[]))
        mid, sc, c = M[mesh]; k = -1 if mir else 1
        w.g["nodes"].append(dict(name=name + "_mesh", mesh=mid, translation=[k * c[0], c[1], c[2]], scale=[k * sc, sc, sc])); w.g["nodes"][i]["children"].append(i + 1)
        if mesh in SM:
            mid, sc, c = SM[mesh]; w.g["nodes"].append(dict(name=name + "_shadow", mesh=mid, translation=[k * c[0], c[1], c[2]], scale=[k * sc, sc, sc])); w.g["nodes"][i]["children"].append(i + 2); shadow += len(sh[mesh][1])
        (w.g["nodes"][ids[par]]["children"] if par else w.g["scenes"][0]["nodes"]).append(i); tris += len(npz[mesh]["F"]) if mesh in npz else glow_n[mesh]
    n = w.save(path); return n, tris, shadow


def joint_table(J, tris, size, shadow=0, offset=None, lay=None):
    m = lambda k: round(J[k] / 1000, 4); d = np.radians; r = lambda a, b: [round(float(d(a)), 3), round(float(d(b)), 3)]
    hipy = m("ankle_h") + m("shank") + m("thigh"); w = hipy + m("waist"); jt = {}
    def add(n, parent, child, pos, rot_sign, lim, what): jt[n] = dict(parent=parent, child=child, position_m=[round(v, 4) for v in pos], axis=[1, 0, 0], positive=what, rotation_x=f"{'-' if rot_sign < 0 else ''}angle", limits_rad=lim)
    add("waist", "pelvis", "torso", (0, w, 0), 1, r(-15, 45), "lean forward"); add("neck", "torso", "head", (0, w + m("neck"), 0), 1, r(-40, 35), "look down")
    for s, k in (("l", 1), ("r", -1)):
        x = k * m("hip_half"); sx = k * m("shoulder_x"); sy = w + m("shoulder_y")
        add(f"hip_{s}", "pelvis", f"thigh_{s}", (x, hipy, 0), -1, r(-35, 110), "thigh swings forward"); add(f"knee_{s}", f"thigh_{s}", f"shank_{s}", (x, hipy - m("thigh"), 0), 1, r(0, 125), "heel goes back towards the seat")
        add(f"ankle_{s}", f"shank_{s}", f"foot_{s}", (x, m("ankle_h"), 0), -1, r(-40, 32), "toes up"); add(f"shoulder_{s}", "torso", f"upper_arm_{s}", (sx, sy, 0), -1, r(-60, 170), "arm swings forward")
        add(f"elbow_{s}", f"upper_arm_{s}", f"forearm_{s}", (sx + k * m("elbow_out"), sy - m("upper_arm"), 0), -1, r(0, 120), "hand comes up"); add(f"wrist_{s}", f"forearm_{s}", f"hand_{s}", (sx + k * (m("elbow_out") + m("wrist_out")), sy - m("upper_arm") - m("forearm"), 0), -1, r(-40, 40), "hand comes up")
    return dict(what="joint table of page/assets/robot.glb", made_by="cad/robot/build_robot.py", units="metres, radians", frame="y up, faces +z, robot's left is +x, floor at y = 0, zero pose stands straight with knees at zero",
                height_m=1.45, mass_kg=45, lengths_m=dict(thigh=m("thigh"), shank=m("shank"), hip_width=2 * m("hip_half"), ankle_height=m("ankle_h"), upper_arm=m("upper_arm"), forearm=m("forearm"), foot_heel_behind_ankle=.065, foot_toe_ahead_of_ankle=.145, foot_width=.085),
                joints=jt, how_to_pose="nodes are nested like the joints: set node.rotation.x of the child link to the signed angle in rotation_x. Limits are the shell clearances checked by cad/robot/pose_test.py, not a control range.",
                foot_offset_mm=dict(value=offset, unit="mm", kind="computed", what="sideways distance from the mid plane of the knee's output bearing (inboard) to the centre line of the foot's sole, measured on the exported meshes", source="cad/robot/build_robot.py from cad/out/layout.json"),
                knee_unit=dict(what="knee_unit_l and knee_unit_r are the outside of our actuator, fixed to the thigh, output flange inboard, rear cover outboard. Hide them to show the full knee.glb in their place.", real_knee=dict(rule="child of thigh_l: knee.glb lands exactly on knee_unit_l with this position and rotation, its x axis forward, its y axis up, plugs down, cut open forwards; for the right leg put it under a group with scale.x = -1", position_m=[round(lay["rear_x"] / 1000, 5), -m("thigh"), 0], quaternion_xyzw=[0, -.70710678, 0, .70710678]), output_face_x_m=round(lay["out_x"] / 1000, 5), rear_face_x_m=round(lay["rear_x"] / 1000, 5)),
                socket=lay["socket"],
                rods=dict(what="ankle push rods rod_a_*, rod_b_* are children of the shank; they stay parallel to themselves", rule="with R the rotation about x of the foot node, node.position = rest + (R * v - v), v = (0, 0, -0.034) m", v_m=[0, 0, -.034]),
                lean_here=dict(what="tops of the shoulder saddles, in the torso frame", l=[m("shoulder_x"), .392, 0], r=[-m("shoulder_x"), .392, 0]),
                shadow='nodes named *_shadow are coarse copies that only cast shadows: draw them with colorWrite off, or skip the others in the shadow pass',
                file=dict(triangles=tris, shadow_triangles=shadow, bytes=size))
