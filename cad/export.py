"""GLB (metres, one named node per part, repeats share one mesh) and STEP writers, and the mesh every check uses."""
import json, struct
import numpy as np
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
from OCP.TopoDS import TopoDS
from OCP.TopLoc import TopLoc_Location
from OCP.BRep import BRep_Tool
from OCP.BRepTools import BRepTools

_face = getattr(TopoDS, 'Face_s', None) or TopoDS.Face
_clean = getattr(BRepTools, 'Clean_s', None) or BRepTools.Clean
_tri = getattr(BRep_Tool, 'Triangulation_s', None) or BRep_Tool.Triangulation


def mesh(shape, tol=0.05, ang=0.35, normals=True):
    """Vertices (mm), normals, triangles. Vertices are shared inside a face only, so edges stay crisp."""
    w = shape.wrapped if hasattr(shape, "wrapped") else shape
    _clean(w); BRepMesh_IncrementalMesh(w, tol, False, ang, False)
    V, N, T, off = [], [], [], 0
    ex = TopExp_Explorer(w, TopAbs_FACE)
    while ex.More():
        f = _face(ex.Current()); ex.Next(); loc = TopLoc_Location(); t = _tri(f, loc)
        if t is None: continue
        tr = loc.Transformation(); n = t.NbNodes(); v = np.empty((n, 3))
        for i in range(1, n + 1):
            p = t.Node(i).Transformed(tr); v[i - 1] = p.X(), p.Y(), p.Z()
        tri = np.array([t.Triangle(i).Get() for i in range(1, t.NbTriangles() + 1)]) - 1
        if f.Orientation() == TopAbs_REVERSED: tri = tri[:, ::-1]
        fn = np.cross(v[tri[:, 1]] - v[tri[:, 0]], v[tri[:, 2]] - v[tri[:, 0]]); nn = np.zeros_like(v)
        for k in range(3): np.add.at(nn, tri[:, k], fn)
        l = np.linalg.norm(nn, axis=1, keepdims=True); nn /= np.where(l > 0, l, 1)
        V.append(v); N.append(nn); T.append(tri + off); off += n
    return np.vstack(V), np.vstack(N), np.vstack(T)


CUT = ("motor_housing", "gear_housing", "rear_cover", "ring2", "ring1", "ring1_cup", "rotor_cup", "output_bearing_outer", "output_bearing_inner", "bearing_keeper",
       "output_flange", "output_seal", "grease_shield", "tube_guide", "gap_pad", "board")


def soft(v, t, deg=32.0):
    """Corner normals: neighbours within `deg` blend, sharper ones stay an edge. Returns unshared vertices, normals."""
    q, inv = np.unique(np.round(v, 4), axis=0, return_inverse=True); f = inv.reshape(-1)[t]; p = q[f]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]); a = np.linalg.norm(n, axis=1); u = n / np.where(a > 0, a, 1)[:, None]
    order = np.argsort(f.reshape(-1), kind="stable"); vs = f.reshape(-1)[order]; tri = order // 3
    start = np.searchsorted(vs, np.arange(len(q) + 1)); out = np.empty((len(f), 3, 3)); c = np.cos(np.radians(deg))
    for i in range(len(q)):
        k = tri[start[i]:start[i + 1]]
        if len(k) == 0: continue
        w = (u[k] @ u[k].T > c).astype(float) @ n[k]; w /= np.maximum(np.linalg.norm(w, axis=1), 1e-12)[:, None]
        out[order[start[i]:start[i + 1]] // 3, order[start[i]:start[i + 1]] % 3] = w
    return p.reshape(-1, 3), out.reshape(-1, 3)


def join(v, n):
    """Share equal corners again."""
    k = np.unique(np.round(np.c_[v, n * 50], 3), axis=0, return_index=True, return_inverse=True)
    return v[k[1]], n[k[1]], k[2].reshape(-1, 3)


def wedge(slots, start=-67.5, size=100.0):
    """The same slice for every cut part, both faces falling in the middle of a slot. Degrees."""
    p = 360.0 / slots; a = (round(start / p - 0.5) + 0.5) * p; return a, a + max(1, round(size / p)) * p


def cut_mesh(it, a0, a1):
    """Take the slice out. Returns (skin v, n, t) and (fresh faces v, n, t), or None when the part is not touched."""
    import manifold3d as mf
    from look import solid
    m = solid(it._mesh[0], it._mesh[2])
    if m.status() != mf.Error.NoError: return None
    r0, r1 = np.radians([a0, a1]); k = np.linspace(r0, r1, 5); R = 120.0
    w = mf.CrossSection([np.vstack([[0, 0], np.c_[R * np.cos(k), R * np.sin(k)]])]).extrude(400.0).translate((0, 0, -100))
    g = (m - w).to_mesh(); v = np.asarray(g.vert_properties)[:, :3].astype(float); t = np.asarray(g.tri_verts).astype(int)
    if len(t) == 0: return None
    face = np.zeros(len(t), bool)
    for a in (r0, r1):
        nrm = np.array([-np.sin(a), np.cos(a), 0]); on = np.abs(v @ nrm) < 2e-3; along = v @ np.array([np.cos(a), np.sin(a), 0]) > -1e-3
        face |= (on & along)[t].all(1)
    out = []
    for sel in (~face, face):
        if not sel.any(): out.append(None); continue
        out.append(join(*soft(v, t[sel])))
    return out


def write_glb(path, items, mats, cuts=True):
    buf = bytearray(); views, acc, meshes, nodes, materials, mid = [], [], [], [], [], {}
    def push(a, target, ctype, kind, mm=False):
        while len(buf) % 4: buf.append(0)
        views.append({"buffer": 0, "byteOffset": len(buf), "byteLength": a.nbytes, "target": target}); buf.extend(a.tobytes())
        d = {"bufferView": len(views) - 1, "componentType": ctype, "count": len(a), "type": kind}
        if mm: d["min"], d["max"] = a.min(0).tolist(), a.max(0).tolist()
        acc.append(d); return len(acc) - 1
    tris = 0; groups = {}
    for it in items:
        if it.mat not in mid:
            d, c, me, ro, gr = mats[it.mat]; mid[it.mat] = len(materials)
            materials.append({"name": it.mat, "pbrMetallicRoughness": {"baseColorFactor": [*[x ** 2.2 for x in c], 1.0], "metallicFactor": me, "roughnessFactor": ro}})
        v, n, t = it._mesh = mesh(it.shape, it.tol, it.ang)
        tris += len(t)
        idx = t.astype(np.uint16 if len(v) < 65536 else np.uint32).reshape(-1, 1)
        prim = {"attributes": {"POSITION": push((v / 1000).astype(np.float32), 34962, 5126, "VEC3", True), "NORMAL": push(n.astype(np.float32), 34962, 5126, "VEC3")},
                "indices": push(idx, 34963, 5123 if idx.dtype == np.uint16 else 5125, "SCALAR"), "material": mid[it.mat]}
        meshes.append({"name": it.name, "primitives": [prim]})
        for lab, loc in zip(it.labels(), it.locs or [None]):
            nd = {"name": lab, "mesh": len(meshes) - 1, "extras": {"part": it.name, "group": it.group, "lift_mm": it.lift, **({"unit": f"{it.unit}_{lab.rsplit('_', 1)[-1]}"} if it.unit else {})}}
            if loc is not None:
                M = loc.wrapped.Transformation(); mat = [[M.Value(r + 1, c + 1) for c in range(4)] for r in range(3)] + [[0, 0, 0, 1]]
                for r in range(3): mat[r][3] /= 1000
                nd["matrix"] = [mat[r][c] for c in range(4) for r in range(4)]
            nodes.append(nd); groups.setdefault(it.group, []).append(len(nodes) - 1)
    extra = {}
    if cuts:
        by = {it.name: it for it in items}; a0, a1 = wedge(sum(1 for _ in by["coil"].locs)); inside = []
        def prim_of(m, mat): v, n, t = m; idx = t.astype(np.uint16 if len(v) < 65536 else np.uint32).reshape(-1, 1); return {"attributes": {"POSITION": push((v / 1000).astype(np.float32), 34962, 5126, "VEC3", True), "NORMAL": push(n.astype(np.float32), 34962, 5126, "VEC3")}, "indices": push(idx, 34963, 5123 if idx.dtype == np.uint16 else 5125, "SCALAR"), "material": mat}
        ch = []
        for name in CUT:
            it = by[name]; c = cut_mesh(it, a0, a1)
            if c is None or c[1] is None: continue
            fm = it.mat + "_face"
            if fm not in mid:
                d, col, me, ro, gr = mats[it.mat]; mid[fm] = len(materials); hi = [0.5 * x + 0.5 * y for x, y in zip(col, (0.93, 0.94, 0.95) if me else col)]
                materials.append({"name": fm, "pbrMetallicRoughness": {"baseColorFactor": [*[x ** 2.2 for x in hi], 1.0], "metallicFactor": me, "roughnessFactor": 0.24 if me else 0.5}})
            meshes.append({"name": f"{name}_cut", "primitives": ([prim_of(c[0], mid[it.mat])] if c[0] is not None else []) + [prim_of(c[1], mid[fm])]})
            nodes.append({"name": f"{name}_cut", "mesh": len(meshes) - 1, "extras": {"cut_of": name, "part": name, "group": it.group, "lift_mm": it.lift}}); ch.append(len(nodes) - 1); tris += sum(len(x[2]) for x in c if x is not None)
        for it in items:                                                       # repeats that lie wholly in the slice
            if it.name in CUT: continue
            for lab, loc in zip(it.labels(), it.locs or [None]):
                v = it._mesh[0]
                if loc is not None: M = loc.wrapped.Transformation(); A = np.array([[M.Value(r + 1, c + 1) for c in range(4)] for r in range(3)]); v = v @ A[:, :3].T + A[:, 3]
                ang = (np.degrees(np.arctan2(v[:, 1], v[:, 0])) - a0) % 360
                if (np.hypot(v[:, 0], v[:, 1]) > 0.5).all() and (ang <= a1 - a0 + 0.35).all() or ((ang > 359.6) | (ang <= a1 - a0 + 0.35)).all(): inside.append(lab)
        groups["cut"] = ch; extra = {"cut_wedge_deg": [round(a0, 3), round(a1, 3)], "in_wedge": inside}
    roots = []
    for g, ch in groups.items(): nodes.append({"name": f"group_{g}", "children": ch}); roots.append(len(nodes) - 1)
    nodes.append({"name": "knee", "children": roots}); top = len(nodes) - 1
    while len(buf) % 4: buf.append(0)
    js = json.dumps({"asset": {"version": "2.0", "generator": "cad/build.py"}, "scene": 0, "scenes": [{"nodes": [top]}], "extras": extra, "nodes": nodes, "meshes": meshes, "materials": materials, "accessors": acc, "bufferViews": views, "buffers": [{"byteLength": len(buf)}]}, separators=(",", ":")).encode()
    js += b" " * (-len(js) % 4)
    with open(path, "wb") as f:
        f.write(struct.pack("<III", 0x46546C67, 2, 12 + 8 + len(js) + 8 + len(buf)) + struct.pack("<II", len(js), 0x4E4F534A) + js + struct.pack("<II", len(buf), 0x004E4942) + buf)
    return tris


def write_step(path, items, mats, single=False, label="knee"):
    from build123d import Compound, Color, export_step
    import copy
    ch = []
    for it in items:
        for lab, loc in zip(it.labels(), it.locs or [None]):
            s = copy.copy(it.shape)
            if loc is not None: s = s.moved(loc)
            s.label = lab; s.color = Color(*mats[it.mat][1]); ch.append(s)
    c = Compound(label=label, children=ch) if len(ch) > 1 else ch[0]
    export_step(c, str(path), write_pcurves=False)       # curves on surfaces can be worked out again by the reader, and are half the file
    shorten(path)


def shorten(path, digits=10):
    """The same STEP file in about half the bytes: numbers to ten figures (a hundredth of a nanometre on 80 mm), equal points, directions and axes written once, lines counted afresh."""
    import re, pathlib
    p = pathlib.Path(path); s = p.read_text(encoding="latin-1"); a = s.index("DATA;") + 5; b = s.rindex("ENDSEC;"); body = re.sub(r"\s*\n\s*", "", s[a:b])
    def num(m):
        v = float(m[0])
        if abs(v) < 1e-12: return "0."
        t = f"{v:.{digits}G}"
        if "E" in t: x, y = t.split("E"); return (x if "." in x else x + ".") + "E" + str(int(y))
        return t if "." in t else t + "."
    rows = [(k, re.sub(r"-?\d+\.\d*(?:E[+-]?\d+)?", num, v)) for k, v in re.findall(r"#(\d+)\s*=\s*((?:'[^']*'|[^;'])*);", body)]
    ref = re.compile(r"#(\d+)"); same = {}; turn = lambda v: ref.sub(lambda m: "#" + same.get(m[1], m[1]), v)
    for kinds in (("CARTESIAN_POINT", "DIRECTION"), ("VECTOR", "AXIS2_PLACEMENT_3D"), ("LINE", "CIRCLE", "PLANE", "CYLINDRICAL_SURFACE", "CONICAL_SURFACE")):      # geometry only: vertices, edges and faces stay as they are
        seen, keep = {}, []
        for k, v in rows:
            v = turn(v)
            if v.split("(")[0].strip() in kinds:
                if v in seen: same[k] = seen[v]; continue
                seen[v] = k
            keep.append((k, v))
        rows = keep
    new = {k: str(i + 1) for i, (k, _) in enumerate(rows)}
    p.write_text(s[:a] + "\n" + "\n".join(f"#{new[k]}=" + ref.sub(lambda m: "#" + new[same.get(m[1], m[1])], v) + ";" for k, v in rows) + "\n" + s[b:], encoding="latin-1")
