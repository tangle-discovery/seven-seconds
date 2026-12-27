"""python cad/check.py [--quick]      every pair of parts for shared space, the envelope, and the clearances that decide whether it turns.
Works on closed meshes (chord error 0.01 to 0.02 mm), so a press or shrink fit drawn at one common size reads as contact, not as a clash."""
import hashlib, json, math, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import manifold3d as mf
import export
from look import solid
from layout import Layout, ROOT, SCREW, pi, cos, sin

DEPTH = 0.03          # mm: volume shared / contact area above this is a clash
VOL = 0.05            # mm3: below this it is meshing noise
# Meant to share space: (part, part, why)
MEANT = {
    ("board_screw", "motor_housing"): "thread", ("cover_screw", "rear_cover"): "thread", ("joint_screw", "gear_housing"): "thread",
    ("keeper_screw", "gear_housing"): "thread", ("flange_screw", "carrier2"): "thread",
    ("output_flange", "output_seal"): "lip pressed 0.0 to 0.3 mm", ("board", "bus_plug"): "pins through the board", ("bus_plug", "bus_plug_pins"): "moulded in", ("ring1_screw", "gear_housing"): "thread", ("phase_leads", "board"): "soldered",
    ("bearing_keeper", "output_seal"): "clamped 0.03 mm", ("plug_gasket", "bus_plug"): "squeezed", ("plug_gasket", "motor_housing"): "squeezed", ("grommet", "wire_tube"): "squeezed",
}


MEMO = ROOT / "cad/.cache/pairs.json"      # answers for pairs whose two meshes have not changed since the last run
_memo, _tag = None, {}


def ask(a, b, what, work):
    """work() once per pair of shapes and the way they lie to each other: tooth 3 beside coil 4 is tooth 1 beside coil 2 again. The answer is kept on disk."""
    global _memo
    if _memo is None:
        try: _memo = json.loads(MEMO.read_text())
        except Exception: _memo = {}
    (h, A), (g, B) = _tag[id(a)], _tag[id(b)]; r = np.round(np.linalg.inv(A) @ B, 4) + 0.0; k = f"{what}:{h}:{g}:{hashlib.sha256(r.tobytes()).hexdigest()[:10]}"
    if k not in _memo: _memo[k] = work()
    return _memo[k]


def solids(items, tol=0.012, ang=0.2):
    out = []
    for it in items:
        parts = it.shape.solids() if hasattr(it.shape, "solids") else [it.shape]
        ms = []
        for s in parts:
            v, n, t = export.mesh(s, tol, ang)
            try: m = solid(v, t)
            except Exception as e: raise RuntimeError(f"{it.name}: its surface is not closed when meshed ({e})")
            if m.status() != mf.Error.NoError or m.volume() <= 0: raise RuntimeError(f"{it.name}: mesh is not closed ({m.status()})")
            ms.append(m)
        m = ms[0] if len(ms) == 1 else mf.Manifold.compose(ms) if not hasattr(mf.Manifold, "batch_boolean") else mf.Manifold.batch_boolean(ms, mf.OpType.Add)
        q = m.to_mesh(); h = hashlib.sha256(np.round(np.asarray(q.vert_properties, np.float64), 4).tobytes() + np.asarray(q.tri_verts).tobytes()).hexdigest()[:16]
        for lab, loc in zip(it.labels(), it.locs or [None]):
            if loc is None: out.append((it.name, lab, m)); _tag[id(m)] = (h, np.eye(4)); continue
            M = loc.wrapped.Transformation(); A = np.array([[M.Value(r + 1, c + 1) for c in range(4)] for r in range(3)]); t = m.transform(A)
            out.append((it.name, lab, t)); _tag[id(t)] = (h, np.vstack([A, [0, 0, 0, 1]]))
    return out


def clashes(S):
    bb = [np.array(m.bounding_box()).reshape(2, 3) for _, _, m in S]; bad, meant = [], []
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if (bb[i][0] > bb[j][1] - 1e-3).any() or (bb[j][0] > bb[i][1] - 1e-3).any(): continue
            def work():
                x = S[i][2] ^ S[j][2]; v = x.volume(); return [v, 2 * v / max(x.surface_area(), 1e-9)]
            v, d = ask(S[i][2], S[j][2], "share", work)
            if v < VOL: continue
            if d < DEPTH: continue
            k = tuple(sorted((S[i][0], S[j][0]))); why = next((w for (a, b), w in MEANT.items() if {a, b} == set(k)), None)
            (meant if why else bad).append((S[i][1], S[j][1], round(v, 3), round(d, 3), why or ""))
    return bad, meant


def gap(S, a, b, search=3.0):
    A = [m for n, _, m in S if n == a]; B = [m for n, _, m in S if n == b]
    return min(ask(p, q, f"gap{search}", lambda: p.min_gap(q, search)) for p in A for q in B if p is not q)


def clearances(L, S):
    g = lambda a, b, need, why: rows.append(dict(what=f"{a} to {b}", have_mm=round(gap(S, a, b), 3), need_mm=need, why=why))
    rows = []
    g("magnet", "stator_core", L.m["gap_mm"] * 0.96, "air gap")
    g("rotor_cup", "ring1_cup", 0.4, "turning cup over the still ring cup")
    g("rotor_cup", "grease_shield", 0.13, "running gap with return groove"); g("encoder_target", "board", 0.5, "turning"); g("encoder_target", "wire_power_plus", 0.1, "wire turns with the tube, target with it"); g("winding_sensor_1", "magnet", 0.5, "turning")
    g("rotor_cup", "motor_housing", 0.3, "turning")
    g("torque_gauge", "gear_housing", 0.1, "gauge must not rub"); g("ring2", "carrier2", 0.4, "turning"); g("magnet", "ring1_cup", 1.0, "pull and drag of magnets on still steel")
    g("coil", "ring1_cup", 0.25, "insulation distance"); g("coil", "motor_housing", 0.25, "insulation distance"); g("coil", "rotor_cup", 0.5, "turning")
    g("carrier1_front", "ring1_cup", 0.3, "turning"); g("carrier2", "ring1_cup", 0.3, "turning"); g("carrier2", "ring2", 0.4, "turning"); g("carrier2", "gear_housing", 0.3, "turning")
    g("planet1", "planet1", 0.4, "planets to each other"); g("planet2", "planet2", 0.4, "planets to each other"); g("planet2", "gear_housing", 0.2, "turning"); g("planet2", "ring1_cup", 0.2, "turning")
    g("wire_tube", "sun1", 0.2, "rotor speed inside, tube turns with the output"); g("tube_guide", "encoder_magnet_motor", 0.2, "turning")
    g("output_flange", "bearing_keeper", 0.25, "turning"); g("board", "encoder_magnet_motor", 0.3, "turning")
    return rows


def envelope(L, S):
    skip = ("wire_power_plus", "wire_power_minus", "wire_can_high", "wire_can_low", "shank_dowel", "thigh_dowel")          # these reach into the shank by intent
    r = z0 = 0; z1 = 0
    for n, lab, m in S:
        if n in skip: continue
        v = np.asarray(m.to_mesh().vert_properties)[:, :3]; r = max(r, np.hypot(v[:, 0], v[:, 1]).max()); z0 = min(z0, v[:, 2].min()); z1 = max(z1, v[:, 2].max())
    return dict(od_mm=round(float(2 * r), 3), length_mm=round(float(z1 - z0), 3), od_limit_mm=L.spec["od_mm"], length_limit_mm=L.spec["length_mm"])


def run(L, items, out=None):
    S = solids(items); bad, meant = clashes(S); cl = clearances(L, S); en = envelope(L, S)
    msg = [f"CLASH {a} with {b}: {v} mm3, about {d} mm deep" for a, b, v, d, _ in bad]
    msg += [f"TOO CLOSE {c['what']}: {c['have_mm']} mm, needs {c['need_mm']} ({c['why']})" for c in cl if c["have_mm"] < c["need_mm"] - 1e-3]
    if en["od_mm"] > en["od_limit_mm"] + 0.02: msg.append(f"TOO WIDE {en['od_mm']} mm")
    if en["length_mm"] > en["length_limit_mm"]: msg.append(f"TOO LONG {en['length_mm']} mm")
    MEMO.parent.mkdir(exist_ok=True); MEMO.write_text(json.dumps(_memo))
    p = pathlib.Path(out or ROOT / "cad/out") / "check.json"
    p.write_text(json.dumps(dict(kind="computed: cad/check.py on the solids of cad/build.py", pieces=len(S), pairs=len(S) * (len(S) - 1) // 2, clashes=bad, meant_overlaps=meant, clearances=cl, envelope=en, ok=not msg), indent=1))
    print(f"checked {len(S)} pieces, {len(S) * (len(S) - 1) // 2} pairs: {len(bad)} clashes, {len(meant)} meant overlaps; envelope {en['od_mm']} x {en['length_mm']} mm; {'CLEAN' if not msg else 'NOT CLEAN'}")
    return msg


if __name__ == "__main__":
    import assembly, time                      # --quick is taken and changes nothing: since equal pairs are asked once, the whole check fits in a minute
    L = Layout(); m = run(L, assembly.build(L)); print("\n".join(m)) if m else None; print(f"{time.process_time():.0f} s of processor time"); sys.exit(bool(m))
