"""Everything that happens to the geometry before Blender: read the manifests, weld points, find the axis a part was
turned about (so that the material can lay its lathe marks round it), cut, spread for the exploded view, and write one
job.json with plain npz meshes. Runs in the cad python (numpy, manifold3d). All lengths in mm."""
import fnmatch, glob, hashlib, json, os
import numpy as np
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
CACHE = os.environ.get('RENDER_CACHE', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'build', 'pictures', 'cache'))
FIRST = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'build', 'pictures', 'first')
TURNED = ('alu_', 'steel_', 'brass', 'magnet', 'cage', 'plastic', 'rubber', 'viton', 'lamination', 'cast', 'copper_bare', 'paint')


def manifests(subs=None, root=None):
    root = root or os.path.join(REPO, 'dense', 'out')
    fs = sorted(glob.glob(os.path.join(root, '*', 'manifest.json')))
    if subs:
        fs = [f for f in fs if os.path.basename(os.path.dirname(f)) in subs]
    return fs


def weld(V, F, tol=2e-4):
    key = np.round(V / tol).astype(np.int64)
    _, idx, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    F = inv.reshape(-1)[F]
    ok = (F[:, 0] != F[:, 1]) & (F[:, 1] != F[:, 2]) & (F[:, 2] != F[:, 0])
    return V[idx], F[ok], ok


def facegeo(V, F):
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    n = np.cross(b - a, c - a); l = np.linalg.norm(n, axis=1)
    return (a + b + c) / 3, n / np.maximum(l, 1e-12)[:, None], l / 2


def lathe(V, F):
    """axis and point about which most of the surface is a surface of revolution; score = share of area that is"""
    c, n, ar = facegeo(V, F)
    lo, hi = V.min(0), V.max(0); mid = (lo + hi) / 2
    best = (0, 2, mid)
    if ar.sum() <= 0: return 0.0, np.array([0, 0, 1.0]), mid
    for ax in range(3):
        a = np.zeros(3); a[ax] = 1
        for o in (np.zeros(3), mid):
            q = c - o; q = q - q[:, ax:ax+1] * a; r = np.linalg.norm(q, axis=1)
            t = np.cross(a, q) / np.maximum(r, 1e-9)[:, None]
            good = np.abs((n * t).sum(1)) < 0.06
            curved = np.abs((n * q).sum(1) / np.maximum(r, 1e-9)) > 0.2       # not only flat ends
            s = ar[good].sum() / ar.sum() + 0.3 * ar[good & curved].sum() / ar.sum()
            if s > best[0] + 1e-3: best = (s, ax, o)
    a = np.zeros(3); a[best[1]] = 1
    return float(min(best[0], 1.0)), a, best[2]


def wedge_solid(cut):
    """cut = {'a0': deg, 'a1': deg, 'z0': mm, 'z1': mm, 'r0': 0} the wedge that is taken away, as a manifold"""
    import manifold3d as m3
    a0, a1 = np.radians(cut['a0']), np.radians(cut['a1']); R = cut.get('R', 400.0)
    k = max(2, int(np.ceil((a1 - a0) / np.radians(30))) + 1)
    pts = [(0.0, 0.0)] + [(R * np.cos(t), R * np.sin(t)) for t in np.linspace(a0, a1, k)]
    if cut.get('r0', 0) > 0:
        r0 = cut['r0']; m = max(8, int(np.degrees(a1 - a0) / 1.5))
        pts = [(r0 * np.cos(t), r0 * np.sin(t)) for t in np.linspace(a1, a0, m)] + pts[1:]
    w = m3.Manifold.extrude(m3.CrossSection([pts]), cut.get('z1', 400) - cut.get('z0', -400))
    return w.translate((0, 0, cut.get('z0', -400)))


def in_wedge(P, cut):
    a0, a1 = np.radians(cut['a0']), np.radians(cut['a1'])
    t = np.mod(np.arctan2(P[:, 1], P[:, 0]) - a0, 2 * np.pi)
    r = np.hypot(P[:, 0], P[:, 1])
    return (t < a1 - a0) & (r > cut.get('r0', 0)) & (P[:, 2] > cut.get('z0', -400)) & (P[:, 2] < cut.get('z1', 400))


def cut_mesh(V, F, wedge):
    """returns V, F, flag per face (1 = new face made by the cut), or None when nothing is left; raises when not solid"""
    import manifold3d as m3
    m = m3.Mesh(vert_properties=V.astype(np.float32), tri_verts=F.astype(np.uint32))
    s = m3.Manifold(m)
    if s.status() != m3.Error.NoError or s.is_empty():
        m.merge(); s = m3.Manifold(m)
        if s.status() != m3.Error.NoError or s.is_empty(): raise ValueError(str(s.status()))
    if s.volume() < 0: raise ValueError('inside out')
    s = s.as_original(); sid = s.original_id()
    r = s - wedge
    if r.is_empty(): return None
    g = r.to_mesh(); V2 = np.asarray(g.vert_properties)[:, :3]; F2 = np.asarray(g.tri_verts).astype(np.int32)
    new = np.ones(len(F2), np.uint8); ri = np.asarray(g.run_index) // 3
    for i, oid in enumerate(np.asarray(g.run_original_id)):
        if oid == sid: new[ri[i]:ri[i+1]] = 0
    return V2, F2, new


def slice_open(V, F, cut):
    """not a solid: just drop the triangles whose middle lies in the wedge (no new face)"""
    c, _, _ = facegeo(V, F)
    return V, F[~in_wedge(c, cut)]


_GEARS = None
def gears():
    """how the parts go round when the knee turns by one: both rings stand still, sun 1 drives, carrier 2 is the knee"""
    global _GEARS
    if _GEARS is None:
        import sys
        d = os.path.join(REPO, 'dense'); d in sys.path or sys.path.insert(0, d); from lay import L
        a, b = L.g1, L.g2; mid = 1 + b['z_ring'] / b['z_sun']; mot = mid * (1 + a['z_ring'] / a['z_sun'])
        _GEARS = dict(knee=1.0, middle=mid, motor=mot, still=0.0, planet1=(mid, -(mot - mid) * a['z_sun'] / a['z_planet'], a['centre_mm'], list(L.ph1)), planet2=(1.0, -(mid - 1) * b['z_sun'] / b['z_planet'], b['centre_mm'], list(L.ph2)))
    return _GEARS


def rz(a): c, s = np.cos(a), np.sin(a); return np.array([[c, -s, 0, 0], [s, c, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1.0]])


def turned(word, M, W, bend):
    """the place M of a piece after the knee has turned by bend (radians). word: 'knee', 'middle', 'motor', 'planet1', 'planet2', 'still', with a factor if any: 'motor*0.44', 'knee*0.5'"""
    w, _, k = (word or 'still').partition('*'); k = float(k) if k else 1.0; g = gears().get(w, 0.0)
    if not isinstance(g, tuple): return rz(bend * g * k) @ M if g else M
    orbit, spin, r, ph = g; c = W.mean(0); t = np.arctan2(c[1], c[0]); p = min(ph, key=lambda q: abs((t - q + np.pi) % (2 * np.pi) - np.pi)); T = np.eye(4); T[:2, 3] = r * np.cos(p), r * np.sin(p)
    return rz(bend * orbit) @ T @ rz(bend * spin * k) @ np.linalg.inv(T) @ M


def twisted(W, tw, bend):
    """a wire that stands still at z0 and goes the whole way with the knee at z1"""
    a = bend * np.clip((W[:, 2] - tw[0]) / (tw[1] - tw[0]), 0, 1); c, s = np.cos(a), np.sin(a); return np.stack([W[:, 0] * c - W[:, 1] * s, W[:, 0] * s + W[:, 1] * c, W[:, 2]], 1)


def build(files, out, cut=None, explode=None, only=None, hide=None, log=print, bare=None, keep=None, bend=0.0):
    """cut: one wedge dict or a list [(pattern of 'sub/name', wedge or None), ...] first match wins.
    bend: degrees the knee is turned (0 = as drawn). Everything that turns goes with it, gears and motor in their true ratio
    keep: [{'name': pattern, 'angle': deg, 'tol': deg}]: pieces standing there stay whole although the cut runs through them
    bare: {'subs': [...], 'r': mm, 'z': mm}: pieces of these that reach further than r or z are left out; 'trim': z where wires in the middle are cut off instead; 'but': a function of name and middle of a piece that keeps it
    explode: {sub: {'shift': [x,y,z], 'layer': mm per layer}}"""
    os.makedirs(out, exist_ok=True); os.makedirs(CACHE, exist_ok=True)
    meshes, inst, bad = [], [], []; wedges = {}
    def wed(name):
        if cut is None: return None
        if isinstance(cut, dict): return cut
        for p, w in cut:
            if fnmatch.fnmatch(name, p): return w
        return None
    def add(V, F, mat, flag=None, tag=''):
        if mat == 'lamination' and np.ptp(V, axis=0).min() < .5: mat = 'lamination_sheet'       # a single sheet, no painted stack on it
        s, a, o = lathe(V, F); i = len(meshes); fn = os.path.join(out, 'm%05d.npz' % i)
        np.savez(fn, V=V.astype('f4'), F=F.astype('i4'), C=(flag if flag is not None else np.zeros(len(F), 'u1')).astype('u1'))
        meshes.append(dict(file=fn, material=mat, lathe=round(s, 3), axis=a.tolist(), org=[float(x) for x in o], name=tag)); return i
    lo, hi = np.full(3, 1e9), np.full(3, -1e9); n = 0
    for f in files:
        d = os.path.dirname(f)
        try: j = json.load(open(f))
        except Exception as e: log('cannot read', f, e); continue
        sub = j.get('sub', os.path.basename(d)); ex = (explode or {}).get(sub)
        for ip, p in enumerate(j['parts']):
            full = sub + '/' + p['name']
            if only and not any(fnmatch.fnmatch(full, q) for q in only): continue
            if hide and any(fnmatch.fnmatch(full, q) for q in hide): continue
            try:
                z = np.load(os.path.join(d, p['mesh'])); V, F, _ = weld(z['V'].astype(float), z['F'].astype(np.int64))
                assert len(F) and np.isfinite(V).all()
            except Exception as e: bad.append((full, 'mesh: %s' % e)); continue
            w = wed(full); base = None
            V0 = V
            for k, M in enumerate(p['places']):
                if bend and p.get('twist'): V, base = V0, None
                M = np.array(M, float).reshape(4, 4); W = V @ M[:3, :3].T + M[:3, 3]; mi = None; mode = p.get('cut', 'yes')
                if bend and p.get('twist'): W = twisted(W, p['twist'], np.radians(bend)); M = np.eye(4); V = W                       # its shape changes, so it gets a mesh of its own
                elif bend: M = turned(p.get('turns'), M, W, np.radians(bend)); W = V @ M[:3, :3].T + M[:3, 3]
                if w is not None:
                    q = W.mean(0); qr, rm = np.hypot(q[0], q[1]), np.hypot(W[:, 0], W[:, 1]).max()
                    if mode == 'whole' and qr < 3 and rm > 4 and np.ptp(W[:, 2]) < 15: mode = 'yes'                     # a cage, a spring ring, a weld all the way round: cut it with the rest
                    for k_ in keep or []:                                                                              # planets that stand on the edge of the cut stay whole, so that their teeth show
                        if fnmatch.fnmatch(full, k_['name']) and abs((np.degrees(np.arctan2(q[1], q[0])) - k_['angle'] + 180) % 360 - 180) < k_['tol'] and qr > k_.get('r', 5): mode = 'keep'
                if bare and sub in bare['subs'] and not (bare.get('but') and bare['but'](full, W.mean(0))) and (np.hypot(W[:, 0], W[:, 1]).max() > bare['r'] or W[:, 2].max() > bare['z']):
                    if not (bare.get('trim') and W[:, 2].min() < bare['trim'] - 20 and np.hypot(*W[W[:, 2] < bare['trim'] - 20, :2].mean(0)) < 6): continue
                    import manifold3d as m3                                                              # a wire that runs down the middle: cut off square where it leaves the machine
                    try: V2, F2, _ = cut_mesh(W, F, m3.Manifold.cube((400, 400, 400), True).translate((0, 0, 200 + bare['trim'])))
                    except Exception as e: bad.append((full, 'not trimmed: %s' % e)); continue
                    M = np.eye(4); c_, _, _ = facegeo(V2, F2); F2 = F2[np.hypot(c_[:, 0], c_[:, 1]) < 30]; W = V2; tr = add(V2, F2, p['material'], None, full)
                    inst.append(dict(mesh=tr, m=M.flatten().tolist(), name='%s.%d' % (full, k), seed=.3 + .1 * k, part=ip)); n += 1; continue
                ## cables that only make sense in the leg
                if w is not None and mode != 'keep':
                    ins = in_wedge(W, w)
                    c = in_wedge(W.mean(0)[None], w)[0]
                    if mode == 'hide' and (ins.any() or c): continue
                    if mode == 'whole' and c and np.hypot(*W[:, :2].mean(0)) > w.get('keep_r', 3.0): continue        # it would hang in the air; what runs along the axis stays
                    if mode == 'yes' and (ins.any() or c or len(W) < 5000 or True):
                        r = np.hypot(W[:, 0], W[:, 1])
                        if ins.all() and r.min() > 0.5 and len(ins) and not _wraps(W, w): continue
                        if ins.any() or _touch(W, w):
                            key = json.dumps(w, sort_keys=True)
                            if key not in wedges: wedges[key] = wedge_solid(w)
                            try:
                                FF = F if np.linalg.det(M[:3, :3]) > 0 else F[:, ::-1]
                                res = cut_mesh(W, FF, wedges[key])
                                if res is None: continue
                                V2, F2, fl = res
                            except Exception as e:
                                bad.append((full, 'not a solid, cut without a face: %s' % e)); V2, F2 = slice_open(W, F, w); fl = None
                                if not len(F2): continue
                            Mi = np.linalg.inv(M); V2 = V2 @ Mi[:3, :3].T + Mi[:3, 3]
                            if np.linalg.det(M[:3, :3]) < 0: F2 = F2[:, ::-1]
                            mi = add(V2, F2, p['material'], fl, full)
                if mi is None:
                    if base is None: base = add(V, F, p['material'], None, full)
                    mi = base
                T = M.copy()
                if ex:
                    e = p.get('explode', (0, 0, 1)); e = e.get('dir', (0, 0, 1)) if isinstance(e, dict) else e
                    T[:3, 3] += np.array(ex.get('shift', [0, 0, 0]), float) + np.array(e, float) * float(p.get('layer', 0) or 0) * ex.get('layer', 0.0)
                    W = V @ T[:3, :3].T + T[:3, 3]
                lo = np.minimum(lo, W.min(0)); hi = np.maximum(hi, W.max(0)); n += 1
                seed = int(hashlib.md5(('%s%d' % (full, k)).encode()).hexdigest()[:6], 16) / 0xffffff
                inst.append(dict(mesh=mi, m=T.flatten().tolist(), name='%s.%d' % (full, k), seed=seed, part=ip))
    log('%d pieces, %d meshes, bounds %s %s' % (n, len(meshes), lo.round(1).tolist(), hi.round(1).tolist()))
    seen = set()
    for a, b in bad:
        if (a, b) not in seen: log('  !', a, b); seen.add((a, b))
    return dict(images=dict(wire_print=wire_print(out)), bend=bend, meshes=meshes, inst=inst, lo=lo.tolist(), hi=hi.tolist(), bad=sorted(seen))


def wire_print(out, words='AWG 18  19x0.23  PTFE  600 V  200 C   '):
    """one repeat of the print on a wire's skin, white on black, 1.15 mm wide; w = its length on the wire in mm"""
    from PIL import Image, ImageDraw; from props import font
    f = font(56); w = int(ImageDraw.Draw(Image.new('L', (9, 9))).textlength(words, font=f)); im = Image.new('L', (w, 72), 0); ImageDraw.Draw(im).text((0, 36), words, fill=255, font=f, anchor='lm'); p = os.path.join(out, 'wire_print.png'); im.save(p); return dict(file=p, w=w / 72 * 1.15, h=1.15)


def _wraps(W, w):
    """could the solid reach round outside the wedge although all its points are inside? no for convex wedges"""
    return False


def _touch(W, w):
    """points all outside, yet a face may run through the wedge: test the box against the wedge coarsely"""
    lo, hi = W.min(0), W.max(0)
    g = np.stack(np.meshgrid(*[np.linspace(lo[i], hi[i], 7) for i in range(3)], indexing='ij'), -1).reshape(-1, 3)
    return in_wedge(g, w).any()
