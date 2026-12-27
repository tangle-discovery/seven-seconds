"""Do two pieces run into each other, do they touch? Answers are kept in dense/out/pairs.db under the shape of both meshes and how they stand to each other, so only what changed is asked again."""
import hashlib, sqlite3, collections
from kit import *
OUT.mkdir(parents=True, exist_ok=True)
class Piece:
    __slots__ = ("r", "k", "M", "box", "_s")
    def __init__(s, r, k, M): s.r, s.k, s.M, s._s = r, k, M, None; V = r["V"] @ M[:3, :3].T + M[:3, 3]; s.box = np.array([V.min(0), V.max(0)])
    @property
    def solid(s):
        if s._s is None:
            if "_m" not in s.r: s.r["_m"] = Manifold(m3.Mesh(s.r["V"], s.r["F"].astype(np.uint32)))
            s._s = move(s.r["_m"], s.M)
        return s._s
def digest(r):
    if "_h" not in r: r["_h"] = hashlib.blake2b(np.ascontiguousarray(r["V"]).tobytes() + np.ascontiguousarray(r["F"]).tobytes(), digest_size=10).hexdigest()
    return r["_h"]
def sheet(p): return p.r["material"] == "lamination" and p.box[1, 2] - p.box[0, 2] < .3
def pieces(rows):
    """all pieces; of the 1,848 core sheets (one shape in many places) every twelfth layer is asked"""
    P = [Piece(r, k, M) for r in rows for k, M in enumerate(r["places"])]; return [p for p in P if not sheet(p) or int(round((p.box[0, 2] - L.z_st0) / (p.box[1, 2] - p.box[0, 2]))) % 12 == 0]
def near(P, gap):
    B = np.array([p.box for p in P]); lo, hi = B[:, 0] - gap / 2, B[:, 1] + gap / 2; o = np.argsort(lo[:, 2]); act = np.zeros(0, int); out = []
    for i in o:
        act = act[hi[act, 2] >= lo[i, 2]]
        if len(act): a = act[(lo[act, 0] <= hi[i, 0]) & (hi[act, 0] >= lo[i, 0]) & (lo[act, 1] <= hi[i, 1]) & (hi[act, 1] >= lo[i, 1])]; out += [(int(j), int(i)) for j in a]
        act = np.append(act, i)
    return out
class Book:
    def __init__(s, gap=.06):
        s.gap, s.new, s.mem = gap, {}, {}; s.db = sqlite3.connect(OUT / "pairs.db", timeout=60); s.db.execute("pragma journal_mode=wal"); s.db.execute("create table if not exists p (k text primary key, v real, g real)"); s.asked = s.known = 0
    def key(s, a, b):
        ha, hb = digest(a.r), digest(b.r)
        if ha > hb: a, b, ha, hb = b, a, hb, ha
        R = np.round(np.linalg.inv(a.M) @ b.M, 4)[:3] + 0.0; return ha + hb + hashlib.blake2b(R.astype(np.float32).tobytes(), digest_size=8).hexdigest()
    def fill(s, ks):
        ks = list(dict.fromkeys(ks))
        for i in range(0, len(ks), 900): q = ks[i:i + 900]; s.mem.update({k: (v, g) for k, v, g in s.db.execute(f"select k, v, g from p where k in ({','.join('?' * len(q))})", q)})
    def volume(s, a, b, k):
        s.asked += 1; r = s.mem.get(k)
        if r is None: r = ((a.solid ^ b.solid).volume(), None); s.mem[k] = s.new[k] = r
        else: s.known += 1
        return r[0]
    def touch(s, a, b, k):
        v, g = s.mem[k]
        if v > 0: return True
        if g is None: g = a.solid.min_gap(b.solid, s.gap); s.mem[k] = s.new[k] = (v, g)
        return g < s.gap
    def close(s): s.db.executemany("insert or replace into p values (?, ?, ?)", [(k, v, g) for k, (v, g) in s.new.items()]); s.db.commit(); s.new = {}
def clash(P, ask=lambda a, b: True, touch=True, gap=.06, talk=False):
    """[(mm3, row a, row b)], loose pieces. ask(a, b) says which pairs matter for overlap; the touch test is over all."""
    B = Book(gap); par = list(range(len(P))); Q = [(a, b) for a, b in near(P, gap) if touch or ask(P[a], P[b])]; K = [B.key(P[a], P[b]) for a, b in Q]; B.fill(K); bad = []; n = 0
    def f(i):
        while par[i] != i: par[i] = par[par[i]]; i = par[i]
        return i
    for (a, b), k in zip(Q, K):
        want = ask(P[a], P[b]); apart = touch and f(a) != f(b)
        if not want and not apart: continue
        v = B.volume(P[a], P[b], k)
        if want and v > .004: bad.append((v, P[a].r, P[b].r))
        if apart and B.touch(P[a], P[b], k): par[f(a)] = f(b)
        n += 1
        if len(B.new) > 400: B.close(); talk and print(f"    {n:,} asked of {len(Q):,} near pairs", flush=True)
    B.close(); g = collections.Counter(f(i) for i in range(len(P))); m = g.most_common(1)[0][0] if g else 0
    return sorted(bad, key=lambda q: -q[0]), [P[i].r for i in range(len(P)) if f(i) != m and not sheet(P[i])] if touch else [], (B.asked, B.known)
