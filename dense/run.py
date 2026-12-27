"""python dense/run.py NAME [NAME ...]: build dense/sub/NAME.py, save dense/out/NAME, and say what is wrong with it: open solids, parts outside the envelope, parts that touch nothing, parts that run into each other.
python dense/run.py NAME --against other,other   also tests it against other builders' last saved parts.     --fast skips the touch test."""
import importlib.util, sys, time, collections
from kit import *

from pairs import pieces, clash
import slot

def main():
    a = sys.argv[1:]; ag = a[a.index("--against") + 1].split(",") if "--against" in a else []; names = [x for i, x in enumerate(a) if not x.startswith("--") and (i == 0 or a[i - 1] != "--against")]; rc = 0; slot.take("look" if "--fast" in a else "build")
    for n in names:
        t = time.time(); sp = importlib.util.spec_from_file_location(n, ROOT / "dense" / "sub" / f"{n}.py"); mod = importlib.util.module_from_spec(sp); sp.loader.exec_module(mod); S = Sub(n); mod.build(S, L); rows = S.save()
        N = sum(len(r["places"]) for r in rows); kinds = collections.Counter(); [kinds.update({r["kind"]: len(r["places"])}) for r in rows]
        print(f"{n}: {N} pieces, {len(kinds)} kinds, {sum(r['triangles'] for r in rows):,} triangles built once ({sum(r['triangles'] * len(r['places']) for r in rows):,} placed), {sum(r['mass_g'] * len(r['places']) for r in rows):.2f} g, {time.time() - t:.1f} s"); print("  " + ", ".join(f"{k} {v}" for k, v in kinds.most_common()))
        nj = [r["name"] for r in rows if not r["job"]]; nj and print("  NO JOB:", ", ".join(nj[:12]))
        P = pieces(load(n)); e = ENV.get(n); out = collections.Counter()
        for p in P:
            r = p.r; V = r["V"] @ p.M[:3, :3].T + p.M[:3, 3]
            if e and e[0] == "rev": q = np.hypot(V[:, 0], V[:, 1]); bad = max(e[1] - q.min() if e[1] > 0 else 0, q.max() - e[2], e[3] - V[:, 2].min(), V[:, 2].max() - e[4])
            elif e: b = e[1:]; bad = max(b[0] - V[:, 0].min(), V[:, 0].max() - b[1], b[2] - V[:, 1].min(), V[:, 1].max() - b[3], b[4] - V[:, 2].min(), V[:, 2].max() - b[5])
            else: bad = 0
            if bad > .02: out[r["name"]] = max(out[r["name"]], round(float(bad), 2))
        out and print("  OUTSIDE THE ENVELOPE by mm:", dict(out.most_common(12)))
        if "--fast" not in a:
            C, loose, n_ = clash(P); agg = collections.Counter(); [agg.update({(x["name"], y["name"]): v}) for v, x, y in C]
            C and print(f"  RUN INTO EACH OTHER, mm3 ({len(C)} pairs):", "; ".join(f"{x} / {y} {v:.3f}" for (x, y), v in agg.most_common(14))); lc = collections.Counter(r['name'] for r in loose); loose and print(f"  TOUCH NOTHING OF THE MAIN BODY HERE ({len(loose)}, fine if another builder's part holds them):", dict(lc.most_common(14)))
        for o in ag:
            if not (OUT / o / "manifest.json").exists(): print(f"  {o}: not built yet"); continue
            lo = np.min([p.box[0] for p in P], 0) - .1; hi = np.max([p.box[1] for p in P], 0) + .1; C, *_ = clash(P + [q for q in pieces(load(o)) if (q.box[1] >= lo).all() and (q.box[0] <= hi).all()], ask=lambda a, b: a.r["sub"] != b.r["sub"], touch=False); agg = collections.Counter(); [agg.update({(x["name"], y["name"]): v}) for v, x, y in C]; print(f"  against {o}:", "; ".join(f"{x} / {y} {v:.3f}" for (x, y), v in agg.most_common(12)) or "clear")
        print(f"  {time.time() - t:.1f} s in all")
if __name__ == "__main__": main()
