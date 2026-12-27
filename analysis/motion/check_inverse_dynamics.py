#!/usr/bin/env python3
"""Outside check of knee.motion.newton_euler: from raw markers and force plates of 24 people to knee moments, against the moments the
dataset's authors published (Visual3D, three-dimensional). Nothing here was tuned to those moments.

Segment masses and inertias: Winter / Dempster fractions (foot .0145, shank .0465, thigh .100 of body mass). Joint centres: middle of the
two-sided knee and ankle markers in the standing trial, carried along by rigid marker clusters; hip from the pelvis markers with the
authors' offsets (0.36, 0.19, 0.30 of ASIS width). Both signals low-passed at 10 Hz, as the authors' pipeline states.
Ours is planar in the walking direction, theirs is resolved in the thigh frame: part of the difference is that.

Known fault of this input, found here: in the text files the treadmill pressure point of some people does not sit under the foot (subject 18:
26 mm BEHIND the heel marker at 8 % of stance; group middle 67 mm ahead of it). The published moments do not carry that offset, ours do, so
this check measures the text files as much as the method. check_newton_euler.py repeats the test where the pressure point is the authors' own.

run: python3 -I check_inverse_dynamics.py WBDSascii.zip WBDSinfo.csv outdir [trials, default 1 2 3 4 5 6 7 8]
"""
import csv, json, pathlib, sys, zipfile
import numpy as np
from scipy.signal import butter, filtfilt
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2])); sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from knee.motion import newton_euler, G
from gait_dataset import table
XY = [0, 1]

def lp(x, fs, fc=10):
    b, a = butter(2, fc / (fs / 2)); return filtfilt(b, a, x, axis=0)

def pts(d, names): return {n: np.stack([d[n + c] for c in "XYZ"], -1) / 1000 for n in names}

def rigid(ref, mov):
    """Rotation and translation that carry the standing cluster ref (k,3) onto mov (n,k,3)."""
    rc, mc = ref.mean(0), mov.mean(1); H = np.einsum("ka,nkb->nab", ref - rc, mov - mc[:, None]); U, _, Vt = np.linalg.svd(H)
    D = np.zeros_like(H); D[:, 0, 0] = D[:, 1, 1] = 1; D[:, 2, 2] = np.sign(np.linalg.det(U @ Vt)); R = np.einsum("nba,ncb->nac", Vt, np.einsum("nab,nbc->nac", U, D).transpose(0, 1, 2))
    R = np.einsum("nji,njk,nlk->nil", Vt, D, U); return lambda p: mc + np.einsum("nab,b->na", R, p - rc)

def subject(z, s, t, mass):
    st = {k: np.nanmean(v, 0) for k, v in pts(table(z, f"51subjs/WBDS{s:02d}static1.txt"), ["R.ASIS", "L.ASIS", "R.PSIS", "L.PSIS", "R.GTR", "R.Knee", "R.Knee.Medial", "R.HF", "R.TT", "R.Ankle", "R.Ankle.Medial", "R.Heel", "R.MT1", "R.MT5"]).items()}
    mk = pts(table(z, f"51subjs/WBDS{s:02d}walkT{t:02d}mkr.txt"), ["R.ASIS", "L.ASIS", "R.PSIS", "L.PSIS", "R.GTR", "R.Knee", "R.HF", "R.TT", "R.Ankle", "R.Heel", "R.MT1", "R.MT5"])
    for k, v in mk.items():
        for c in range(3):
            bad = ~np.isfinite(v[:, c])
            if bad.any():
                if bad.mean() > .2: raise ValueError("marker lost " + k)
                v[bad, c] = np.interp(np.where(bad)[0], np.where(~bad)[0], v[~bad, c])
        mk[k] = lp(v, 150)
    def hip(P):
        o = (P["R.ASIS"] + P["L.ASIS"]) / 2; ml = P["R.ASIS"] - P["L.ASIS"]; w = np.linalg.norm(ml, axis=-1, keepdims=True); ml = ml / w
        ap = o - (P["R.PSIS"] + P["L.PSIS"]) / 2; ap = ap - (ap * ml).sum(-1, keepdims=True) * ml; ap = ap / np.linalg.norm(ap, axis=-1, keepdims=True)
        ax = np.cross(ml, ap); ax = ax * np.sign(ax[..., 1:2]); return o + w * (.36 * ml - .19 * ap - .30 * ax)
    H = hip(mk); kc, ac = (st["R.Knee"] + st["R.Knee.Medial"]) / 2, (st["R.Ankle"] + st["R.Ankle.Medial"]) / 2; toe = (st["R.MT1"] + st["R.MT5"]) / 2
    sk = ["R.Knee", "R.HF", "R.TT", "R.Ankle"]; ft = ["R.Heel", "R.MT1", "R.MT5"]
    S, F = (rigid(np.stack([st[q] for q in c]), np.stack([mk[q] for q in c], 1)) for c in (sk, ft))
    K, A, A2, To = S(kc), S(ac), F(ac), F(toe)
    n = len(H); dt = 1 / 150; dd = lambda x: np.gradient(np.gradient(x, dt, axis=0), dt, axis=0); ang = lambda v: np.unwrap(np.arctan2(v[:, 1], v[:, 0]))
    P = lambda x: x[:, XY]; H, K, A, To = map(P, (H, K, A, To))
    def body(prox, dist, m, c, rg): L = np.mean(np.linalg.norm(dist - prox, axis=1)); com = prox + c * (dist - prox); return dict(m=m, I=m * (rg * L) ** 2, c=com, a=dd(com), alpha=dd(ang(dist - prox)), prox=prox)
    seg = [body(A, To, .0145 * mass, .5, .475), body(K, A, .0465 * mass, .433, .302), body(H, K, .1 * mass, .433, .323)]
    g = table(z, f"51subjs/WBDS{s:02d}walkT{t:02d}grf.txt"); best = None
    for i in "12":                                                  # the right foot's belt is the one under the right heel marker
        f = np.nan_to_num(np.stack([g["Fx" + i], g["Fy" + i], np.nan_to_num(g["COPx" + i]) / 1000 * np.nan_to_num(g["Fy" + i])], -1)); on = g["Fy" + i] > 20
        zc = np.nanmedian(g["COPz" + i][on]) / 1000; d = abs(zc - np.median(mk["R.Heel"][:, 2]))
        if best is None or d < best[0]: best = (d, f, on)
    f = lp(best[1], 300)[::2][:n]; on = best[2][::2][:n]; n = min(n, len(f)); f, on = f[:n], on[:n]
    for b in seg: b.update({k: v[:n] for k, v in b.items() if k not in ("m", "I")})
    Fg = f[:, :2] * (f[:, 1:2] > 20); cop = np.stack([np.where(f[:, 1] > 20, f[:, 2] / np.maximum(f[:, 1], 20), A[:n, 0]), 0 * f[:, 0]], -1)
    m = newton_euler(seg, Fg, cop); up = np.where(~on[:-1] & on[1:])[0] + 1; up = [u for i, u in enumerate(up) if i == 0 or u - up[i - 1] > 75]
    T = np.median(np.diff(up)); out = {k: [] for k in ("ankle", "knee", "hip")}
    for a, b in zip(up[:-1], up[1:]):
        if abs(b - a - T) > .08 * T: continue
        x = np.linspace(a, b, 101); w = Fg[a:b, 1]
        if w.max() > 1.9 * mass * G or np.mean(w > 20) > .85: continue      # the left foot trod on this belt
        for k in out: out[k].append(np.interp(x, np.arange(n), m[k]) / mass)
    return {k: np.mean(v, 0) for k, v in out.items()}, len(out["knee"])

def main(zp, info, outdir, *trials):
    z = zipfile.ZipFile(zp); trials = [int(t) for t in trials] or list(range(1, 9)); meta = {}
    for r in csv.DictReader(open(info, encoding="latin1")):
        if r["AgeGroup"] == "Young" and r["FileName"].endswith("grf.txt") and "walkT" in r["FileName"]: meta[int(r["Subject"]), int(r["FileName"].split("walkT")[1][:2])] = (float(r["Mass"]), float(r["GaitSpeed(m/s)"]), float(r["LegLength"]))
    rows, curves = [], {}; rms = lambda x: float(np.sqrt(np.mean(np.square(x))))
    for (s, t), (mass, v, leg) in sorted(meta.items()):
        if t not in trials: continue
        try: ours, n = subject(z, s, t, mass); k = table(z, f"51subjs/WBDS{s:02d}walkT{t:02d}knt.txt")
        except Exception as e: rows.append(dict(subject=s, trial=t, skipped=str(e)[:60])); continue
        if not np.isfinite(k["RKneeMomentZ"]).all(): rows.append(dict(subject=s, trial=t, skipped="published curve has gaps")); continue
        if n < 3: rows.append(dict(subject=s, trial=t, skipped=f"only {n} clean strides")); continue
        r = dict(subject=s, trial=t, v_m_s=v, strides=n)
        # their hip moment is flexion +, ours extension +
        for q, c in (("ankle", "RAnkleMomentZ"), ("knee", "RKneeMomentZ"), ("hip", "RHipMomentZ")):
            y, x = k[c] * (-1 if q == "hip" else 1), ours[q]; r[q] = dict(rmse=rms(x - y), rms_published=rms(y), rms_ours=rms(x), r=float(np.corrcoef(x, y)[0, 1]), peak_published=float(y[5:30].max()), peak_ours=float(x[5:30].max())); curves.setdefault((t, q), []).append((x, y))
        rows.append(r)
    ok = [r for r in rows if "knee" in r]; lines = ["trial,n,speed_m_s,joint,rmse_Nm_per_kg,rms_published,rms_ours,rms_ratio,rmse_share_of_range,correlation_mean_curve,early_peak_published,early_peak_ours,rmse_of_mean_curve"]
    summ = {}
    for t in trials:
        for q in ("ankle", "knee", "hip"):
            if (t, q) not in curves: continue
            R = [r for r in ok if r["trial"] == t]; a = lambda f: float(np.mean([f(r) for r in R])); X, Y = (np.mean([c[i] for c in curves[t, q]], 0) for i in (0, 1))
            row = [len(R), a(lambda r: r["v_m_s"]), a(lambda r: r[q]["rmse"]), a(lambda r: r[q]["rms_published"]), a(lambda r: r[q]["rms_ours"]), rms(X) / rms(Y), rms(X - Y) / np.ptp(Y), float(np.corrcoef(X, Y)[0, 1]), a(lambda r: r[q]["peak_published"]), a(lambda r: r[q]["peak_ours"]), rms(X - Y)]
            summ[f"T{t:02d} {q}"] = row; lines.append(f"T{t:02d},{row[0]},{row[1]:.2f},{q}," + ",".join(f"{x:.3f}" for x in row[2:]))
    o = pathlib.Path(outdir); (o / "inverse_dynamics_check.csv").write_text("\n".join(lines) + "\n")
    json.dump(dict(what="our planar inverse dynamics against the dataset's published moments, N·m per kg", kind="computed against measured", source="doi 10.6084/m9.figshare.5722711", subjects=rows,
                   mean_curves={f"T{t:02d} {q}": dict(ours=np.round(np.mean([c[0] for c in v], 0), 3).tolist(), published=np.round(np.mean([c[1] for c in v], 0), 3).tolist()) for (t, q), v in curves.items()}), open(o / "inverse_dynamics_check.json", "w"), separators=(",", ":"))
    print("\n".join(lines)); print("skipped", [r for r in rows if "skipped" in r])
    k = [r["knee"] for r in ok]; print("ALL knee: rmse mean %.3f max %.3f N·m/kg, rms ratio %.3f +- %.3f, r median %.3f min %.3f, n %d" % (np.mean([x["rmse"] for x in k]), max(x["rmse"] for x in k), np.mean([x["rms_ours"] / x["rms_published"] for x in k]), np.std([x["rms_ours"] / x["rms_published"] for x in k]), np.median([x["r"] for x in k]), min(x["r"] for x in k), len(k)))

if __name__ == "__main__": main(*sys.argv[1:])
