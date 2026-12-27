#!/usr/bin/env python3
"""Second outside check of knee.motion.newton_euler, on a dataset whose files carry the pressure point its authors used.

van der Zee, Mundinger & Kuo (2022) Sci Data 9:704, doi 10.6084/m9.figshare.16530939, files p1..p3_5StridesData.mat (three people, up to 33
conditions, 0.7 to 2.0 m/s). We take joint positions, ground force and pressure point from the file, add our own segment masses (Winter
fractions) and our own accelerations, work in the walking plane only, and compare with the knee, ankle and hip moments in the same file
(Visual3D, three-dimensional). Body mass = mean vertical force / g.
run: python3 -I check_newton_euler.py outdir p1_5StridesData.mat ...
"""
import json, pathlib, sys
import numpy as np, scipy.io as sio
from scipy.signal import butter, filtfilt
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from knee.motion import newton_euler, G

def main(outdir, *files):
    rows = []; rms = lambda x: float(np.sqrt(np.nanmean(np.square(x)))); ex = {}
    for f in files:
        who = pathlib.Path(f).name[:2]; D = sio.loadmat(f, squeeze_me=True, struct_as_record=False)["data"]
        for i, t in enumerate(np.ravel(D)):
            try: K, L, F = t.Kinetic_Kinematic, t.Link_Model_Based, t.Force
            except AttributeError: continue
            if not hasattr(L, "r_kne_moment"): continue
            n = len(L.r_kne_moment)
            if n < 200 or np.size(F.force2) < 3 * n: continue
            fs = 120.; b, a = butter(2, 6 / (fs / 2)); yz = [1, 2]; P = lambda x: np.asarray(x, float)[:, yz] * [-1, 1]      # they walk towards -y
            hip, kn, an, toe = P(K.rThProxEndPos), P(K.rShProxEndPos), P(K.rFtProxEndPos), P(K.rFtDistEndPos)
            k = np.round(np.linspace(0, len(F.force2) - 1, n)).astype(int); f1, f2, cp = F.force1[k], P(F.force2[k]), P(F.cop2[k])
            if not all(np.isfinite(x).all() for x in (hip, kn, an, toe, f2)): continue
            M = np.mean(F.force1[:, 2] + F.force2[:, 2]) / G
            d2 = lambda x: np.gradient(np.gradient(filtfilt(b, a, x, axis=0), 1 / fs, axis=0), 1 / fs, axis=0); ang = lambda v: np.unwrap(np.arctan2(v[:, 1], v[:, 0]))
            def body(p, q, m, c, rg): l = np.mean(np.linalg.norm(q - p, axis=1)); com = p + c * (q - p); return dict(m=m, I=m * (rg * l) ** 2, c=com, a=d2(com), alpha=d2(ang(q - p)), prox=p)
            on = f2[:, 1] > 25; f2 = np.where(on[:, None], f2, 0); cp = np.where(on[:, None], cp, an)
            m = newton_euler([body(an, toe, .0145 * M, .5, .475), body(kn, an, .0465 * M, .433, .302), body(hip, kn, .1 * M, .433, .323)], f2, cp)
            s = slice(10, n - 10); v = -np.median(np.gradient(toe[:, 0], 1 / fs)[on & np.roll(on, 12) & np.roll(on, -12)]); r = dict(who=who, trial=i + 1, belt_m_s=round(float(v), 2), body_kg=round(float(M), 1))
            for q, y, sg in (("ankle", L.r_ank_moment, -1), ("knee", L.r_kne_moment, 1), ("hip", L.r_hip_moment, -1)):
                y = sg * np.asarray(y, float)[s, 0]; x = m[q][s] / M; r[q] = dict(rmse=rms(x - y), rms_published=rms(y), rms_ours=rms(x), r=float(np.corrcoef(x, y)[0, 1]), max_published=float(np.nanmax(y)), max_ours=float(np.nanmax(x)))
            rows.append(r)
            if who == "p1" and i == 2: ex = dict(ours=np.round(m["knee"][s] / M, 3).tolist(), published=np.round(np.asarray(L.r_kne_moment, float)[s, 0], 3).tolist())
    o = pathlib.Path(outdir); L = ["person,trial,belt_m_s,joint,rmse_Nm_per_kg,rms_published,rms_ours,ratio,correlation,max_published,max_ours"]
    for r in rows:
        for q in ("ankle", "knee", "hip"): x = r[q]; L.append(f"{r['who']},{r['trial']},{r['belt_m_s']},{q},{x['rmse']:.3f},{x['rms_published']:.3f},{x['rms_ours']:.3f},{x['rms_ours']/x['rms_published']:.3f},{x['r']:.4f},{x['max_published']:.3f},{x['max_ours']:.3f}")
    (o / "newton_euler_check.csv").write_text("\n".join(L) + "\n"); S = {}
    for q in ("ankle", "knee", "hip"):
        x = [r[q] for r in rows]; S[q] = dict(n=len(x), rmse_mean=np.mean([a["rmse"] for a in x]), rmse_max=max(a["rmse"] for a in x), ratio_mean=np.mean([a["rms_ours"] / a["rms_published"] for a in x]), ratio_min=min(a["rms_ours"] / a["rms_published"] for a in x), ratio_max=max(a["rms_ours"] / a["rms_published"] for a in x), r_min=min(a["r"] for a in x), r_median=np.median([a["r"] for a in x]))
        print(q, {k: round(float(v), 3) for k, v in S[q].items()})
    (o / "newton_euler_check.json").write_text(json.dumps(dict(source="doi 10.6084/m9.figshare.16530939", summary={q: {k: round(float(v), 4) for k, v in s.items()} for q, s in S.items()}, example_p1_trial3_knee_Nm_per_kg=ex), separators=(",", ":")))

if __name__ == "__main__": main(*sys.argv[1:])
