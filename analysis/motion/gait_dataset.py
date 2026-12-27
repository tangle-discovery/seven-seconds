#!/usr/bin/env python3
"""Turn the public Fukuchi, Fukuchi & Duarte (2018) walking data into dimensionless mean curves.

Input (not in the repository, 687 MB): WBDSascii.zip and WBDSinfo.csv from
https://doi.org/10.6084/m9.figshare.5722711 (version 6). Paper: https://peerj.com/articles/4640/
Output: analysis/motion/human_gait.json, which is all knee/motion.py needs.

Who: the 24 young adults, treadmill, eight speeds (40 to 145 % of comfortable), handrail users left out.
Moments in the files are N·m per kg body mass. Here every curve becomes dimensionless (Hof 1996):
  moment / (m g L), force / (m g), speed / sqrt(g L), time / sqrt(L / g), with L the subject's leg length.
Right-leg curves, 0 % = right heel strike. Signs: hip flexion +, knee flexion +, ankle dorsiflexion +,
pelvis forward tilt +; moments are internal, positive for knee EXTENSION, ankle plantarflexion and hip flexion (as in the files).

run: python3 -I gait_dataset.py WBDSascii.zip WBDSinfo.csv human_gait.json
"""
import csv, json, sys, zipfile
import numpy as np
G = 9.81

def table(z, name):
    lines = z.read(name).decode("latin1").splitlines()
    head = lines[0].split("\t")
    a = np.array([[float(x) if x.strip() else np.nan for x in l.split("\t")] for l in lines[1:] if l.strip()])
    return {h: a[:, i] for i, h in enumerate(head)}

def stride_time(z, s, t):
    """Stride time from the right heel marker's forward position: first strong peak of its autocorrelation, 150 samples a second."""
    x = table(z, f"51subjs/WBDS{s:02d}walkT{t:02d}mkr.txt")["R.HeelX"]; dt = 1 / 150.0
    x = x[np.isfinite(x)]; x = x - x.mean(); n = len(x)
    f = np.fft.rfft(x, 2 * n); c = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    k = np.arange(int(0.7 / dt), int(2.6 / dt)); i = k[np.argmax(c[k] * (1 - 0.02 * k * dt))]
    y0, y1, y2 = c[i - 1:i + 2]; return float((i + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)) * dt)

def main(zp, info, out):
    z = zipfile.ZipFile(zp); names = set(z.namelist())
    speed, sub, rails = {}, {}, {}
    for r in csv.DictReader(open(info, encoding="latin1")):
        s, f = int(r["Subject"]), r["FileName"]
        sub[s] = (r["AgeGroup"], float(r["Mass"]), float(r["LegLength"]), float(r["Height"]) / 100)
        if "walkT" in f and f.endswith("grf.txt"):
            t = int(f.split("walkT")[1][:2])
            speed[s, t] = float(r["GaitSpeed(m/s)"]); rails[s, t] = r["TreadHands"].strip().lower() in ("yes", "y")
    A = {"pelvis_tilt": ("RPelvisAngleZ", 1), "hip": ("RHipAngleZ", 1), "knee": ("RKneeAngleZ", 1), "ankle": ("RAnkleAngleZ", 1)}
    M = {"hip": ("RHipMomentZ", 1), "knee": ("RKneeMomentZ", 1), "ankle": ("RAnkleMomentZ", 1), "knee_sideways": ("RKneeMomentX", 1)}
    res = {"source": "Fukuchi CA, Fukuchi RK, Duarte M (2018) PeerJ 6:e4640, data doi 10.6084/m9.figshare.5722711 v6",
           "kind": "measured: public gait laboratory data, mean of young adults, treadmill", "speeds": []}
    for t in range(1, 9):
        ang, mom, grf, v, T, L, H, used, raw = {k: [] for k in A}, {k: [] for k in M}, {"fwd": [], "up": [], "side": []}, [], [], [], [], [], []
        for s, (grp, m, leg, h) in sorted(sub.items()):
            fa, fk = (f"51subjs/WBDS{s:02d}walkT{t:02d}{k}.txt" for k in ("ang", "knt"))
            if grp != "Young" or fa not in names or fk not in names or rails.get((s, t), True) or not np.isfinite(leg): continue
            a, k = table(z, fa), table(z, fk)
            if len(a["Time"]) != 101 or not np.isfinite(a["RKneeAngleZ"]).all() or not np.isfinite(k["RKneeMomentZ"]).all(): continue
            for q, (c, sg) in A.items(): ang[q].append(sg * a[c])
            for q, (c, sg) in M.items(): mom[q].append(sg * k[c] / (G * leg))
            grf["fwd"].append(k["RGRFX"] / G); grf["up"].append(k["RGRFY"] / G); grf["side"].append(k["RGRFZ"] / G)
            v.append(speed[s, t] / np.sqrt(G * leg)); T.append(stride_time(z, s, t) * np.sqrt(G / leg)); L.append(leg); H.append(h); used.append(s)
        ms = lambda d: {q: {"mean": np.round(np.mean(x, 0), 5).tolist(), "sd": np.round(np.std(x, 0, ddof=1), 5).tolist()} for q, x in d.items()}
        rms = [float(np.sqrt(np.mean(x[:-1] ** 2))) for x in mom["knee"]]
        res["speeds"].append({"trial": f"T{t:02d}", "n": len(used), "v_star": float(np.mean(v)), "T_star": float(np.nanmean(T)), "leg_m": float(np.mean(L)),
            "leg_over_height": float(np.mean(np.array(L) / np.array(H))), "v_m_s": float(np.mean(np.array(v) * np.sqrt(G * np.array(L)))),
            "angles_deg": ms(ang), "moments_star": ms(mom), "grf_star": ms(grf),
            "knee_rms_star_each_subject": {"mean": float(np.mean(rms)), "sd": float(np.std(rms, ddof=1)), "max": float(np.max(rms))}})
        x = res["speeds"][-1]; print(x["trial"], x["n"], "T", np.round([np.min(T), np.median(T), np.max(T)], 2), round(x["v_m_s"], 2), round(x["v_star"], 3), round(x["T_star"], 3), round(rms and np.mean(rms), 4))
    json.dump(res, open(out, "w"), separators=(",", ":"))

if __name__ == "__main__": main(*sys.argv[1:4])
