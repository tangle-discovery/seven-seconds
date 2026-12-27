#!/usr/bin/env python3
"""Where does the ground force pass the knee, seen from the front? Decides whether the knee bearing's offset from the foot adds to the
sideways load or takes from it. Right leg of the 24 young walkers of Fukuchi 2018, raw markers and force plates (z points to the right, so
minus z is inboard for the right leg). Middle of stance = 15 to 85 % of the time on the ground.

Two lines, both as distance from the knee centre at knee height, inboard positive:
  people   the measured force line against the measured knee centre, times leg length ratio
  robot    foot straight under the knee (page/assets/robot.json): pressure point against the ankle centre, plus side force over up force times
           the knee's height 0.42 m
Known fault of these files: the pressure point is off along the walking direction for some subjects; the sideways direction was not checked by anyone else.

run: python3 -I sideways_line.py WBDSascii.zip WBDSinfo.csv out.json"""
import csv, json, pathlib, sys, zipfile
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2])); sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from gait_dataset import table
from check_inverse_dynamics import pts, rigid, lp
from knee.motion import robot

def one(z, s, t):
    st = {k: np.nanmean(v, 0) for k, v in pts(table(z, f"51subjs/WBDS{s:02d}static1.txt"), ["R.Knee", "R.Knee.Medial", "R.HF", "R.TT", "R.Ankle", "R.Ankle.Medial"]).items()}
    mk = pts(table(z, f"51subjs/WBDS{s:02d}walkT{t:02d}mkr.txt"), ["R.Knee", "R.HF", "R.TT", "R.Ankle", "R.Heel"])
    for v in mk.values():
        for c in range(3):
            b = ~np.isfinite(v[:, c])
            if b.mean() > .2: raise ValueError("marker lost")
            if b.any(): v[b, c] = np.interp(np.where(b)[0], np.where(~b)[0], v[~b, c])
    c = ["R.Knee", "R.HF", "R.TT", "R.Ankle"]; mv = rigid(np.stack([st[q] for q in c]), np.stack([lp(mk[q], 150) for q in c], 1)); K, A = mv((st["R.Knee"] + st["R.Knee.Medial"]) / 2), mv((st["R.Ankle"] + st["R.Ankle.Medial"]) / 2)
    g = table(z, f"51subjs/WBDS{s:02d}walkT{t:02d}grf.txt"); heel = np.median(mk["R.Heel"][:, 2])
    i = min("12", key=lambda i: abs(np.nanmedian(g["COPz" + i][np.nan_to_num(g["Fy" + i]) > 20]) / 1000 - heel)); F = lp(np.nan_to_num(np.stack([g["Fy" + i], g["Fz" + i], g["COPz" + i] / 1000 * g["Fy" + i]], 1)), 300)[::2]; n = min(len(F), len(K)); F, K, A = F[:n], K[:n], A[:n]
    on = F[:, 0] > 20; up = np.where(~on[:-1] & on[1:])[0] + 1; P, R, S, U = [], [], [], []
    for a in up:
        e = a + np.argmax(~on[a:]) if (~on[a:]).any() else n
        if not 45 < e - a < 200: continue
        j = np.linspace(a, e - 1, 101).astype(int)[15:86]; r = F[j, 1] / F[j, 0]; cop = F[j, 2] / F[j, 0]
        P.append(-(cop + r * K[j, 1] - K[j, 2])); R.append(np.stack([-(cop - A[j, 2]), -r])); U.append(F[j, 0])
    leg = np.linalg.norm(np.mean(K - A, 0)) ; return np.mean(P, 0), np.mean(R, 0), np.mean(U, 0), leg, len(P)

if __name__ == "__main__":
    zp, info, outp = sys.argv[1:4]; z = zipfile.ZipFile(zp); rows = list(csv.DictReader(open(info, encoding="latin-1"))); r = robot(); res = {}
    young = sorted({int(q["Subject"]) for q in rows if q.get("AgeGroup", "").lower().startswith("y")}) if "Subject" in rows[0] else list(range(1, 25))
    for t in (3, 5, 7):
        a = []
        for s in young:
            try: P, R, U, leg, n = one(z, s, t); k = r["shank"] / leg; a.append((P * k * 1e3, (R[0] * k + R[1] * (r["shank"] + r["ankle"])) * 1e3, R[0] * k * 1e3, R[1] * 100))
            except (KeyError, ValueError) as e: print(s, t, repr(e)[:80])
        q = lambda i: dict(mean_mm=round(float(np.mean([x[i].mean() for x in a])), 1), sd_between_people_mm=round(float(np.std([x[i].mean() for x in a])), 1), lowest_mm=round(float(min(x[i].min() for x in a)), 1), highest_mm=round(float(max(x[i].max() for x in a)), 1))
        res[f"T{t:02d}"] = dict(people=len(a), force_line_inboard_of_knee_people=q(0), force_line_inboard_of_knee_robot=q(1), pressure_point_inboard_of_ankle=q(2), side_over_up_percent_inboard=round(float(np.mean([x[3].mean() for x in a])), 2)); print(t, res[f"T{t:02d}"], flush=True)
    json.dump(dict(kind="computed: analysis/motion/sideways_line.py from Fukuchi 2018 raw files (measured)", note="inboard positive, at knee height, scaled to the robot's shank", trials=res), open(outp, "w"), indent=1)
