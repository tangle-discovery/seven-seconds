#!/usr/bin/env python3
"""Read the measured gait of a Unitree G1 off a published figure (its data files are promised 'upon acceptance' and are not out yet).

Source: 'Biomechanical Comparisons Reveal Divergence of Human and Humanoid Gaits', arXiv 2602.21666, Fig. 2, file gait_comparison_full.png:
left-to-right human (treadmill, 22 people) and Unitree G1 on its maker's controller (joint torques estimated on the robot, 200 samples/s, N·m per kg).
Three speeds: 0.5, 1.0, 1.5 m/s. We trace the coloured lines, 101 points a cycle. Stride time is not in the figure; it follows from the three
panels of one joint, power = moment x angular speed, by least squares.
run: python3 -I g1_gait_from_figure.py gait_comparison_full.png g1_gait.json"""
import json, sys
import numpy as np
from PIL import Image
im = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int); H, W, _ = im.shape; S = H / 2000.
dark = im.sum(2) < 120
cols = [x for x in range(W) if dark[int(.03 * H):int(.94 * H), x].mean() > .9]; rows = [y for y in range(H) if dark[y, int(.15 * W):int(.98 * W)].mean() > .9]
def groups(v):
    out = [[v[0]]]
    for a in v[1:]: (out[-1].append(a) if a - out[-1][-1] < 4 else out.append([a]))
    return [np.mean(g) for g in out]
cx, ry = groups(cols), groups(rows); print("vertical lines", np.round(cx), "horizontal", np.round(ry))
xL, xM, xR = cx[-3], cx[-2], cx[-1]; COL = {"0.5": (31, 90, 255), "1.0": (122, 40, 226), "1.5": (242, 194, 20)}
names = ["hip_deg", "knee_deg", "ankle_deg", "hip_Nm_kg", "knee_Nm_kg", "ankle_Nm_kg", "hip_W_kg", "knee_W_kg", "ankle_W_kg"]; GAP = [213., 192.5, 193.]      # pixels between the two labelled ticks, measured on panels where no printed digit touches the lower tick
major = [50., 50., 50., 1., 1., 1., 2.5, 2.5, 2.5]
def ticks(y0, y1):
    """Tick marks on the axis just right of the left panel's edge: rows with ink in the first pixels, away from the frame."""
    seg = im[int(y0) + 8:int(y1) - 8, int(xL) + 6:int(xL) + 13].sum(2) < 400; r = np.where(seg.mean(1) > .8)[0] + int(y0) + 8; return groups(list(r)) if len(r) else []
out = {"source": "arXiv 2602.21666 Fig. 2, traced", "kind": "measured on the robot by the authors (estimated joint torque), read off a figure by us", "sign": "as printed: knee moment negative = extension", "curves": {}}
for i, nm in enumerate(names):
    y0, y1 = ry[i], ry[i + 1]; t = ticks(y0, y1); print(nm, "ticks", np.round(t, 1)); hi = t[0]; lo = hi + GAP[i // 3]; val = lambda y: (lo - y) / (lo - hi) * major[i]
    for who, a, b in (("human", xL, xM), ("g1", xM, xR)):
        for sp, c in COL.items():
            box = im[int(y0) + 5:int(y1) - 5, int(a) + 4:int(b) - 4]; d = np.abs(box - np.array(c)).sum(2) < 90; ys = np.array([np.mean(np.where(d[:, k])[0]) if d[:, k].any() else np.nan for k in range(d.shape[1])]) + int(y0) + 5
            x = (np.arange(len(ys)) + 4) / (b - a) * 100; ok = np.isfinite(ys); v = np.interp(np.arange(101), x[ok], val(ys[ok])); out["curves"].setdefault(who, {}).setdefault(sp, {})[nm] = np.round(v, 4).tolist(); out["curves"][who][sp].setdefault("traced_share", {})[nm] = round(float(ok.mean()), 2)
for who, D in out["curves"].items():
    for sp, c in D.items():
        # stride time from hip and knee and ankle: P = s tau dtheta/dphase / T ; one 1/T for all, sign per joint free
        num = den = 0; rr = []
        for j in ("hip", "knee", "ankle"):
            th = np.radians(np.array(c[j + "_deg"])); f = np.fft.rfft(th[:100]); f[13:] = 0; dth = np.fft.irfft(f * 2j * np.pi * np.arange(51), 100); x = np.array(c[j + "_Nm_kg"][:100]) * dth; y = np.array(c[j + "_W_kg"][:100]); g = (x @ y) / (x @ x); rr.append((round(1 / g, 3), round(float(np.corrcoef(x, y)[0, 1]), 3))); num += abs(x @ y); den += x @ x
        c["stride_s"] = round(den / num, 3); c["stride_check"] = rr; k = np.array(c["knee_Nm_kg"][:100]); print(who, sp, "stride", c["stride_s"], rr, "knee rms %.3f peak ext %.2f peak flex %.2f N·m/kg, angle %.0f..%.0f" % (np.sqrt((k**2).mean()), -k.min(), k.max(), min(c["knee_deg"]), max(c["knee_deg"])), c["traced_share"]["knee_Nm_kg"])
json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"))
