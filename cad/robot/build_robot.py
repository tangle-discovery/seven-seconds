#!/usr/bin/env python3
"""Rebuild the robot: castings and machined links -> parts.npz -> page/assets/robot.glb + robot.json

  python3 cad/robot/build_robot.py            full quality, baked atlas
  python3 cad/robot/build_robot.py --rough    coarse grid, plain materials
"""
import sys, os, json, time, argparse, subprocess
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; sys.path.insert(0, str(HERE))
import parts as P
from sdf import join, Piece
from cull import seen, lighten

ap = argparse.ArgumentParser()
ap.add_argument("--rough", action="store_true"); ap.add_argument("--only"); ap.add_argument("--h", type=float); ap.add_argument("--tex", type=int, default=1024)
ap.add_argument("--pack", action="store_true", help="skip the geometry, use the links already in WORK"); ap.add_argument("--paint", action="store_true", help="with --pack: keep the baked masks, repaint only")
ap.add_argument("--sheet", help="with --pack: bake and paint only this sheet, robot or knee"); ap.add_argument("--work", default=os.environ.get("ROBOT_WORK", str(REPO / "build/robot")))
A = ap.parse_args(); W = Path(A.work); W.mkdir(parents=True, exist_ok=True)
h = A.h or (2.0 if A.rough else 1.3)

LINKS = {"thigh": P.thigh, "knee_unit": P.knee_unit, "shank": P.shank, "rod_a": lambda h: P.pushrod("a"), "rod_b": lambda h: P.pushrod("b"),
         "socket": lambda h: P.socket(h)[0], "socket_cut": lambda h: P.socket(h)[1], "hub": lambda h: P.hub(), "seat_screws": lambda h: P.seat_screws(), "hub_screws": lambda h: P.hub_screws(), "lead_free": lambda h: P.lead_free(), "lead_in": lambda h: P.lead_in(), "foot": P.foot, "pelvis": P.pelvis, "torso": P.torso, "head": P.head, "upper_arm": P.upper_arm, "forearm": P.forearm, "hand": P.hand}
# triangles for each link in the shipped file; knees and shoulders get the most
BUDGET = dict(socket=2900, socket_cut=1100, hub=1600, seat_screws=400, hub_screws=300, lead_free=1100, lead_in=1300, thigh=2500, knee_unit=1500, shank=3500, rod_a=300, rod_b=300, foot=1150, pelvis=2300, torso=5000, head=3900, upper_arm=1800, forearm=1200, hand=1500)
tot = 0
P.Q = 1.0 if A.rough else 1.9
for n, f in ({} if A.pack else LINKS).items():
    if A.only and n not in A.only.split(","): continue
    t = time.time(); ps = f(h); raw = sum(len(q.F) for q in ps); light = []
    p = join(ps); grp = np.concatenate([np.full(len(q.F), i) for i, q in enumerate(ps)]); small = [i for i in range(len(ps)) if len(ps[i].F) in (16, 22)]      # screws stay whole
    turned = [i for i in range(len(ps)) if ps[i].turned]; s = np.isin(grp, turned); k0 = seen(p); room = max(300, BUDGET[n] - int((s & k0).sum())); share = max(.35, (k0 & ~s).sum() / max(1, (~s).sum())); e = 0.
    if (~s).any(): body, e = lighten(Piece(p.V, p.F[~s], p.N[~s], p.M[~s]), int(room / share)); q = join([body, Piece(p.V, p.F[s], p.N[s], p.M[s])]); g2 = np.r_[np.full(len(body.F), -1), np.where(np.isin(grp[s], small), grp[s], -1)]
    else: q, g2 = p, np.where(np.isin(grp, small), grp, -1)
    k = seen(q); k |= np.isin(g2, np.unique(g2[k & (g2 >= 0)])); q = Piece(q.V, q.F[k], q.N[k], q.M[k]); sid = g2[k]; tot += len(q.F)
    np.savez_compressed(W / f"{n}.npz", V=q.V, F=q.F, N=q.N, M=q.M, S=sid)
    print(f"{n:10s} drawn {raw:6d}  seen {int(k0.sum()):6d}  shipped {len(q.F):5d} tris, off by {e:.2f} mm  {time.time() - t:5.1f} s  box {np.round(q.V.min(0))} {np.round(q.V.max(0))}", flush=True)
print("unique triangles", tot)

import glb
if A.only: sys.exit()
OUT = REPO / "page/assets"; OUT.mkdir(parents=True, exist_ok=True); pal = json.load(open(HERE / "palette.json"))
if not A.rough:
    from atlas import SHEETS
    py = f"{sys.executable} {HERE}/atlas.py"; do = lambda t: subprocess.Popen((f"{py} unwrap {W} {t} && blender -b -P {HERE}/atlas.py -- {W} {t} && " if not A.paint else "") + f"{py} paint {W} {t} {A.tex}", shell=True)
    if any([p.wait() for p in [do(t) for t in SHEETS if not A.sheet or t == A.sheet]]): sys.exit("a texture sheet failed")
D = {n: dict(np.load(W / f"{n}.npz")) for n in LINKS}; s = D["foot"]; sole = s["V"][np.unique(s["F"][s["M"] == P.MAT["rubber"]])]
off = round(float((sole[:, 0].min() + sole[:, 0].max()) / 2 + P.FOOT_OFFSET), 1); lay = dict(rear_x=P.KX(0), out_x=P.X_OUT, socket=P.socket_facts())
if A.rough: size, tris, sh = glb.write(OUT / "robot.glb", D, P.J, pal)
else: size, tris, sh = glb.write(OUT / "robot.glb", D, P.J, pal, {n: d["UV"] for n, d in D.items()}, {s_: {k: ((W / f"{s_}_{k}.webp").read_bytes(), "image/webp") for k in ("base", "orm")} for s_ in SHEETS}, True, P.glow)
json.dump(glb.joint_table(P.J, tris, size, sh, off, lay), open(OUT / "robot.json", "w"), indent=1); print(f"robot.glb {size / 1e3:.0f} kB, {tris} triangles on screen, {sh} for shadows, foot offset {off} mm")
