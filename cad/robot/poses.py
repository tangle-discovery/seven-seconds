"""Poses of the robot for looks and for the clearance test. Angles in degrees, signs as in robot.json."""
import json, math
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[2]
POSES = {"stand": {}, "squat": dict(hip=100, knee=118, ankle=25, waist=20, pitch=14, shoulder=74, elbow=30, neck=-26),
         "stride": dict(hip_l=28, knee_l=8, ankle_l=2, hip_r=-12, knee_r=38, ankle_r=-6, waist=4, shoulder_l=-20, shoulder_r=24, elbow=30),
         "swing": dict(hip_l=26, knee_l=65, ankle_l=3, hip_r=-2, knee_r=6, waist=4, shoulder_l=-16, shoulder_r=20, elbow=34)}


def motion(cycle, phase):
    """a pose from page/data/motion.json"""
    c = json.load(open(REPO / "page/data/motion.json"))["cycles"][cycle]; i = int(round(phase * c["n"])) % c["n"]
    p = {k: math.degrees(v[i]) for k, v in c["joints"].items()}; p["pitch"] = math.degrees(c["root"]["pitch"][i]); return p


def T(x=0, y=0, z=0): m = np.eye(4); m[:3, 3] = (x, y, z); return m
def R(d): c, s = math.cos(math.radians(d)), math.sin(math.radians(d)); m = np.eye(4); m[1:3, 1:3] = ((c, -s), (s, c)); return m


V_ROD = np.array([0, 0, -.034, 0]); MIR = np.diag([-1., 1, 1, 1])


def place(pose):
    """link name -> 4x4 in metres, y up; and the lift that puts the lower foot on the floor"""
    p = motion(*(lambda a, b: (a, float(b)))(*pose.split("@"))) if "@" in pose else POSES[pose] if isinstance(pose, str) else pose
    q = lambda n, s: p.get(f"{n}_{s}", p.get(n, 0)); W = {}; root = R(p.get("pitch", 0)); W["pelvis"] = root
    to = W["torso"] = root @ T(0, .09) @ R(p.get("waist", 0) if "@" not in str(pose) else 0); W["head"] = to @ T(0, .375) @ R(p.get("neck", 0))
    for s, k in (("l", 1), ("r", -1)):
        m = np.eye(4) if k > 0 else MIR; hip = root @ T(k * .1) @ R(-q("hip", s)); kn = hip @ T(0, -.35) @ R(q("knee", s)); an = kn @ T(0, -.35) @ R(-q("ankle", s))
        W[f"thigh_{s}"] = hip @ m; W[f"knee_unit_{s}"] = hip @ T(0, -.35) @ m; W[f"shank_{s}"] = kn @ m; W[f"foot_{s}"] = an @ m; d = (R(-q("ankle", s)) @ V_ROD - V_ROD)[:3]
        W[f"rod_a_{s}"] = kn @ m @ T(*(np.array((.049, -.128, -.048)) + d)); W[f"rod_b_{s}"] = kn @ m @ T(*(np.array((-.045, -.188, -.046)) + d))
        sh = to @ T(k * .185, .315) @ R(-q("shoulder", s)); el = sh @ T(k * .006, -.215) @ R(-q("elbow", s)); W[f"upper_arm_{s}"] = sh @ m; W[f"forearm_{s}"] = el @ m; W[f"hand_{s}"] = el @ T(k * .009, -.205) @ R(-q("wrist", s)) @ m
    low = min((W[f"foot_{s}"] @ (0, -.07, z, 1))[1] for s in "lr" for z in (-.06, .13)); return W, T(0, -low)


V = {"tq": ((1.75, 1.15, 3.6), (0, .70, 0), 1.62), "phone": ((1.5, 1.35, 3.3), (0, .68, 0), 1.75), "front": ((0, .9, 4), (0, .72, 0), 1.6), "side": ((4, .9, 0), (0, .72, 0), 1.6), "back": ((-1.9, 1.2, -3.5), (0, .72, 0), 1.6),
     "knee": ((1.5, .62, 1.5), (.09, .45, 0), .42), "outer": ((2.2, .6, .5), (.1, .52, 0), .62), "leg": ((1.7, .7, 1.6), (.09, .44, 0), .92), "top": ((1.0, 1.75, 1.7), (0, 1.16, 0), .72), "in": ((-1.2, .55, 1.6), (.09, .42, 0), .5), "foot": ((1.0, .35, 1.1), (.1, .09, .03), .3),
     "hand": ((1.3, .8, 1.2), (.2, .68, 0), .34), "head": ((.5, 1.42, 1.5), (0, 1.33, 0), .34), "backtop": ((-1.2, 1.6, -1.8), (0, 1.1, 0), .72), "hips": ((.9, .95, 1.8), (0, .8, 0), .5)}
FOLLOW = {"knee": "shank_l", "outer": "shank_l", "leg": "shank_l", "in": "shank_l", "foot": "foot_l", "top": "torso", "hand": "hand_l", "head": "head", "backtop": "torso", "hips": "pelvis"}


def VIEWS(view, pose):
    e, t, f = V[view]
    if view in FOLLOW:
        W, l = place(pose); W0, l0 = place("stand"); k = FOLLOW[view]; d = (l @ W[k])[:3, 3] - (l0 @ W0[k])[:3, 3]; e = np.array(e) + d; t = np.array(t) + d
    return np.array(e, float), np.array(t, float), f
