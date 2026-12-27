#!/usr/bin/env python3
"""Mass fractions of a Unitree G1 from its published URDF, link by link, for knee/motion.py.
input: https://raw.githubusercontent.com/unitreerobotics/unitree_ros/master/robots/g1_description/g1_29dof_rev_1_0.urdf
run: python3 -I robot_masses.py g1.urdf"""
import sys, xml.etree.ElementTree as ET, numpy as np
r = ET.parse(sys.argv[1]).getroot(); J = {j.find("child").get("link"): (j.find("parent").get("link"), np.array(list(map(float, (j.find("origin").get("xyz") if j.find("origin") is not None else "0 0 0").split())))) for j in r.findall("joint")}
def at(l):
    p = np.zeros(3)
    while l in J: q, o = J[l]; p, l = p + o, q
    return p
L = {l.get("name"): (float(l.find("inertial/mass").get("value")), np.array(list(map(float, l.find("inertial/origin").get("xyz").split()))), float(l.find("inertial/inertia").get("iyy"))) for l in r.findall("link") if l.find("inertial") is not None}
tot = sum(m for m, _, _ in L.values()); hip, knee, ank = at("left_hip_pitch_link"), at("left_knee_link"), at("left_ankle_pitch_link")
def seg(names, top, length):
    m = np.array([L[n][0] for n in names]); c = np.array([at(n) + L[n][1] for n in names]); com = (m[:, None] * c).sum(0) / m.sum()
    I = sum(L[n][2] + L[n][0] * ((c[i] - com)[[0, 2]] ** 2).sum() for i, n in enumerate(names))
    print(f"{names[0]:26s} mass {m.sum():.3f} kg = {m.sum()/tot:.5f} of {tot:.2f}; centre below/above joint {abs(top[2]-com[2]):.4f} m = {abs(top[2]-com[2])/length:.3f} of {length:.3f}; fwd {com[0]-top[0]:+.4f}; gyration {np.sqrt(I/m.sum())/length:.3f}")
seg(["left_hip_pitch_link", "left_hip_roll_link", "left_hip_yaw_link"], hip, hip[2] - knee[2]); seg(["left_knee_link"], knee, knee[2] - ank[2]); seg(["left_ankle_pitch_link", "left_ankle_roll_link"], ank, 1.)
seg(["pelvis", "waist_yaw_link", "waist_roll_link", "torso_link", "head_link", "logo_link", "pelvis_contour_link"], hip, 1.); seg([n for n in L if n.startswith("left_") and any(k in n for k in ("shoulder", "elbow", "wrist", "hand"))], at("left_shoulder_pitch_link"), 1.)
print("hip height over ankle axis", hip[2] - ank[2], "thigh", hip[2] - knee[2], "shank", knee[2] - ank[2])
