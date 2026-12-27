"""Checks knee/gear.py against hardware we did not design. Writes outside.json and outside.md. Every published number carries its page.
Row types: 'direct' = the tooth geometry is published, so the same formulas run on the same gear.
           'envelope' = only size, torque and performance are published; our model designs its own train for that torque and diameter and the two are compared. Weaker."""
import json, math, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from knee import gear
HERE = pathlib.Path(__file__).resolve().parent
rows = []
def add(what, quantity, unit, published, ours, kind, source, note=""):
    err = None if not published else (ours / published - 1) * 100
    rows.append(dict(what=what, quantity=quantity, unit=unit, published=published, ours=round(float(ours), 4), error_pct=None if err is None else round(err, 1), type=kind, source=source, note=note))

# ---- A. KHK MSGA1 carburised ground spur gears: bending and contact torque, mass
KHK = "https://khkgears.us/media/gqxbee2t/catalog-2025-spur-gears.pdf p.52-53 (ratings, mass), p.48 (assumptions: JGMA 401-01/402-01, equal mating gear, 600 rpm, two-way load 2/3, sFlim 47 and sHlim 166 kgf/mm2, SF 1.2, SH 1.15)"
data = {18: (12.1, 6.37, 8, 15, .020), 20: (14.2, 8.04, 8, 17, .027), 25: (19.6, 13.1, 10, 20, .041), 30: (25.1, 19.0, 10, 25, .065), 48: (45.8, 50.6, 12, 30, .16), 50: (48.1, 55.1, 12, 35, .18), 80: (83.9, 147, 20, 45, .47), 100: (103, 224, 20, 45, .69)}
eb, eh, em = [], [], []
for z, (Tb, Th, bore, hub, mass) in data.items():
    b, m = 10.0, 1.0
    e1, e2 = (float(v) for v in gear._eps(z, z, 0, 0, z, False)); eps = e1 + e2
    YF, YS = (float(v) for v in gear._form(z, 0.0)); Ye = .25 + .75 / eps
    v = math.pi * z * m * 600 / 60 / 1000
    KV = 1 + 0.025 * v ** 0.7 + 0.02                         # quality N5 ground, slow
    khb = float(gear.khb(b, z * m))
    F = 2 * 47 * 9.807 * (2 / 3) / 1.2 * b * m / (YF * YS * Ye * KV * khb); tb = F * z * m / 2000
    sH = 166 * 9.807 / 1.15
    F = (sH / (2.495 * 189.8 * math.sqrt((4 - eps) / 3)))**2 * b * z * m * .5 / (KV * khb); th = F * z * m / 2000
    M = (math.pi / 4 * (z * m)**2 * 10 + math.pi / 4 * hub**2 * 10 - math.pi / 4 * bore**2 * 20) * gear.STEEL * 1e-3
    eb.append(tb / Tb - 1); eh.append(th / Th - 1); em.append(M / mass - 1)
    add(f"KHK MSGA1-{z}", "allowable torque, bending", "Nm", Tb, tb, "direct", KHK, "their allowables and safety factors, our tooth form and load factors")
    add(f"KHK MSGA1-{z}", "allowable torque, surface", "Nm", Th, th, "direct", KHK)
    add(f"KHK MSGA1-{z}", "mass", "kg", mass, M, "direct", KHK, "volume at the pitch circle; keyway not removed")

# ---- B. MIT mini cheetah actuator: measured friction, backlash
MIT = "https://web.archive.org/web/20251210220822id_/https://dspace.mit.edu/bitstream/handle/1721.1/118671/1057343368-MIT.pdf"
stage = dict(m_mm=.5, z_sun=20, z_planet=40, z_ring=100, planets=3, face_mm=5.0, x_sun=0.0, x_planet=0.0, x_ring=0.0, centre_mm=15.0, od_mm=55.0)
lube = dict(XL=1.0, eta_mPas=90.0, Ra_um=1.2)               # assumed: stock gears as cut, ordinary grease
def one(w, T):
    k = gear.K_LOSS; gear.K_LOSS = 1.0
    r = gear._stage_eval(stage, T, "42CrMo4 QT", 6.0, True, "s2", w, lube)[2]
    gear.K_LOSS = k
    return r
pred = np.mean([one(w, T) for w in (4, 12, 24) for T in (5, 10, 17)])
klt = 0.04 / pred
add("MIT mini cheetah 6:1", "load proportional loss, K_LOSS = 1", "-", 0.04, pred, "direct", MIT + " p.52 eq. 2.27: friction = 0.09 + 0.04 x torque, measured on a dynamometer", "geometry p.27: Misumi and KHK stock gears m 0.5, 20/40/100, HK0408 needles. This point sets K_LOSS and is then not a check")
j = 0.018 + 0.012 * .5
add("MIT mini cheetah 6:1", "backlash at the output", "arcmin", math.degrees(0.005) * 60, math.degrees(2 * j / 30) * 60, "direct", MIT + " p.24: roughly 0.005 rad", "our play per mesh is for matched ground gears; stock gears carry two to three times that, and the MIT text says nothing was done about it")

# ---- C. AK80-9
AK = "https://arxiv.org/abs/2110.01562 section III: Coulomb 0.37 Nm, gear friction 8.8% of nominal torque, measured"
s9 = dict(m_mm=.5, z_sun=15, z_planet=52, z_ring=120, planets=3, face_mm=8.0, x_sun=.1, x_planet=.1, x_ring=.1, centre_mm=16.85, od_mm=70.0)
k0 = gear.K_LOSS; gear.K_LOSS = klt
r9 = gear._stage_eval(s9, 18.0, "42CrMo4 QT", 5.0, True, "s2", 8.0, lube)[2]
add("T-Motor / CubeMars AK80-9", "load proportional loss, after tuning on MIT", "-", 0.088, r9, "envelope", AK, "tooth counts not on file, 15/52/120 assumed for 9:1; part of their 8.8% may be motor saturation, which their regression cannot separate")
add("T-Motor / CubeMars AK80-9", "backlash at the output", "arcmin", 0.15 * 60, math.degrees(2 * j / (2 * 16.85)) * 60, "envelope", "https://arxiv.org/abs/2404.05039 section IV: 0.15 degree measured, 0.19 specified")

# ---- D. Industrial gearheads: our model designs a train for their torque inside their diameter
gear.K_LOSS = klt; gear._options.cache_clear(); gear._best_stages.cache_clear()
WIT = "https://www.wittenstein-group.com/fileadmin/website/international/11-landingpages/sp-plus-high-speed/alpha-advanced-line-katalog-en.PDF"
AP = "https://apexdynamicsusa.com/wp-content/uploads/2026/08/ababr-catalog.pdf p.3"
NE = "https://www.neugart.com/fileadmin/user_upload/Downloads/Catalog_Chapters/05_2026/PLE/PLE_2026_05_EN.pdf p.20-22"
MX = "https://www.maxongroup.com/medias/sys_master/root/9406824972318/GP-42-C.pdf"
amin = 1 / (math.pi / 180 / 60)
ind = [("Wittenstein TP+ 010 MF, 25:1", 25, 158, 86, .94, 32, 3.0, .44, WIT + " p.84"), ("Wittenstein TP+ 004 MF, 25:1", 25, 66, 62, .94, 12, 4.0, .22, WIT + " p.82"), ("Apex AB060, 25:1", 25, 60, 58, .94, 7, 7.0, None, AP), ("Apex AB042, 25:1", 25, 22, 40, .94, 3, 7.0, None, AP),
       ("Neugart PLE060, 25:1", 25, 40, 58, .97, 2.5, 12, None, NE), ("Neugart PLE040, 25:1", 25, 18, 38, .97, .9, 19, None, NE), ("maxon GP 42 C, 26:1", 26, 7.5, 39, .81, None, 48, None, MX)]
for name, i, T, od, eta, C, bl, T0, src in ind:
    o = gear.options("planetary2", i, T, od_limit_mm=od, inner_od_limit_mm=od, sun_bore_min_mm=4.0, ratio_tol=.12)
    if not o:
        add(name, "design found", "-", 1, 0, "envelope", src, "our rules find no train here"); continue
    e = gear.evaluate(dict(o[0], output_bearing=False, ring_guided=False), T)
    add(name, "efficiency at full load", "-", eta, e["efficiency_peak"], "envelope", src, "catalogue figure, includes seals; steel gears in oil or grease at 3000 rpm in" if name[0] in "WA" else "maker's figure")
    if C: add(name, "torsional stiffness", "Nm/arcmin", C, e["stiffness_Nm_per_rad"] / amin, "envelope", src, "ours is teeth, pins and carrier only; theirs adds output shaft or flange, housing and bearings")
    add(name, "backlash (theirs is the catalogue limit)", "arcmin", bl, e["backlash_arcmin"], "envelope", src)
gear.K_LOSS = k0; gear._options.cache_clear(); gear._best_stages.cache_clear()

# ---- E. Unitree G1 knee: does a gear train that ships pass our own strength rules at its 120 Nm?
G1 = "https://www.fangzhenxiu.com/post/16003162 (Chinese copy of the published teardown note): z, face widths 6.5 and 8 mm, tip diameters 11.5/14.5 and 17.0/24.25 mm, pins, bearings; ratio also at https://agientry.com/en/articles/grant-gao-autonomous-knee-actuator"
g1 = dict(kind="planetary2", ratio=22.5, T_peak_Nm=120.0, material="18CrNiMo7-6", sun_bore_mm=5.0,
          stage1=dict(m_mm=.65, z_sun=16, z_planet=20, z_ring=56, planets=4, face_mm=6.5, x_sun=.1, x_planet=0.0, x_ring=0.0, centre_mm=.65 * 18, od_mm=42.0),
          stage2=dict(m_mm=1.21, z_sun=12, z_planet=18, z_ring=48, planets=4, face_mm=8.0, x_sun=.3, x_planet=0.0, x_ring=0.0, centre_mm=1.21 * 15.2, od_mm=66.0))
e = gear.evaluate(dict(g1, output_bearing=False, ring_guided=False), 120.0)
for k in ("s1_bend_sun", "s1_contact_sun", "s2_bend_sun", "s2_bend_planet", "s2_contact_sun"):
    add("Unitree G1 knee at 120 Nm", "static factor " + k, "-", None, e["sf"][k], "direct", G1, "steel grade not on file, 18CrNiMo7-6 assumed. A product that survives should come out at or above 1")
add("Unitree G1 knee at 120 Nm", "second stage sun contact stress", "MPa", None, e["stage2"]["sigma_H_sun_MPa"], "direct", G1)

d = dict(_about=__doc__, K_LOSS=dict(value=round(float(klt), 3), kind="measured", source=f"MIT dynamometer line 0.04 over our prediction {pred:.4f}"),
         summary=dict(khk_bending_mean_pct=round(100 * np.mean(eb), 1), khk_bending_worst_pct=round(100 * max(eb, key=abs), 1), khk_surface_mean_pct=round(100 * np.mean(eh), 1), khk_surface_worst_pct=round(100 * max(eh, key=abs), 1), khk_mass_worst_pct=round(100 * max(em, key=abs), 1)), rows=rows)
(HERE / "outside.json").write_text(json.dumps(d, indent=1, ensure_ascii=False))
L = ["# Gear model against hardware we did not design", "", "Made by `python analysis/gear/outside.py`. Published numbers carry their page in `outside.json`.", "",
     f"K_LOSS (measured over predicted mesh loss) = {klt:.2f}, set on one point, the MIT dynamometer line. Everything else in the loss rows is then a check.", "",
     "| hardware | quantity | published | ours | error | type | note |", "|---|---|---|---|---|---|---|"]
for r in rows:
    L.append(f"| {r['what']} | {r['quantity']} | {'' if r['published'] is None else round(r['published'],3)} {r['unit'] if r['published'] is not None else ''} | {r['ours']} | {'' if r['error_pct'] is None else str(r['error_pct'])+' %'} | {r['type']} | {r['note']} |")
(HERE / "outside.md").write_text("\n".join(L) + "\n")
print(d["K_LOSS"], d["summary"]);
for r in rows: print(r["what"], "|", r["quantity"], "|", r["published"], "|", r["ours"], "|", r["error_pct"])
