"""Colour, roughness, metal and occlusion for every texel of the atlas, from where it sits on the machine.
Wear goes where use puts it: palms on the shoulders, scuffs and dust at the feet, a film of oil under the
knee's output seal, bright metal on proud edges, dirt in the corners."""
import json, io
from pathlib import Path
import numpy as np, numba as nb
from PIL import Image
from sdf import MAT
from atlas import SHEETS, SIZE
import parts as P
from noise import noise, fbm, step, mix
HERE = Path(__file__).resolve().parent


@nb.njit(cache=True)
def raster(UV, V, N, M, K, S, mat, link, pos, nrm):
    for t in range(len(UV)):
        a, b, c = UV[t, 0] * S - .5, UV[t, 1] * S - .5, UV[t, 2] * S - .5; A = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        if abs(A) < 1e-12: continue
        for y in range(max(0, int(min(a[1], b[1], c[1])) - 1), min(S - 1, int(max(a[1], b[1], c[1])) + 2) + 1):
            for x in range(max(0, int(min(a[0], b[0], c[0])) - 1), min(S - 1, int(max(a[0], b[0], c[0])) + 2) + 1):
                u = ((b[0] - x) * (c[1] - y) - (b[1] - y) * (c[0] - x)) / A; v = ((c[0] - x) * (a[1] - y) - (c[1] - y) * (a[0] - x)) / A; w = 1 - u - v
                inside = u >= 0 and v >= 0 and w >= 0
                if not inside and (mat[y, x] >= 0 or min(u, v, w) < -.6 * 2 / max(1e-6, abs(A)) ** .5): continue
                mat[y, x] = M[t]; link[y, x] = K[t]; uu, vv = min(max(u, 0), 1), min(max(v, 0), 1); ww = 1 - uu - vv
                for i in range(3): pos[y, x, i] = V[t, 0, i] * uu + V[t, 1, i] * vv + V[t, 2, i] * ww; nrm[y, x, i] = N[t, 0, i] * uu + N[t, 1, i] * vv + N[t, 2, i] * ww


def socket(C, R, Mt, sky, x, y, z, nrm, is_, on, crev, edge, fine, mid, big, grain):
    """The place the motor goes, five times closer than the rest: lathe rings, an oily bore, the bright ring where the last motor sat, saw marks on the slice."""
    P3 = np.stack([x, y, z], -1); r = np.sqrt(y ** 2 + z ** 2); nr = (nrm[..., 1] * y + nrm[..., 2] * z) / np.maximum(r, 1e-6); fl = (np.abs(nrm[..., 0]) > .9).astype(float); el = np.degrees(np.arctan2(y, z)); one = np.zeros_like(P3)
    q1 = one.copy(); q1[..., 0] = np.where(fl > 0, r, x + 200); ring = fbm(q1, 1.7, 3); m = is_("machined"); s = m * on("socket", "socket_cut", "hub")
    C = mix(C, C * (.80 + .34 * ring)[..., None], s); R += s * (.26 * (ring - .5) + .05)
    c = is_("cast"); C = mix(C, C * (.98 + .17 * noise(P3, 2.2))[..., None], c); R += c * .12 * (noise(P3, 3.1) - .5)                          # sand
    down = np.clip(-y / 40, 0, 1); bore = s * on("socket", "socket_cut") * (nr < -.5); film = np.clip(bore * (.45 + .4 * down) + s * on("hub") * step(.50, .30, np.abs(r - 9) / 14) * .6, 0, 1) * step(.25, .5, big + .25 * down)
    land = s * on("socket", "socket_cut") * fl * (r > P.LAY["r_gh"]) * (r < P.KNEE_R + .4) * (nrm[..., 0] > 0); hub = s * on("hub") * fl
    sit = np.maximum(land * step(.35, .6, mid + .3 * (r > P.R_THIGH)), hub * (r > 17) * (r < P.LAY["r_flange"]) * step(.35, .6, mid)); C = mix(C, [226, 226, 222], sit * .7); R = R * (1 - sit * .7) + .13 * sit * .7
    fret = (land + hub * (r < P.LAY["r_flange"])) * step(.58, .72, fbm(P3 * [1, 1, 1] + 60, .30, 3)); C = mix(C, [72, 58, 48], fret * .38); R += fret * .22; Mt -= fret * .3         # a little dark fretting where two metals have worked on each other
    C = mix(C, C * np.array([.50, .43, .33]), film); R = R * (1 - film) + film * .11; drip = c * on("socket") * step(-60, -80, el) * step(-120, -100, el) * step(.45, .62, mid) * (x > P.X_LAND); C = mix(C, C * [.5, .44, .36], drip * .8); R = R * (1 - drip * .8) + drip * .8 * .16
    for a in P.SEAT_SCREWS[1::3]: p = P.AHEAD(a, P.R_THIGH, P.X_LAND); d = np.sqrt((y - p[1]) ** 2 + (z - p[2]) ** 2); k = land * step(3.0, 1.9, d + 1.2 * (mid - .5)); C = mix(C, [38, 70, 128], k * .6); R += k * .3; Mt *= 1 - k * .8        # a trace of blue thread lock
    w = is_("sawn"); t = fbm(np.stack([x * .94 + r * .34, one[..., 0], one[..., 0]], -1), 1.5, 3); C = mix(C, C * (.82 + .30 * t)[..., None], w); R += w * .3 * (t - .5); C = mix(C, [120, 112, 98], w * step(.55, .75, fine) * .15)
    b = on("socket", "socket_cut", "hub") * m; e = b * step(.45, .8, edge); C = mix(C, [235, 235, 232], e * .6); R = R - e * .06; sky = np.where(bore + on("hub") * (nrm[..., 0] > 0) > 0, sky * .72, sky)
    return C, np.clip(R, .06, 1), np.clip(Mt, 0, 1), sky


# painted cooling fins: link, axis, centre (the other two coordinates), radius, from, to, pitch
FINS = [("pelvis", 0, (0, 0), 41, 78, 116, 5.2), ("torso", 0, (315, 0), 37.5, 158, 190, 5.2), ("upper_arm", 0, (-215, 0), 31, 14, 27, 4.4)]


def main(W, S, sheet="robot"):
    ORDER = SHEETS[sheet]; close = sheet == "knee"
    D = [dict(np.load(W / f"{n}.npz")) for n in ORDER]; mat = np.full((S, S), -1); link = np.full((S, S), -1); pos = np.zeros((S, S, 3)); nrm = np.zeros((S, S, 3))
    for i, d in enumerate(D): raster(d["UV"], d["V"][d["F"]], d["N"], d["M"].astype(np.int64), np.full(len(d["F"]), i), S, mat, link, pos, nrm)
    k = np.load(W / f"masks_{sheet}.npy").astype(float); k = np.array([np.array(Image.fromarray((k[..., c] * 255).astype(np.uint8)).resize((S, S), Image.BICUBIC)) / 255. for c in range(3)])
    from scipy.ndimage import gaussian_filter as gf
    sky, crev, edge = gf(k[0], .6), gf(k[1], .5), 1 - gf(k[2], .5); base_e = np.median(edge[mat >= 0]); edge = np.clip((edge - base_e) / max(1e-6, np.percentile(edge[mat >= 0], 99) - base_e), 0, 1)
    pal = json.load(open(HERE / "palette.json")); names = list(pal); C = np.zeros((S, S, 3)); R = np.full((S, S), .6); Mt = np.zeros((S, S))
    for i, n in enumerate(names): s = mat == MAT[n]; C[s] = pal[n]["rgb"]; R[s] = pal[n]["rough"]; Mt[s] = pal[n]["metal"]
    is_ = lambda *a: np.isin(mat, [MAT[x] for x in a]).astype(float); on = lambda *a: np.isin(link, [ORDER.index(x) for x in a if x in ORDER]).astype(float)
    x, y, z = pos[..., 0], pos[..., 1], pos[..., 2]; seed = pos + link[..., None] * 731.; big = fbm(seed, .018); mid = fbm(seed, .07); fine = fbm(seed, .45, 2); grain = noise(seed, 1.1); dirt = np.clip((1 - crev) * 1.6, 0, 1)
    # casting: sand grain, faint blotches of the anodising bath, brown dirt in corners, edges rubbed
    s = is_("cast"); C = mix(C, C * (.90 + .20 * big + .16 * (grain - .5) + .06 * (fine - .5))[..., None], s); R += s * (.10 * (grain - .5) + .10 * (mid - .5)); C = mix(C, [92, 78, 60], s * dirt * .55 * (.5 + mid)); e = s * step(.35, .8, edge + .5 * (mid - .5)); C = mix(C, [186, 180, 168], e * .6); R -= e * .16; Mt += e * .25
    # bare aluminium: lathe rings and finger marks
    s = is_("machined", "knee"); rad = np.sqrt((y + on("knee_unit") * 0) ** 2 + z ** 2); R += s * (.10 * (np.sin(rad * 2.2) * .5) * (np.abs(nrm[..., 0]) > .8) + .16 * (mid - .45)); C = mix(C, C * (.94 + .12 * big)[..., None], s); C = mix(C, [96, 88, 74], s * dirt * .45)
    ends = [P.KX(P.LAY["z_cov0"]) - .6, P.KX(P.LAY["z_joint"]), P.KX(P.LAY["z_joint"]) + 6.5, P.KX(P.LAY["z_th1"]) + .4]; s = is_("knee"); t = np.max([np.abs(x - v) < .75 for v in ends], 0) * (rad > P.KNEE_R - 1.5) + ((np.abs(rad - P.KNEE_R + 2.6) < .8) | (np.abs(rad - 15.6) < .5)) * (nrm[..., 0] > .8); t = np.clip(s * np.maximum(t, step(.55, .85, edge + .4 * (mid - .5)) * .8), 0, 1)
    C = mix(C, [200, 200, 196], t); R = R * (1 - t) + t * .2; tip = np.zeros_like(x)
    for a_, r_ in ((96, 27.5), (117, 30.5), (138, 30.5), (158, 27), (232, 24)): c_ = P.AHEAD(a_, r_); tip = np.maximum(tip, step(5.6, 3.6, np.sqrt((y - c_[1]) ** 2 + (z - c_[2]) ** 2) + 1.6 * (mid - .5)))
    tip = tip * s * (nrm[..., 0] > .8); C = mix(C, C * 1.5, tip); R = R - tip * .10
    # enamel: gone on proud edges down to metal through a dark primer line, dull with dust low down, polished where touched
    s = is_("enamel"); C = mix(C, C * (.93 + .14 * big)[..., None], s); R += s * .10 * (mid - .5); C = mix(C, [52, 58, 48], s * dirt * .5)
    chip = edge + .85 * (mid - .5) + .35 * (fine - .5); low = on("shank") * step(-150, -240, y) * .10 + on("thigh") * step(-190, -270, y) * .06; hood = on("head") * step(60, 98, z) * .08; bare = s * step(.60, .68, chip + low + hood); prim = s * step(.52, .60, chip + low + hood) - bare
    C = mix(C, [58, 52, 44], np.clip(prim, 0, 1) * .75); C = mix(C, [178, 172, 160], bare); Mt += bare * .75; R += bare * .10
    # shoulders: many palms have rested here
    xs = np.abs(x); t = s * on("torso") * step(330, 352, y) * step(0, .35, nrm[..., 1]); rr = np.sqrt(((xs - 182) / 46) ** 2 + ((z - 2) / 40) ** 2) + .55 * (big - .5) + .22 * (mid - .5); palm = t * step(1.25, .55, rr); thru = t * step(.66, .50, rr + .25 * (fine - .5))
    C = mix(C, [146, 160, 138], palm * .55 * (1 - thru)); R = R * (1 - palm) + palm * .20; C = mix(C, [70, 62, 50], t * step(.74, .66, rr) * (1 - thru) * .55); C = mix(C, [196, 188, 172], thru); Mt = np.maximum(Mt, thru * .9); R = R * (1 - thru) + thru * .24
    # chest plate: the joint between its two halves
    line = is_("enamel") * on("torso") * (y < 330) * (nrm[..., 2] > 0) * np.clip(1.4 - np.abs(y - 196) / 1.3, 0, 1); C = mix(C, [24, 27, 24], line); sky = sky * (1 - .5 * line); Mt *= 1 - line
    # black anodised: fins, rims worn bright
    s = is_("anodised")
    for l, ax, (c1, c2), r, a, b, pt in FINS:
        xa = np.abs(x); q = np.sqrt((y - c1) ** 2 + (z - c2) ** 2); f = s * on(l) * (np.abs(q - r) < 1.5) * (xa > a) * (xa < b); g = f * np.clip(.5 + .9 * np.sin((xa - a) / pt * 2 * np.pi), 0, 1); C = mix(C, [10, 11, 13], g * .9); sky = sky * (1 - .65 * g); C = mix(C, [92, 95, 100], f * np.clip(-.55 - np.sin((xa - a) / pt * 2 * np.pi), 0, 1) * 1.4)
    e = s * step(.55, .85, edge + .5 * (mid - .5)); C = mix(C, [132, 132, 130], e * .55); R -= e * .1; R += s * .12 * (mid - .5); C = mix(C, [70, 64, 54], s * dirt * .25)
    # rubber: pale with floor dust on the soles, shiny at the fingertips
    s = is_("rubber"); C = mix(C, C * (.85 + .4 * mid)[..., None], s); sole = s * on("foot"); C = mix(C, [128, 118, 102], sole * np.clip(.25 + .8 * step(-56, -70, y) * mid + .5 * (fine - .5), 0, .7)); e = s * step(.4, .8, edge); C = mix(C, [84, 80, 74], e * .5); R -= s * on("hand") * .18
    # dust settles on the feet and climbs the shins, scuffs on the toes
    d_ = on("foot") * (1 - is_("rubber")) * np.clip(step(-20, -58, y) * .55 + step(.3, 1, nrm[..., 1]) * .25, 0, 1) * (.4 + mid); C = mix(C, [152, 141, 122], np.clip(d_, 0, .6)); R += d_ * .15
    sc = on("foot") * is_("cast") * step(92, 128, z) * step(.52, .60, noise(pos * [.25, 1, .06] + 50, 1.2)); C = mix(C, [196, 190, 178], sc * .7); Mt += sc * .3; d2 = on("shank") * is_("cast", "enamel") * step(-230, -340, y) * .35 * mid; C = mix(C, [152, 141, 122], d2)
    # oil: weeps from the output seal, wets the shank's plate and runs down the S
    oil = on("shank") * is_("cast", "machined") * step(30, -20, y) * step(-112, -30, y) * step(.50, .62, fbm(pos * [1, .16, 1], .11, 3)) * step(6, -6, x + 8); oil = np.maximum(oil, on("thigh") * is_("cast", "machined") * step(-372, -392, y) * step(.42, .6, mid)); C = mix(C, C * [.55, .50, .42], oil * .8); R = R * (1 - oil * .85) + oil * .85 * .16
    # webbing: weave; battery and hands: finger grease; cables dull
    s = is_("webbing"); C = mix(C, C * (.78 + .3 * (np.sin(x * 2.4) * np.sin(y * 2.4) > 0))[..., None], s); C = mix(C, [80, 58, 30], s * dirt * .6); s = is_("polymer"); C = mix(C, C * (.88 + .25 * mid)[..., None], s); R += s * .2 * (mid - .5); e = s * step(.45, .85, edge + .4 * (mid - .5)); C = mix(C, [120, 120, 116], e * .4)
    s = is_("steel"); C = mix(C, C * (.8 + .4 * mid)[..., None], s); C = mix(C, [40, 34, 28], s * dirt * .5)
    if close: C, R, Mt, sky = socket(C, R, Mt, sky, x, y, z, nrm, is_, on, crev, edge, fine, mid, big, grain)
    # screws: a dark socket in the head
    for d in D:
        scr = np.flatnonzero(d["S"] >= 0)
        for size in (16, 22):
            for i in np.unique(d["S"][scr]):
                t = np.flatnonzero(d["S"] == i)
                if len(t) != size: continue
                top = t[2 * (6 if size == 16 else 8):]; c = d["UV"][top].reshape(-1, 2).mean(0) * S; r = np.linalg.norm(d["UV"][top].reshape(-1, 2) * S - c, axis=1).max(); Y, X = np.ogrid[:S, :S]; m = np.clip((r * .56 - np.sqrt((X + .5 - c[0]) ** 2 + (Y + .5 - c[1]) ** 2)) + .5, 0, 1); C = mix(C, [14, 13, 12], m * .9); sky = sky * (1 - .8 * m); Mt = Mt * (1 - m); break
    ao = np.clip(.12 + .95 * sky, 0, 1) ** 1.15; C = C * (1 - .28 * (1 - np.clip(sky, 0, 1)))[..., None]; bg = mat < 0
    from scipy.ndimage import distance_transform_edt as edt
    i = edt(bg, return_indices=True)[1]; out = [A[i[0], i[1]] for A in (np.clip(C, 0, 255), ao, np.clip(R, .06, 1), np.clip(Mt, 0, 1))]
    base = Image.fromarray(out[0].astype(np.uint8)); orm = Image.fromarray((np.stack(out[1:], -1) * 255).astype(np.uint8)); base.save(W / f"{sheet}_base.png"); orm.save(W / f"{sheet}_orm.png")
    for n, im, q in (("base", base, 86), ("orm", orm.resize((S // 2, S // 2) if S > 1024 or close else (S, S), Image.LANCZOS), 80)): im.save(W / f"{sheet}_{n}.webp", quality=q, method=6); print(n, im.size, (W / f"{sheet}_{n}.webp").stat().st_size)
