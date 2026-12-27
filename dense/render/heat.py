"""The knee by its own computed temperatures. python dense/render/heat.py prints them.
The numbers come from knee/thermal.py: the same stepping as hold_time, stopped after so many seconds, from the warmth after two hours of walking
(page/data/flow.json /heat/start). Nothing here is chosen but the two ends of the scale: the air of the network (black) and the limit of the copper (brightest);
between them lightness goes straight with the temperature.
Sixteen nodes, so sixteen temperatures: what lies between two of them (liners, papers) takes the colour of what it touches."""
import json, math, os, sys
import numpy as np
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
HOT = 1                                                                     # phase V: at the drawn place of the rotor it stands at .97 of the crest, so holding still it is the one that gets hot


def temps(torque=140.0, seconds=7.0, n=700):
    sys.path.insert(0, REPO); from knee import thermal as t
    h = json.load(open(os.path.join(REPO, 'page', 'data', 'flow.json')))['heat']; c = t.columns([t.load()]); T = np.array(h['start'], float)[None]; N = len(h['nodes']); d = np.arange(N); Ta = h['air_C']
    Tm, wm, pg = t.joint_to_loss(c, np.array([torque]), np.array([-0.0])); cu, fe, pg = t.copper20(c, Tm)[:, 0], t.iron(c, wm)[:, 0], pg[:, 0]; q0, q1 = t.heat(c, t.geometry(c), cu, fe, pg, t.STILL); q0, q1 = q0[0], q1[0]; qc = np.zeros(N); qc[t.CU] = q1[t.CU] * t.ALPHA_CU; bc = q1 - 20 * qc; old = None
    for dt in np.diff(np.linspace(0, seconds, n)):
        if old is None or np.abs(T - old).max() > 1: G, Ga, C, g = t.assemble(c, T, Ta, 0.0, 0.0, t.STILL[0]); old = T.copy(); base = -G[0]; base[d, d] += G[0].sum(1) + Ga[0]; b0 = q0 + Ga[0] * Ta
        f = (1 + t.ALPHA_BR * (T[0, 5] - 20)) ** -2.0; A = base.copy(); A[d, d] += C[0] / dt - f * qc; T = np.linalg.solve(A, b0 + f * bc + C[0] / dt * T[0])[None]
    lim = float(c['copper_limit_C'][0]); s = float(t.hold_time(c, torque, start=np.array(h['start'])))
    return dict(T={k: float(v) for k, v in zip(h['nodes'], T[0])}, air=Ta, limit=lim, seconds=seconds, torque=torque, until_limit_s=s, copper_W=float(cu[0]), start=float(max(h['start'])),
                tw=float(c['tooth_w_mm'][0]), ry=float(c['stator_od_mm'][0]) / 2 - float(c['yoke_t_mm'][0]))


def ramp(n=32):
    """black, dark red, orange, yellow, white: lightness L* goes straight from 0 to 96, colour as strong as the screen can. Linear RGB"""
    def rgb(L, C, h):
        a, b = C * math.cos(h), C * math.sin(h); y = (L + 16) / 116; f = lambda t: t ** 3 if t > 6 / 29 else 3 * (6 / 29) ** 2 * (t - 4 / 29); X, Y, Z = .95047 * f(y + a / 500), f(y), 1.08883 * f(y - b / 200)
        return np.array([3.2404542 * X - 1.5371385 * Y - .4985314 * Z, -.9692660 * X + 1.8760108 * Y + .0415560 * Z, .0556434 * X - .2040259 * Y + 1.0572252 * Z])
    out = []
    for t in np.linspace(0, 1, n):
        L, h = 96 * t, math.radians(38 + 62 * max(0, t - .30) / .70); lo, hi = 0.0, 140.0
        for _ in range(30): m = (lo + hi) / 2; q = rgb(L, m, h); lo, hi = (m, hi) if q.min() >= -1e-6 and q.max() <= 1 + 1e-6 else (lo, m)
        out.append(np.clip(rgb(L, lo * .96, h), 0, 1))
    return np.array(out)


LOOSE = {'link_jump_wire': [0, 0, 0, 1, 1, 1, 2, 2, 2] * 2}                   # as dense/sub/winding.py runs() lists them: U, V, W, U, V, W, three wires each


def paint(job, **k):
    """a temperature for every piece of the job: a number, or -1 where the place in the winding decides (coils), -2 in the iron (teeth, yoke)"""
    h = temps(**k); T = h['T']; man = {}; e = [T['endsB'], T['ends'], T['endsB']]
    WHOLE = dict(rotor='rotor', stage_one='stage1', stage_two='gears', output='gears', gear_housing='housing', motor_housing='housing', board='board', wiring='housing')
    for i in job['inst']:
        sub, name = i['name'].rsplit('.', 1)[0].split('/', 1); M = np.array(i['m']).reshape(4, 4); V = np.load(job['meshes'][i['mesh']]['file'])['V']; W = V @ M[:3, :3].T + M[:3, 3]; c = (W.min(0) + W.max(0)) / 2; a = math.degrees(math.atan2(c[1], c[0])) % 360
        if sub not in man: man[sub] = json.load(open(os.path.join(REPO, 'dense', 'out', sub, 'manifest.json')))['parts']
        if sub in WHOLE: t = T[WHOLE[sub]]
        elif sub == 'stator_core': t = -2.0
        else:
            p = man[sub][i['part']]; t = -1.0; job_ = p.get('job', '')
            if name.startswith('star_strip') or name.startswith('star_braze') or name.startswith('star_tape') or name.startswith('star_wire_ends'): t = sum(e) / 3
            elif 'phase ' in job_ and job_.split('phase ')[1][:1] in 'UVW': t = e['UVW'.index(job_.split('phase ')[1][0])]
            elif name in LOOSE: n = [j for j, q in enumerate(man[sub]) if q['name'] == name].index(i['part']); t = e[LOOSE[name][n % 18]]
        if sub == 'board' and name.startswith('bridge_switch') and 118 < a < 174: t = T['switch']     # the four of phase V
        i['temp'] = float(t)
    job['heat'] = dict(h, hot=HOT, z0=14.2, z1=29.7, ramp=ramp().tolist()); return h


def scale(path, h, ticks):
    """the scale, drawn with the same table as the picture: air at the foot, the copper's limit at the head, a mark at each temperature that was computed"""
    from PIL import Image, ImageDraw; from props import font
    im = Image.open(path).convert('RGB'); w, H = im.size; u = H / 1000; x0, x1, y0, y1 = int(w - 246 * u), int(w - 233 * u), int(90 * u), int(530 * u); R = ramp(256); s = np.where(R <= .0031308, 12.92 * R, 1.055 * np.maximum(R, 1e-9) ** (1 / 2.4) - .055)
    d = ImageDraw.Draw(im); f = font(max(9, int(17 * u))); at = lambda t: y1 - (t - h['air']) / (h['limit'] - h['air']) * (y1 - y0)
    for y in range(y0, y1 + 1): d.line([(x0, y), (x1, y)], fill=tuple(int(round(v * 255)) for v in s[int(round((y1 - y) / (y1 - y0) * 255))]))
    d.rectangle([x0 - 1, y0 - 1, x1 + 1, y1 + 1], outline=(92, 94, 98)); last = 1e9
    for t, word in sorted(ticks): y = min(at(t), last - 19 * u); last = y; d.line([(x1 + 2, at(t)), (x1 + 7 * u, at(t)), (x1 + 13 * u, y)], fill=(150, 152, 156), width=max(1, int(1.2 * u))); d.text((x1 + 17 * u, y), word, fill=(206, 207, 210), font=f, anchor='lm')
    im.save(path)


if __name__ == '__main__':
    h = temps(); print(json.dumps({k: (round(v, 2) if isinstance(v, float) else {a: round(b, 1) for a, b in v.items()} if isinstance(v, dict) else v) for k, v in h.items()}, indent=1))
