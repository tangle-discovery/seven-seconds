"""Things everyone knows the size of, laid beside the machine: its own drawing on an A2 sheet, a steel rule, a pencil. Built here in millimetres, coloured by materials.py.
add(job, work, what, z0): what = [{'kind': 'sheet' | 'rule' | 'pencil', 'at': (x, y), 'turn': degrees, ...}], z0 is the floor; returns the height on which the machine stands"""
import json, math, os, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [p for p in (HERE, os.path.dirname(HERE)) if p not in sys.path]
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
FONT = 'Inter.ttc'


def font(px):
    from PIL import ImageFont
    for f in (FONT, 'DejaVuSans.ttf'):
        try: return ImageFont.truetype(f, px)
        except OSError: pass
    return ImageFont.load_default()


def smooth(rg, n, cells):
    """soft noise 0..1 on n x n, periodic"""
    from scipy.ndimage import zoom
    a = rg.random((cells, cells)); a = np.pad(a, 2, mode='wrap'); b = zoom(a, n / cells, order=3); k = int(2 * n / cells); return np.clip(b[k:k + n, k:k + n], 0, 1)


def print_sheet(work, svg, k=12, fold=354):
    """the drawing as printed, with the ring of a cup, two drops and a pencilled tick; k pixels per mm"""
    from PIL import Image, ImageDraw
    png = os.path.join(work, 'sheet.png'); subprocess.run(['rsvg-convert', '-w', str(594 * k), svg, '-o', png], check=True); im = np.asarray(Image.open(png).convert('RGB')).astype(np.float32) / 255; rg = np.random.default_rng(4)
    ink = im * .90 + .10 * im.mean(2, keepdims=True); h, w = im.shape[:2]                                                        # a plotter's black is not quite black
    ink = np.maximum(ink, .10)
    def stain(cx, cy, r, wd, dark, gap=0.0):
        s = int((r + 8) * k); x0, y0 = int(cx * k) - s, int(cy * k) - s; y, x = np.mgrid[0:2 * s, 0:2 * s]; x = (x - s) / k; y = (y - s) / k; a = np.arctan2(y, x); q = np.hypot(x, y)
        wob = .5 * np.sin(a * 2 + .7) + .3 * np.sin(a * 5 + 2) + .2 * np.sin(a * 11); d = q - r - wob * .5; w_ = wd * (.75 + .45 * np.sin(a + 1.1) + .2 * np.sin(a * 3)); n = smooth(rg, 2 * s, 40)
        ring = np.clip(1 - np.abs(d) / w_, 0, 1) ** .5 * .55 + np.exp(-((d - w_ * .85) / .22) ** 2) * .9 + np.exp(-((d + w_ * .85) / .18) ** 2) * .5; ring *= .35 + .9 * n
        ring *= np.clip((np.cos(a - gap) + .93) * 3, 0, 1); ring = np.clip(ring * dark, 0, 1)[..., None]; X0, Y0, X1, Y1 = max(0, x0), max(0, y0), min(w, x0 + 2 * s), min(h, y0 + 2 * s)
        if X1 > X0 and Y1 > Y0: p = ring[Y0 - y0:Y1 - y0, X0 - x0:X1 - x0]; ink[Y0:Y1, X0:X1] *= 1 - p * (1 - np.array([.62, .42, .24]))
    stain(298, 322, 39, 1.6, 1.0, 2.0); stain(318, 334, 38.6, .9, .45, -1.0)
    for x, y, r in ((352, 292, 1.6), (357, 299, .8), (262, 360, 1.1)): stain(x, y, r, r * .8, .7, 0)
    x0 = int((fold - 1.2) * k); n = int(2.4 * k); u = (np.arange(n) / k - 1.2)[None, :]; q = np.exp(-(u / .22) ** 2) * (.25 + .75 * np.clip((np.interp(np.arange(h), np.linspace(0, h, 700), rg.random(700))[:, None] - .3) * 2.2, 0, 1))                                      # along the fold the ink has cracked off
    ink[:, x0:x0 + n] += ((.93 - ink[:, x0:x0 + n]) * np.clip(q, 0, 1)[..., None] * .8).astype(np.float32); Image.fromarray((np.clip(ink, 0, 1) * 255).astype(np.uint8)).save(png); return png


def print_rule(work, L=150, W=19, k=40, end=14):
    """a hard steel rule: millimetres on the lower edge, half millimetres above the first 50, figures every ten. White = etched black"""
    from PIL import Image, ImageDraw
    m = 4; im = Image.new('L', (int((L + m + end) * k), W * k), 0); d = ImageDraw.Draw(im); f = font(int(3.1 * k)); g = font(int(1.7 * k)); lw = int(.13 * k)
    line = lambda x, y0, y1, w=lw: d.rectangle([x * k + m * k - w / 2, y0 * k, x * k + m * k + w / 2, y1 * k], fill=255)
    for i in range(L + 1):
        n = 5.6 if i % 10 == 0 else 4.3 if i % 5 == 0 else 3.0; line(i, W - n, W)
        if i % 10 == 0 and i: t = str(i // 10); b = d.textbbox((0, 0), t, font=f); d.text((i * k + m * k - b[2] - .35 * k, (W - 9.4) * k), t, fill=255, font=f)
    for i in range(2 * L + 1):
        n = 4.6 if i % 10 == 0 else 3.4 if i % 2 == 0 else 2.2; line(i / 2, 0, n)
        if i % 20 == 0 and i: t = str(i // 2); b = d.textbbox((0, 0), t, font=g); d.text((i / 2 * k + m * k - b[2] - .3 * k, 4.6 * k), t, fill=255, font=g)
    p = os.path.join(work, 'rule.png'); im.save(p); return p


def add(job, work, what, z0):
    from kit import CrossSection, rect, slab, rev, cyl, Manifold, poly, around, move, less
    top = z0; j = job; job.setdefault('images', {})
    def put(name, V, F, mat, M, seed=.5):
        f = os.path.join(work, 'prop_%s.npz' % name); np.savez(f, V=np.asarray(V, 'f4'), F=np.asarray(F, 'i4'), C=np.zeros(len(F), 'u1')); j['meshes'].append(dict(file=f, material=mat, lathe=0.0, axis=[0, 0, 1], org=[0, 0, 0], name=name))
        j['props'].append(dict(mesh=len(j['meshes']) - 1, m=np.asarray(M).flatten().tolist(), name='prop/' + name, seed=seed))
    def man(name, s, mat, M): m = s.to_mesh(); put(name, np.asarray(m.vert_properties)[:, :3], np.asarray(m.tri_verts), mat, M)
    def place(p, z, tilt=np.eye(4)): c, s = math.cos(math.radians(p.get('turn', 0))), math.sin(math.radians(p.get('turn', 0))); M = np.array([[c, -s, 0, p['at'][0]], [s, c, 0, p['at'][1]], [0, 0, 1, z], [0, 0, 0, 1.0]]); return M @ tilt
    job['props'] = []
    for p in sorted(what, key=lambda p: p['kind'] != 'sheet'):
        if p['kind'] == 'sheet':                                            # A2, folded once and opened again: the fold stands up a little, a corner curls
            nx, ny = 298, 211; x, y = np.meshgrid(np.linspace(0, 594, nx), np.linspace(0, 420, ny)); fold = lambda t, a: np.exp(-np.abs(t - a) / 13.0)
            fx, fy = p.get('foot', (300, 210)); far = np.clip((np.hypot(x - fx, y - fy) - 41) / 45, 0, 1)        # the machine presses it flat
            t = math.radians(p.get('turn', 0))
            for o in what:                                                  # and so do the things that lie on it
                if o['kind'] == 'sheet': continue
                L = (75, 0) if o['kind'] == 'rule' else (0, 0); L2 = -75 if o['kind'] == 'rule' else o.get('length', 148); b = math.radians(o.get('turn', 0)); e = []
                for r in (L[0], L2): wx, wy = o['at'][0] + r * math.cos(b) - p['at'][0], o['at'][1] + r * math.sin(b) - p['at'][1]; e.append((wx * math.cos(t) + wy * math.sin(t) + fx, fy - (-wx * math.sin(t) + wy * math.cos(t))))
                (ax, ay), (bx, by) = e; u = np.clip(((x - ax) * (bx - ax) + (y - ay) * (by - ay)) / ((bx - ax) ** 2 + (by - ay) ** 2), 0, 1); far = np.minimum(far, np.clip((np.hypot(x - ax - u * (bx - ax), y - ay - u * (by - ay)) - 13) / 30, 0, 1))
            z = (p.get('rise', 3.0) * fold(x, p.get('fold', 354)) + .5 * np.sin(x / 71 + 1) * np.sin(y / 57 + 2) + .5) * far; q = np.clip((x + y * .9 - 850) / 120, 0, 1); z = z + 16 * q ** 2 + .12
            V = np.stack([x, 420 - y, z], 2).reshape(-1, 3); i = np.arange(nx * ny).reshape(ny, nx); a, b, c, d = i[:-1, :-1].ravel(), i[:-1, 1:].ravel(), i[1:, 1:].ravel(), i[1:, :-1].ravel(); F = np.vstack([np.stack([a, d, c], 1), np.stack([a, c, b], 1)])
            V[:, 0] -= fx; V[:, 1] -= 420 - fy; put('sheet', V, F, 'print_sheet', place(p, z0)); job['images']['sheet'] = dict(file=print_sheet(work, os.path.join(REPO, p.get('svg', 'cad/drawings/01_assembly.svg')), fold=p.get('fold', 354)), x0=-fx, y0=-(420 - fy), w=594, h=420); top = z0 + .12
        if p['kind'] == 'rule':
            L, W = 150, 19; s = slab(rect(L + 18, W, 1.2, 8), 0, .9, .08).translate([5, 0, 0]) - cyl(2.6, -1, 2, x=L / 2 + 8.0, y=0); man('rule', s, 'steel_rule', place(p, p.get('z', z0 + .13)) @ tilted(p)); job['images']['rule'] = dict(file=print_rule(work), x0=-L / 2 - 4, y0=-W / 2, w=L + 18, h=W)
        if p['kind'] == 'pencil':
            hexa = lambda af: poly([(af / 2 / math.cos(math.pi / 6) * math.cos(a), af / 2 / math.cos(math.pi / 6) * math.sin(a)) for a in around(6)]).offset(-.5).offset(.5); L = p.get('length', 148); C = rev([(0, 0), (.16, 0), (.25, .4), (5.0, 25.5), (5.0, L), (0, L)], 96)
            R = np.array([[0, 0, 1, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1.0]]); M = place(p, p.get('z', z0 + .13) + 3.45) @ R
            man('lead', cyl(1.1, 0, L) ^ C, 'graphite', M); man('wood', (less(hexa(6.7).extrude(L), cyl(1.1, -1, L + 1))) ^ C, 'cedar', M); man('lacquer', less(hexa(6.9).extrude(L - .4), hexa(6.7).extrude(L)) ^ C, 'pencil_lacquer', M)
    return top


def tilted(p):
    a = math.radians(p.get('tip', 0)); c, s = math.cos(a), math.sin(a); return np.array([[c, 0, s, 0], [0, 1, 0, 0], [-s, 0, c, 0], [0, 0, 0, 1.0]])
