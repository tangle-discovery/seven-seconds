"""The pictures owed every round.
  python dense/render/shots.py NAME [NAME ...] [--px 900] [--spp 64] [--sub a,b] [--threads 2] [--root DIR] [--out x.png] [--crop x0,x1,y0,y1]
writes renders/NAME.png. `python dense/render/shots.py list` prints the names."""
import argparse, json, math, os, subprocess, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import prep
from quick import look, run
REPO = prep.REPO; OUT = os.path.join(REPO, 'renders')
ACT = ['stator_core', 'winding', 'rotor', 'stage_one', 'stage_two', 'output', 'gear_housing', 'motor_housing', 'board', 'wiring']
FIRST = ['motor', 'rotor', 'rear', 'housing', 'gears1', 'gears2', 'output', 'wires']
rot = lambda ax, d: (lambda c, s: np.array({'x': [[1, 0, 0, 0], [0, c, -s, 0], [0, s, c, 0]], 'y': [[c, 0, s, 0], [0, 1, 0, 0], [-s, 0, c, 0]], 'z': [[c, -s, 0, 0], [s, c, 0, 0], [0, 0, 1, 0]]}[ax] + [[0, 0, 0, 1.]]))(math.cos(math.radians(d)), math.sin(math.radians(d)))

# light in units of R (half the size of the thing), in the camera's level frame: x right, y away from the camera, z up
DAY = dict(boxes=[dict(pos=(-3.6, .6, 3.6), w=4.2, h=3.0, power=1.55, col=(.97, .985, 1.0)),                  # the window, high left
                  dict(pos=(.6, 1.6, 5.2), w=4.4, h=1.1, power=.80, col=(1, .975, .94)),                     # ceiling tubes above and behind
                  dict(pos=(4.2, 1.8, 1.5), w=.9, h=3.2, power=.45, col=(1, .95, .88)),                      # a narrow one on the right, for the rims
                  dict(pos=(1.4, -5.0, 2.8), w=2.4, h=1.6, power=.22, col=(1, .97, .93))],                    # bounce from behind the camera
           flags=[dict(pos=(-2.4, -2.9, .9), w=1.2, h=2.4), dict(pos=(3.2, -1.7, 1.2), w=1.3, h=2.4)], room=.8)
# the cables to the thigh and to the ankle hang in the leg; on the bench they are unplugged
BARE = dict(subs=['wiring'], r=41.8, z=64.5, trim=62.5)
ONE_PLUG = dict(BARE, but=lambda n, c: -21 < c[0] < -2.5 and c[1] < -25 and not any(w in n for w in ('clamp', 'ground')))                     # the left plug stays in, with its cable
CABLE = ('wiring/ankle_wire', 'wiring/ankle_sleeve', 'wiring/lacing')
WHOLE = dict(BARE, but=lambda n, c: ONE_PLUG['but'](n, c) or n.startswith(CABLE))                                        # and the cable to the ankle comes out of the hub in its sleeve
# a long strip along the barrel draws the black housing, a large soft box above, a card near the lens looks into the cut
STUDIO = dict(boxes=[dict(pos=(-3.0, .9, 3.9), w=3.6, h=2.4, power=1.35, col=(1, .99, .97)),               # large soft box, high left, a little behind
                     dict(pos=(-2.9, -2.6, .55), aim=(0, 0, .1), w=.42, h=3.2, power=.50, col=(1, .985, .96)), # the long strip along the barrel: one clean bright line
                     dict(pos=(3.3, 2.2, 1.4), w=.60, h=3.6, power=.75, col=(.94, .97, 1.0)),                 # strip behind right, draws the rim
                     dict(pos=(-2.6, 3.4, .9), w=.5, h=2.8, power=.35, col=(1, .97, .93)),                    # strip behind left, low
                     dict(pos=(4.4, -2.0, .8), aim=(0, 0, .1), w=.9, h=2.2, power=.26, col=(1, .74, .46)),    # a warm lamp further off on the right, so black does not go dead
                     dict(pos=(2.6, -4.2, 1.7), aim=(0, 0, .1), w=1.0, h=1.6, power=.20, col=(1, .98, .95))], # small card right of the lens, for the writing
              flags=[dict(pos=(-1.2, -3.4, .9), w=.8, h=2.6), dict(pos=(3.0, -.9, 1.2), w=1.2, h=2.6)], room=.20)
INTO = dict(boxes=[dict(pos=(-3.0, .8, 4.0), w=3.4, h=2.4, power=.95, col=(1, .99, .97)),                  # from above, for the rims and the flange
                   dict(pos=(-1.9, -3.9, 2.0), aim=(0, 0, -.15), w=2.0, h=1.7, power=.62, col=(1, .97, .93)),  # the card left of the lens that looks into the cut: off centre, so the two cut faces differ
                   dict(pos=(.9, -4.0, -.10), aim=(0, 0, -.2), w=2.2, h=.6, power=.34, col=(1, .96, .91)),     # a low one for the rotor web, the magnets and the slots
                   dict(pos=(-1.75, -.55, -.44), aim=(0, 0, -.12), w=1.3, h=.5, power=.085, col=(1, .985, .96)), # lies on the plate left of the picture: what the magnets mirror
                   dict(pos=(3.0, -2.6, .4), aim=(0, 0, 0), w=.5, h=2.4, power=.34, col=(1, .98, .95)),       # a narrow one on the right, for the steel
                   dict(pos=(3.3, 2.4, 1.5), w=.55, h=3.6, power=.60, col=(.94, .97, 1.0)), dict(pos=(-2.9, 3.0, .8), w=.5, h=2.8, power=.35, col=(1, .97, .93))],
            flags=[dict(pos=(1.1, -3.9, 1.6), w=.8, h=1.8)], room=.30)
# a window on the left, a white wall on the right: soft, one direction, the shadow side still open
WINDOW = dict(boxes=[dict(pos=(-6.0, 1.8, 4.0), aim=(0, 0, 0), w=5.0, h=5.0, power=3.4, col=(.93, .97, 1.0), edge=.12),
                     dict(pos=(5.0, -1.0, 3.0), w=4.0, h=4.0, power=.42, col=(1, .95, .88)),
                     dict(pos=(.8, 4.8, 3.6), w=4.4, h=.7, power=.55, col=(1, .96, .90)), dict(pos=(-1.0, -5.0, 3.4), w=2.0, h=1.2, power=.18, col=(1, .98, .95))],
              flags=[dict(pos=(2.6, -2.6, 1.0), w=1.4, h=2.2)], room=.9)
SHOTS = {
 'hero': dict(say='the whole actuator, output side up, one of its two plugs in, the ankle cable out of the hub, the knee bent by 95 degrees', subs='act', bare=WHOLE, bend=95, az=27, el=25, lens=90, at=(-3.5, -4.0, 30.0), width=104.0, fstop=14, focus=(16.0, -36.0, 32.0), light=STUDIO, floor='granite', edge=dict(back=125, turn=14), exposure=.62),
 # the rotor stands 32 degrees further out than the stator, so its magnets show, and so does the inner ring of the output bearing with its rollers; on the other side the cut runs through a slot (copper from end to end) and leaves the planets whole
 'cutaway': dict(say='a third taken out: through a planet, a tooth and a magnet on one side, through a slot on the other, planets whole there', subs='act', bare=BARE, az=149, el=24, lens=90, fill=.99, fstop=36, light=INTO, floor='granite', edge=dict(back=120, turn=-13), exposure=.42,
                 hide=['*/grease_in_pin', '*/grease_pin', '*/insulation_film*'], cut=[('rotor/*', dict(a0=32.14, a1=119.95)), ('output/bearing_inner_ring', dict(a0=30.0, a1=119.95)), ('output/crossed_roller', dict(a0=30.0, a1=119.95)), ('output/roller_*', dict(a0=30.0, a1=119.95)), ('stator_core/*', dict(a0=.05, a1=123.7)), ('winding/*', dict(a0=.05, a1=123.7)), ('motor_housing/*', dict(a0=.05, a1=123.7)), ('*', dict(a0=.05, a1=119.95))],
                 keep=[dict(name=n, angle=120, tol=24) for n in ('stage_*/planet*', 'stage_*/needle*', 'stage_*/pin*', 'stage_*/*planet*', 'stage_*/*washer*')]),
 # daylight from a window, the machine on its own drawing, a steel rule against the barrel with its zero under the left edge: through a 200 mm lens the right edge stands at 78 to 79 (the rule lies nearer than the axis; at 70 mm it read 74)
 'size': dict(say='the machine on its own drawing with a steel rule and a pencil', subs='act', bare=BARE, az=10, el=33, lens=200, at=(-34, -4, 17), width=214, aspect=1.25, fstop=22, focus=(4, -36, 26), light=dict(WINDOW, R=62, at=(0, 0, 30)), floor='granite', exposure=-.02,
              props=[dict(kind='sheet', at=(0, 0), turn=6, foot=(415, 170)), dict(kind='rule', at=(43.5, -44.1), turn=10), dict(kind='pencil', at=(-124, -38), turn=66)]),
}

# the same cut in the dark, seven seconds into the hardest hold: every surface shines by its computed temperature (heat.py), the lamps only just show the shape, in a cold colour so that nobody takes lamp light for warmth
SHOTS['heat'] = dict(SHOTS['cutaway'], say='the cutaway by its own computed temperatures, 7 s into holding 140 N.m dead still', heat=True, aspect=1.6, gain=.07, view='Standard', exposure=0.0, glare=0, film=.35, hide=SHOTS['cutaway']['hide'] + ['winding/*resin*', 'winding/*fillet*', '*/grease*', '*/*_grease'],
                     light=dict(boxes=[dict(b, col=(.42, .66, 1.0)) for b in INTO['boxes']], flags=INTO['flags'], room=.02))


def shot(name, a):
    s = SHOTS[name]; t = time.time(); have = {os.path.basename(os.path.dirname(f)): f for f in prep.manifests(None, a.root)}
    want = a.sub.split(',') if a.sub else (s['subs'] if isinstance(s['subs'], list) else (FIRST if a.root else ACT))
    fs = [have[w] for w in want if w in have]; miss = [w for w in want if w not in have]
    if miss: print('not there yet:', ', '.join(miss))
    if not fs: sys.exit('nothing to show')
    work = a.into or os.path.join(prep.CACHE, 'shot_%s_%d' % (name, os.getpid())); j = prep.build(fs, work, cut=s.get('cut'), explode=s.get('explode'), only=s.get('only'), hide=s.get('hide'), bare=s.get('bare'), keep=s.get('keep'), bend=s.get('bend', 0.0))
    pose = s.get('pose', np.eye(4)); lo, hi = np.full(3, 1e9), np.full(3, -1e9)
    pts = []
    for i in j['inst']:                                                    # true bounds after the pose
        V = np.load(j['meshes'][i['mesh']]['file'])['V']; M = pose @ np.array(i['m']).reshape(4, 4); W = V @ M[:3, :3].T + M[:3, 3]; lo = np.minimum(lo, W.min(0)); hi = np.maximum(hi, W.max(0)); pts.append(W[::max(1, len(W) // 40)])
    pts = np.vstack(pts); w, h = a.px, int(round(a.px / s.get('aspect', 1.0) / 2) * 2)
    at = (pose @ np.array([*s['at'], 1.0]))[:3] if 'at' in s else None; keep = None
    if 'width' in s:                                                       # so many mm across the frame at the point looked at
        e, z = math.radians(s['el']), math.radians(s['az']); d = np.array([math.sin(z) * math.cos(e), -math.cos(z) * math.cos(e), math.sin(e)]); dist = s['width'] * s['lens'] / 36.0; p, c = (at + d * dist).tolist(), at.tolist()
    else: p, c, dist = look(lo, hi, s['az'], s['el'], s['lens'], s['fill'], aspect=w / h, at=at, pts=pts)
    cam = dict(pos=p, target=c, lens=s['lens'], fstop=s.get('fstop', 11), roll=s.get('roll', 0), shift=s.get('shift', (0, 0)))
    if 'focus' in s: cam['focus'] = (pose @ np.array([*s['focus'], 1.0]))[:3].tolist()
    L = dict(s['light']); L.setdefault('at', ((lo + hi) / 2).tolist()); L.setdefault('R', float(np.linalg.norm(hi - lo) / 2)); L['gain'] = s.get('gain', 1.0)
    out = os.path.abspath(a.out) if a.out else os.path.join(OUT, name + '.png'); os.makedirs(os.path.dirname(out), exist_ok=True)
    j.update(pose=np.asarray(pose).tolist(), cam=cam, light=L, ground=dict(z=float(lo[2]) - .01, kind=s.get('floor', 'paper'), rot=s.get('floor_rot', .5), dx=s.get('dx', 0), dy=s.get('dy', 0), edge=s.get('edge')) if s.get('floor', 'paper') else None, shop=s.get('shop'),
             w=w, h=h, spp=a.spp, noise=a.noise, bounces=s.get('bounces', 8), bevel=3, ao=True, threads=a.threads, out=out, glare=s.get('glare', .05), exposure=s.get('exposure', 0.0), look=s.get('look', 'AgX - Medium High Contrast'))
    j['view'] = s.get('view', 'AgX')
    if s.get('heat'): import heat; h = heat.paint(j)
    if s.get('props'): import props; j['ground']['z'] = float(lo[2]) - .13; props.add(j, work, s['props'], j['ground']['z'])
    if a.draft: j.update(draft=1, bevel=0)
    if a.crop: j['crop'] = [float(x) for x in a.crop.split(',')]
    if a.into: json.dump(j, open(os.path.join(work, 'job.json'), 'w')); return                  # only make the job (for a render that already waits in the queue)
    run(j, work)
    if a.px >= 2000 and not a.crop: subprocess.run(['cp', out, out[:-4] + '_raw.png'])                  # the bare picture, should the grain have to change
    film(out, s.get('film', 1.0) * (.6 if a.px >= 2000 else 1.0))
    if s.get('heat') and not a.crop: T = h['T']; heat.scale(out, h, [(h['air'], '25 °C, the air'), (T['rotor'], '%.0f  magnets and gears' % T['rotor']), (T['ends' + 'B'], '%.0f  other two phases' % T['endsB']), (T['ends'], '%.0f  copper, phase V' % T['ends']), (h['limit'], '%.0f  copper\'s limit' % h['limit'])])
    subprocess.run(['rm', '-rf', work]); print('%s: %s in %.0f s, %d pieces' % (name, out, time.time() - t, len(j['inst'])))


def film(path, k):
    """what a camera adds: corners a little darker, a trace of grain, stronger in the dark"""
    from PIL import Image
    im = np.asarray(Image.open(path).convert('RGB')).astype(np.float32) / 255; h, w = im.shape[:2]; y, x = np.mgrid[0:h, 0:w]; r2 = ((x / w - .5) ** 2 + ((y / h - .5) * h / w) ** 2) * 4
    im = im * (1 - .10 * k * np.clip(r2, 0, 2))[..., None]; rg = np.random.default_rng(1); g = rg.normal(size=(h, w, 1)) * .75 + rg.normal(size=(h, w, 3)) * .35
    im = im + g * .010 * k * (.45 + .55 * (1 - im)) ; Image.fromarray((np.clip(im, 0, 1) * 255 + .5).astype(np.uint8)).save(path)


def main():
    a = argparse.ArgumentParser(usage=__doc__); g = a.add_argument
    g('name', nargs='+'); g('--px', type=int, default=900); g('--spp', type=int, default=64); g('--noise', type=float, default=.03); g('--sub'); g('--threads', type=int, default=2); g('--root'); g('--out'); g('--crop'); g('--into'); g('--draft', action='store_true'); a = a.parse_args()
    if a.name == ['list']: print('\n'.join('%-14s %s' % (k, v.get('say', '')) for k, v in SHOTS.items())); return
    for n in a.name: shot(n, a)


if __name__ == '__main__': main()
