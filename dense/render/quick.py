"""A look at one subsystem in under a minute, for the builder at the bench.

  python dense/render/quick.py SUB                      600 px, three quarter view, on a granite plate -> dense/out/SUB/quick.png
  options: --px 900  --spp 24  --cut            take a quarter away (--wedge A0,A1 in degrees: this wedge instead)
           --stay 'crossed_roller*,roller_*'    these stand in the cut, uncut; other parts marked whole go when their middle is in the wedge
           --az 35 --el 28 --zoom 1.0           where the camera stands (degrees) and how close
           --at x,y,z                           look at this point (mm) instead of the middle
           --lay                                lay the axis level, the output end towards you
           --only 'coil*,magnet*'  --hide 'cover*'    parts by name
           --out path.png  --root DIR           DIR with <SUB>/manifest.json when not dense/out
"""
import argparse, json, math, os, subprocess, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import prep


def look(lo, hi, az, el, lens, fill, aspect=1.0, at=None, pts=None):
    """camera that holds the box (or the points) in the frame, az from -y towards +x"""
    c = np.array(at, float) if at is not None else (np.array(lo) + hi) / 2
    a, e = math.radians(az), math.radians(el); d = np.array([math.sin(a) * math.cos(e), -math.cos(a) * math.cos(e), math.sin(e)])
    P = pts if pts is not None else np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]); tan = 18.0 / lens
    r = np.array([math.cos(a), math.sin(a), 0]); u = np.cross(r, -d) * 1.0; u = np.cross(-d, r) * -1 if u[2] < 0 else u
    q = P - c; dist = 0
    for v, t in ((r, tan), (u, tan / aspect)): dist = max(dist, (np.abs(q @ v) / (t * fill) + q @ d).max())
    return (c + d * dist).tolist(), c.tolist(), dist


BENCH = dict(boxes=[dict(pos=(-2.6, -0.9, 3.4), w=3.2, h=2.4, power=1.0, col=(1, .985, .96)),              # big key, high left
                    dict(pos=(3.4, .8, 1.9), w=.8, h=3.4, power=.42, col=(.93, .96, 1.0)),                  # strip on the right
                    dict(pos=(.3, 3.6, 2.6), w=3.6, h=1.0, power=.55, col=(1, 1, 1)),                      # low bank behind, for the rims
                    dict(pos=(-.4, -4.5, 1.6), w=1.4, h=1.0, power=.10, col=(1, .97, .92))],                # weak card by the camera
             flags=[dict(pos=(-3.4, 1.6, .9), w=1.4, h=2.6), dict(pos=(2.3, -2.4, 1.6), w=1.2, h=2.6)], room=.35)


def run(job, work, log=True):
    f = os.path.join(work, 'job.json'); json.dump(job, open(f, 'w'))
    env = dict(os.environ); env.pop('OMP_NUM_THREADS', None)
    sys.path.insert(0, os.path.dirname(HERE)); import slot; slot._held.clear(); slot.take('render')          # one render at a time on this computer (DENSE_RENDER=4 lifts it elsewhere)
    p = subprocess.run(['nice', '-n', str(job.get('nice', 3)), 'blender', '-b', '--factory-startup', '-noaudio', '-P', os.path.join(HERE, 'scene.py'), '--', f], capture_output=True, text=True, env=env)
    slot._held.clear()                                             # give the place back at once: a second picture in the same program would wait for itself
    good = [l for l in p.stdout.splitlines() if 'PICTURE' in l or 'unknown' in l]
    print('\n'.join(good), flush=True)
    if not any('PICTURE' in l for l in good): print(p.stdout[-3000:], p.stderr[-3000:]); sys.exit(1)


def main():
    a = argparse.ArgumentParser(usage=__doc__); g = a.add_argument
    g('sub'); g('--px', type=int, default=600); g('--spp', type=int, default=12); g('--cut', action='store_true'); g('--az', type=float, default=35); g('--el', type=float, default=30)
    g('--zoom', type=float, default=1.0); g('--at'); g('--lay', action='store_true'); g('--wedge'); g('--stay'); g('--only'); g('--hide'); g('--out'); g('--root'); g('--threads', type=int, default=2); g('--noise', type=float, default=.08); g('--bevel', type=int, default=1); g('--fstop', type=float, default=22)
    a = a.parse_args(); t = time.time(); a.px = min(a.px, 1000); cap = max(6, int(6.5e6 / a.px ** 2))
    if a.spp > cap: print('  (one render place for seventeen: --spp held to %d at %d px)' % (cap, a.px)); a.spp = cap
    subs = a.sub.split(',')
    fs = prep.manifests(subs, a.root)
    if not fs: sys.exit('no manifest for %s under %s' % (a.sub, a.root or 'dense/out'))
    work = os.path.join(prep.CACHE, 'quick_%s_%d' % (a.sub.replace(',', '_'), os.getpid())); pat = lambda s: ['*/' + x if '/' not in x else x for x in s.split(',')] if s else None
    j = prep.build(fs, work, cut=[(q, None) for q in pat(a.stay) or []] + [('*', dict(zip(('a0', 'a1'), [float(x) for x in a.wedge.split(',')])) if a.wedge else dict(a0=-100 + a.az, a1=-10 + a.az))] if a.cut or a.wedge else None, only=pat(a.only), hide=pat(a.hide))
    if not j['inst']: sys.exit('nothing to show')
    lo, hi = np.array(j['lo']), np.array(j['hi']); pose = np.eye(4)
    if a.lay:                                                       # z of the machine points to the camera's left front
        pose[:3, :3] = np.array([[0, -1, 0], [0, 0, -1], [1, 0, 0]], float) if False else np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]], float)
        C = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]) @ pose[:3, :3].T; lo, hi = C.min(0), C.max(0)
    at = [float(x) for x in a.at.split(',')] if a.at else None
    if at and a.lay: at = (pose[:3, :3] @ np.array(at)).tolist()
    p, c, dist = look(lo, hi, a.az, a.el, 90, 1.02 * a.zoom, at=at); R = max(np.linalg.norm(hi - lo) / 2, 1.0)
    out = os.path.abspath(a.out) if a.out else os.path.join(os.path.dirname(fs[0]), 'quick.png')
    j.update(pose=pose.tolist(), cam=dict(pos=p, target=c, lens=90, fstop=a.fstop), ground=dict(z=float(lo[2]) - .01), light=dict(at=((lo + hi) / 2).tolist(), R=float(R), **BENCH),
             w=a.px, h=a.px, spp=a.spp, noise=a.noise, bounces=5, bevel=a.bevel, ao=False, threads=a.threads, out=out, prefilter='FAST', dn='BALANCED', minspp=4)
    run(j, work); subprocess.run(['rm', '-rf', work]); print('%s in %.0f s' % (out, time.time() - t))


if __name__ == '__main__': main()
