"""The same picture as a shot, ray-cast in seconds without Blender: for aiming the camera and seeing what the cut leaves.
python dense/render/preview.py NAME [out.png] [--px 700]     colours are flat, one lamp at the camera"""
import argparse, json, os, sys, types
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(HERE)]
import prep, shots


def cast(j, out):
    from embreex import rtcore_scene as rs
    from embreex.mesh_construction import TriangleMesh
    from PIL import Image
    from lay import MATERIALS
    VV, FF, CC, n = [], [], [], 0; pose = np.array(j['pose'])
    for t in j['inst'] + j.get('props', []):
        d = j['meshes'][t['mesh']]; z = d.setdefault('_z', None) or dict(np.load(d['file'])); d['_z'] = z; M = (np.eye(4) if t['name'].startswith('prop/') else pose) @ np.array(t['m']).reshape(4, 4); V = z['V'] @ M[:3, :3].T + M[:3, 3]
        k = d['material'].replace('_sheet', ''); h = MATERIALS.get(k, (0, '#e8e6e0' if k == 'print_sheet' else '#9a9a98' if k == 'steel_rule' else '#355040'))[1]; c = np.array([int(h[i:i+2], 16) / 255 for i in (1, 3, 5)]) ** 2.0; c = np.where(z['C'][:, None] > 0, c * .35 + .55 * np.maximum(c, .55), c)
        VV.append(V); FF.append(z['F'] + n); CC.append(c); n += len(V)
    V = np.vstack(VV).astype('f4'); F = np.vstack(FF).astype('i4'); C = np.vstack(CC); S = rs.EmbreeScene(); TriangleMesh(S, V[F]); c = j['cam']; w, h = j['w'], j['h']
    o = np.array(c['pos']); f = np.array(c['target']) - o; f /= np.linalg.norm(f); r = np.cross(f, [0, 0, 1]); r /= np.linalg.norm(r); u = np.cross(r, f); a = 18.0 / c['lens']
    X, Y = np.meshgrid((np.arange(w) + .5) / w * 2 - 1, (1 - (np.arange(h) + .5) / h * 2) * h / w); D = f + a * (X[..., None] * r + Y[..., None] * u); D = (D / np.linalg.norm(D, axis=2)[..., None]).reshape(-1, 3).astype('f4'); O = np.broadcast_to(o, D.shape).astype('f4')
    q = S.run(O, D, query='INTERSECT', output=True); hit = q['primID'] >= 0; t = q['primID'][hit]; e = V[F[t]]; N = np.cross(e[:, 1] - e[:, 0], e[:, 2] - e[:, 0]); N /= np.maximum(1e-12, np.linalg.norm(N, axis=1))[:, None]; s = np.abs((N * D[hit]).sum(1)); L = np.array([-.5, 0, .8]) @ np.stack([r, f, u]); l2 = np.abs(N @ (L / np.linalg.norm(L)))
    im = np.full((w * h, 3), .10); im[hit] = C[t] * (.25 + .5 * s + .5 * l2)[:, None]; Image.fromarray((np.clip(im, 0, 1) ** (1 / 2.0) * 255).reshape(h, w, 3).astype('u1')).save(out); print(out)


if __name__ == '__main__':
    if sys.argv[1].endswith('.json'): cast(json.load(open(sys.argv[1])), sys.argv[2]); sys.exit()                 # a job that already lies there
    p = argparse.ArgumentParser(); p.add_argument('name'); p.add_argument('out', nargs='?'); p.add_argument('--px', type=int, default=700); p.add_argument('--sub'); p.add_argument('--root'); a = p.parse_args()
    work = os.path.join(prep.CACHE, 'pre_%s_%d' % (a.name, os.getpid())); os.makedirs(work, exist_ok=True)
    shots.shot(a.name, types.SimpleNamespace(px=a.px, spp=8, noise=.1, sub=a.sub, threads=1, root=a.root, out=None, crop=None, draft=False, into=work, name=a.name)); cast(json.load(open(os.path.join(work, 'job.json'))), a.out or 'pre_%s.png' % a.name)
    import shutil; shutil.rmtree(work)
