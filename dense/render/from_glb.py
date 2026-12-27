"""Turn the first drawing (cad/out/knee.glb) into manifests of the kit.py kind, to try light and materials on.
python dense/render/from_glb.py  ->  build/pictures/first/<group>/manifest.json"""
import json, os, sys
import numpy as np, trimesh
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.path.join(os.path.dirname(__file__), '..', '..', 'build', 'pictures', 'first')
MAT = {'al6082': 'alu_anodised_black', 'al7075': 'alu_turned', 'lamination': 'lamination', 'lcp': 'nomex', 'copper': 'copper_enamel',
       'bearingsteel': 'steel_ground', 'springsteel': 'steel_spring', 'rotorsteel': 'steel_turned', 'magnet': 'magnet_nickel',
       'gearsteel': 'steel_gear', 'carburised': 'steel_gear', 'nitrided': 'steel_gear', 'peek': 'cage_polyamide', 'glass': 'ic_black',
       'fr4': 'pcb_black', 'chip': 'ic_black', 'ceramic': 'ceramic_tan', 'silicone': 'rubber_grey', 'pa66': 'plastic_black',
       'gold': 'gold', 'eptfe': 'plastic_white', 'screw': 'steel_black_oxide', 'flex': 'kapton', 'ptfe': 'rubber_black',
       'wire_r': 'wire_red', 'wire_k': 'wire_black', 'wire_s': 'wire_white'}
WHOLE = ('coil', 'screw', 'planet', 'needles', 'sun', 'pin1', 'pin2', 'magnet', 'dowel', 'board_', 'wire', 'jumper', 'phase', 'star', 'rollers', 'washer', 'bearing_front', 'bearing_rear', 'stator_ins')
def main():
    s = trimesh.load(os.path.join(REPO, 'cad/out/knee.glb'))
    b = s.bounds; k = 1000.0 if (b[1]-b[0]).max() < 1 else 1.0
    group = {}
    j = json.load(open(os.path.join(REPO, 'cad/out/parts.json')))
    for p, d in j.items():
        for n in d['nodes']: group[n] = d['group']
    subs = {}
    for node in s.graph.nodes_geometry:
        if '_cut' in node: continue
        M, g = s.graph[node]; m = s.geometry[g]
        # the file is y up: bring it back to z along the axis
        A = np.array([[1, 0, 0, 0], [0, 0, -1, 0], [0, 1, 0, 0], [0, 0, 0, 1.0]]) if (b[1]-b[0])[1] < (b[1]-b[0])[2]*0.9 else np.eye(4)
        T = A @ M; T[:3, 3] *= k
        subs.setdefault(group.get(node, 'other'), {}).setdefault(g, []).append((node, T, m))
    for sub, d in subs.items():
        o = os.path.join(OUT, sub); os.makedirs(o, exist_ok=True); parts = []
        for g, l in d.items():
            m = l[0][2]; f = g.replace('/', '_') + '.npz'
            np.savez(os.path.join(o, f), V=(np.asarray(m.vertices)*k).astype('f4'), F=np.asarray(m.faces).astype('i4'))
            mat = getattr(m.visual, 'material', None); mn = getattr(mat, 'name', '')
            parts.append(dict(name=l[0][0], mesh=f, material=MAT.get(mn, 'steel_ground'), places=[list(map(float, t.flatten())) for _, t, _ in l],
                              cut='whole' if any(w in l[0][0] for w in WHOLE) else 'yes', explode=[0, 0, 1], layer=0, group=sub))
        json.dump(dict(sub=sub, parts=parts), open(os.path.join(o, 'manifest.json'), 'w'))
        print(sub, len(parts), 'meshes', sum(len(p['places']) for p in parts), 'pieces')
if __name__ == '__main__': main()
