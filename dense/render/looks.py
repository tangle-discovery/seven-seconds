"""Writes LOOKS.md from the tables in materials.py, for the page's shader. python dense/render/looks.py"""
import os, sys, types
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(HERE)]
sys.modules.setdefault('bpy', types.ModuleType('bpy')); import materials as M
from lay import MATERIALS
srgb = lambda c: '#' + ''.join('%02x' % round(255 * (12.92 * x if x <= .0031308 else 1.055 * x ** (1 / 2.4) - .055)) for x in (min(1, max(0, v)) for v in c))
KIND = dict(machined='turn', ground='ground', gear='ground', cutmill='line', stack='stack', weave='weave', twill='twill', braid='braid', plain='-')
def row(k, p): return '| %s | %s | %g | %g | %g | %s %g | %g | %s | %g / %g | %s |' % (k, srgb(p['base']), p['metal'], p['rough'], p['aniso'], KIND[p['finish']], p['pitch'] if p['finish'] != 'plain' else 0, p['slope'] if p['finish'] != 'plain' else 0, '%g @ %g' % (p['grain'], p['grain_mm']) if p['grain'] else '-', p['coat'], p['coat_rough'], srgb(p['edge_col']) + ' %g' % p['edge'] if p['edge'] and 'edge_col' in p else '-')
head = '| key | base (sRGB) | metal | rough | aniso | marks, pitch mm | slope | grain @ mm | coat / its rough | worn edge |\n|---|---|---|---|---|---|---|---|---|---|\n'
def main():
    a = {k: dict(M.D, **M.T[k]) for k in sorted(M.T) if k in MATERIALS or k == 'lamination_sheet'}; miss = sorted(set(MATERIALS) - set(M.T))
    cut = '\n'.join(row(k, dict(M.cut_look(k, a[k]))) for k in ('alu_machined', 'cast_alu', 'steel_gear', 'steel_ground', 'steel_turned', 'magnet_nickel', 'copper_enamel', 'brass', 'lamination_sheet'))
    open(os.path.join(HERE, 'LOOKS.md'), 'w').write('''# Looks: the numbers behind the photographs, for the page's shader

Written by `python dense/render/looks.py` from `materials.py`. Do not edit here.
1. Base is sRGB. With metal 1 it is the colour of the reflection, with metal 0 the colour of the body.
2. `turn`: marks run round the axis the part was turned about, elsewhere (flats, pockets) as arcs of a 10 mm end mill. `ground`: round on turned bodies, straight along the tooth on flanks. `line`: straight across a cut face.
3. Slope is how far the marks tilt the normal (0.05 = 3 degrees), across the marks. Do not use a height map: tilt the normal by slope x (noise of position / pitch).
4. Stretch the highlight across the marks (aniso), so a flat turned face shows the bow tie of two bright fans.
5. Break every edge by 0.1 to 0.25 mm in the normal and mix in the worn edge colour there.
6. Vary roughness by plus or minus 0.05 in patches of 3 mm. Never one flat value.
7. Black flags and long lamps make the metal: bright bands need dark bands beside them. Keep the room at a third of the lamps or less.
8. Grease and oil are clear and amber: transmission 0.92, dark where thick (absorbs to %s, 0.9 per mm), rough 0.10.
9. Copper wire: red brown varnish patches (%s) over the enamel, about half the area.
10. Cut faces have their own table: they are polished like a show model.

%s%s

## Cut faces

%s%s

## How the pictures are lit (for whoever makes the next one, so that they match)

1. Take a light set from shots.py as it stands: STUDIO for the whole machine, INTO for anything cut open, WINDOW for the machine on paper. Places are in units of R, half the size of the thing, seen from the camera; for a close-up give `light=dict(INTO, at=<middle of the machine>, R=62)`, so that the lamps keep their true size and only the camera comes near. A lamp that shrinks with the picture makes metal look like a toy.
2. Metal is what it mirrors. One long narrow lamp along the barrel, a black cloth right beside it, a dim room (.20 to .30). One bright line with a sharp dark neighbour says metal; an even grey says plastic.
3. The highlight must run across the tool marks: Anisotropic Rotation .25 with the tangent along the marks. All pictures made before 06:41Z on 24 December had it along them and look flat; make them again and change nothing else.
4. Two colours of light: the main lamps nearly white, one weak lamp far right at (1, .74, .46), the rim lamps slightly blue. Steel stays cold, aluminium warm, black anodise does not go dead.
5. The two faces of a cut must differ in brightness, so the card that looks into the cut stands left of the lens, not at it. A cut wants f/36, a whole machine f/14 with the focus on the lettering.
6. Magnets are mirrors standing upright: they show what lies on the plate before them. A small lamp lying there makes them silver, but at power .16 two of them went white and at .107 a small patch stayed; the big picture has .085.
7. Cut metal is darker than you think: gear steel .30, ground steel .45, aluminium .65, with a thin bright line only where there is a hard skin or a plating. White cut faces look like plaster.
8. View AgX Medium High Contrast, exposure 0 to .6; look at the brightest 0.1 per cent: if a face larger than a rivet is above 243 of 255, take that one lamp down by a third, never the exposure.
9. Leave out what only makes sense in the leg (`bare=BARE`), hide the grease inside pins, keep planets on the edge of a cut whole (`keep=`). Give `prep.build` the angle (`bend=`) and it turns gears, rotor and wires in their true ratio; do not turn meshes yourself.
10. 24 samples at 760 px for a look, 48 at 2400 px for the last one; the denoiser gets colour and normal as well and does the rest. Look at a crop first: `--px 2400 --crop x0,x1,y0,y1`.
11. A long lens (200 mm) for anything with a rule in it: at 70 mm a rule before the 80 mm barrel reads 74.
''' % (srgb(M.T['grease']['thick']), srgb(M.T['copper_enamel']['varnish']), head, '\n'.join(row(k, p) for k, p in a.items()), head, cut))
    print('LOOKS.md', len(a), 'keys', 'missing: ' + ', '.join(miss) if miss else '')
if __name__ == '__main__': main()
