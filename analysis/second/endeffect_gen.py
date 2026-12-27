"""Writes END-EFFECT.md from endload*.json.  python endeffect_gen.py"""
import json, os
rd = lambda p: json.load(open(p)) if os.path.exists(p) else None
A, X, F = rd('endload.json'), rd('endload_14mm.json'), rd('endload_refined.json')
W = rd('endload_low.json')
rows = sorted([r for r in (W['rows'] if W else []) if r['slot_Jpk_A_mm2']]+A['rows']+(X['rows'] if X else []), key=lambda r: (r['stack_mm'], r['slot_Jpk_A_mm2'])); nl = {r['stack_mm']: r['d_axis_linkage_ratio'] for r in rows if not r['slot_Jpk_A_mm2']}
f = lambda x, n=3: '-' if x is None else f'{x:.{n}f}'
def tab(h, rr): return '\n'.join(['| '+' | '.join(h)+' |', '|'+'---|'*len(h)]+['| '+' | '.join(map(str, r))+' |' for r in rr])
over = lambda r: '-' if r['torque_ratio'] is None else f"{100*(nl[r['stack_mm']]/r['torque_ratio']-1):.0f} %"
pk = {r['stack_mm']: r for r in rows if r['slot_Jpk_A_mm2'] == 90}; md = {r['stack_mm']: r for r in rows if r['slot_Jpk_A_mm2'] == 45}; S = sorted(pk)
s = A['seconds_per_3d_solve']; t = f'''# End effect against saturation: 3-D over 2-D, reference section, no magnet overhang

**Yes, the end effect grows with saturation.** With no current the ratio is {f(nl[S[0]])} to {f(nl[S[-1]])} for {S[0]:g} to {S[-1]:g} mm stacks. At 90 A/mm2 torque falls to {', '.join(f"{f(pk[k]['torque_ratio'])} at {k:g} mm" for k in S)} of the 2-D value.

{tab(['stack', 'slot peak A/mm2', 'phase peak A', 'd-axis flux linkage 3-D/2-D', 'torque 3-D/2-D', 'whole flux linkage 3-D/2-D', '3-D torque from gap stress, Nm', '3-D torque from flux linkage, Nm', '2-D torque, Nm', 'stack lost at the two ends, mm', '2-D reads high by, if kT was fitted at low current'], [[f"{r['stack_mm']:g} mm", f"{r['slot_Jpk_A_mm2']:g}", f(r['I_pk_A'],0), f(r['d_axis_linkage_ratio']), f(r['torque_ratio']), f(r['total_linkage_ratio']), f(r['torque_3d_Nm'],2), f(r['torque_3d_from_linkage_Nm'],2), f(r['torque_2d_Nm'],2), f(r['lost_length_mm'],2), over(r)] for r in rows])}

## How to use it

The ends cost a fixed length, not a fixed percentage: about {f(sum(pk[k]['lost_length_mm'] for k in S)/len(S),2)} mm of stack at 90 A/mm2, {f(sum(md[k]['lost_length_mm'] for k in S)/len(S),2)} mm at 45 A/mm2 and {f(sum((1-nl[k])*k for k in S)/len(S),2)} mm with no current. For this section, take that length off the stack in the 2-D torque. Other sections will have their own length.

The two 3-D torque columns are independent routes (stress in the gap, and 1.5 x pole pairs x d-axis linkage x current). The second carries a residue of position ripple from averaging only three positions.

## Does it explain the 9 to 20 % gap?

The size fits: the last column runs from {over(pk[S[-1]])} at {S[-1]:g} mm to {over(pk[S[0]])} at {S[0]:g} mm at 90 A/mm2, and from {over(md[S[-1]])} to {over(md[S[0]])} at 45 A/mm2. I have not solved any of the seven published motors, so this does not show the end effect is the whole cause.@@LOW@@ A test you can make with your own numbers: if the end effect is the cause, the gap should shrink with stack length roughly as (lost length) / stack, and vanish as current goes to zero. A gap that does not fall from the 4 mm to the 23 mm motor points at something else, such as magnet temperature, the current definition or the way the makers define peak torque. The NO20 curve beyond its last point is a weak suspect: moving its saturation by 0.04 T either way moves 2-D peak torque here by about 1 % (check_steel.json).

'''
low = [r for r in rows if r['slot_Jpk_A_mm2'] in (10, 20)]
t = t.replace('@@LOW@@', '' if not low else ' It starts early: at 12 mm the ends already cost '+' and '.join(f"{f(r['lost_length_mm'],2)} mm at {r['slot_Jpk_A_mm2']:g} A/mm2" for r in low)+'.')
if F:
    c, g = ([r for r in F['rows'] if r['mesh'] == k] for k in ('coarse', 'fine'))
    t += f'''## Mesh refinement, {c[0]['stack_mm']:g} mm stack

Smaller elements in the cross-section (by 1.5) and along the stack (by 1.5), one rotor position (0.5 of the sixth under load).

{tab(['slot peak A/mm2', 'torque ratio, coarse', 'torque ratio, fine', 'flux ratio, coarse', 'flux ratio, fine'], [[f"{a['slot_Jpk_A_mm2']:g}", f(a['torque_ratio'],4), f(b['torque_ratio'],4), f(a['d_axis_linkage_ratio'],4), f(b['d_axis_linkage_ratio'],4)] for a, b in zip(c, g)])}

Unknowns: {c[0]['unknowns']} coarse, {g[0]['unknowns']} fine.

'''
else: t += 'The mesh refinement is still running; this page will be updated.\n\n'
t += f'''## Cost

One 3-D solve took {s['wall_median']:.0f} s (median) and {s['wall_max']:.0f} s at most, four at a time on one thread each, on a busy shared host; {s['cpu_median']:.0f} s of that was processor time. A loaded point averages three rotor positions, so three solves.

## Limits

Each ratio divides by an endless machine on the same cross-section mesh with the same formulation. The coil is a plain ring that starts 0.25 mm above the stack and is as wide as half a slot. Rotor iron and magnets are as long as the stack. Laminations pass flux across the stack only through the 3 % insulation gaps. Above 1.8 T of polarisation the NO20 curve is extrapolated. Nothing here is measured.
'''
open('END-EFFECT.md', 'w').write(t)
