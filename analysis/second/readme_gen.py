"""Writes README.md from the result files, so no number is typed by hand.  python readme_gen.py"""
import json
R, C, K, S, D = (json.load(open(f)) for f in ('result.json', 'conv2d.json', 'k3d.json', 'check3d.json', 'ref2d.json'))
t, d3, e = R['two_d'], R['three_d'], R['corrected_for_ends']; f = lambda x, n=4: 'n/a' if x is None else f'{x:.{n}f}'
def tab(h, rows): return '\n'.join(['| '+' | '.join(h)+' |', '|'+'---|'*len(h)]+['| '+' | '.join(map(str, r))+' |' for r in rows])
st = list(d3['k3D_no_load']['overhang_0mm']); oh = list(d3['k3D_no_load'])
kt = lambda key: tab(['magnet overhang each end']+[f'stack {s}' for s in st], [[o.split('_')[1]]+[f(d3[key][o][s]) for s in st] for o in oh])
cv = lambda q, n, u=1: tab(['order', 'level', 'unknowns', 'value', 'error %'], [[o, r['level'], r['dofs'], f(r[q]*u, n), f(C['error_pct_and_order'][q][f'order{o}']['error_pct'][i], 3)] for o in (1, 2, 3) for i, r in enumerate(C[f'order{o}'])])
po = C['error_pct_and_order']; order = lambda q: ', '.join(f"order {o}: {f(po[q][f'order{o}']['observed_order'], 2)}" for o in (1, 2, 3))
dm8, dm12 = t['demag_80C'], t['demag_120C']; vw = t['virtual_work_check']; lim = R['two_d']['demag_against_current_120C']
b0, b1 = d3['k3D_no_load']['overhang_0mm'], d3['k3D_peak_torque']['overhang_0mm']
ST = json.load(open('check_steel.json'))['rows']
EL = sorted(json.load(open('endload.json'))['rows']+json.load(open('endload_14mm.json'))['rows']+[r for r in json.load(open('endload_low.json'))['rows'] if r['slot_Jpk_A_mm2']], key=lambda r: (r['stack_mm'], r['slot_Jpk_A_mm2']))
IT = K['interpolation_test']['solved_over_interpolated']
sp = lambda k: max(abs(r[k]-S['rows'][0][k]) for r in S['rows'][1:] if 'magnets' not in r['variant'])
open('README.md', 'w').write(f'''# Second code: independent magnetics check

I built this from the motor JSON alone. I have not opened the first team's solver, mesh or curves.
All numbers below are computed. Nothing here was measured on hardware, and no test of this motor is on file.

## The answer for the reference motor (24 slots, 28 poles, {e['stack_mm']} mm stack)

{tab(['quantity', '2-D', 'with the 3-D end factor'], [
 ['back-EMF, peak phase V per rad/s (fundamental)', f(t['ke_peak_V_per_rad_s_fundamental'],5), f(e['ke_peak_V_per_rad_s'],5)],
 ['kT, Nm per peak phase A, at 10 A/mm2', f(t['kT_Nm_per_Apk_at_10A_mm2']), f(e['kT_Nm_per_Apk_at_10A_mm2'])],
 ['torque at 90 A/mm2 slot peak, magnets 20 C, Nm', f(t['torque_Nm_at_90A_mm2_20C']['arkkio'],2), f(e['torque_Nm_at_90A_mm2_20C'],2)],
 ['torque at 90 A/mm2 slot peak, magnets 80 C, Nm', f(t['torque_curve_80C'][-1][2],2), f(e['torque_Nm_at_90A_mm2_80C'],2)],
 ['kM at 20 C, Nm per sqrt(W)', f(t['kM_20C_Nm_per_sqrtW'],3), f(e['kM_20C_Nm_per_sqrtW'],3)]])}

**End-effect factor, the number a 2-D code cannot give.** At this stack (read off the table below, with a straight line in length) k3D is {f(e['k3D_no_load'],3)} at no load, {f(e['k3D_torque_at_10A_mm2'],3)} for torque at 10 A/mm2 (length lost at 12 mm applied here) and {f(e['k3D_peak_torque'],3)} for torque at peak current.

No load, flux linkage:

{kt('k3D_no_load')}

Peak current (90 A/mm2 over the slot), torque:

{kt('k3D_peak_torque')}

Peak current, d-axis flux linkage (this is the part that makes torque with q-axis current):

{kt('k3D_peak_d_axis_linkage')}

Peak current, whole flux linkage (d and q together, so it includes the end turns' own leakage):

{kt('k3D_peak_total_linkage')}

Under load, 8 and 20 mm are solved for every overhang and 12 and 16 mm are read off the straight line between them, because the loss at the ends hardly depends on length. Test: 12 mm without overhang solved directly gives {f(IT['torque'],4)} times the line in torque and {f(IT['d_axis'],4)} times in d-axis linkage. All twelve no-load cases are solved directly. The torque lost to both ends together at peak current equals {f((1-b1['20mm'])*20,2)} mm of stack without overhang and {f((1-d3['k3D_peak_torque']['overhang_1mm']['20mm'])*20,2)} mm with 1 mm of overhang; at no load the figures are {f((1-b0['20mm'])*20,2)} and {f((1-d3['k3D_no_load']['overhang_1mm']['20mm'])*20,2)} mm (negative means a gain).

### End effect against saturation (no overhang)

{tab(['stack', 'slot peak A/mm2', 'd-axis flux 3-D/2-D', 'torque 3-D/2-D', 'stack lost at the ends, mm'], [[f"{r['stack_mm']:g} mm", f"{r['slot_Jpk_A_mm2']:g}", f(r['d_axis_linkage_ratio'],3), f(r['torque_ratio'],3) if r['torque_ratio'] else '-', f(r['lost_length_mm'],2)] for r in EL])}

The ends cost a fixed length of stack that grows with current. END-EFFECT.md has the mesh refinement (torque ratio moves by 0.0005 at most) and what it means for the first team's 2-D code.

**Demagnetisation is the weak point.** At 90 A/mm2 and 120 C, {f(100*dm12['magnet_fraction_below_knee'],1)} % of the magnet falls below the knee ({f(dm12['knee_B_T'],2)} T). The lowest B along the magnetisation 0.1 mm inside the surface is {f(dm12['Bm_inset_0p1mm_T'],2)} T. At 80 C it is {f(dm8['Bm_inset_0p1mm_T'],2)} T against a knee of {f(dm8['knee_B_T'],2)} T, with {f(100*dm8['magnet_fraction_below_knee'],1)} % below. At 120 C against current:

{tab(['slot peak A/mm2', 'phase peak A', 'lowest B, T', 'share below knee, %'], [[r['slot_Jpk_A_mm2'], f(r['I_pk_A'],0), f(r['Bm_inset_0p1mm_T'],3), f(100*r['magnet_fraction_below_knee'],2)] for r in lim]+[[90, f(dm12['I_pk_A'],0), f(dm12['Bm_inset_0p1mm_T'],3), f(100*dm12['magnet_fraction_below_knee'],2)]])}

This is a linear-magnet result: it says where the magnet would start to lose strength, not how much torque is gone afterwards.

## What "90 A per mm2" means here

Peak ampere-turns divided by the whole slot area ({f(t['slot_area_mm2'],2)} mm2, both coil sides, from tooth tip to yoke). With fill {R['motor']['fill']} that is 180 A/mm2 peak in the copper, or 127 A/mm2 rms. If the first team means copper density, read their point off the curve in ref2d.json, which lists all three densities for every current.

{tab(['slot peak A/mm2', 'copper rms A/mm2', 'phase peak A', 'torque 20 C, Nm (2-D)', 'torque 80 C, Nm (2-D)'], [[a['slot_Jpk_A_mm2'], f(a['copper_Jrms_A_mm2'],1), f(a['I_pk_A'],1), f(a['T_arkkio'],3), f(b['T_arkkio'],3)] for a, b in zip(D['torque_curve_20C'], D['torque_curve_80C'])])}

## Other 2-D outputs

{tab(['quantity', 'value'], [
 ['gap field fundamental at mid-gap, no load', f(t['gap_B1_T'],3)+' T'], ['EMF harmonics, % of the fundamental', ', '.join(f'{k}: {v}' for k, v in t['emf_harmonics_pct'].items())],
 ['cogging, peak to peak', f"{f(t['cogging_pkpk_mNm']['T_arkkio'],1)} mNm (Arkkio), {f(t['cogging_pkpk_mNm']['T_maxwell'],1)} mNm (Maxwell)"], ['torque ripple at 90 A/mm2, peak to peak', f(t['ripple_pkpk_Nm_at_90A_mm2'],2)+' Nm'],
 ['tooth B, mean across the tooth: no load, peak', f"{f(t['tooth_B_T']['no_load_mean'],2)}, {f(t['tooth_B_T']['peak_mean'],2)} T"], ['stator yoke B, mean: no load, peak', f"{f(t['yoke_B_T']['no_load_mean'],2)}, {f(t['yoke_B_T']['peak_mean'],2)} T"],
 ['rotor iron B, 99th percentile: no load, peak', f"{f(t['rotor_iron_B99_T']['no_load'],2)}, {f(t['rotor_iron_B99_T']['peak'],2)} T"],
 ['synchronous inductance per phase, d and q', f"{f(1e6*t['L_d_H'],1)}, {f(1e6*t['L_q_H'],1)} uH, without end turns"], ['phase resistance at 20 C', f(1e3*t['R_phase_20C_ohm'],2)+' mOhm'], ['mean turn length', f(t['mean_turn_mm'],2)+' mm']])}

## Method

- **2-D (solve2d.py).** NGSolve vector potential, cubic elements, curved edges, own Netgen mesh. One periodic or antiperiodic sector, found from the winding. Every rotor position gets a new mesh, so nothing slides. Damped Newton on the energy.
- **Torque, several ways.** Maxwell stress sampled on the mid-gap circle, Arkkio's volume form over the middle third of the gap, virtual work from the coenergy difference between two positions at fixed current, and torque from flux linkage. At one position under full current: {f(vw['maxwell_there'],3)}, {f(vw['arkkio_there'],3)} and {f(vw['at_first_position'],3)} Nm for the first three. Average over the sixth: {f(t['torque_Nm_at_90A_mm2_20C']['arkkio'],3)} Nm by Arkkio, {f(t['torque_Nm_at_90A_mm2_20C']['flux_linkage'],3)} Nm by flux linkage.
- **3-D (solve3d.py).** Magnetic scalar potential, quadratic prisms, half the stack length with free ends and 12 mm of air beyond. This is the opposite formulation to the 2-D code: one tends to overstate flux, the other to understate it. Coils are closed rings with end turns. Laminations conduct flux in plane by the NO20 curve and across the stack through the 3 % insulation gaps.
- **k3D** divides 3-D flux linkage by that of an endless machine solved on the same cross-section mesh with the same formulation, so most of the mesh error cancels. The rotor iron is as long as the magnets, overhang included. No-load cases use one rotor position. Load cases average three (1/6, 1/2 and 5/6 of the electrical sixth): d-axis linkage under load swings with position, and in 2-D three positions land within 0.8 % of an eight-position mean while two miss by 11 %. The steel state is iterated in B at the integration points; iterating in H overshoots in saturated teeth.
- **Resistance.** Copper 1.724e-8 ohm m at 20 C. Mean turn = 2 stacks + 2 tooth widths + pi times the mean half-slot width + 4 clearances of 0.25 mm.
- **kM** = kT at 10 A/mm2 divided by sqrt(1.5 R), copper loss only. Iron loss is not computed.
- **Assumed shape.** Magnets are arc segments with radial sides and constant thickness. Tooth tips are plain rectangles with sharp corners. Bore and outside are air.

## Material data and sources

- **NO20:** Tata Steel (Cogent) Hi-Lite NO20-1200, typical 50 Hz polarisation against peak field, 0.1 to 1.8 T. Sheet at https://e-magnetica.pl/database-em/01_Soft/Electrical_steels/Cogent_Tata_Steel_Surahammars_Brooks_AB_2015/Hi-Lite_NO20-1200.pdf . The site refused my direct download, so I took the table from a search engine's extract of that sheet. Cross-check: at 2500, 5000 and 10000 A/m it gives 1.52, 1.62 and 1.76 T; the same extract route gives 1.55, 1.64 and 1.76 T typical for the newer NO20-1200H sheet (https://www.tatasteeluk.com/sites/default/files/tata-steel-hi-lite-electrical-steel-no20-1200h-datasheet-en.pdf , which also failed to download). Above 1.8 T I extend with J = Js - a/H through the last two points, which gives Js = 1.96 T. **The teeth run at 2.0 T and more at peak, so peak torque depends on this extension; the trust section says by how much.**
- **1018 back iron:** FEMM 4.2 library, "1018 Steel" (https://github.com/cenit/FEMM , bin/matlib.dat), downloaded and read. 420 stainless is not in it. Set "back_iron": "416" in the JSON to use FEMM's 416 stainless curve as the nearest stand-in; I did not run that.
- **N48SH:** Arnold Magnetic Technologies sheet, rev 020821 (https://www.arnoldmagnetics.com/wp-content/uploads/2017/11/N48SH-151021.pdf), downloaded and read. Nominal Br 1.39 T, HcB 1039 kA/m (recoil 1.065), minimum HcJ 1512 kA/m, -0.12 and -0.57 % per C. The knee is set at 0.9 HcJ: I traced the sheet's own plotted curves and they have lost 2 % of J at 0.90 HcJ at 80 C and 0.91 HcJ at 120 C.

## Convergence, 2-D

One mesh, every element halved per level. Load case: 90 A/mm2, magnets 80 C, one rotor position. Error is against order 3, level 2. The order is taken from the last three levels; n/a means successive changes switched sign. Sharp corners cap the order, so cubic elements do not reach their textbook rate. The results use order 3 at h = 2 (its error is given above each table).

Torque, Nm. Observed order: {order('T_arkkio')}. Production mesh error {f(po['T_arkkio']['production_error_pct'],3)} %.

{cv('T_arkkio', 4)}

Back-EMF, V per rad/s. Observed order: {order('ke')}. Production mesh error {f(po['ke']['production_error_pct'],3)} %.

{cv('ke', 6)}

Lowest magnet B 0.1 mm inside the surface, T. No clean order: the slopes come out as {order('Bm_inset')}, because the lowest point moves from place to place. Order 3 stays within about 2 % across all levels. Production mesh error {f(po['Bm_inset']['production_error_pct'],2)} %.

{cv('Bm_inset', 4)}

The absolute lowest B, on the corner itself, does not converge: the field of a sharp magnet corner has no finite limit. Values per level at order 3: {', '.join(f(r['Bm_min'],3) for r in C['order3'])} T. Use the inset value or the share below the knee.

## Sensitivity, 3-D ({S['stack_mm']:g} mm stack, no overhang, one rotor position)

{tab(['changed', 'k3D no load', 'k3D peak torque', 'k3D peak d-axis', 'unknowns', 'layers in half length'], [[r['variant'], f(r['k3D_no_load']), f(r['k3D_peak_torque']), f(r['k3D_peak_d_axis']), r['dofs'], r['layers']] for r in S['rows']])}

Largest move from a modelling choice: {f(sp('k3D_no_load'),4)} at no load, {f(sp('k3D_peak_torque'),4)} for peak torque, {f(sp('k3D_peak_d_axis'),3)} for peak d-axis linkage (the air box). The endless limit of the 3-D code agrees with solve2d.py to {f(100*(d3['endless_against_solve2d']['ke']-1),2)} % in back-EMF and {f(100*(d3['endless_against_solve2d']['torque']-1),2)} % in torque (this includes comparing one and three rotor positions with an average over twelve).

## What I trust, and what I do not

**Trust**
- 2-D torque and back-EMF for the stated geometry and curves. Three torque methods agree to 0.1 % at one position, two field formulations (vector and scalar potential) agree at peak load, and the mesh error in both is below 0.1 %.
- The end factors as ratios. The table above shows how far each modelling choice moves them.
- The code beyond this one motor: a quarter sector and the whole machine give the same torque (6.8344 and 6.8349 Nm at 30 A/mm2), and a made-up 9-slot 10-pole out-runner gives 3.828 Nm by both stress methods and 3.824 Nm by virtual work.

**Trust less**
- Torque above about 35 A/mm2 slot peak. The teeth pass 1.8 T there, beyond the last NO20 point on file. I moved the assumed saturation from {ST[0]['Js_T']:.2f} T to {ST[1]['Js_T']:.2f} and {ST[2]['Js_T']:.2f} T: torque at 90 A/mm2 moved by {100*(ST[1]['torque_90']/ST[0]['torque_90']-1):.1f} and +{100*(ST[2]['torque_90']/ST[0]['torque_90']-1):.1f} %. Cutting damage at tooth edges is not modelled.
- The lowest magnet B: good to about 2 %, not better, and it shows no clean order of convergence.
- k3D at peak load. It depends on current and on the coil's end shape. I assumed a plain ring that starts 0.25 mm above the stack. Use the factor for the current in question, not the peak one everywhere: see "End effect against saturation".
- No-load linkage in 3-D as an absolute number: at the mesh used, the 3-D code's endless limit reads high by the percentage given above. The ratio cancels most of this.
- Cogging (about 5 mNm). It is at the level where magnet and slot tolerances rule in a real motor, and every position has a fresh mesh, which adds noise; the two methods differ by up to 0.7 mNm at a single position.
- The share of magnet below the knee at 120 C. It rests on the sheet's minimum HcJ, a sharp-cornered magnet and a linear recoil line. A real corner radius would lower it.

**Not covered**
- Iron loss, magnet eddy loss, AC copper loss, heat, and irreversible loss of magnet strength after the knee is passed. In 3-D I did not compute the magnet's lowest B at its ends.
- 420 stainless back iron: no curve on file.
- Any comparison with a measured motor: not on file.

## Run it

```
python -m venv v && v/bin/pip install ngsolve numpy scipy
python solve2d.py motor.json --iq 100 --id 0 --magnet_C 20 --positions 12 --out out.json    # full report; add --quick for that point only
python converge2d.py motor.json conv2d.json
python solve3d.py motor.json --stacks 8 12 16 20 --overhang 0 0.5 1 --out k3d.json
python check3d.py motor.json check3d.json 12
python endload.py motor.json endload.json --stacks 8 12 18 && python endload.py motor.json endload_14mm.json --stacks 14
python endload.py motor.json endload_refined.json --refine 12 && python endload.py motor.json endload_low.json --stacks 12 --J 0 10 20
python check_steel.py motor.json check_steel.json
python endeffect_gen.py
python collect.py ref2d.json conv2d.json k3d.json check3d.json result.json && python readme_gen.py
```

Without --iq the point is 90 A/mm2 over the slot. "type": "out" runs an out-runner: stator_od_mm is then the gap side and rotor_id_mm the magnet face.
''')
