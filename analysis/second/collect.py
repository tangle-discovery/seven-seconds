"""Gather every headline number into result.json.  python collect.py REF2D CONV2D K3D CHECK3D OUT"""
import json, sys
from motorlib import *
r, c, k, s = (json.load(open(f)) for f in sys.argv[1:5]); m = Motor(r['motor']); L = m.d['stack_mm']; nl, p = r['no_load_20C'], r['point']
EL = sorted(json.load(open('endload.json'))['rows']+json.load(open('endload_14mm.json'))['rows']+[q for q in json.load(open('endload_low.json'))['rows'] if q['slot_Jpk_A_mm2']], key=lambda q: (q['stack_mm'], q['slot_Jpk_A_mm2']))
rows = {(q['stack_mm'], q['overhang_mm']): q for q in k['rows']}; st = sorted({a for a, _ in rows}); ov = sorted({b for _, b in rows})
def at(key, o):       # k3D times stack length is close to a straight line in stack length: interpolate that
    return float(np.interp(L, st, [rows[a, o][key]*a for a in st])/L)
table = lambda key: {f'overhang_{o:g}mm': {f'{a:g}mm': rows[a, o][key] for a in st} for o in ov}
kn, kt = at('k3D_no_load', 0.), at('k3D_peak_torque', 0.); lo = next(q for q in EL if q['slot_Jpk_A_mm2'] == 10); k10 = 1-lo['lost_length_mm']/L       # length lost at 10 A/mm2, solved at 12 mm
kT, kM = r['kT_20C_low_current'], r['kM_20C']
E = k['endless']; Lend = [(q['L_q_apparent_H']-E['lam_dq_peak_per_m'][1]*q['stack_mm']*1e-3/k['I_pk_A']) for q in k['rows'] if q['overhang_mm'] == 0]
out = dict(motor=r['motor'], back_iron='1018 low-carbon steel', magnet=dict(MAG, note='Arnold N48SH rev 020821, nominal Br, minimum HcJ'),
  conventions='currents are phase amplitudes; slot current density is peak ampere-turns over the whole slot area (both coil sides, tip to yoke); copper density divides by fill',
  two_d=dict(gap_B1_T=nl['gap_B1_T'], ke_peak_V_per_rad_s_fundamental=nl['ke_fund'], ke_waveform_peak=nl['ke_wave_peak'], emf_harmonics_pct=nl['emf_harmonics_pct'],
    kT_Nm_per_Apk_from_emf=nl['kT_from_emf_per_Apk'], kT_Nm_per_Apk_at_10A_mm2=kT, cogging_pkpk_mNm={a: 1e3*nl['cogging_pkpk_Nm'][a]['pkpk'] for a in ('T_maxwell', 'T_arkkio')},
    ripple_pkpk_Nm_at_90A_mm2=p['torque']['T_arkkio']['pkpk'], torque_Nm_at_90A_mm2_20C=dict(maxwell=p['torque']['T_maxwell']['mean'], arkkio=p['torque']['T_arkkio']['mean'], flux_linkage=p['torque_from_flux']),
    virtual_work_check=p['virtual_work'], torque_curve_20C=[[q['slot_Jpk_A_mm2'], q['I_pk_A'], q['T_arkkio']] for q in r['torque_curve_20C']],
    torque_curve_80C=[[q['slot_Jpk_A_mm2'], q['I_pk_A'], q['T_arkkio']] for q in r['torque_curve_80C']], torque_curve_columns=['slot peak A/mm2', 'phase peak A', 'Nm'],
    tooth_B_T=dict(no_load_mean=nl['B_tooth_mean'], peak_mean=p['B_tooth_mean'], peak_99pct=p['B99']['tooth']), yoke_B_T=dict(no_load_mean=nl['B_yoke_mean'], peak_mean=p['B_yoke_mean'], peak_99pct=p['B99']['yoke']),
    rotor_iron_B99_T=dict(no_load=nl['B99']['rotor'], peak=p['B99']['rotor']), L_d_H=r['L_d_H'], L_q_H=r['L_q_H'], L_q_apparent_peak_H=r['L_q_apparent_peak_H'],
    R_phase_20C_ohm=r['R_phase_20C_ohm'], mean_turn_mm=r['mean_turn_mm'], slot_area_mm2=r['slot_area_mm2'], kM_20C_Nm_per_sqrtW=kM, demag_80C=r['demag_80C'], demag_120C=r['demag_120C'], demag_against_current_120C=r['demag_against_current_120C']),
  convergence_2d=c['error_pct_and_order'],
  three_d=dict(definition='3-D flux linkage over 2-D flux linkage times stack length, same mesh and formulation', k3D_no_load=table('k3D_no_load'), k3D_peak_torque=table('k3D_peak_torque'),
    k3D_peak_d_axis_linkage=table('k3D_peak_d_axis'), k3D_peak_total_linkage=table('k3D_peak_total_linkage'), endless_against_solve2d=dict(ke=E['ke_per_m']*L*1e-3/nl['ke_fund'], torque=E['torque_per_m']*L*1e-3/p['torque']['T_arkkio']['mean']),
    end_turn_leakage_H_apparent_peak=dict(zip([f'{a:g}mm' for a in st], Lend)), end_effect_against_saturation=EL, end_effect_refinement=json.load(open('endload_refined.json'))['rows'], seconds_per_3d_solve=json.load(open('endload.json'))['seconds_per_3d_solve'], interpolation_test=k['interpolation_test'], sensitivity=s['rows'], steel_extension_check=json.load(open('check_steel.json'))['rows'], sensitivity_stack_mm=s['stack_mm']),
  corrected_for_ends=dict(stack_mm=L, k3D_no_load=kn, k3D_peak_torque=kt, k3D_torque_at_10A_mm2=k10, ke_peak_V_per_rad_s=nl['ke_fund']*kn, kT_Nm_per_Apk_at_10A_mm2=kT*k10, torque_Nm_at_90A_mm2_20C=p['torque']['T_arkkio']['mean']*kt,
    torque_Nm_at_90A_mm2_80C=r['torque_curve_80C'][-1]['T_arkkio']*kt, kM_20C_Nm_per_sqrtW=kM*k10))
dump(out, sys.argv[5]); print(json.dumps(json.load(open(sys.argv[5]))['corrected_for_ends'], indent=0), json.dumps(out['three_d']['endless_against_solve2d']), Lend)
