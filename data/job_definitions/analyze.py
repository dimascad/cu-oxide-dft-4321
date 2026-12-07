"""Turns whatever result files exist into RESULTS_AUTO.md (derived numbers only; every line says what it came from)."""
import json, os, math
kT = 8.617333e-5 * 1800; a_Cu = 0.0255; A = 6.005 ** 2
def L(f):
    return json.load(open(f)) if os.path.exists(f) else None
main, bCu, bFe, aFe = L('pw_all_result.json'), L('res_bulk_Cu.json'), L('res_bulk_Fe.json'), L('res_atom_Fe.json')
Fe, vc, vCu, O2, Oon = (L('res_%s.json' % n) for n in ('Fe_on_MgO', 'vac_clean', 'vac_Cu', 'O2', 'O_on_MgO'))
out = ['# Auto results (generated; do not edit by hand)', '', f'kT(1800 K) = {kT:.4f} eV; a_Cu = {a_Cu}; cell area = {A:.2f} A^2', '']
def line(txt, val=None): out.append(f'- {txt}' + ('' if val is None else f': {val:.3f} eV'))
if main:
    line('Benchmark dE_ads(Cu/MgO, vs vacuum atom), compare to Liu SI Table 7', main.get('dE_ads_eV'))
    Es, Ec = main['E_surface'], main['E_Cu_surface']
    if bCu:
        eb = bCu['E_per_atom']
        line('Cu cohesive energy from our runs (atom - bulk; expt about 3.5)', main['E_Cu_atom'] - eb)
        line('E_trap(Cu) vs bulk Cu metal (negative = beats staying in Cu metal)', Ec - Es - eb)
        line('E_trap(Cu) vs Cu in steel (bulk Cu + kT ln a_Cu)', Ec - Es - (eb + kT * math.log(a_Cu)))
    if Fe and bFe:
        eF = Fe['E'] - Es - bFe['E_per_atom']
        line('E_trap(Fe) vs bulk Fe', eF)
        if bCu:
            ratio = a_Cu * math.exp(-((Ec - Es - bCu['E_per_atom']) - eF) / kT)
            out.append(f'- Cu:Fe site-occupancy ratio at 1800 K, a_Fe = 1 (Langmuir, crude): {ratio:.3g}')
    if Fe and aFe: line('dE_ads(Fe/MgO, vs vacuum atom)', Fe['E'] - aFe['E'] - Es)
    if vc and O2:
        for d, tag in ((-2.227, 'air 0.21 atm, 1800 K'), (-3.891, 'Fe/FeO pO2=1e-10, 1800 K'), (-6.391, 'graphite pO2=1e-24, 1800 K')):
            mu = O2['E'] / 2 + d
            out.append(f'- O-vacancy formation (per 2x2 cell) at dmu_O = {d} ({tag}): {vc["E"] - Es + mu:+.3f} eV = {(vc["E"] - Es + mu) / A * 16.0218:+.3f} J/m^2')
        if Oon:
            for d in (-2.227, -3.891, -6.391): out.append(f'- O-adatom formation at dmu_O = {d}: {Oon["E"] - Es - (O2["E"] / 2 + d):+.3f} eV')
    if vc and vCu and bCu: line('Cu at O-vacancy: E_trap vs bulk Cu', vCu['E'] - vc['E'] - bCu['E_per_atom'])
else: out.append('- main benchmark pending')
# NOTE 2026-11-25: dmu_O values are now the 1800 K ideal-gas ones (O2 shift -2.106 eV per O atom at 1 atm); the earlier 0 K values were wrong.
# Cu substitution on a Mg site: Cu + 1/2 O2 + slab(MgO) -> slab(Cu on Mg site) + MgO(bulk)
import numpy as np
bm = L('bulk_a.json')
if bm and main and O2 and bCu:
    c = np.polyfit(bm['vols'], bm['E'], 2); e_mgo = np.polyval(c, -c[1] / (2 * c[0]))
    out.append(f'- E(MgO bulk, per formula unit, parabola fit): {e_mgo:.3f} eV')
    for nm, lab in (('CuMg_top', 'top-layer Mg site'), ('CuMg_sub', 'second-layer Mg site')):
        r = L('res_%s.json' % nm)
        if not r: continue
        C0 = r['E'] + e_mgo - main['E_surface'] - bCu['E_per_atom'] - O2['E'] / 2   # dG at dmu_O = 0
        out.append(f'- Cu on {lab}: dG(dmu_O) = {C0:+.3f} - dmu_O (eV); at air (dmu_O -2.227 at 1800 K): {C0 + 2.227:+.2f}; Fe/FeO (-3.891): {C0 + 3.891:+.2f}; graphite (-6.391): {C0 + 6.391:+.2f}; zero at dmu_O = {C0:+.2f} eV, i.e. pO2 = {math.exp(2*(C0 + 2.106)/kT):.1e} atm (1800 K ideal-gas O2 reference)')
# Bulk host ranking: 2 Cu + (M2O3 primitive cell) + O2 -> 2 CuM2O4 per primitive cell; dG per formula unit = C - dmu_O
RH, RF, RA, RCA = (L('res_%s.json' % n) for n in ('bulk_Fe2O3', 'bulk_CuFe2O4', 'bulk_Al2O3', 'bulk_CuAl2O4'))
if main and O2 and bCu:
    for nm, ox, sp, honda in (('CuFe2O4 from Fe2O3', RH, RF, 'senior design CALPHAD: -45.6 kJ = -0.47 eV at 1 atm, before dilution'),
                              ('CuAl2O4 from Al2O3', RA, RCA, 'senior design CALPHAD: +23 kJ = +0.24 eV after dilution, never crosses')):
        if ox and sp:
            C1 = (sp['E'] - 2 * bCu['E_per_atom'] - ox['E'] - O2['E']) / 2
            out.append(f'- Bulk host {nm}: dG(dmu_O) = {C1:+.3f} - dmu_O per formula unit (eV); at 1 atm O2, 1800 K (dmu_O -2.106): {C1 + 2.106:+.2f} eV = {(C1 + 2.106) * 96.485:+.0f} kJ; air: {C1 + 2.227:+.2f}; Fe/FeO: {C1 + 3.891:+.2f}; zero at pO2 = {math.exp(2 * (C1 + 2.106) / kT):.1e} atm. [{honda}]')
# Screened ternaries: DFT reaction energy per formula unit vs the senior design CALPHAD dG at 1527 C (kJ, raw, before dilution)
def _E(n, key='E'):
    r = L('res_%s.json' % n); return r[key] if r else None
if main and O2 and bCu:
    EC, EO2 = bCu['E_per_atom'], O2['E']
    cell = {n: _E(n) for n in ('bulk_Fe2O3', 'bulk_Al2O3', 'bulk_Cr2O3', 'bulk_MnO', 'bulk_CoO', 'bulk_CuFe2O4', 'bulk_CuAl2O4', 'bulk_CuCr2O4', 'bulk_CuMn2O4', 'bulk_CuCo2O4', 'bulk_CuAlO2')}
    g = lambda n: cell[n]
    rx = [('CuFe2O4  Cu+Fe2O3+0.5O2', 'bulk_CuFe2O4', 'bulk_Fe2O3', lambda: g('bulk_CuFe2O4') / 2 - EC - g('bulk_Fe2O3') / 2 - 0.5 * EO2, 1, -45.7),
          ('CuAl2O4  Cu+Al2O3+0.5O2', 'bulk_CuAl2O4', 'bulk_Al2O3', lambda: g('bulk_CuAl2O4') / 2 - EC - g('bulk_Al2O3') / 2 - 0.5 * EO2, 1, -32.3),
          ('CuCr2O4  Cu+Cr2O3+0.5O2', 'bulk_CuCr2O4', 'bulk_Cr2O3', lambda: g('bulk_CuCr2O4') / 2 - EC - g('bulk_Cr2O3') / 2 - 0.5 * EO2, 1, -30.0),
          ('CuMn2O4  Cu+2MnO+O2', 'bulk_CuMn2O4', 'bulk_MnO', lambda: g('bulk_CuMn2O4') / 2 - EC - 2 * g('bulk_MnO') - EO2, 2, -64.4),
          ('CuCo2O4  Cu+2CoO+O2', 'bulk_CuCo2O4', 'bulk_CoO', lambda: g('bulk_CuCo2O4') / 2 - EC - 2 * g('bulk_CoO') - EO2, 2, -35.8),
          ('CuAlO2   Cu+0.5Al2O3+0.25O2', 'bulk_CuAlO2', 'bulk_Al2O3', lambda: g('bulk_CuAlO2') - EC - 0.25 * g('bulk_Al2O3') - 0.25 * EO2, 0.5, -30.1)]
    out.append('')
    out.append('## Screened ternaries: DFT 0 K reaction energy vs CALPHAD dG(1527 C) [kJ per formula unit; n_O = O atoms taken from O2]')
    for nm, p, r, f, nO, cal in rx:
        if cell.get(p) is not None and cell.get(r) is not None:
            e = f() * 96.485
            out.append(f'- {nm}: DFT 0 K {e:+.0f} kJ; CALPHAD {cal:+.1f} kJ; DFT - CALPHAD = {e - cal:+.0f} kJ (per O atom consumed: {(e - cal) / nO:+.0f}); DFT with O2 at 1800 K, 1 atm: {e + nO * 2.106 * 96.485:+.0f} kJ')
# O2-free spinel formation: CuO + M2O3 -> CuM2O4 (per formula unit)
cuo_ = L('res_bulk_CuO.json')
if cuo_:
    out.append('')
    out.append('## Spinel formation from oxides, no O2: CuO + M2O3 -> CuM2O4 (kJ per formula unit, DFT 0 K); CALPHAD spinel stability limit in brackets')
    n_cuo = len(__import__('ase.spacegroup', fromlist=['crystal']).crystal(['Cu', 'O'], basis=[(0.25, 0.25, 0), (0, 0.4184, 0.25)], spacegroup=15, cellpar=[4.684, 3.423, 5.129, 90, 99.54, 90], primitive_cell=True)) // 2
    for nm, sp, ox, lim in (('CuCr2O4', 'bulk_CuCr2O4', 'bulk_Cr2O3', '1900 K'), ('CuFe2O4', 'bulk_CuFe2O4', 'bulk_Fe2O3', '1700 K'), ('CuAl2O4', 'bulk_CuAl2O4', 'bulk_Al2O3', '1550 K')):
        s_, o_ = L('res_%s.json' % sp), L('res_%s.json' % ox)
        if s_ and o_:
            e = (s_['E'] / 2 - cuo_['E'] / n_cuo - o_['E'] / 2) * 96.485
            out.append(f'- {nm}: {e:+.0f} kJ  [{lim}]')
# Sulfide vs oxide capture: formation energies per anion atom and the sulfur-potential window
try:
    from ase import Atoms as _A
    from ase.thermochemistry import IdealGasThermo as _IGT
    S2 = L('res_S2.json'); EnaM = L('res_bulk_Na.json'); EFe = L('res_bulk_Fe.json'); ECu = L('res_bulk_Cu.json')
    comp = {n: L('res_%s.json' % n) for n in ('bulk_Cu2S', 'bulk_FeS_noU', 'bulk_Na2S', 'bulk_Cu2O', 'bulk_Na2O')}
    if S2 and EnaM and EFe and ECu and all(comp.values()) and O2:
        eNa, eFe, eCu = EnaM['E_per_atom'], EFe['E_per_atom'], ECu['E_per_atom']
        # constant C in dG(dmu_X) = C - dmu_X per anion atom X, for M + X -> MX (per anion)
        c = {'Cu2S': comp['bulk_Cu2S']['E'] - 2 * eCu - S2['E'] / 2, 'FeS': comp['bulk_FeS_noU']['E'] / 2 - eFe - S2['E'] / 2,
             'Na2S': comp['bulk_Na2S']['E'] - 2 * eNa - S2['E'] / 2,
             'Cu2O': comp['bulk_Cu2O']['E'] / 2 - 2 * eCu - O2['E'] / 2,
             'Na2O': comp['bulk_Na2O']['E'] - 2 * eNa - O2['E'] / 2}
        out.append('')
        out.append('## Sulfide vs oxide: formation energy per anion atom at dmu_X = 0 (eV), dG(dmu_X) = C - dmu_X')
        for k, v in c.items(): out.append(f'- {k}: C = {v:+.3f} eV ({v * 96.485:+.0f} kJ per mol anion atom)')
        out.append(f'- Sulfur exchange 2Cu + FeS -> Cu2S + Fe: {(c["Cu2S"] - c["FeS"]) * 96.485:+.0f} kJ (negative = Cu takes S from Fe)')
        out.append(f'- Cu2S stable (dG<0) above dmu_S = {c["Cu2S"]:+.2f} eV; FeS stable above dmu_S = {c["FeS"]:+.2f} eV; window where Cu2S forms but FeS does not: {c["Cu2S"]:+.2f} < dmu_S < {c["FeS"]:+.2f} eV (width {c["FeS"] - c["Cu2S"]:.2f} eV, 0 K S2 reference, crude)')
        out.append(f'- Na2S formation C = {c["Na2S"]:+.2f} eV: far more stable than Cu2S or FeS, so Na2S acts as a sulfur and basicity reservoir, not as a Cu host by itself')
except Exception as _e:
    out.append(f'- sulfide block pending: {_e!r}')
# Bulk host screen: Cu(I) delafossites, O2-free route  1/2 Cu2O + 1/2 M2O3 -> CuMO2   (kJ per Cu, DFT 0 K)
try:
    cu2o = L('res_bulk_Cu2O.json')
    ox = {'Al': ('res_bulk_Al2O3.json', 2), 'Cr': ('res_bulk_Cr2O3.json', 2), 'Fe': ('res_bulk_Fe2O3.json', 2),
          'Ga': ('res_cod_Ga2O3_1538347.json', 6), 'La': ('res_cod_La2O3_1537842.json', 16), 'In': ('res_cod_In2O3_1538147.json', 16),
          'Sc': ('res_cod_O3Sc2_1538144.json', 16), 'Y': ('res_cod_O3Y2_1009013.json', 16)}
    dele = {'Al': ('res_cod_AlCuO2_1531583.json', 2), 'Cr': ('res_cod_CrCuO2_8104065.json', 2), 'Fe': ('res_cod_CuFeO2_1008929.json', 1),
            'Ga': ('res_cod_CuGaO2_1531589.json', 2), 'La': ('res_cod_CuLaO2_9008169.json', 3), 'In': ('res_cod_CuInO2_1531594.json', 2),
            'Sc': ('res_cod_CuO2Sc_1531592.json', 2), 'Y': ('res_cod_CuO2Y_1531596.json', 2)}
    rows = []
    for m in dele:
        d, o = L(dele[m][0]), L(ox[m][0])
        if d and o and cu2o:
            e = (d['E'] / dele[m][1] - 0.5 * cu2o['E'] / 2 - 0.5 * o['E'] / ox[m][1]) * 96.485
            rows.append((e, m))
    if rows:
        out.append('')
        out.append('## Bulk host screen, Cu(I) delafossites CuMO2, O2-free: 1/2 Cu2O + 1/2 M2O3 -> CuMO2 (kJ per Cu, DFT 0 K; more negative = more stable host)')
        for e, m in sorted(rows): out.append(f'- Cu{m}O2: {e:+.0f} kJ per Cu')
except Exception as _e:
    out.append(f'- delafossite screen pending: {_e!r}')
open('RESULTS_AUTO.md', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
