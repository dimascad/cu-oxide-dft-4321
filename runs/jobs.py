"""Queued DFT jobs for the Cu/MgO project. Usage: jobs.py <name>   (one job per process; run_queue.sh runs several at once)
Each job writes res_<name>.json. Same settings as build_and_run.py 'pw' (PBE, PW 400 eV, spin-polarised, 4-layer 2x2 MgO(100),
bottom 2 layers fixed, a(MgO) from bulk_a.json). Energies in eV."""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase import Atoms
from ase.build import bulk
from ase.eos import EquationOfState
from ase.constraints import FixAtoms
from ase.optimize import BFGS
from gpaw import GPAW, PW
from build_and_run import slab, energy, calc, CFG, A_MGO

C = dict(CFG['pw'])
NOREL = dict(C, relax=False)

def top_z(s): return max(a.position[2] for a in s)

def top_O(s):
    z = top_z(s)
    return [a for a in s if a.symbol == 'O' and abs(a.position[2] - z) < 1e-6]

def adatom(sym, mag, dz=2.0):
    s = slab(C, False); o = top_O(s)[0]
    s += Atoms(sym, positions=[[o.position[0], o.position[1], top_z(s) + dz]], magmoms=[mag])
    return s

def vacancy(with_cu):
    s = slab(C, False); o = top_O(s)[0]; xy = o.position[:2].copy(); z = o.position[2]
    del s[o.index]
    if with_cu: s += Atoms('Cu', positions=[[xy[0], xy[1], z + 0.3]], magmoms=[1.0])
    return s

def eos_metal(sym, struct, a0, mag, kpts):
    vols, es = [], []
    for f in (0.97, 0.985, 1.0, 1.015, 1.03):
        b = bulk(sym, struct, a=a0 * f); b.set_initial_magnetic_moments([mag] * len(b))
        b.calc = GPAW(mode=PW(400), xc='PBE', kpts=kpts, spinpol=mag != 0,
                      occupations={'name': 'fermi-dirac', 'width': 0.1}, txt=f'bulk_{sym}.txt')
        vols.append(b.get_volume()); es.append(b.get_potential_energy() / len(b))
    v0, e0, B = EquationOfState(vols, es).fit()
    return dict(E_per_atom=e0, V_per_atom=v0)

def atom(sym, mag):
    a = Atoms(sym, positions=[[7.5, 8, 8.5]], cell=[15, 16, 17], pbc=False, magmoms=[mag])
    return energy(a, dict(NOREL, kpts=(1, 1, 1)), f'atom_{sym}')

def molecule_O2():
    m = Atoms('O2', positions=[[0, 0, 0], [0, 0, 1.23]], cell=[10, 11, 12], pbc=False, magmoms=[1.0, 1.0])
    m.center()
    return energy(m, dict(C, relax=True, kpts=(1, 1, 1)), 'O2')

def rs_slab(cat, a, with_cu, layers=4, vac=7.5):
    """Rock-salt (100) slab, 2x2 cell, same construction as build_and_run.slab but any cation / lattice constant."""
    p = a / 2**0.5; d = a / 2; n = 2
    s = Atoms(pbc=(True, True, True))
    for k in range(layers):
        for i in range(n):
            for j in range(n):
                mg, o = ((0, 0), (.5, .5)) if k % 2 == 0 else ((.5, .5), (0, 0))
                s += Atoms(cat, positions=[[(i + mg[0]) * p, (j + mg[1]) * p, k * d]])
                s += Atoms('O', positions=[[(i + o[0]) * p, (j + o[1]) * p, k * d]])
    top = (layers - 1) * d
    s.set_cell([n * p, n * p, top + 2 * vac]); s.translate([0, 0, vac])
    if with_cu:
        o = top_O(s)[0]
        s += Atoms('Cu', positions=[[o.position[0], o.position[1], top_z(s) + 2.0]], magmoms=[1.0])
    return s

def fe_sub(with_cu, U=4.0):
    """MgO slab with one top-layer Mg replaced by Fe (Hubbard U on Fe d), optional Cu atop the nearest top O."""
    s = slab(C, False); z = top_z(s)
    fe = [a for a in s if a.symbol == 'Mg' and abs(a.position[2] - z) < 1e-6][0]
    fe.symbol = 'Fe'; s.set_initial_magnetic_moments([4.0 if a.symbol == 'Fe' else 0.0 for a in s])
    if with_cu:
        o = min(top_O(s), key=lambda x: s.get_distance(fe.index, x.index, mic=True))
        s += Atoms('Cu', positions=[[o.position[0], o.position[1], z + 2.0]], magmoms=[1.0])
    return s, dict(C, setups={'Fe': ':d,%.1f' % U})

def cu_sub(layer):
    """MgO slab with one Mg replaced by Cu (Cu2+ on a cation site). layer 0 = top layer, 1 = second layer."""
    s = slab(C, False); zs = sorted(set(round(a.position[2], 2) for a in s))[::-1]
    z = zs[layer]
    m = [a for a in s if a.symbol == 'Mg' and abs(a.position[2] - z) < 0.05][0]
    m.symbol = 'Cu'; s.set_initial_magnetic_moments([1.0 if a.symbol == 'Cu' else 0.0 for a in s])
    return s

def _sorted_by(a, key):
    return sorted(range(len(a)), key=key)

def hematite():
    from ase.spacegroup import crystal
    a = crystal(['Fe', 'O'], basis=[(0, 0, 0.3553), (0.3059, 0, 0.25)], spacegroup=167,
                cellpar=[5.038, 5.038, 13.772, 90, 90, 120], primitive_cell=True)
    fe = [x.index for x in a if x.symbol == 'Fe']
    fe = sorted(fe, key=lambda i: a.get_scaled_positions()[i][2])
    m = [0.0] * len(a)
    for i, s in zip(fe, (5, -5, -5, 5)): m[i] = s
    a.set_initial_magnetic_moments(m); return a

def corundum():
    from ase.spacegroup import crystal
    return crystal(['Al', 'O'], basis=[(0, 0, 0.3523), (0.3064, 0, 0.25)], spacegroup=167,
                   cellpar=[4.759, 4.759, 12.991, 90, 90, 120], primitive_cell=True)

def spinel(A, B, a0, u, inverse, mags):
    """AB2O4 spinel, 14-atom primitive cell. inverse=True: Fe on the A sites; B sites hold two B and two Cu (nearest-neighbour Cu chain)."""
    from ase.spacegroup import crystal
    s = crystal(['X', 'Y', 'O'], basis=[(1/8, 1/8, 1/8), (1/2, 1/2, 1/2), (u, u, u)], spacegroup=227, setting=2,
                cellpar=[a0, a0, a0, 90, 90, 90], primitive_cell=True)
    X = [x.index for x in s if x.symbol == 'X']; Y = [x.index for x in s if x.symbol == 'Y']
    if not inverse:
        for i in X: s[i].symbol = A
        for i in Y: s[i].symbol = B
    else:
        for i in X: s[i].symbol = 'Fe'
        d = [(s.get_distance(i, j, mic=True), i, j) for i in Y for j in Y if i < j]
        _, i0, j0 = min(d)
        rest = [i for i in Y if i not in (i0, j0)]
        for i in (i0, j0): s[i].symbol = 'Cu'
        for i in rest: s[i].symbol = 'Fe'
    s.set_initial_magnetic_moments([mags.get(x.symbol, 0.0) if not (inverse and x.symbol == 'Fe') else 0.0 for x in s])
    if inverse:
        mm = [0.0] * len(s)
        for x in s:
            if x.symbol == 'Fe': mm[x.index] = 5.0 if x.index in X else -5.0
            if x.symbol == 'Cu': mm[x.index] = 1.0
        s.set_initial_magnetic_moments(mm)
    return s

def solid(atoms, tag, U=None, spin=True, k=(4, 4, 4)):
    if isinstance(U, (int, float)): U = {'Fe': U}
    setups = {el: ':d,%.1f' % u for el, u in U.items()} if U else None
    kw = dict(mode=PW(400), xc='PBE', kpts=k, spinpol=spin, occupations={'name': 'fermi-dirac', 'width': 0.05},
              convergence={'density': 1e-5}, maxiter=300, txt=f'{tag}.txt')
    if setups: kw['setups'] = setups
    atoms.calc = GPAW(**kw)
    return dict(E=atoms.get_potential_energy(), n=len(atoms), formula=atoms.get_chemical_formula())

def rocksalt(cat, a, mag, k=(6, 6, 6)):
    r = bulk(cat + 'O', 'rocksalt', a=a); r.set_initial_magnetic_moments([mag if x.symbol == cat else 0.0 for x in r]); return r

def corundum_afm(cat, a, c, z, mag):
    from ase.spacegroup import crystal
    s = crystal([cat, 'O'], basis=[(0, 0, z), (0.3059, 0, 0.25)], spacegroup=167, cellpar=[a, a, c, 90, 90, 120], primitive_cell=True)
    ids = sorted([x.index for x in s if x.symbol == cat], key=lambda i: s.get_scaled_positions()[i][2])
    m = [0.0] * len(s)
    for i, sg in zip(ids, (1, -1, -1, 1)): m[i] = sg * mag
    s.set_initial_magnetic_moments(m); return s

def delafossite(M, a, c, u, mag=0.0):
    from ase.spacegroup import crystal
    return crystal(['Cu', M, 'O'], basis=[(0, 0, 0), (0, 0, 0.5), (0, 0, u)], spacegroup=166, cellpar=[a, a, c, 90, 90, 120], primitive_cell=True)

def cuo():
    from ase.spacegroup import crystal
    a = crystal(['Cu', 'O'], basis=[(0.25, 0.25, 0), (0, 0.4184, 0.25)], spacegroup=15, cellpar=[4.684, 3.423, 5.129, 90, 99.54, 90], primitive_cell=True)
    a.set_initial_magnetic_moments([1.0 if x.symbol == 'Cu' else 0.0 for x in a]); return a

def hematite_pattern(signs):
    from ase.spacegroup import crystal
    a = crystal(['Fe', 'O'], basis=[(0, 0, 0.3553), (0.3059, 0, 0.25)], spacegroup=167, cellpar=[5.038, 5.038, 13.772, 90, 90, 120], primitive_cell=True)
    fe = sorted([x.index for x in a if x.symbol == 'Fe'], key=lambda i: a.get_scaled_positions()[i][2])
    m = [0.0] * len(a)
    for i, s in zip(fe, signs): m[i] = 5.0 * s
    a.set_initial_magnetic_moments(m); return a

def hem_slab(signs, site=None, vac_total=14.0, term='Fe'):
    """Fe2O3(0001) slab: conventional hexagonal cell (Fe12O18, single-Fe termination both faces, inversion symmetric), spins copied
    from the bulk primitive pattern by position. site: None | 'top' (Cu atop surface Fe) | 'bulkFe' (Cu where the missing Fe-bilayer partner would sit)."""
    from ase.spacegroup import crystal
    conv_ = crystal(['Fe', 'O'], basis=[(0, 0, 0.3553), (0.3059, 0, 0.25)], spacegroup=167, cellpar=[5.038, 5.038, 13.772, 90, 90, 120], primitive_cell=False)
    prim = hematite_pattern(signs)
    pf = [x for x in prim if x.symbol == 'Fe']
    m = [0.0] * len(conv_)
    for x in conv_:
        if x.symbol != 'Fe': continue
        ok = False
        for p in pf:
            f = np.linalg.solve(prim.cell.array.T, x.position - p.position)
            if np.allclose(f, np.round(f), atol=1e-3):
                m[x.index] = 1.0 * prim.get_initial_magnetic_moments()[p.index]; ok = True; break
        assert ok, 'Fe atom without a primitive-cell match'
    conv_.set_initial_magnetic_moments(m)
    s = conv_.copy(); s.wrap()
    if term == 'O':   # drop the outer Fe plane on each face: O3-terminated slab, Fe10O18
        zz = s.positions[:, 2]; zl, zh = zz.min(), zz.max()
        keep = [i for i, x in enumerate(s) if not (x.symbol == 'Fe' and (abs(x.position[2] - zl) < 0.05 or abs(x.position[2] - zh) < 0.05))]
        s = s[keep]
        mm = s.get_initial_magnetic_moments().copy(); net = mm.sum()
        for i in sorted([i for i, x in enumerate(s) if x.symbol == 'Fe'], key=lambda i: s.positions[i][2]):
            if abs(net) < 1: break
            if np.sign(mm[i]) == np.sign(net): mm[i] *= -1; net = mm.sum()
        s.set_initial_magnetic_moments(mm)
    z = s.positions[:, 2]; zlo, zhi = z.min(), z.max()
    partner = None
    if site == 'bulkFe':
        s2 = crystal(['Fe', 'O'], basis=[(0, 0, 0.3553), (0.3059, 0, 0.25)], spacegroup=167, cellpar=[5.038, 5.038, 13.772, 90, 90, 120], primitive_cell=False).repeat((1, 1, 2))
        s2.wrap(); cand = [x for x in s2 if x.symbol == 'Fe' and 13.8 < x.position[2] < 14.3]
        partner = cand[0].position.copy()
    top_fe = [x for x in s if x.symbol == ('Fe' if term == 'Fe' else 'O') and abs(x.position[2] - zhi) < 0.05][0]
    s.set_cell([s.cell[0], s.cell[1], [0, 0, (zhi - zlo) + vac_total]]); s.translate([0, 0, 7.0 - zlo]); s.pbc = (True, True, True)
    if site == 'top':
        s += Atoms('Cu', positions=[[top_fe.position[0], top_fe.position[1], top_fe.position[2] + 2.4]], magmoms=[1.0])
    elif site == 'Oatop':
        s += Atoms('Cu', positions=[[top_fe.position[0], top_fe.position[1], top_fe.position[2] + 2.0]], magmoms=[1.0])
    elif site == 'bulkFe':
        s += Atoms('Cu', positions=[[partner[0], partner[1], partner[2] - zlo + 7.0]], magmoms=[1.0])
    return s

def hem_energy(site, tag, signs, term='Fe'):
    s = hem_slab(signs, site, term=term)
    z0 = min(a.position[2] for a in s)
    s.set_constraint(FixAtoms(indices=[a.index for a in s if a.symbol != 'Cu' and a.position[2] < z0 + 3.6]))
    c = dict(C, setups={'Fe': ':d,4.0'}, kpts=(3, 3, 1), relax=False, nosym=True)
    s.calc = calc(c, tag)
    BFGS(s, logfile=f'{tag}_relax.log', trajectory=f'{tag}.traj').run(fmax=0.05, steps=60)
    return dict(E=s.get_potential_energy(), n=len(s), mag=float(s.get_magnetic_moment()))

def antifluorite(M, X, a):
    from ase.spacegroup import crystal
    return crystal([X, M], basis=[(0, 0, 0), (0.25, 0.25, 0.25)], spacegroup=225, cellpar=[a, a, a, 90, 90, 90], primitive_cell=True)

def cuprite():
    from ase.spacegroup import crystal
    return crystal(['O', 'Cu'], basis=[(0.25, 0.25, 0.25), (0, 0, 0)], spacegroup=224, setting=2, cellpar=[4.27, 4.27, 4.27, 90, 90, 90], primitive_cell=True)

def nias_FeS():
    from ase.spacegroup import crystal
    a = crystal(['Fe', 'S'], basis=[(0, 0, 0), (1 / 3, 2 / 3, 0.25)], spacegroup=194, cellpar=[3.45, 3.45, 5.76, 90, 90, 120], primitive_cell=True)
    fe = [x.index for x in a if x.symbol == 'Fe']; m = [0.0] * len(a)
    for i, s in zip(sorted(fe, key=lambda i: a.positions[i][2]), (4.0, -4.0)): m[i] = s
    a.set_initial_magnetic_moments(m); return a

def feo_slab(with_cu):
    s = rs_slab('Fe', 4.33, with_cu)
    s.set_initial_magnetic_moments([4.0 if x.symbol == 'Fe' else (1.0 if x.symbol == 'Cu' else 0.0) for x in s]); return s

def feo_energy(with_cu, tag):
    s = feo_slab(with_cu); z0 = min(a.position[2] for a in s)
    s.set_constraint(FixAtoms(indices=[a.index for a in s if a.symbol != 'Cu' and a.position[2] < z0 + 3.3]))
    c = dict(C, setups={'Fe': ':d,4.0'}, kpts=(3, 3, 1), relax=False, nosym=True)
    s.calc = calc(c, tag)
    BFGS(s, logfile=f'{tag}_relax.log', trajectory=f'{tag}.traj').run(fmax=0.05, steps=60)
    return dict(E=s.get_potential_energy(), n=len(s))

def molecule_S2():
    m = Atoms('S2', positions=[[0, 0, 0], [0, 0, 1.90]], cell=[10, 11, 12], pbc=False, magmoms=[1.0, 1.0]); m.center()
    m.calc = calc(dict(C, kpts=(1, 1, 1), relax=False), 'S2')
    return m.get_potential_energy()

def feo_slab_afm(with_cu):
    s = rs_slab('Fe', 4.33, with_cu)
    zs = sorted(set(round(a.position[2], 1) for a in s if a.symbol != 'Cu'))
    m = []
    for a in s:
        if a.symbol == 'Fe': m.append(4.0 if zs.index(round(a.position[2], 1)) % 2 == 0 else -4.0)
        elif a.symbol == 'Cu': m.append(1.0)
        else: m.append(0.0)
    s.set_initial_magnetic_moments(m); return s

def feo_energy2(with_cu, tag):
    from gpaw import Mixer
    s = feo_slab_afm(with_cu); z0 = min(a.position[2] for a in s)
    s.set_constraint(FixAtoms(indices=[a.index for a in s if a.symbol != 'Cu' and a.position[2] < z0 + 3.3]))
    c = dict(C, setups={'Fe': ':d,4.0'}, kpts=(3, 3, 1), relax=False, nosym=True, width=0.2, mixer=Mixer(0.05, 5, 50), density=1e-4, maxiter=300)
    s.calc = calc(c, tag)
    BFGS(s, logfile=f'{tag}_relax.log', trajectory=f'{tag}.traj').run(fmax=0.05, steps=60)
    return dict(E=s.get_potential_energy(), n=len(s))

STRUCT = os.path.expanduser('~/School/Autumn2026/MSE-4321-ModSimDesign/project/structures/cod_raw/')

def cod_atoms(cif, mags=None):
    from ase.io import read
    import warnings; warnings.filterwarnings('ignore')
    a = read(STRUCT + cif)
    m = [(mags or {}).get(x.symbol, 0.0) for x in a]
    a.set_initial_magnetic_moments(m); return a

def cod_job(cif, mags=None, U=None):
    a = cod_atoms(cif, mags)
    k = tuple(int(min(6, max(2, np.ceil(24.0 / l)))) for l in a.cell.lengths())
    return solid(a, 'cod_' + cif[:-4], U=U, spin=bool(mags), k=k)

_SCREEN = {   # cif: (magnetic moments, Hubbard U)
 'AlCuO2_1531583.cif': (None, None), 'CuGaO2_1531589.cif': (None, None), 'CuInO2_1531594.cif': (None, None),
 'CuO2Sc_1531592.cif': (None, None), 'CuO2Y_1531596.cif': (None, None), 'CuLaO2_9008169.cif': (None, None),
 'CrCuO2_8104065.cif': ({'Cr': 3.0}, {'Cr': 3.7}), 'CuFeO2_1008929.cif': ({'Fe': 5.0}, {'Fe': 4.0}),
 'Ga2O3_1538347.cif': (None, None), 'O3Rh2_1544346.cif': (None, None), 'La2O3_1537842.cif': (None, None),
 'In2O3_1538147.cif': (None, None), 'O3Sc2_1538144.cif': (None, None), 'O3Y2_1009013.cif': (None, None),
 'CuGa2O4_1536350.cif': ({'Cu': 1.0}, None),
}
for _c, (_m, _u) in _SCREEN.items():
    JOBS_SCREEN = globals().setdefault('JOBS_SCREEN', {})
    JOBS_SCREEN['cod_' + _c[:-4]] = (lambda c=_c, m=_m, u=_u: cod_job(c, m, u))

def conv(ecut, kpts, dip=False):
    """Single points on the relaxed pw geometries with other cutoff / k / dipole: how stable is dE_ads?"""
    from ase.io import read
    clean = read('pw_clean.traj'); cu = read('pw_CuMgO.traj')
    cu.set_initial_magnetic_moments([1.0 if a.symbol == 'Cu' else 0.0 for a in cu])
    atom_ = Atoms('Cu', positions=[[7.5, 8, 8.5]], cell=[15, 16, 17], pbc=False, magmoms=[1.0])
    if dip:
        clean.pbc = cu.pbc = (True, True, False)
    out = {}
    for tag, at, kp in (('E_surface', clean, kpts), ('E_Cu_surface', cu, kpts), ('E_Cu_atom', atom_, (1, 1, 1))):
        c = dict(C, ecut=ecut, kpts=kp, relax=False, dipole=dip and tag != 'E_Cu_atom')
        at.calc = calc(c, f'conv_{ecut}_{kpts[0]}{kpts[1]}{kpts[2]}{"_dip" if dip else ""}_{tag}')
        out[tag] = at.get_potential_energy()
    out['dE_ads_eV'] = out['E_Cu_surface'] - out['E_Cu_atom'] - out['E_surface']
    return out

def vib_Cu():
    """Harmonic vibrations of the adsorbed Cu atom only (3 modes), then Helmholtz free energy at 1800 K."""
    from ase.io import read
    from ase.vibrations import Vibrations
    from ase.thermochemistry import HarmonicThermo
    a = read('pw_CuMgO.traj')
    a.set_initial_magnetic_moments([1.0 if x.symbol == 'Cu' else 0.0 for x in a])
    a.calc = calc(dict(C, relax=False, nosym=True), 'vib_Cu')
    idx = [x.index for x in a if x.symbol == 'Cu']
    v = Vibrations(a, indices=idx, name='vib_Cu_dir2'); v.run()
    e = [float(x.real) for x in v.get_energies() if abs(x.imag) < 1e-9 and x.real > 0]
    ht = HarmonicThermo(vib_energies=e)
    return dict(vib_eV=e, zpe_eV=0.5 * sum(e), F_1800K_eV=float(ht.get_helmholtz_energy(1800, verbose=False)))

def CaO_chain():
    out = {}; vols, es = [], []
    for f in (0.97, 0.985, 1.0, 1.015, 1.03):
        b = bulk('CaO', 'rocksalt', a=4.81 * f)
        b.calc = GPAW(mode=PW(400), xc='PBE', kpts=(4, 4, 4), txt='bulk_CaO.txt')
        vols.append(b.get_volume()); es.append(b.get_potential_energy())
    v0 = EquationOfState(vols, es).fit()[0]; a = (4 * v0) ** (1 / 3); out['a_CaO'] = a
    s = rs_slab('Ca', a, False); out['E_surface'] = energy(s, C, 'CaO_clean')
    s = rs_slab('Ca', a, True);  out['E_Cu_surface'] = energy(s, C, 'CaO_Cu')
    atom_cu = json.load(open('pw_all_result.json'))['E_Cu_atom']
    out['dE_ads_eV'] = out['E_Cu_surface'] - atom_cu - out['E_surface']
    return out

JOBS = {
 'bulk_Cu':      lambda: eos_metal('Cu', 'fcc', 3.61, 0.0, (10, 10, 10)),
 'bulk_Fe':      lambda: eos_metal('Fe', 'bcc', 2.87, 2.2, (10, 10, 10)),
 'atom_Fe':      lambda: dict(E=atom('Fe', 4.0)),
 'Fe_on_MgO':    lambda: dict(E=energy(adatom('Fe', 3.0), C, 'Fe_on_MgO')),
 'vac_clean':    lambda: dict(E=energy(vacancy(False), C, 'vac_clean')),
 'vac_Cu':       lambda: dict(E=energy(vacancy(True), C, 'vac_Cu')),
 'O2':           lambda: dict(E=molecule_O2()),
 'O_on_MgO':     lambda: dict(E=energy(adatom('O', 0.0, 1.5), C, 'O_on_MgO')),
}

for _e in (300, 400, 500, 600): JOBS[f'conv_{_e}_331'] = (lambda e=_e: conv(e, (3, 3, 1)))
JOBS['conv_400_221'] = lambda: conv(400, (2, 2, 1))
JOBS['conv_400_441'] = lambda: conv(400, (4, 4, 1))
JOBS['conv_400_331_dip'] = lambda: conv(400, (3, 3, 1), True)
JOBS['vib_Cu'] = vib_Cu
JOBS['FeO2_clean'] = lambda: feo_energy2(False, 'FeO2_clean')
JOBS['FeO2_Cu'] = lambda: feo_energy2(True, 'FeO2_Cu')
JOBS['bulk_FeS_noU'] = lambda: solid(nias_FeS(), 'bulk_FeS_noU', U=None, k=(6, 6, 4))
JOBS['S2'] = lambda: dict(E=molecule_S2())
JOBS['bulk_Cu2S'] = lambda: solid(antifluorite('Cu', 'S', 5.57), 'bulk_Cu2S', spin=False, k=(6, 6, 6))
JOBS['bulk_Na2S'] = lambda: solid(antifluorite('Na', 'S', 6.54), 'bulk_Na2S', spin=False, k=(6, 6, 6))
JOBS['bulk_Na2O'] = lambda: solid(antifluorite('Na', 'O', 5.55), 'bulk_Na2O', spin=False, k=(6, 6, 6))
JOBS['bulk_Na'] = lambda: eos_metal('Na', 'bcc', 4.23, 0.0, (10, 10, 10))
JOBS['bulk_Cu2O'] = lambda: solid(cuprite(), 'bulk_Cu2O', spin=False, k=(6, 6, 6))
JOBS['bulk_FeS'] = lambda: solid(nias_FeS(), 'bulk_FeS', U={'Fe': 4.0}, k=(6, 6, 4))
JOBS['bulk_FeO'] = lambda: solid(rocksalt('Fe', 4.33, 4.0), 'bulk_FeO', U={'Fe': 4.0}, k=(6, 6, 6))
JOBS['FeO_clean'] = lambda: feo_energy(False, 'FeO_clean')
JOBS['FeO_Cu'] = lambda: feo_energy(True, 'FeO_Cu')
_PAT = {'A': (1, -1, -1, 1), 'B': (1, 1, -1, -1), 'C': (1, -1, 1, -1), 'FM': (1, 1, 1, 1)}
def _signs():
    return _PAT[json.load(open('hem_pattern.json'))['best']] if os.path.exists('hem_pattern.json') else _PAT['A']
JOBS['hemslab_clean'] = lambda: hem_energy(None, 'hemslab_clean', _signs())
JOBS['hemslab_top'] = lambda: hem_energy('top', 'hemslab_top', _signs())
JOBS['hemslab_bulkFe'] = lambda: hem_energy('bulkFe', 'hemslab_bulkFe', _signs())
JOBS['hemO_clean'] = lambda: hem_energy(None, 'hemO_clean', _signs(), term='O')
JOBS['hemO_Cu'] = lambda: hem_energy('Oatop', 'hemO_Cu', _signs(), term='O')
for _n, _s in (('A', (1, -1, -1, 1)), ('B', (1, 1, -1, -1)), ('C', (1, -1, 1, -1)), ('FM', (1, 1, 1, 1))):
    JOBS['hem_' + _n] = (lambda s=_s, n=_n: solid(hematite_pattern(s), 'hem_' + n, U=4.0))
JOBS['bulk_CuO'] = lambda: solid(cuo(), 'bulk_CuO', k=(4, 4, 4))
JOBS['bulk_MnO'] = lambda: solid(rocksalt('Mn', 4.445, 5.0), 'bulk_MnO', U={'Mn': 3.9}, k=(6, 6, 6))
JOBS['bulk_CoO'] = lambda: solid(rocksalt('Co', 4.26, 3.0), 'bulk_CoO', U={'Co': 3.3}, k=(6, 6, 6))
JOBS['bulk_Cr2O3'] = lambda: solid(corundum_afm('Cr', 4.959, 13.594, 0.3475, 3.0), 'bulk_Cr2O3', U={'Cr': 3.7})
JOBS['bulk_CuMn2O4'] = lambda: solid(spinel('Cu', 'Mn', 8.30, 0.26, False, {'Cu': 1.0, 'Mn': 4.0}), 'bulk_CuMn2O4', U={'Mn': 3.9})
JOBS['bulk_CuCr2O4'] = lambda: solid(spinel('Cu', 'Cr', 8.53, 0.26, False, {'Cu': 1.0, 'Cr': 3.0}), 'bulk_CuCr2O4', U={'Cr': 3.7})
JOBS['bulk_CuCo2O4'] = lambda: solid(spinel('Cu', 'Co', 8.11, 0.26, False, {'Cu': 1.0, 'Co': 1.0}), 'bulk_CuCo2O4', U={'Co': 3.3})
JOBS['bulk_CuAlO2'] = lambda: solid(delafossite('Al', 2.857, 16.96, 0.1075), 'bulk_CuAlO2', spin=False)
JOBS['bulk_Fe2O3'] = lambda: solid(hematite(), 'bulk_Fe2O3', U=4.0)
JOBS['bulk_Al2O3'] = lambda: solid(corundum(), 'bulk_Al2O3', spin=False)
JOBS['bulk_CuFe2O4'] = lambda: solid(spinel(None, None, 8.40, 0.255, True, {}), 'bulk_CuFe2O4', U=4.0)
JOBS['bulk_CuAl2O4'] = lambda: solid(spinel('Cu', 'Al', 8.08, 0.26, False, {'Cu': 1.0}), 'bulk_CuAl2O4')
JOBS['CuMg_top'] = lambda: dict(E=energy(cu_sub(0), C, 'CuMg_top'))
JOBS['CuMg_sub'] = lambda: dict(E=energy(cu_sub(1), C, 'CuMg_sub'))
JOBS['CaO_chain'] = CaO_chain
def _fe(with_cu):
    s, c = fe_sub(with_cu); return dict(E=energy(s, c, 'FeMgO_Cu' if with_cu else 'FeMgO_clean'))
JOBS['FeMgO_clean'] = lambda: _fe(False)
JOBS['FeMgO_Cu'] = lambda: _fe(True)

JOBS.update(JOBS_SCREEN)

# ---- Dec 7: corundum-type slabs (Al2O3, Cr2O3) built like hem_slab; added only, nothing above edited ----
COR = {'Al': dict(a=4.759, c=12.991, z=0.3523, x=0.3064, mag=0.0, signs=(1, 1, 1, 1), U=None),
       'Cr': dict(a=4.959, c=13.594, z=0.3475, x=0.3059, mag=3.0, signs=(1, -1, -1, 1), U=3.7)}

def cor_slab(cat, site=None, vac_total=14.0):
    """Same recipe as hem_slab (conventional hexagonal cell, single cation plane on both faces, inversion symmetric).
    site: None | 'top' (Cu 2.4 A above the top cation) | 'partner' (where the missing cation bilayer partner sits)."""
    from ase.spacegroup import crystal
    p = COR[cat]; cp = [p['a'], p['a'], p['c'], 90, 90, 120]
    mk = lambda prim_: crystal([cat, 'O'], basis=[(0, 0, p['z']), (p['x'], 0, 0.25)], spacegroup=167, cellpar=cp, primitive_cell=prim_)
    conv_ = mk(False); prim = mk(True)
    ids = sorted([x.index for x in prim if x.symbol == cat], key=lambda i: prim.get_scaled_positions()[i][2])
    mp = [0.0] * len(prim)
    for i, sg in zip(ids, p['signs']): mp[i] = sg * p['mag']
    prim.set_initial_magnetic_moments(mp)
    pf = [x for x in prim if x.symbol == cat]
    m = [0.0] * len(conv_)
    for x in conv_:
        if x.symbol != cat: continue
        ok = False
        for q in pf:
            f = np.linalg.solve(prim.cell.array.T, x.position - q.position)
            if np.allclose(f, np.round(f), atol=1e-3):
                m[x.index] = prim.get_initial_magnetic_moments()[q.index]; ok = True; break
        assert ok, 'cation without a primitive-cell match'
    conv_.set_initial_magnetic_moments(m)
    s = conv_.copy(); s.wrap()
    z = s.positions[:, 2]; zlo, zhi = z.min(), z.max()
    partner = None
    if site == 'partner':
        s2 = mk(False).repeat((1, 1, 2)); s2.wrap()
        cand = [x for x in s2 if x.symbol == cat and p['c'] + 0.03 < x.position[2] < p['c'] + 0.53]
        partner = cand[0].position.copy()
    top = [x for x in s if x.symbol == cat and abs(x.position[2] - zhi) < 0.05][0]
    s.set_cell([s.cell[0], s.cell[1], [0, 0, (zhi - zlo) + vac_total]]); s.translate([0, 0, 7.0 - zlo]); s.pbc = (True, True, True)
    if site == 'top':
        s += Atoms('Cu', positions=[[top.position[0], top.position[1], top.position[2] + 2.4]], magmoms=[1.0])
    elif site == 'partner':
        s += Atoms('Cu', positions=[[partner[0], partner[1], partner[2] - zlo + 7.0]], magmoms=[1.0])
    return s

def cor_energy(cat, site, tag):
    s = cor_slab(cat, site)
    z0 = min(a.position[2] for a in s)
    s.set_constraint(FixAtoms(indices=[a.index for a in s if a.symbol != 'Cu' and a.position[2] < z0 + 3.6]))
    c = dict(C, kpts=(3, 3, 1), relax=False, nosym=True)
    if COR[cat]['U']: c['setups'] = {cat: ':d,%.1f' % COR[cat]['U']}
    s.calc = calc(c, tag)
    BFGS(s, logfile=f'{tag}_relax.log', trajectory=f'{tag}.traj').run(fmax=0.05, steps=60)
    return dict(E=s.get_potential_energy(), n=len(s), mag=float(s.get_magnetic_moment()))

for _cat, _pre in (('Al', 'A2'), ('Cr', 'Cr2')):
    for _site, _suf in ((None, 'clean'), ('top', 'top'), ('partner', 'part')):
        JOBS[f'{_pre}_{_suf}'] = (lambda c=_cat, s=_site, t=f'{_pre}_{_suf}': cor_energy(c, s, t))

if __name__ == '__main__':
    name = sys.argv[1]; t0 = time.time()
    out = JOBS[name](); out['wall_s'] = round(time.time() - t0, 1); out['a_MgO'] = A_MGO
    json.dump(out, open(f'res_{name}.json', 'w'), indent=1); print(name, out)
