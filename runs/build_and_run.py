"""Cu/MgO(100) adsorption pilot (GPAW, serial). Usage: build_and_run.py {smoke|pilot} [slab|atom|clean|all]
Benchmark: Liu et al., npj Comput Mater 6, 102 (2020), doi 10.1038/s41524-020-00371-x
  dE_ads = E(M/Surface) - E(M) - E(Surface); (2x2) MgO(100), 4 layers all relaxed, O-atop most stable,
  isolated atom in 15x16x17 A cell, spin-polarised. Paper used VASP PBE-D, 600 eV, 3x3x1 k. Here: GPAW PBE, no D3.
smoke = 2 layers, LCAO dzp, Gamma, loose: timing/plumbing test ONLY, energies NOT converged, not for reporting.
pw = plane waves (no BSSE), 4 layers, 3x3x1 k, bottom 2 layers fixed, rest relaxed, a(MgO) from the 'bulk' step.
  Usage: build_and_run.py pw bulk   then   build_and_run.py pw all"""
import sys, time, json, os
from ase.build import bulk, surface
from ase import Atoms
from ase.constraints import FixAtoms
from ase.optimize import BFGS
from ase.eos import EquationOfState
from gpaw import GPAW, PW

A_MGO = 4.26  # A, approx PBE; replace with bulk-relaxed value for the real run (paper does not state it in main text)
CFG = {
 'smoke': dict(layers=2, vac=6.0, kpts=(1, 1, 1), mode='lcao', basis='dzp', h=0.25, maxiter=40, density=1e-3),
 'pilot': dict(layers=4, vac=7.5, kpts=(3, 3, 1), mode='lcao', basis='dzp', h=0.2,  maxiter=200, density=1e-5),
 'pw':    dict(layers=4, vac=7.5, kpts=(3, 3, 1), mode='pw', ecut=400, maxiter=200, density=1e-5, relax=True),
}
if os.path.exists('bulk_a.json'): A_MGO = json.load(open('bulk_a.json'))['a_A']

def slab(c, with_cu):
    """(2x2) rocksalt (100) slab, square in-plane cell of side 2*a/sqrt2; layer k alternates Mg/O checkerboard."""
    p = A_MGO / 2**0.5; d = A_MGO / 2; n = 2
    atoms = Atoms(pbc=(True, True, True))
    for k in range(c['layers']):
        for i in range(n):
            for j in range(n):
                mg, o = ((0, 0), (.5, .5)) if k % 2 == 0 else (((.5, .5), (0, 0)))
                atoms += Atoms('Mg', positions=[[(i + mg[0]) * p, (j + mg[1]) * p, k * d]])
                atoms += Atoms('O',  positions=[[(i + o[0]) * p,  (j + o[1]) * p,  k * d]])
    top = (c['layers'] - 1) * d
    atoms.set_cell([n * p, n * p, top + 2 * c['vac']])
    atoms.translate([0, 0, c['vac']])
    if with_cu:  # Cu atop a surface O (top layer index layers-1)
        o_top = [a for a in atoms if a.symbol == 'O' and abs(a.position[2] - (top + c['vac'])) < 1e-6][0]
        atoms += Atoms('Cu', positions=[[o_top.position[0], o_top.position[1], top + c['vac'] + 2.0]], magmoms=[1.0])
    return atoms

def calc(c, tag):
    kw = dict(xc='PBE', kpts=c['kpts'], occupations={'name': 'fermi-dirac', 'width': c.get('width', 0.05)}, spinpol=True,
              convergence={'density': c['density']}, maxiter=c['maxiter'], txt=f'{tag}.txt')
    if c.get('mixer'): kw['mixer'] = c['mixer']
    if c.get('nosym'): kw['symmetry'] = 'off'
    if c.get('setups'): kw['setups'] = c['setups']
    if c.get('dipole'): kw['poissonsolver'] = {'dipolelayer': 'xy'}
    if c['mode'] == 'pw': kw['mode'] = PW(c['ecut'])
    else: kw.update(mode=c['mode'], basis=c['basis'], h=c['h'])
    return GPAW(**kw)

def energy(s, c, tag):
    """Single point, or relax everything above the bottom 2 layers when c['relax']."""
    s.calc = calc(c, tag)
    if not c.get('relax'): return s.get_potential_energy()
    z0 = min(a.position[2] for a in s); d = A_MGO / 2
    s.set_constraint(FixAtoms(indices=[a.index for a in s if a.symbol != 'Cu' and a.position[2] < z0 + 1.5 * d]))
    BFGS(s, logfile=f'{tag}_relax.log', trajectory=f'{tag}.traj').run(fmax=0.05, steps=80)
    return s.get_potential_energy()

def bulk_a():
    """PBE lattice constant of MgO by energy-volume fit (PW 400, 4x4x4 k, non-spin)."""
    vols, es = [], []
    for f in (0.97, 0.985, 1.0, 1.015, 1.03):
        b = bulk('MgO', 'rocksalt', a=4.26 * f); b.calc = GPAW(mode=PW(400), xc='PBE', kpts=(4, 4, 4), txt='bulk_mgo.txt')
        vols.append(b.get_volume()); es.append(b.get_potential_energy())
    v0 = EquationOfState(vols, es).fit()[0]
    a = (4 * v0) ** (1 / 3)  # rocksalt primitive cell volume = a^3/4
    json.dump({'a_A': a, 'vols': vols, 'E': es}, open('bulk_a.json', 'w'), indent=1); print('a(MgO)=', a)

if __name__ == '__main__':
    run, what = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else 'all')
    c = CFG[run]; out = {}
    t0 = time.time()
    if what == 'bulk': bulk_a(); sys.exit()
    if what in ('clean', 'all'):
        s = slab(c, False); out['E_surface'] = energy(s, c, f'{run}_clean')
    if what in ('slab', 'all'):
        s = slab(c, True); out['E_Cu_surface'] = energy(s, c, f'{run}_CuMgO')
    if what in ('atom', 'all'):
        a = Atoms('Cu', positions=[[7.5, 8, 8.5]], cell=[15, 16, 17], pbc=False, magmoms=[1.0])
        ac = dict(c, kpts=(1, 1, 1), relax=False); out['E_Cu_atom'] = energy(a, ac, f'{run}_Cu_atom')
    out['wall_s'] = round(time.time() - t0, 1); out['converged_flag'] = 'CHECK *_txt for SCF convergence'
    if all(k in out for k in ('E_surface', 'E_Cu_surface', 'E_Cu_atom')):
        out['dE_ads_eV'] = out['E_Cu_surface'] - out['E_Cu_atom'] - out['E_surface']
    json.dump(out, open(f'{run}_{what}_result.json', 'w'), indent=1); print(out)
