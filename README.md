# Cu on oxide surfaces: DFT calculations for MSE 4321

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/dimascad/cu-oxide-dft-4321/blob/main/Cu_Capstone_Reproduce.ipynb)

Question: can an oxide surface hold Cu from molten steel more strongly than Cu dissolved in the steel? The binding energy of one Cu atom on each surface is computed with GPAW (plane-wave DFT, PBE, spin-polarized; ASE 3.29, GPAW 26.7).

## Run it three ways

1. **In Colab (about 10 minutes).** Click the badge above and choose Runtime > Run all. The first cell installs GPAW and ASE, the second clones this repo.
2. **Locally.** Download `Cu_Capstone_Reproduce.ipynb` and `cu_capstone_data.zip` (or clone this repo), run `pip install ase gpaw jupyter`, and open the notebook. With the repo cloned the zip is not needed.
3. **Read the results without running anything.** [`Cu_Capstone_Reproduce_executed.ipynb`](Cu_Capstone_Reproduce_executed.ipynb) is the same notebook with all outputs saved, so GitHub shows every number and figure. It was run with `RUN_WARM = True`, so it also shows the warm-restart results (Cu atom 47 s, MgO(100) slab 17 min, slab + Cu 17 min on one laptop core; all three within 0.0004 eV of the Mac logs).

Every slide number is printed with `matches slide: PASS` or `FAIL` next to it.

## Which cells run live and which load saved results

| Part | What it does | Time |
|---|---|---|
| Section 1, live | bulk Cu, isolated Cu atom, O2, bulk MgO, each with GPAW | about 3 min on a laptop core, maybe 8 min on Colab |
| Sections 2 to 4, saved | recompute every slide number and figure from the stored energies | seconds |
| Section 5, warm restart (`RUN_WARM = True`) | one SCF each from the stored relaxed geometry: MgO(100) slab (12 min), MgO(100) + Cu (13 min), Cu atom (1 min); must match the Mac logs within 0.01 eV | about 26 min on a laptop core, allow 1 h on Colab |
| Section 6, raw logs | rebuild each binding energy from the last `Extrapolated:` line of the GPAW logs in `runs/` | seconds |
| Section 7, long tier (`RUN_LONG = True`) | rerun the full MgO(100) + Cu relaxation; writes the geometry after every step to Google Drive (or a local folder) and resumes from the last frame if the session dies | hours |

Sections 5 and 7 are off by default so that Run all finishes in minutes.

## Cost of the large calculations

Total job wall time on one Mac core, taken from `wall_s` in the `res_*.json` files (`pw_all_result.json` for MgO). Each includes the geometry relaxation.

| Calculation | JSON file | Hours |
|---|---|---|
| MgO(100) benchmark set: clean slab, slab + Cu, Cu atom | `pw_all_result.json` | 2.8 |
| Fe2O3(0001) clean slab | `res_hemslab_clean.json` | 5.6 |
| Fe2O3(0001) + Cu, best site (Fe bilayer) | `res_hemslab_bulkFe.json` | 5.9 |
| Fe2O3(0001) + Cu, atop Fe | `res_hemslab_top.json` | 9.7 |
| Fe-substituted MgO + Cu | `res_FeMgO_Cu.json` | 10.2 |
| O-terminated Fe2O3(0001) clean | `res_hemO_clean.json` | 22.8 |

These are the reason the notebook loads the stored energies for the large slabs and offers the warm restart as the check.

## Which numbers are on which slide

Slide numbers refer to the final talk: 1 objective, 2 where this comes from (Ellingham), 3 variables, 4 strategy, 5 activity and carbon, 6 model description, 7 E_trap results, 8 hematite surface free energy vs oxygen potential, 9 host screen and CALPHAD, 10 mechanisms and why these oxides, 11 assessment of the approach, 12 assessment of the model, 13 references.

| Slide | Numbers | Notebook section |
|---|---|---|
| 4, 5 | kT ln(1/a_Cu) = 0.57 eV; oxygen levels Delta mu_O = -2.23, -3.89, -6.39 eV | 1.3, 2.3 |
| 7 | E_trap on every surface (Fig. 5); MgO(100) -0.90 / +2.58 / +3.15 eV; Fe2O3 Fe-bilayer -2.25 / +1.23 / +1.80 eV (Table 4); Cu-O 2.04 A (Fig. 6) | 2.1, 2.3, 2.4, 6 |
| 8 | Surface free energies 1.46, 5.21, 7.03, 9.76 J/m2; crossover +1.20 eV, about 3e18 atm (Table 5, Fig. 7) | 2.4 |
| 9 | Delafossite screen (Fig. 8, kJ per Cu) | 2.6 |
| 9 | CALPHAD phases and L_Cu (Table 6) | input from senior design, not recomputed here |
| 10 | CuCrO2 -30 kJ per Cu; best hematite site +1.80 eV | 2.6, 2.3 |
| 11 | -0.90 eV vs +2.58 eV; atop Fe +2.66 eV, Fe bilayer +1.23 eV | 2.1, 2.3 |
| 12 | Liu comparison: -0.90 vs -1.16 eV, cell 6.005 vs 8.414 A, 0.26 eV gap (Table 8); convergence shifts; Cu cohesive energy 3.48 eV | 1.2, 2.1, 2.2 |
| not on a slide | Cu:Fe site ratio, O-vacancy and adatom energies, spinel formation energies (backup material) | 2.5, 2.6 |

## Files

| Path | Contents |
|---|---|
| `Cu_Capstone_Reproduce.ipynb` | The reproduction notebook |
| `Cu_Capstone_Reproduce_executed.ipynb` | The same notebook with outputs saved |
| `cu_capstone_data.zip` | Result files only (fallback if the clone fails) |
| `runs/` | The working directory of the calculations: `build_and_run.py` (MgO slab and Cu), `jobs.py` (all other jobs), `analyze.py`, `run_queue.sh`, the raw GPAW logs (`*.txt`), relaxation logs (`*_relax.log`), final geometries (`*.traj`), result files (`res_*.json`) |
| `data/` | Result files used by the notebook, plus copies of the job definitions |
| `MANIFEST.sha256` | SHA-256 of every file |

## Settings used for every calculation

PBE, plane waves with a 400 eV cutoff, PAW datasets from GPAW, Fermi-Dirac smearing 0.05 eV, spin-polarized, density convergence 1e-5, k-points 3x3x1 for slabs, relaxation with BFGS to a largest force of 0.05 eV/Angstrom. Hubbard U (Fe 4.0, Cr 3.7, Mn 3.9, Co 3.3 eV) on the transition-metal oxides. Slabs are periodic in x and y with vacuum along z.

## Reference

C.-Y. Liu, S. Zhang, D. Martinez, M. Li, T. P. Senftle, npj Comput. Mater. 6, 102 (2020), doi:10.1038/s41524-020-00371-x (MgO(100) benchmark).

## Rerun a calculation from scratch

Every large result comes from one command, `python jobs.py NAME` (files in `data/job_definitions/`). Names and the wall time each took on the Mac (one core) are listed in section 8 of the notebook, for example `bulk_Cu` (about 2 minutes), `vac_clean` (MgO slab with an O vacancy, 2.4 hours), `hemslab_bulkFe` (hematite with Cu at the best site, 5.9 hours).

- Laptop or workstation: `sh rerun/run_job.sh NAME`
- Cluster (SLURM): `sbatch rerun/run_job_slurm.sh NAME` (template, edit the account and module lines)
- Colab: set `RUN_JOB = True` and `JOB = 'NAME'` in section 8 of the notebook. It runs in the background, writes to Google Drive and compares the energy with the saved one.

The result file `res_NAME.json` should match `data/res_NAME.json` to within about 0.01 eV in the energy.
