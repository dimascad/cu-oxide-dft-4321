# Cu on oxide surfaces: DFT calculations for MSE 4321

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/dimascad/cu-oxide-dft-4321/blob/main/Cu_Capstone_Reproduce.ipynb)

Question: can an oxide surface hold Cu from molten steel more strongly than Cu dissolved in the steel? The binding energy of one Cu atom on each surface is computed with GPAW (plane-wave DFT, PBE, spin-polarized; ASE 3.29, GPAW 26.7).

## Run it three ways

1. **In Colab (about 10 minutes).** Click the badge above and choose Runtime > Run all. The first cell installs GPAW and ASE, the second clones this repo.
2. **Locally.** Download `Cu_Capstone_Reproduce.ipynb` and `cu_capstone_data.zip` (or clone this repo), run `pip install ase gpaw jupyter`, and open the notebook. With the repo cloned the zip is not needed.
3. **Read the results without running anything.** [`Cu_Capstone_Reproduce_executed.ipynb`](Cu_Capstone_Reproduce_executed.ipynb) is the same notebook with all outputs saved, so GitHub shows every number and figure. It was run with `RUN_WARM = True`, so it also shows the warm-restart results (Cu atom 51 s, MgO(100) slab 16 min, slab + Cu 24 min on a heavily loaded laptop; all three within 0.001 eV of the Mac logs).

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

## Cost of the large calculations (one core, Apple laptop, wall time from the logs)

| Calculation | Hours |
|---|---|
| MgO(100) slab + Cu, relaxed | 1.8 |
| MgO(100) slab, Cu atom and bulk setup (whole benchmark set) | 2.8 |
| Fe2O3(0001) clean slab | 5.6 |
| Fe2O3(0001) + Cu, best site (Fe bilayer) | 5.9 |
| Fe2O3(0001) + Cu, atop Fe | 9.7 |
| Fe-substituted MgO + Cu | 10.2 |
| O-terminated Fe2O3(0001) clean | 22.8 |

These are the reason the notebook loads the stored energies for the large slabs and offers the warm restart as the check.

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
