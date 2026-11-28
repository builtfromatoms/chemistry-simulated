# Chemistry Simulated

Code and data for the YouTube series *Chemistry Simulated* on Built From Atoms.
Each episode asks one question and answers it with a calculation that runs on an ordinary laptop.
The numbers and shapes in the videos come from the scripts in this repository.

| Episode | Video | Folder |
|---|---|---|
| 1. Why is water bent? | [Why Water Is Bent: DFT on H2O in PySCF](https://youtu.be/grrWGlfedA4) | [`e01-water-bent`](e01-water-bent) |
| 2. Why are carrots orange? | [Why Carrots Are Orange: TDDFT on Beta-Carotene in PySCF](https://youtu.be/wjGWBKl0Sec) | [`e02-carrots-orange`](e02-carrots-orange) |
| 3. Why does carbon dioxide trap heat? | [Why CO2 Traps Heat: Calculating IR Absorption in PySCF](https://youtu.be/vUXx2JkOhok) | [`e03-co2-heat`](e03-co2-heat) |

## Running the scripts

Python 3.12 and the packages in `requirements.txt`:

```
python -m venv .venv
.venv/bin/pip install -r requirements.txt        # on Windows: .venv\Scripts\pip
cd e01-water-bent
python water.py
```

Each script writes its results to `data/` in the episode folder. The files we got are already there,
so you can compare your run with ours. Small differences in the last digits are normal between
machines and library versions.

If a script stops with `malloc(...) failed`, it ran out of memory. Setting `OMP_NUM_THREADS=4` before
running it lowers the memory use at the cost of some speed.

On Windows, PySCF 2.15 sometimes fails to load one of its libraries. `pyscf_win.py` works around that
and is imported by every script; it does nothing on other systems.

## What the calculations are

Density functional theory, run with [PySCF](https://pyscf.org): B3LYP for shapes and energies, and
time-dependent DFT (TDDFT) with B3LYP and CAM-B3LYP for light absorption.
Geometries are optimised with [geomeTRIC](https://github.com/leeping/geomeTRIC).
It is a standard method, not the most accurate one available, and each episode ends with where it misses.
The measured values we compare with are listed in each episode's README together with their sources.

## Licence

Code: MIT (see `LICENSE`). Data in the `data/` folders: CC BY 4.0 (see `LICENSE-DATA`).
If you use something from here, a link back to the channel or this repository is enough.
