# Light absorption of the simplest conjugated chains, H-(CH=CH)n-H, for n = 1 to 11.
#
#   python polyenes.py               all chains, writes data/polyenes/n01.json ... n11.json
#   python polyenes.py --only 1,2,3  just these chains
#
# For each chain: build a flat all-trans geometry, optimise it (B3LYP/def2-SVP with density fitting,
# geomeTRIC), then compute the six lowest singlet excitations with TDDFT, once with B3LYP and once
# with CAM-B3LYP (def2-SVP), and keep the brightest one (largest oscillator strength).
# A chain that already has a file in data/polyenes is skipped, so the run can be stopped and restarted.
# The short chains take seconds; n = 11 took two and a half hours on our laptop.
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pyscf_win  # noqa: E402,F401
from pyscf import dft, gto, tddft  # noqa: E402
from pyscf.geomopt.geometric_solver import optimize  # noqa: E402

HC_NM = 1239.84193     # eV * nm
HARTREE_EV = 27.2114
BOHR = 0.52917721092
OUT = Path(__file__).resolve().parent / "data" / "polyenes"


def polyene(n):
    """Flat all-trans H-(CH=CH)n-H in the xy plane, as a PySCF geometry string."""
    C, H = [], []
    angle = np.radians(124.0)
    pos = np.zeros(2)
    d = np.array([1.0, 0.0])
    C.append(pos.copy())
    for i in range(2 * n - 1):
        length = 1.34 if i % 2 == 0 else 1.46       # double, single, double, ...
        turn = (np.pi - angle) * (1 if i % 2 == 0 else -1)
        c, s = np.cos(turn), np.sin(turn)
        d = np.array([c * d[0] - s * d[1], s * d[0] + c * d[1]])
        pos = pos + length * d
        C.append(pos.copy())
    C = np.array(C)
    for i, p in enumerate(C):
        nb = [C[j] for j in (i - 1, i + 1) if 0 <= j < len(C)]
        v = sum((p - q) / np.linalg.norm(p - q) for q in nb)
        if len(nb) == 1:                             # end carbon: two hydrogens, 60 degrees either side
            b = v / np.linalg.norm(v)
            perp = np.array([-b[1], b[0]])
            for sign in (1, -1):
                H.append(p + 1.09 * (b * np.cos(np.radians(60)) + sign * perp * np.sin(np.radians(60))))
        else:
            H.append(p + 1.09 * v / np.linalg.norm(v))
    atoms = [("C", *c, 0.0) for c in C] + [("H", *h, 0.0) for h in H]
    return "; ".join(f"{s} {x:.4f} {y:.4f} {z:.4f}" for s, x, y, z in atoms)


def excitations(mol, xc, nstates=6):
    mf = dft.RKS(mol).density_fit()
    mf.xc = xc
    mf.kernel()
    td = tddft.TDDFT(mf)
    td.nstates = nstates
    td.kernel()
    e = np.array(td.e) * HARTREE_EV
    f = np.array(td.oscillator_strength())
    i = int(np.argmax(f))
    return {"states_eV": e.round(3).tolist(), "f": f.round(3).tolist(),
            "bright_eV": round(float(e[i]), 3), "bright_nm": round(HC_NM / float(e[i]), 1),
            "bright_f": round(float(f[i]), 3)}


ap = argparse.ArgumentParser()
ap.add_argument("--nmax", type=int, default=11)
ap.add_argument("--only", default="", help="comma-separated chain lengths, e.g. 1,2,3")
args = ap.parse_args()
todo = [int(x) for x in args.only.split(",")] if args.only else list(range(1, args.nmax + 1))
OUT.mkdir(parents=True, exist_ok=True)

for n in todo:
    path = OUT / f"n{n:02d}.json"
    if path.exists():
        print(f"n={n:2d}: already in {path.name}, skipped")
        continue
    t0 = time.perf_counter()
    mol = gto.M(atom=polyene(n), basis="def2-svp", verbose=0, max_memory=4000)
    mf = dft.RKS(mol).density_fit()
    mf.xc = "b3lyp"
    mol = optimize(mf, maxsteps=80)
    t_opt = time.perf_counter() - t0
    xyz = (mol.atom_coords() * BOHR).round(4).tolist()
    symbols = [mol.atom_symbol(i) for i in range(mol.natm)]
    result = {"n": n, "formula": f"C{2 * n}H{2 * n + 2}",
              "atoms": [[s, *p] for s, p in zip(symbols, xyz)],
              "method": "geometry B3LYP/def2-SVP (DF); TDDFT/def2-SVP (DF), 6 singlets"}
    for xc, key in (("b3lyp", "B3LYP"), ("camb3lyp", "CAM-B3LYP")):
        result[key] = excitations(mol, xc)
    result["seconds"] = {"optimise": round(t_opt, 1), "total": round(time.perf_counter() - t0, 1)}
    path.write_text(json.dumps(result, indent=1))
    print(f"n={n:2d} {result['formula']:8s} B3LYP {result['B3LYP']['bright_nm']:6.1f} nm   "
          f"CAM-B3LYP {result['CAM-B3LYP']['bright_nm']:6.1f} nm   ({result['seconds']['total']:.0f} s)", flush=True)
