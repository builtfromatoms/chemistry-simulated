# Beta-carotene (C40H56): shape and light absorption, with the same methods as polyenes.py.
#
#   python carotene.py                    CAM-B3LYP only (what the video uses), writes data/beta_carotene.json
#   python carotene.py --xc camb3lyp,b3lyp
#
# Starts from the PubChem 3D conformer (CID 5280489, data/beta-carotene-pubchem-5280489.sdf), optimises it
# with B3LYP/def2-SVP (density fitting, geomeTRIC), then computes the two lowest singlet excitations with
# TDDFT/def2-SVP and keeps the brightest. It also reports how far each end ring is turned out of the plane
# of the chain (the C5=C6-C7=C8 dihedral in carotenoid numbering).
#
# On our laptop the optimisation took 3 h 21 min (35 steps) and the CAM-B3LYP excitations 9 h 46 min.
# Everything is saved as it goes in data/beta_carotene_partial.json. If the run stops, start it again:
# it continues from the last optimisation step, or skips the parts that are already done.
# PySCF writes its full log to data/beta_carotene.log and data/beta_carotene_tddft.log.
import argparse
import json
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pyscf_win  # noqa: E402,F401
from pyscf import dft, gto, tddft  # noqa: E402
from pyscf.geomopt.geometric_solver import optimize  # noqa: E402

HC_NM = 1239.84193
HARTREE_EV = 27.2114
BOHR = 0.52917721092
DATA = Path(__file__).resolve().parent / "data"
PARTIAL = DATA / "beta_carotene_partial.json"

sdf = (DATA / "beta-carotene-pubchem-5280489.sdf").read_text().splitlines()
n_atoms, n_bonds = int(sdf[3][:3]), int(sdf[3][3:6])
atoms = [(line.split()[3], *map(float, line.split()[:3])) for line in sdf[4:4 + n_atoms]]
bonds = [(int(line[:3]) - 1, int(line[3:6]) - 1, int(line[6:9])) for line in sdf[4 + n_atoms:4 + n_atoms + n_bonds]]


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - b0 @ b1 * b1, b2 - b2 @ b1 * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def ring_twists(xyz):
    """Dihedral across the single bond that joins each ring to the chain: ring C=C, then chain C=C."""
    double = {(i, j) for i, j, o in bonds if o == 2} | {(j, i) for i, j, o in bonds if o == 2}
    nbr = {}
    for i, j, _ in bonds:
        nbr.setdefault(i, []).append(j)
        nbr.setdefault(j, []).append(i)
    out = []
    for i, j, order in bonds:
        if order != 1 or atoms[i][0] != "C" or atoms[j][0] != "C":
            continue
        di = [k for k in nbr[i] if (i, k) in double]
        dj = [k for k in nbr[j] if (j, k) in double]
        if not di or not dj:
            continue
        ci = sum(atoms[k][0] == "C" for k in nbr[i])
        cj = sum(atoms[k][0] == "C" for k in nbr[j])
        # i is ring carbon C6 (three carbon neighbours), di[0] is ring carbon C5, j and dj[0] are in the chain
        if ci == 3 and cj == 2 and sum(atoms[k][0] == "C" for k in nbr[di[0]]) == 3:
            out.append(abs(dihedral(xyz[di[0]], xyz[i], xyz[j], xyz[dj[0]])))
    return [round(d, 1) for d in out]


def excitations(mol, xc, nstates=2):
    mf = dft.RKS(mol).density_fit()
    mf.xc = xc
    mf.max_memory = 4000
    mf.kernel()
    td = tddft.TDDFT(mf)
    td.nstates = nstates
    td.verbose = 5          # logs every Davidson iteration, so the long run can be followed
    td.kernel()
    e = np.array(td.e) * HARTREE_EV
    f = np.array(td.oscillator_strength())
    i = int(np.argmax(f))
    if i == nstates - 1:
        print(f"note: with {xc} the brightest state is the highest one computed; a brighter one may lie above")
    return {"states_eV": e.round(3).tolist(), "f": f.round(3).tolist(),
            "bright_eV": round(float(e[i]), 3), "bright_nm": round(HC_NM / float(e[i]), 1),
            "bright_f": round(float(f[i]), 3)}


ap = argparse.ArgumentParser()
ap.add_argument("--xc", default="camb3lyp", help="camb3lyp, b3lyp or both separated by a comma")
args = ap.parse_args()

result = json.loads(PARTIAL.read_text()) if PARTIAL.exists() else {
    "formula": "C40H56", "source": "PubChem CID 5280489 (3D conformer), then optimised",
    "method": "geometry B3LYP/def2-SVP (DF); TDDFT/def2-SVP (DF), 2 singlets",
    "bonds": bonds, "opt_steps": [], "clock": {"started": datetime.now().isoformat(timespec="seconds")},
    "seconds": {}}
steps = result["opt_steps"]     # every optimisation step with its clock time (used for the time-lapse)
t0 = time.perf_counter() - result["seconds"].get("so_far", 0.0)


def save():
    result["seconds"]["so_far"] = round(time.perf_counter() - t0, 1)
    PARTIAL.write_text(json.dumps(result))


def record(env):
    if env.get("mol") is None:
        return
    xyz = (env["mol"].atom_coords() * BOHR).round(3).tolist()
    if steps and xyz == steps[-1]["xyz"]:
        return
    e = env.get("energy", env.get("e_tot"))
    steps.append({"clock": datetime.now().isoformat(timespec="seconds"),
                  "elapsed_s": round(time.perf_counter() - t0, 1),
                  "E": None if e is None else float(e), "xyz": xyz})
    save()
    print(f"step {len(steps):2d}  E = {steps[-1]['E']}  ({steps[-1]['elapsed_s'] / 60:.0f} min)", flush=True)


if "atoms" not in result:
    start = "; ".join(f"{s} {x} {y} {z}" for s, x, y, z in atoms)
    if steps:
        start = "; ".join(f"{a[0]} {x} {y} {z}" for a, (x, y, z) in zip(atoms, steps[-1]["xyz"]))
        print(f"continuing from optimisation step {len(steps)}", flush=True)
    else:
        print("ring twists in the PubChem start:", ring_twists(np.array([a[1:] for a in atoms])), flush=True)
    mol = gto.M(atom=start, basis="def2-svp", verbose=4, output=str(DATA / "beta_carotene.log"), max_memory=4000)
    mf = dft.RKS(mol).density_fit()
    mf.xc = "b3lyp"
    mol = optimize(mf, maxsteps=60, callback=record)
    xyz = mol.atom_coords() * BOHR
    result["atoms"] = [[mol.atom_symbol(i), *xyz[i].round(4).tolist()] for i in range(mol.natm)]
    result["ring_twist_deg"] = ring_twists(xyz)
    result["seconds"]["optimise"] = round(time.perf_counter() - t0, 1)
    result["clock"]["optimised"] = datetime.now().isoformat(timespec="seconds")
    save()
    print("ring twists after optimisation:", result["ring_twist_deg"], flush=True)

mol = gto.M(atom=[[a[0], tuple(a[1:])] for a in result["atoms"]], basis="def2-svp", verbose=4,
            output=str(DATA / "beta_carotene_tddft.log"), max_memory=4000)
names = {"camb3lyp": "CAM-B3LYP", "b3lyp": "B3LYP"}
for xc in args.xc.split(","):
    key = names[xc]
    if key in result:
        continue
    result[key] = excitations(mol, xc)
    result["clock"][key] = datetime.now().isoformat(timespec="seconds")
    save()
    print(key, result[key]["bright_nm"], "nm", flush=True)

result["seconds"]["total"] = round(time.perf_counter() - t0, 1)
result["seconds"].pop("so_far", None)
(DATA / "beta_carotene.json").write_text(json.dumps(result, indent=1))
print("done:", result["seconds"])
