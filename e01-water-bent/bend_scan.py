# Bending water by hand: energy as the H-O-H angle is set from 80 to 180 degrees,
# with the O-H length relaxed at every angle. Also optimises H2S and CO2.
#
#   python bend_scan.py      writes data/bend_scan.json (about a minute on a laptop)
#
# Same level as water.py: B3LYP/def2-TZVP.
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pyscf_win  # noqa: E402,F401
from pyscf import dft, gto  # noqa: E402
from pyscf.geomopt.geometric_solver import optimize  # noqa: E402

HARTREE_KCAL = 627.509
HARTREE_EV = 27.2114
BOHR = 0.52917721092
OUT = Path(__file__).resolve().parent / "data" / "bend_scan.json"


def energy(r, theta):
    """water with both O-H = r (angstrom) and angle theta (degrees)"""
    t = np.radians(theta) / 2
    geo = (f"O 0 0 0; H 0 {r * np.sin(t):.6f} {r * np.cos(t):.6f}; "
           f"H 0 {-r * np.sin(t):.6f} {r * np.cos(t):.6f}")
    mf = dft.RKS(gto.M(atom=geo, basis="def2-tzvp", verbose=0, max_memory=3000))
    mf.xc = "b3lyp"
    mf.conv_tol = 1e-9
    return mf.kernel()


def optimised_angle(geo):
    mf = dft.RKS(gto.M(atom=geo, basis="def2-tzvp", verbose=0, max_memory=3000))
    mf.xc = "b3lyp"
    x = optimize(mf, maxsteps=60).atom_coords() * BOHR
    v1, v2 = x[1] - x[0], x[2] - x[0]
    angle = np.degrees(np.arccos(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2)))
    return float(angle), float((np.linalg.norm(v1) + np.linalg.norm(v2)) / 2)


t0 = time.perf_counter()
angles = sorted(set(list(range(80, 181, 5)) + [105.25]))
scan, r = [], 0.97
for theta in reversed(angles):  # start straight; each step starts from the last bond length
    res = minimize_scalar(lambda x: energy(x, theta), bounds=(r - 0.06, r + 0.06),
                          method="bounded", options={"xatol": 1e-4})
    r = res.x
    scan.append({"angle": theta, "E_hartree": res.fun, "r_oh": round(r, 4)})
scan.sort(key=lambda s: s["angle"])
emin = min(s["E_hartree"] for s in scan)
for s in scan:
    s["dE_kcal"] = round((s["E_hartree"] - emin) * HARTREE_KCAL, 2)
    s["dE_eV"] = round((s["E_hartree"] - emin) * HARTREE_EV, 3)
    s["E_hartree"] = round(s["E_hartree"], 7)
t_scan = time.perf_counter() - t0

h2s = optimised_angle("S 0 0 0; H 0 0.96 0.93; H 0 -0.96 0.93")
co2 = optimised_angle("C 0 0 0; O 0 1.121 0.300; O 0 -1.121 0.300")  # started bent, at 150 degrees

straight = next(s for s in scan if s["angle"] == 180)
OUT.parent.mkdir(exist_ok=True)
OUT.write_text(json.dumps({
    "method": "B3LYP/def2-TZVP (PySCF); O-H length relaxed at each angle",
    "water_scan": scan,
    "water_linear_cost": {"kcal_mol": straight["dE_kcal"], "eV": straight["dE_eV"]},
    "h2s": {"angle_deg": round(h2s[0], 2), "sh_angstrom": round(h2s[1], 4), "experiment_angle_deg": 92.11},
    "co2": {"angle_deg": round(co2[0], 2), "co_angstrom": round(co2[1], 4), "started_from_deg": 150.0},
    "seconds": {"scan": round(t_scan, 1), "total": round(time.perf_counter() - t0, 1)},
}, indent=1))

print("angle   dE (kcal/mol)   O-H (A)")
for s in scan:
    print(f"{s['angle']:6.1f}  {s['dE_kcal']:10.2f}     {s['r_oh']:.4f}")
print(f"straight water costs {straight['dE_kcal']} kcal/mol ({straight['dE_eV']} eV)")
print(f"H2S {h2s[0]:.2f} deg (measured 92.11), CO2 {co2[0]:.2f} deg")
