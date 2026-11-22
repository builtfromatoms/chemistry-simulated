# The rest of the data behind the animation:
#   - the optimisation path of water from a rough starting guess, and of CO2 from 150 degrees
#   - the in-plane lone-pair orbital of water, bent and nearly straight (178 degrees)
#   - optimised H2S
#
#   python paths_and_orbitals.py     writes data/paths_and_orbitals.json
#
# B3LYP/def2-TZVP throughout. The orbital surfaces are drawn at +-0.06.
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pyscf_win  # noqa: E402,F401
from pyscf import dft, gto  # noqa: E402
from pyscf.geomopt.geometric_solver import optimize  # noqa: E402
from skimage.measure import marching_cubes  # noqa: E402

BOHR = 0.52917721092
HARTREE_EV = 27.2114
OUT = Path(__file__).resolve().parent / "data" / "paths_and_orbitals.json"


def rks(geo):
    mol = gto.M(atom=geo, basis="def2-tzvp", verbose=0, max_memory=3000)
    mf = dft.RKS(mol)
    mf.xc = "b3lyp"
    return mol, mf


def optimisation_path(geo, symbols):
    mol, mf = rks(geo)
    steps = [{"xyz": (mol.atom_coords() * BOHR).round(4).tolist(), "E": None}]

    def record(env):
        if env.get("mol") is None:
            return
        xyz = (env["mol"].atom_coords() * BOHR).round(4).tolist()
        if xyz != steps[-1]["xyz"]:  # the first call repeats the starting geometry
            steps.append({"xyz": xyz, "E": env.get("energy", env.get("e_tot"))})

    t = time.perf_counter()
    final = (optimize(mf, maxsteps=60, callback=record).atom_coords() * BOHR).round(4).tolist()
    if steps[-1]["xyz"] != final:
        steps.append({"xyz": final, "E": None})
    for s in steps:
        s["E"] = None if s["E"] is None else float(s["E"])
    return {"symbols": symbols, "steps": steps, "seconds": round(time.perf_counter() - t, 1)}


def angle(xyz):
    x = np.array(xyz)
    v1, v2 = x[1] - x[0], x[2] - x[0]
    return float(np.degrees(np.arccos(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2))))


def water(theta, r):
    t = np.radians(theta) / 2
    return f"O 0 0 0; H 0 {r * np.sin(t):.6f} {r * np.cos(t):.6f}; H 0 {-r * np.sin(t):.6f} {r * np.cos(t):.6f}"


def in_plane_lone_pair(theta, r, iso=0.06, step=0.09):
    """Of the two highest occupied orbitals, the one that is symmetric with respect to the
    molecular plane (x is perpendicular to it). The other one is the out-of-plane p orbital."""
    mol, mf = rks(water(theta, r))
    mf.kernel()
    nocc = mol.nelectron // 2
    lo = np.array([-3.2, -3.2, -3.2])
    axes = [np.arange(lo[i], -lo[i] + step, step) for i in range(3)]
    pts = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)
    ao = mol.eval_gto("GTOval", pts / BOHR)
    best = None
    for k in (nocc - 1, nocc - 2):
        psi = (ao @ mf.mo_coeff[:, k]).reshape([len(a) for a in axes])
        antisym = np.sum((psi - psi[::-1]) ** 2) / np.sum((psi + psi[::-1]) ** 2)
        if best is None or antisym < best[0]:
            best = (antisym, k, psi)
    _, k, psi = best
    out = {"theta": theta, "index_from_homo": int(nocc - 1 - k),
           "energy_eV": round(float(mf.mo_energy[k] * HARTREE_EV), 3), "lobes": []}
    for sign in (1, -1):
        if (sign * psi).max() < iso:
            continue
        v, f, n, _ = marching_cubes(sign * psi, iso, spacing=(step,) * 3)
        out["lobes"].append({"sign": sign, "verts": (v + lo).round(3).ravel().tolist(),
                             "normals": (-n).round(3).ravel().tolist(), "faces": f.ravel().tolist()})
    xyz = (mol.atom_coords() * BOHR).round(4).tolist()
    out["atoms"] = [["O", *xyz[0]], ["H", *xyz[1]], ["H", *xyz[2]]]
    return out


t0 = time.perf_counter()
data = {"method": "B3LYP/def2-TZVP (PySCF), optimiser geomeTRIC"}
data["water_opt"] = optimisation_path(water(125, 1.05), ["O", "H", "H"])
data["co2_opt"] = optimisation_path("C 0 0 0; O 0 1.121 0.300; O 0 -1.121 0.300", ["C", "O", "O"])
h2s = optimisation_path("S 0 0 0; H 0 0.96 0.93; H 0 -0.96 0.93", ["S", "H", "H"])
data["h2s"] = {"symbols": h2s["symbols"], "xyz": h2s["steps"][-1]["xyz"],
               "angle_deg": round(angle(h2s["steps"][-1]["xyz"]), 2)}
w = data["water_opt"]["steps"][-1]["xyz"]
r_eq = float(np.linalg.norm(np.array(w[1]) - np.array(w[0])))
data["orbital_bent"] = in_plane_lone_pair(round(angle(w), 2), r_eq)
data["orbital_straight"] = in_plane_lone_pair(178.0, 0.9363)  # O-H relaxed near straight, from bend_scan
data["seconds_total"] = round(time.perf_counter() - t0, 1)
OUT.parent.mkdir(exist_ok=True)
OUT.write_text(json.dumps(data, separators=(",", ":")))

for key in ("water_opt", "co2_opt"):
    print(key, " -> ".join(f"{angle(s['xyz']):.1f}" for s in data[key]["steps"]))
print("H2S", data["h2s"]["angle_deg"])
for key in ("orbital_bent", "orbital_straight"):
    o = data[key]
    print(f"{key}: {o['theta']} deg, {o['energy_eV']} eV")
