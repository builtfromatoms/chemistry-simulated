# Water: optimised geometry, dipole moment, and the electron density surface
# coloured by electrostatic potential (the cloud shown in the video).
#
#   python water.py          writes data/water.json
#
# B3LYP/def2-TZVP, geometry optimised with geomeTRIC. The surface is the
# 0.002 e/bohr^3 density contour, and the potential is evaluated on its vertices.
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

BOHR = 0.52917721092  # angstrom
ISO = 0.002           # e/bohr^3
GRID = 0.10           # angstrom
OUT = Path(__file__).resolve().parent / "data" / "water.json"

t0 = time.perf_counter()
mol = gto.M(atom="O 0 0 0.117; H 0 0.757 -0.469; H 0 -0.757 -0.469", basis="def2-tzvp", verbose=0)
mf = dft.RKS(mol)
mf.xc = "b3lyp"
mol_eq = optimize(mf, maxsteps=50)
t_opt = time.perf_counter() - t0

mf = dft.RKS(mol_eq)
mf.xc = "b3lyp"
energy = mf.kernel()
dm = mf.make_rdm1()

xyz = mol_eq.atom_coords() * BOHR
v1, v2 = xyz[1] - xyz[0], xyz[2] - xyz[0]
angle = np.degrees(np.arccos(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2)))
r_oh = (np.linalg.norm(v1) + np.linalg.norm(v2)) / 2
dipole = np.linalg.norm(mf.dip_moment(unit="Debye", verbose=0))

# density on a grid around the molecule, then the isosurface
lo, hi = xyz.min(0) - 3.2, xyz.max(0) + 3.2
axes = [np.arange(lo[i], hi[i] + GRID, GRID) for i in range(3)]
pts = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)
ao = mol_eq.eval_gto("GTOval", pts / BOHR)
rho = np.einsum("pi,ij,pj->p", ao, dm, ao).reshape([len(a) for a in axes])
verts, faces, normals, _ = marching_cubes(rho, ISO, spacing=(GRID,) * 3)
verts += lo
normals = -normals  # marching_cubes points them inwards here

# electrostatic potential on the surface, in kcal/mol for a +1 test charge
r = verts / BOHR
v_nuc = sum(Z / np.linalg.norm(r - R, axis=1) for Z, R in zip(mol_eq.atom_charges(), mol_eq.atom_coords()))
v_el = np.zeros(len(r))
for i in range(0, len(r), 2000):
    v_el[i:i + 2000] = np.einsum("gij,ij->g", mol_eq.intor("int1e_grids", grids=r[i:i + 2000]), dm)
esp = (v_nuc - v_el) * 627.509
t_all = time.perf_counter() - t0

masses = mol_eq.atom_mass_list()
com = (xyz * masses[:, None]).sum(0) / masses.sum()
result = {
    "method": "B3LYP/def2-TZVP (PySCF), geometry optimised with geomeTRIC",
    "atoms": [[s, *(p - com).round(4).tolist()] for s, p in zip(["O", "H", "H"], xyz)],
    "angle_deg": round(float(angle), 2),
    "oh_angstrom": round(float(r_oh), 4),
    "energy_hartree": round(float(energy), 6),
    "dipole_debye": round(float(dipole), 3),
    "experiment": {"angle_deg": 104.48, "oh_angstrom": 0.958, "dipole_debye": 1.857,
                   "source": "NIST CCCBDB (Hoy and Bunker 1979; Shostak et al. 1991)"},
    "surface": {"iso": ISO, "units": "e/bohr^3",
                "verts": (verts - com).round(4).ravel().tolist(),
                "normals": normals.round(3).ravel().tolist(),
                "faces": faces.ravel().tolist(),
                "esp_kcal": esp.round(2).tolist()},
    "seconds": {"optimise": round(t_opt, 1), "total": round(t_all, 1)},
}
OUT.parent.mkdir(exist_ok=True)
OUT.write_text(json.dumps(result, separators=(",", ":")))

print(f"angle {angle:.2f} deg (measured 104.48)")
print(f"O-H   {r_oh:.4f} A   (measured 0.958)")
print(f"dipole {dipole:.2f} D  (measured 1.857)")
print(f"surface: {len(verts)} vertices, potential {esp.min():.1f} to {esp.max():.1f} kcal/mol")
print(f"time: {t_opt:.1f} s to optimise, {t_all:.1f} s in total")
