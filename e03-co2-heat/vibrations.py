# Vibrations and infrared intensities of eight small molecules: N2, O2, CO, CO2, H2O, CH4, O3 and N2O.
#
#   python vibrations.py                  all eight, writes data/vibrations.json
#   python vibrations.py --only CO2,N2    just these (the others already in the file are kept)
#
# For each molecule: optimise the shape (B3LYP/aug-cc-pVTZ, geomeTRIC), then the analytic Hessian gives the
# harmonic frequencies and normal modes. The infrared intensity of each mode comes from the dipole derivative:
# the dipole moment is computed with every atom moved +-0.005 angstrom along x, y and z (central differences),
# projected on the normal mode, and I = 42.2561 * (dmu/dQ)^2 km/mol with dmu/dQ in D / (angstrom amu^1/2).
# O2 is a triplet and runs unrestricted.
#
# Afterwards, for CO2 and N2, the dipole moment is computed along one motion as it is stretched or bent by up
# to 0.15 angstrom: the bend and the uneven stretch of CO2, and the stretch of N2.
# Each molecule took between 31 seconds and 4 minutes on our laptop.
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pyscf_win  # noqa: E402,F401
from pyscf import dft, gto  # noqa: E402
from pyscf.geomopt.geometric_solver import optimize  # noqa: E402
from pyscf.hessian import thermo  # noqa: E402

BOHR = 0.52917721092          # angstrom
AU_DEBYE = 2.541746
KM_MOL = 42.2561              # (D / (A amu^0.5))^2 -> km/mol

MOLS = {   # name: (geometry in angstrom, spin)
    'N2': ('N 0 0 0; N 0 0 1.10', 0),
    'O2': ('O 0 0 0; O 0 0 1.21', 2),
    'CO': ('C 0 0 0; O 0 0 1.13', 0),
    'CO2': ('C 0 0 0; O 0 0 1.16; O 0 0 -1.16', 0),
    'H2O': ('O 0 0 0.117; H 0 0.757 -0.469; H 0 -0.757 -0.469', 0),
    'O3': ('O 0 0 0.44; O 0 1.08 -0.22; O 0 -1.08 -0.22', 0),
    'N2O': ('N 0 0 -1.20; N 0 0 -0.07; O 0 0 1.12', 0),
    'CH4': ('C 0 0 0; H 0.629 0.629 0.629; H -0.629 -0.629 0.629; H -0.629 0.629 -0.629; H 0.629 -0.629 -0.629', 0),
}

ap = argparse.ArgumentParser()
ap.add_argument('--basis', default='aug-cc-pvtz')
ap.add_argument('--xc', default='b3lyp')
ap.add_argument('--only', default='')
ap.add_argument('--out', default=str(Path(__file__).resolve().parent / 'data' / 'vibrations.json'))
a = ap.parse_args()
names = a.only.split(',') if a.only else list(MOLS)
out_path = Path(a.out)
res = json.loads(out_path.read_text()) if out_path.exists() and a.only else {}
res['method'] = f'{a.xc.upper()}/{a.basis}, harmonic frequencies (analytic Hessian), IR intensities from finite-difference dipole derivatives'


def scf(mol):
    mf = (dft.UKS(mol) if mol.spin else dft.RKS(mol)); mf.xc = a.xc; mf.conv_tol = 1e-11; mf.grids.level = 5
    mf.kernel()
    return mf


def dipole(mol):
    mf = scf(mol)
    return np.array(mf.dip_moment(unit='Debye', verbose=0))


for name in names:
    geo, spin = MOLS[name]
    t0 = time.perf_counter()
    mol = gto.M(atom=geo, basis=a.basis, spin=spin, verbose=0, symmetry=False)
    mf = scf(mol)
    mol = optimize(mf, maxsteps=50)
    mf = scf(mol)
    hess = mf.Hessian().kernel()
    freq = thermo.harmonic_analysis(mol, hess)
    nu = np.array(freq['freq_wavenumber']).real          # cm-1, rotations/translations removed
    modes = np.array(freq['norm_mode'])                  # (nmode, natm, 3), mass-weighted -> Cartesian displacement per unit Q
    # dipole derivatives (D / A) by central differences, h = 0.005 A
    xyz = mol.atom_coords() * BOHR
    h = 0.005
    dmu = np.zeros((mol.natm, 3, 3))
    for i in range(mol.natm):
        for k in range(3):
            d = []
            for s in (1, -1):
                p = xyz.copy(); p[i, k] += s * h
                m = mol.copy(); m.set_geom_(p, unit='Angstrom'); m.build()
                d.append(dipole(m))
            dmu[i, k] = (d[0] - d[1]) / (2 * h)
    # norm_mode from thermo is a Cartesian displacement per unit normal coordinate. Turn it back into the
    # normalised mass-weighted eigenvector L; then dmu/dQ = sum over atoms i and axes k of dmu/dx_ik * L_ik / sqrt(m_i)
    mass = mol.atom_mass_list(isotope_avg=True)
    inten = []
    for q in range(len(nu)):
        L = modes[q] * np.sqrt(mass)[:, None]            # back to the mass-weighted eigenvector
        L /= np.linalg.norm(L)
        dq = np.einsum('ik,ikc->c', L / np.sqrt(mass)[:, None], dmu)
        inten.append(float(KM_MOL * dq @ dq))
    res[name] = {
        'atoms': [[mol.atom_symbol(i), *map(float, xyz[i].round(4))] for i in range(mol.natm)],
        'spin': spin, 'dipole_D': float(np.linalg.norm(dipole(mol))),
        'freq_cm': [round(float(x), 1) for x in nu], 'ir_km_mol': [round(x, 2) for x in inten],
        'modes': [m.round(4).tolist() for m in modes],
        'seconds': round(time.perf_counter() - t0, 1)}
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=1))
    print(f"{name:4s} " + '  '.join(f"{f:7.1f} cm-1 {i:7.2f} km/mol" for f, i in zip(res[name]['freq_cm'], inten))
          + f"   ({res[name]['seconds']} s)", flush=True)

# dipole along a vibration: CO2 bend and asymmetric stretch, N2 stretch
scan = {}
for name, kind in [x for x in (('CO2', 'bend'), ('CO2', 'asym'), ('N2', 'stretch')) if x[0] in res]:
    xyz0 = np.array([p[1:] for p in res[name]['atoms']])
    sym = [p[0] for p in res[name]['atoms']]
    pts = []
    for s in np.linspace(-0.15, 0.15, 7):           # angstrom
        p = xyz0.copy()
        if kind == 'bend':    # move C sideways, both O the other way (keeps the centre of mass)
            p[0, 0] += s; p[1:, 0] -= s * 12.0 / 32.0
        elif kind == 'asym':  # C along the axis against both O
            p[0, 2] += s; p[1:, 2] -= s * 12.0 / 32.0
        else:
            p[0, 2] -= s / 2; p[1, 2] += s / 2
        m = gto.M(atom=[[e, tuple(c)] for e, c in zip(sym, p)], basis=a.basis, spin=res[name]['spin'], verbose=0)
        pts.append([round(float(s), 3), round(float(np.linalg.norm(dipole(m))), 4)])
    scan[f'{name}_{kind}'] = pts
    print(name, kind, pts, flush=True)
res['dipole_scan'] = scan
out_path.write_text(json.dumps(res, indent=1))
