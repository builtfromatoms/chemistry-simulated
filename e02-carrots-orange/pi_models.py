"""The two classic cheap models for the colour of polyenes, run on the same geometries as the DFT work.

    python pi_models.py      writes data/pi_models.json (a few seconds; needs the results of polyenes.py and carotene.py)

Only the pi electrons are treated: one p orbital and one electron per carbon in the conjugated chain.

Hueckel: one-electron model. Excitation energy = LUMO - HOMO.
PPP (Pariser-Parr-Pople): adds the repulsion between pi electrons, solved with Hartree-Fock and then
singles CI (all one-electron jumps mixed). The bright state is the one with the largest transition dipole.

Both use the same hopping integral beta for neighbouring carbons. It depends on the bond length
(shorter bond, stronger coupling) and on the twist between the two p orbitals (scaled by cos of the angle),
which is how the rotated end rings of beta-carotene enter. Parameters are the usual textbook ones:
beta(1.397 A) = -2.39 eV, carbon U = 11.13 eV, Mataga-Nishimoto repulsion.
"""
import json
import time
from pathlib import Path

import numpy as np

HC_NM = 1239.84193
BETA0, R0, DECAY = -2.39, 1.397, 0.30   # eV, angstrom, angstrom
U = 11.13                               # eV, on-site repulsion for carbon
E2 = 14.397                             # e^2/(4 pi eps0) in eV*angstrom
data = Path(__file__).resolve().parent / "data"


def pi_system(atoms, bonds=None):
    """carbons with three neighbours (sp2), their positions, p-orbital directions and neighbour pairs"""
    sym = [a[0] for a in atoms]
    xyz = np.array([a[1:4] for a in atoms], float)
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    if bonds is None:
        cut = {('C', 'C'): 1.65, ('C', 'H'): 1.25, ('H', 'C'): 1.25, ('H', 'H'): 0.0}
        nb = [[j for j in range(len(sym)) if j != i and d[i, j] < cut[sym[i], sym[j]]] for i in range(len(sym))]
    else:
        nb = [[] for _ in sym]
        for i, j, _ in bonds:
            nb[i].append(j); nb[j].append(i)
    pi = [i for i in range(len(sym)) if sym[i] == 'C' and len(nb[i]) == 3]
    normals = []
    for i in pi:
        a, b, c = (xyz[k] - xyz[i] for k in nb[i])
        n = np.cross(a - b, a - c)
        normals.append(n / np.linalg.norm(n))
    idx = {a: k for k, a in enumerate(pi)}
    pairs = [(idx[i], idx[j]) for i in pi for j in nb[i] if j in idx and idx[j] > idx[i]]
    return xyz[pi], np.array(normals), pairs


def hamiltonian(pos, normals, pairs):
    h = np.zeros((len(pos), len(pos)))
    for i, j in pairs:
        r = np.linalg.norm(pos[i] - pos[j])
        b = BETA0 * np.exp(-(r - R0) / DECAY) * abs(normals[i] @ normals[j])
        h[i, j] = h[j, i] = b
    return h


def hueckel(h):
    e = np.linalg.eigvalsh(h)
    n = len(e) // 2
    return float(e[n] - e[n - 1])


def ppp(h, pos):
    n = len(pos)
    r = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    g = E2 / (r + E2 / U)                      # Mataga-Nishimoto; equals U on the diagonal
    nocc = n // 2
    _, c = np.linalg.eigh(h)
    for _ in range(200):                       # Hartree-Fock for the pi electrons
        p = 2 * c[:, :nocc] @ c[:, :nocc].T
        q = np.diag(p) - 1                     # net charge on each carbon (core charge 1)
        f = h + np.diag(0.5 * np.diag(p) * U + g @ q - U * q)
        f -= 0.5 * p * g * (1 - np.eye(n))
        eps, c_new = np.linalg.eigh(f)
        if np.allclose(np.abs(c_new.T @ c), np.eye(n), atol=1e-9):
            c = c_new; break
        c = c_new
    # singles CI, singlet states
    occ, vir = range(nocc), range(nocc, n)
    exc = [(i, a) for i in occ for a in vir]
    mo = lambda p_, q_: c[:, p_] * c[:, q_]
    a_mat = np.zeros((len(exc), len(exc)))
    for x, (i, a) in enumerate(exc):
        for y, (j, b) in enumerate(exc):
            coul = mo(i, a) @ g @ mo(j, b)        # (ia|jb)
            exch = mo(i, j) @ g @ mo(a, b)        # (ij|ab)
            a_mat[x, y] = (eps[a] - eps[i]) * (x == y) + 2 * coul - exch
    w, v = np.linalg.eigh(a_mat)
    dip = np.array([np.sqrt(2) * sum(v[k, s] * (mo(i, a) @ pos) for k, (i, a) in enumerate(exc))
                    for s in range(len(w))])
    f = 2 / 3 * (w / 27.2114) * (np.linalg.norm(dip, axis=1) / 0.52917721092) ** 2
    s = int(np.argmax(f[:6]))
    return float(w[s]), float(w[0])


def run(atoms, bonds=None):
    pos, normals, pairs = pi_system(atoms, bonds)
    h = hamiltonian(pos, normals, pairs)
    t = time.perf_counter()
    eh = hueckel(h)
    t_h = time.perf_counter() - t
    t = time.perf_counter()
    ep, e1 = ppp(h, pos)
    t_p = time.perf_counter() - t
    return {'pi_atoms': len(pos),
            'hueckel_eV': round(eh, 3), 'hueckel_nm': round(HC_NM / eh, 1), 'hueckel_seconds': round(t_h, 4),
            'ppp_bright_eV': round(ep, 3), 'ppp_bright_nm': round(HC_NM / ep, 1), 'ppp_lowest_eV': round(e1, 3),
            'ppp_seconds': round(t_p, 3)}


out = {'method': __doc__.strip().splitlines()[0],
       'parameters': {'beta0_eV': BETA0, 'r0_A': R0, 'decay_A': DECAY, 'U_eV': U}, 'chains': {}}
for f in sorted((data / 'polyenes').glob('n[0-9][0-9].json')):
    ch = json.loads(f.read_text())
    out['chains'][ch['n']] = run(ch['atoms'])
car = json.loads((data / 'beta_carotene.json').read_text())
out['beta_carotene'] = run(car['atoms'], car['bonds'])
flat = [[a[0], a[1], a[2], a[3]] for a in car['atoms']]
pos, normals, pairs = pi_system(flat, car['bonds'])
h_flat = hamiltonian(pos, np.tile(normals[0], (len(pos), 1)), pairs)   # same molecule, rings not twisted
eh = hueckel(h_flat); ep, _ = ppp(h_flat, pos)
out['beta_carotene_untwisted'] = {'hueckel_nm': round(HC_NM / eh, 1), 'ppp_bright_nm': round(HC_NM / ep, 1)}
(data / 'pi_models.json').write_text(json.dumps(out, indent=1))

print(' n   Hueckel   PPP      B3LYP    CAM')
for n, r in out['chains'].items():
    ch = json.loads((data / 'polyenes' / f'n{n:02d}.json').read_text())
    cam = ch.get('CAM-B3LYP', {}).get('bright_nm', float('nan'))
    print(f"{n:2d}  {r['hueckel_nm']:6.0f}  {r['ppp_bright_nm']:6.0f}   {ch['B3LYP']['bright_nm']:6.0f}  {cam:6.0f}")
b = out['beta_carotene']
print(f"beta-carotene: {b['pi_atoms']} pi atoms, Hueckel {b['hueckel_nm']} nm, PPP {b['ppp_bright_nm']} nm "
      f"({b['ppp_seconds']} s); rings flat: Hueckel {out['beta_carotene_untwisted']['hueckel_nm']}, "
      f"PPP {out['beta_carotene_untwisted']['ppp_bright_nm']}")
