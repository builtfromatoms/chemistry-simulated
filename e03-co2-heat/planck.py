# How much of the ground's infrared glow falls in a few wavelength ranges.
#
#   python planck.py      writes data/planck.json
#
# Planck's law per wavenumber for a surface at 288 K (15 degrees C), integrated numerically.
# The shares are areas under the curve: how much of the glow lies in each range, not how much
# heat a gas absorbing there would hold back.
import json
from pathlib import Path

import numpy as np

H, C, KB = 6.62607015e-34, 2.99792458e10, 1.380649e-23     # J s, cm/s, J/K
T = 288.0
RANGES = {                                                  # cm-1
    "co2_uneven_stretch_2250_2400": (2250, 2400),
    "co2_bend_600_750": (600, 750),
    "window_8_to_12_um": (1e4 / 12, 1e4 / 8),
    "beyond_20_um": (1, 500),
}


def planck(nu, t):
    return nu ** 3 / np.expm1(H * C * nu / (KB * t))


nu = np.linspace(1, 20000, 400000)
b = planck(nu, T)
total = np.trapezoid(b, nu)
out = {"temperature_K": T, "peak_cm-1": round(float(nu[np.argmax(b)]), 1),
       "peak_um": round(1e4 / float(nu[np.argmax(b)]), 2), "share": {}}
for name, (a, z) in RANGES.items():
    m = (nu >= a) & (nu <= z)
    out["share"][name] = round(float(np.trapezoid(b[m], nu[m]) / total), 4)
path = Path(__file__).resolve().parent / "data" / "planck.json"
path.parent.mkdir(exist_ok=True)
path.write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
