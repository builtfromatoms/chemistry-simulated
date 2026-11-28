# Episode 3: Why does carbon dioxide trap heat?

Video: [Why CO2 Traps Heat: Calculating IR Absorption in PySCF](https://youtu.be/vUXx2JkOhok)

## Scripts

| Script | What it does | Time on our laptop |
|---|---|---|
| `vibrations.py` | Optimises N2, O2, CO, CO2, H2O, CH4, O3 and N2O, computes their vibrations and how strongly each one absorbs infrared light, and scans the dipole moment of CO2 and N2 along three motions | 31 s for N2, 4 min for N2O, about 17 min for all eight |
| `planck.py` | The infrared glow of the ground at 288 K, and the share of it that falls in a few wavelength ranges | under a second |

The laptop has an Intel Core i7-13645HX and 16 GB of RAM. The calculations run on the CPU.

## Method

B3LYP/aug-cc-pVTZ in PySCF, geometries optimised with geomeTRIC. Harmonic frequencies and normal modes from the
analytic Hessian. Infrared intensities from the derivative of the dipole moment along each normal mode, by central
differences (every atom moved 0.005 angstrom along x, y and z). O2 is a triplet and runs unrestricted.

## Results

Frequencies in cm-1, intensities in km/mol. Degenerate modes (the bends of the linear molecules, the triply
degenerate modes of CH4) are listed once, with the intensity summed over the set.

| Molecule | Vibration | Calculated | Measured | Calculated intensity | Measured intensity |
|---|---|---|---|---|---|
| N2 | stretch | 2447 | 2330 | 0 | not IR active |
| O2 | stretch | 1626 | 1556 | 0 | not IR active |
| CO | stretch | 2207 | 2143 | 80 | |
| CO2 | bend (x2) | 673 | 667 | 61 | 54 |
| CO2 | even stretch | 1369 | 1333 | 0 | not IR active |
| CO2 | uneven stretch | 2400 | 2349 | 675 | 665 |
| H2O | bend | 1627 | 1595 | 76 | |
| H2O | even stretch | 3797 | 3657 | 5 | |
| H2O | uneven stretch | 3899 | 3756 | 63 | |
| CH4 | bend (x3) | 1339 | 1306 | 35 | 33.4 |
| CH4 | bend (x2) | 1558 | 1534 | 0 | not IR active |
| CH4 | even stretch | 3028 | 2917 | 0 | not IR active |
| CH4 | stretch (x3) | 3129 | 3019 | 67 | 69.7 |
| O3 | bend | 746 | 705 | 5.4 | |
| O3 | uneven stretch | 1190 | 1042 | 234 | |
| O3 | even stretch | 1249 | 1110 | 0.01 | |
| N2O | bend (x2) | 617 | 589 | 10 | 7.0 |
| N2O | N-O stretch | 1323 | 1285 | 70 | 54.7 |
| N2O | N-N stretch | 2340 | 2224 | 396 | 345 |

Every vibration that is symmetric about the centre of the molecule comes out at exactly zero intensity. The dipole
scans show it directly: stretching N2 by 0.15 angstrom leaves its dipole moment at 0.000 D the whole way, while
bending CO2 by the same amount gives 0.50 D and its uneven stretch gives 2.36 D.

The ground's glow at 288 K (`planck.py`) peaks at 565 cm-1, or 17.7 micrometers. Of it, 0.2 % lies between 2250
and 2400 cm-1, around the strong uneven stretch of CO2; 15.6 % lies between 600 and 750 cm-1, around its weak bend;
25.3 % lies in the window from 8 to 12 micrometers, where none of N2, O2, CO, CO2, H2O and CH4 has a vibration; and
28.4 % lies beyond 20 micrometers. These are areas under the curve, not the amount of heat each gas holds back.

## Where it misses

- The frequencies come out 1 to 5 % too high, because a harmonic calculation treats every bond as a perfect
  spring. Real bonds get softer as they stretch. The error is largest for bonds to hydrogen (3.8 % for H2O and CH4).
- Ozone is the exception: its uneven stretch comes out 14 % too high (8.4 micrometers against a measured 9.6), and
  the two stretches swap order. Ozone's electronic structure is hard for B3LYP. Its line still falls in the window.
- Each vibration is one sharp line here. In the air each one is a band, broadened by rotation and collisions.
  The CO2 band around 15 micrometers is about 150 cm-1 wide.
- Water vapour also absorbs through its rotation, mostly beyond 20 micrometers. A vibration calculation does not
  see that at all.
- N2 and O2 absorb a little when two molecules collide. That is far weaker than CO2, but not exactly zero.
- None of this says how much warmer the planet gets. That needs radiative transfer through the whole atmosphere
  and a climate model.

## Measured values

Frequencies: NIST Computational Chemistry Comparison and Benchmark Database (CCCBDB), Release 22, experimental
data (Herzberg 1945; Shimanouchi; Huber and Herzberg 1979; Irikura 2007; Jacox 1994 for O3).
Intensities: CO2 and CH4 from Person and Zerbi (eds.), *Vibrational Intensities in Infrared and Raman
Spectroscopy*, 1982; the CO2 uneven stretch from Davies and Orville-Thomas 1969; N2O from Kagan 1982.
The intensities NIST lists for H2O and O3 are themselves calculations, so they are left out of the table.
