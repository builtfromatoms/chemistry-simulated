# Episode 1: Why is water bent?

Video: [Calculating Why Water Is Bent](https://www.youtube.com/@BuiltFromAtoms)

## Scripts

| Script | What it does | Time on our laptop |
|---|---|---|
| `water.py` | Optimises water and computes the dipole moment and the density surface coloured by electrostatic potential | about 6 s |
| `bend_scan.py` | Sets the H-O-H angle from 80 to 180 degrees, relaxes the bond length at each angle, and records the energy. Also optimises H2S and CO2 | about 70 s |
| `paths_and_orbitals.py` | Records the optimisation path of water (from 125 degrees) and of CO2 (from 150 degrees), and computes the in-plane lone-pair orbital of bent and nearly straight water | about 15 s |

The laptop has an Intel Core i7-13645HX and 16 GB of RAM. The calculations run on the CPU.

## Results

All at B3LYP/def2-TZVP.

| | Calculated | Measured |
|---|---|---|
| H-O-H angle | 105.25° | 104.48° |
| O-H bond | 0.963 Å | 0.958 Å |
| Dipole moment | 2.06 D | 1.857 D |
| H-S-H angle in H2S | 92.55° | 92.11° |
| CO2, started at 150° | 180.00° | linear |
| Cost of making water straight | 29.5 kcal/mol (1.28 eV) | |
| In-plane lone-pair orbital, bent / at 178° | −10.6 eV / −8.3 eV | |

For comparison, RT at 25 °C is 0.59 kcal/mol, so straightening water costs about fifty times the thermal energy.
Opening or closing the angle by five degrees from the minimum costs less than 0.5 kcal/mol (see `data/bend_scan.json`).

The calculation is for one molecule in vacuum with no vibration, and B3LYP is an approximation, so it does not
match the gas-phase measurements exactly. The dipole moment is about 11 % too high. Dipole moments are sensitive
to the basis set, and def2-TZVP has no diffuse functions; we have not tested how much of the difference that explains.

## Measured values and sources

- Water: angle 104.4776°, O-H 0.958 Å (Hoy and Bunker, 1979), dipole moment 1.857 D (Shostak et al., 1991),
  bending vibration 1595 cm⁻¹ (Shimanouchi). From the NIST Computational Chemistry Comparison and Benchmark
  Database, https://cccbdb.nist.gov/exp2x.asp?casno=7732185
- Hydrogen sulfide: angle 92.11° (Cook et al., 1975). https://cccbdb.nist.gov/exp2x.asp?casno=7783064
- Boiling point of hydrogen sulfide, −60.3 °C: ATSDR, Toxicological Profile for Hydrogen Sulfide, chapter 4.

## Data files

`data/water.json`, `data/bend_scan.json` and `data/paths_and_orbitals.json` are the outputs we used for the video.
The surfaces are triangle meshes in ångström (vertices, normals, faces), so they can be loaded straight into
three.js, Blender or similar.
