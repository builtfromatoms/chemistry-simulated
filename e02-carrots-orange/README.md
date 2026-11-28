# Episode 2: Why are carrots orange?

Video: [Why Carrots Are Orange: TDDFT on Beta-Carotene in PySCF](https://www.youtube.com/@BuiltFromAtoms)

## Scripts

| Script | What it does | Time on our laptop |
|---|---|---|
| `polyenes.py` | Builds the chains H-(CH=CH)n-H for n = 1 to 11, optimises each one and computes its absorption with TDDFT (B3LYP and CAM-B3LYP) | 14 s for n = 1, 2.5 h for n = 11, about 6 h for all eleven |
| `carotene.py` | Optimises beta-carotene from the PubChem structure, measures how far the end rings are twisted, and computes its absorption with TDDFT (CAM-B3LYP) | 3 h 21 min for the shape, 9 h 46 min for the absorption |
| `pi_models.py` | The two classic cheap models, Hückel and Pariser-Parr-Pople (PPP), on the same geometries | under a second |

`pi_models.py` reads the geometries written by the other two scripts, so run it last. The data files we got
are already in `data/`, so it can also be run straight away.

The laptop has an Intel Core i7-13645HX and 16 GB of RAM. The calculations run on the CPU.
Doubling the length of the chain made the calculation five to seven times slower.

## Method

Geometries: B3LYP/def2-SVP with density fitting, optimised with geomeTRIC. Absorption: TDDFT/def2-SVP with
density fitting, six singlet states for the chains and two for beta-carotene. We report the brightest state
(largest oscillator strength) and convert its energy to a wavelength with λ = 1239.84 / E(eV) nm.

## Results

Wavelength of the brightest absorption, in nm.

| Double bonds | B3LYP | CAM-B3LYP | Hückel | PPP | Measured |
|---|---|---|---|---|---|
| 1 (ethylene) | 152 | 152 | 210 | 142 | 162 |
| 2 (butadiene) | 209 | 203 | 303 | 195 | 217 |
| 3 (hexatriene) | 258 | 247 | 389 | 236 | 258 |
| 4 | 304 | 287 | 468 | 270 | |
| 5 | 346 | 323 | 540 | 299 | |
| 6 | 386 | 355 | 607 | 323 | |
| 7 | 425 | 385 | 668 | 344 | |
| 8 | 461 | 412 | 725 | 362 | |
| 9 | 496 | 437 | 777 | 378 | |
| 10 | 529 | 461 | 824 | 391 | |
| 11 | 561 | 482 | 868 | 403 | |
| Beta-carotene | | 483 | 831 | 394 | 451 (hexane) |

Beta-carotene, CAM-B3LYP: 2.569 eV, oscillator strength 4.15. The second state, at 3.595 eV, has an
oscillator strength of zero.

Ring twist in the optimised beta-carotene (the C5=C6-C7=C8 dihedral): 45.5° and 47.2°. In the crystal it is 41.6°.

The two functionals agree within about 10 nm for the short chains and drift apart as the chains get longer,
80 nm at eleven double bonds. CAM-B3LYP is the range-separated one, built to fix a known weakness of B3LYP in
long conjugated molecules, which is why the video trusts it more. That is a judgement about the method, not
something the calculation proves on its own.

Beta-carotene lands almost exactly where the plain eleven-bond chain does. Measurements suggest why: the twisted
end rings shift the absorption toward blue (lycopene, which has the same eleven double bonds in one open chain,
absorbs at 471 nm, 20 nm further toward red than beta-carotene), and the ten methyl groups shift it toward red.
In beta-carotene the two come close to cancelling. This is our reading of the measurements; we did not calculate
the two effects separately.

## Where it misses

- One molecule in vacuum, compared with measurements in a liquid. The solvent shifts the band.
- A single vertical excitation, compared with a broad measured band that includes vibrations.
- Long polyenes have a dark state just below the bright one (2Ag). TDDFT with these functionals describes it badly.
  It does not change the colour, but it matters for what happens after the light is absorbed.
- def2-SVP is a small basis set, chosen so that beta-carotene could run on a laptop at all.

## Measured values and sources

- Ethylene, 7.66 eV (162 nm): Lasorne et al., 2014.
- Butadiene 217 nm and hexatriene 258 nm: OpenStax Organic Chemistry, section 14.8.
- Beta-carotene 451 nm in hexane: PhotochemCAD, https://omlc.org/spectra/PhotochemCAD/html/041.html
- Lycopene 471 nm in hexane: Lycopene (data page), Wikipedia.
- Ring twist in the crystal, 41.6°: Senge, Hope and Smith, 1992, Crystallography Open Database entry 5000109.
- Start structure: PubChem CID 5280489, 3D conformer (`data/beta-carotene-pubchem-5280489.sdf`).
- Further reading on the effective conjugation length of carotenoids: Ghosh et al., arXiv:0712.2475.

## Data files

- `data/polyenes/nNN.json`: optimised geometry, all computed states and oscillator strengths for both
  functionals, and the time it took, for each chain.
- `data/beta_carotene.json`: optimised geometry, bonds, ring twists, the CAM-B3LYP states, and every
  optimisation step with its energy and clock time (the time-lapse in the video is drawn from these).
- `data/pi_models.json`: the Hückel and PPP results, including beta-carotene with the rings forced flat.
