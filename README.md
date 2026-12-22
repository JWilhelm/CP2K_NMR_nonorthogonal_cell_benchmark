# CP2K: NMR shifts in non-orthogonal cells

Benchmark for a fix related to [cp2k/cp2k#2221](https://github.com/cp2k/cp2k/issues/2221).

## Idea of the test

A lattice can be described by different lattice vectors, for example (a, b, c), (b, c, a) or (a, a+b, c). Lattice and atoms are the same,
so all NMR shieldings must be the same. A second group puts a molecule into boxes of different shape with the same vacuum.

## The error

`calculate_jrho_resp` (`src/qs_linres_current.F`) builds the current density from pairs of atoms and keeps the nearest periodic image of each
pair. It compared |x|, |y|, |z| of the distance with half the lengths of the lattice vectors A, B, C. That is right only for A, B, C along
x, y, z. In other cells the nearest image can be skipped, or a more distant one is added. The fix finds the nearest image with `pbc`.

`GAUGE ATOM` is implemented only for orthorhombic cells. It stopped with "CPASSERT failed" after the whole response calculation; now it
stops before with a message that names the gauge and the cells.

## Test set

`make_inputs.py` writes all inputs. A case is wrong if one element of a shielding tensor differs by more than 1 ppm from the reference cell
(a molecule in an orthorhombic box, which never had the error, differs by up to 0.91 ppm from the cubic box), or if the run stops.

* Molecules H2O (two positions), CH4, CH2O in cubic, orthorhombic, hexagonal, triclinic and fcc boxes; butadiyne and three H2O molecules in a long
  box with other vectors or rotated by 45 degrees; H2O in a small box of 3 x 6 x 3 Angstrom. GAPW, gauges R, R_AND_STEP_FUNCTION and ATOM.
* Crystals diamond, LiH, Ne with 4 to 64 atoms, perfect and with random displacements of up to 0.1 Angstrom. GPW; without one-centre
  currents GAUGE R and R_AND_STEP_FUNCTION give identical numbers, so most crystals are run with R only.

The set grew while the cause was searched; no case was taken out because of its result. The 72 molecules in the boxes and the first crystals were fixed first.
Added later: long and small boxes, Ne, displaced crystals, and the cases with `CHI_PBC T`.

## Result

| | the current CP2K master | with the fix |
|---|---|---|
| GAUGE R and R_AND_STEP_FUNCTION, wrong shifts | 35 of 95 | 27 of 95 |
| of these: molecules | 4 of 61 | 0 of 61 |
| of these: crystals | 31 of 34 | 27 of 34 |
| GAUGE ATOM in cells where it is not implemented, no clear message | 27 of 27 | 0 of 27 |

The number of 95 contains five cases with GAUGE ATOM in cells where it is implemented. Corrected are H2O in the small box (largest error 9.8 -> 0.1 ppm), LiH with 16 displaced atoms (1015 -> 0.000 ppm), Ne with 8 displaced atoms
(13.5 -> 0.000 ppm), and with `CHI_PBC T` LiH with 8 and Ne with 4 displaced atoms (15.9 -> 0.18 and 11.0 -> 0.05 ppm). The six cases `lih` and `diamond`
(54 or 64 atoms) were not run with the fix, because their cubic reference is already meaningless; they count as wrong.

All cases: [table_all_cases.md](table_all_cases.md).

## Why crystals are still wrong in some cells

These errors have other causes and are not solved here. Causes 1 to 3 were shown for the examples named below; which of them dominates in each
of the 27 cases was not studied one by one.

1. **`CHI_PBC F` (default).** The susceptibility then contains the absolute positions of the orbital centres, so it changes when a centre is
   replaced by its periodic image, which is what other lattice vectors do. Four displaced Ne atoms, atom centres: the cubic and the skewed
   cell differ by 1.59 ppm for every atom, with `CHI_PBC T` by less than 0.01 ppm (`*_chi_pbc` cases).
2. **Localization in strongly skewed cells.** The weights of the spread functional (`initialize_weights`) are negative for vectors such as
   (a, a+b, a+b+c). The orbitals are then spread out instead of localized: spread of Ne -96465 instead of +131, shieldings 127 to 196 ppm instead
   of 137 ppm. Shorter vectors for the same lattice avoid this.
3. **Distances of exactly half a cell.** In perfect crystals two images are equally near and round-off decides. With displaced atoms the same
   crystals agree exactly (`lih_16_atoms` and `neon_8_atoms` against `*_displaced`).
4. **Too small or unsuitable cells.** The 8-atom cells of LiH depend on the choice of the orbital centres by up to 11 ppm also in the cubic cell. Diamond with 8 atoms
   and the 64-atom cells of LiH and diamond give meaningless numbers already in the cubic cell (LiH, 64 displaced atoms: -154 to 173 ppm). The reason
   is not known. These cases have no usable reference and are counted as wrong.

The 165-atom system of the issue was not tested.

## How to run

```
python3 make_inputs.py
./run_all.sh <cp2k.psmp> current_CP2K_master 2 $(ls cases)      # 2 cases at the same time, 2 MPI ranks each
./run_all.sh <cp2k.psmp of the pull request> pull_request 2 $(ls cases)
python3 make_table.py current_CP2K_master pull_request
```

Versions: CP2K master of 22 December 2026 (45d27ec), pull request built on aba92eb, gfortran 14.3, OpenMPI. Restart and wave function files
are not included.

The account name and the scratch path of the cluster in all files are replaced by `user` and `/scratch/...` (`neutral_paths.py`).
