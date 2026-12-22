#!/usr/bin/env python3
"""Writes the inputs of the test set for cp2k/cp2k#2221 (NMR shieldings in non-orthogonal cells): cases/<case>/run.inp"""
import math
import os
import random

PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cases")

MOLECULES = {
    "h2o": [("O", 0.10, 0.05, 0.0), ("H", 0.857, 0.636, 0.1), ("H", -0.657, 0.636, -0.1)],
    "ch4": [("C", 0.0, 0.0, 0.0), ("H", 0.63, 0.63, 0.63), ("H", -0.63, -0.63, 0.63),
            ("H", -0.63, 0.63, -0.63), ("H", 0.63, -0.63, -0.63)],
    "ch2o": [("C", 0.0, 0.0, 0.0), ("O", 0.7, 0.7, 0.7), ("H", 0.32, -0.80, -0.69), ("H", -0.98, 0.31, -0.40)],
}


# long molecules along y in a box of 8 x 16 x 8 Angstrom^3; the same box is written in three ways
LONG_MOLECULES = {
    "butadiyne": [("C", 0.1, 0.69, 0.0), ("C", 0.1, -0.69, 0.0), ("C", 0.0, 1.90, 0.0), ("C", 0.0, -1.90, 0.0),
                  ("H", 0.0, 2.96, 0.0), ("H", 0.0, -2.96, 0.0)],
    "h2o_trimer": [("O", 0.0, -2.9, 0.0), ("H", 0.0, -1.94, 0.0), ("H", 0.93, -3.14, 0.0),
                   ("O", 0.0, 0.0, 0.0), ("H", 0.0, 0.96, 0.0), ("H", 0.0, -0.24, 0.93),
                   ("O", 0.0, 2.9, 0.0), ("H", 0.76, 3.49, 0.0), ("H", -0.76, 3.49, 0.0)],
}
W, H = 8.0, 16.0
LONG_CELLS = {
    "aligned": [(W, 0, 0), (0, H, 0), (0, 0, W)],  # reference
    "permuted_vectors": [(0, H, 0), (0, 0, W), (W, 0, 0)],  # the same lattice with A along y, B along z, C along x
    "rotated_45_degrees": [(W * 0.5**0.5, W * 0.5**0.5, 0), (-H * 0.5**0.5, H * 0.5**0.5, 0), (0, 0, W)],  # box and molecule rotated about z
}


H2O_ALONG_Y = [("O", 0.05, 0.0, 0.96), ("H", 0.0, -0.77, 1.55), ("H", 0.0, 0.77, 1.55)]
SMALL_BOX_CELLS = {
    "aligned": [(3, 0, 0), (0, 6, 0), (0, 0, 3)],  # reference
    "permuted_vectors": [(0, 6, 0), (0, 0, 3), (3, 0, 0)],
    "skewed_vectors": [(3, 0, 0), (3, 6, 0), (0, 0, 3)],
    "skewed_permuted_vectors": [(3, 6, 0), (0, 0, 3), (3, 0, 0)],
}


def triclinic(a, b, c, al, be, ga):
    al, be, ga = (math.radians(x) for x in (al, be, ga))
    cx, cy = c * math.cos(be), c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    return [(a, 0.0, 0.0), (b * math.cos(ga), b * math.sin(ga), 0.0), (cx, cy, math.sqrt(c * c - cx * cx - cy * cy))]


L = 9.0
CELLS = {
    "cubic": [(L, 0, 0), (0, L, 0), (0, 0, L)],  # reference
    "orthorhombic": [(L, 0, 0), (0, 1.15 * L, 0), (0, 0, 1.3 * L)],  # shows the effect of the box shape alone
    # the same lattice of molecules as "cubic", described by the lattice vectors a, a+b, c
    "cubic_skewed_vectors": [(L, 0, 0), (L, L, 0), (0, 0, L)],
    "hexagonal": triclinic(1.1547 * L, 1.1547 * L, L, 90, 90, 120),
    "triclinic": triclinic(1.15 * L, 1.2 * L, 1.25 * L, 75, 80, 70),
    "fcc_primitive": triclinic(1.2247 * L, 1.2247 * L, 1.2247 * L, 60, 60, 60),
}
OT = """      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_ALL
      &END OT
"""
BROYDEN = """      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.2
        BETA 0.5
      &END MIXING
"""
GAUGES = ["R", "R_AND_STEP_FUNCTION", "ATOM"]


# crystals: lattice constant, atoms of the primitive fcc cell (in units of the lattice constant), method, basis set, potential
CRYSTALS = {
    "diamond": (3.567, [("C", 0.0, 0.0, 0.0), ("C", 0.25, 0.25, 0.25)], "GPW", "DZVP-GTH", "GTH-BLYP-q4"),
    "lih": (4.084, [("Li", 0.0, 0.0, 0.0), ("H", 0.5, 0.5, 0.5)], "GPW", "DZVP-MOLOPT-SR-GTH", "GTH-BLYP"),
}
NEON = (4.43, [("Ne", 0.0, 0.0, 0.0)])  # fcc, GPW, DZVP-MOLOPT-SR-GTH
# supercells in units of the lattice constant; the first three describe the same crystal with the same 64 atoms per cell
SUPERCELLS = {
    "cubic": [(2, 0, 0), (0, 2, 0), (0, 0, 2)],  # reference
    "cubic_skewed_vectors": [(2, 0, 0), (2, 2, 0), (0, 0, 2)],
    "cubic_strongly_skewed_vectors": [(2, 0, 0), (2, 2, 0), (2, 2, 2)],
    "fcc_primitive_3x3x3": [(0, 1.5, 1.5), (1.5, 0, 1.5), (1.5, 1.5, 0)],
}


HEXAGONAL = [(1.5, -1.5, 0), (0, 1.5, -1.5), (1, 1, 1)]  # 120 degrees in the (111) plane, 27 atoms
# two cubic cells side by side along y; the same lattice with A along y, B along z, C along x
LONG_CRYSTAL_CELLS = {"aligned": [(1, 0, 0), (0, 2, 0), (0, 0, 1)], "permuted_vectors": [(0, 2, 0), (0, 0, 1), (1, 0, 0)]}


# the same crystal in the cubic cell of 8 atoms: one lattice described by three sets of vectors, so the shifts must be equal
SMALL_CELLS = {
    "cubic": [(1, 0, 0), (0, 1, 0), (0, 0, 1)],  # reference
    "cubic_skewed_vectors": [(1, 0, 0), (1, 1, 0), (0, 0, 1)],
    "cubic_strongly_skewed_vectors": [(1, 0, 0), (1, 1, 0), (1, 1, 1)],
}


def crystal_atoms(a, basis, cell):
    """All atoms r = (n + b) a of the fcc lattice inside the supercell."""
    det = lambda m: (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                     + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
    d, out, n = det(cell), [], range(-8, 9)
    for el, *b in basis:
        for i in n:
            for j in n:
                for k in n:
                    r = [b[0] + (j + k) / 2, b[1] + (i + k) / 2, b[2] + (i + j) / 2]
                    f = [det([r if q == p else cell[q] for q in range(3)]) / d for p in range(3)]
                    if all(-1e-6 <= x < 1 - 1e-6 for x in f):
                        out.append((el, *[a * x for x in r]))
    assert len(out) == round(abs(d) * 4 * len(basis)), len(out)
    return out


def cp2k_input(atoms, cell, gauge, shift=(0.0, 0.0, 0.0), extra=""):
    s = f"""&GLOBAL
  PRINT_LEVEL LOW
  PROJECT nmr
  RUN_TYPE LINEAR_RESPONSE
&END GLOBAL

&FORCE_EVAL
  METHOD QS
  &DFT
    BASIS_SET_FILE_NAME EMSL_BASIS_SETS
    POTENTIAL_FILE_NAME POTENTIAL
    &MGRID
      CUTOFF 250
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-12
      METHOD GAPW
    &END QS
    &SCF
      EPS_SCF 1.0E-7
      MAX_SCF 60
      SCF_GUESS ATOMIC
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_ALL
      &END OT
    &END SCF
    &XC
      &XC_FUNCTIONAL BLYP
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &PROPERTIES
    &LINRES
      EPS 1.0E-10
      MAX_ITER 100
      PRECONDITIONER FULL_ALL
      &CURRENT
        GAUGE {gauge}
{extra}      &END CURRENT
      &LOCALIZE
        EPS_LOCALIZATION 1.0E-7
        MAX_ITER 1000
      &END LOCALIZE
      &NMR
        INTERPOLATE_SHIFT F
        &PRINT
          &CHI_TENSOR
          &END CHI_TENSOR
          &SHIELDING_TENSOR
          &END SHIELDING_TENSOR
        &END PRINT
      &END NMR
    &END LINRES
  &END PROPERTIES
  &SUBSYS
    &CELL
"""
    for name, v in zip("ABC", cell):
        s += "      %s %.8f %.8f %.8f\n" % (name, *v)
    s += "    &END CELL\n    &COORD\n"
    for el, *r in atoms:
        s += "      %-2s %12.8f %12.8f %12.8f\n" % (el, *[x + d for x, d in zip(r, shift)])
    s += "    &END COORD\n"
    for el in sorted({a[0] for a in atoms}):
        s += f"    &KIND {el}\n      BASIS_SET 6-31Gx\n      LEBEDEV_GRID 50\n      POTENTIAL ALL\n      RADIAL_GRID 50\n    &END KIND\n"
    return s + "  &END SUBSYS\n&END FORCE_EVAL\n"


def main():
    cases = {}
    for mol, atoms in MOLECULES.items():
        for cname, cell in CELLS.items():
            for g in GAUGES:
                cases[f"{mol}__{cname}__{g}"] = cp2k_input(atoms, cell, g)
                # molecule across the corner of the cell: moved by (a+b+c)/2
                half = [sum(v[i] for v in cell) / 2 for i in range(3)]
                if mol == "h2o":
                    cases[f"{mol}_at_half_cell__{cname}__{g}"] = cp2k_input(atoms, cell, g, half)
    for mol, atoms in LONG_MOLECULES.items():
        for cname, cell in LONG_CELLS.items():
            for g in GAUGES:
                c = 0.5**0.5
                turned = [(el, c * (x - y), c * (x + y), z) for el, x, y, z in atoms] if "rotated" in cname else atoms
                cases[f"{mol}__{cname}__{g}"] = cp2k_input(turned, cell, g)
    for crystal, (a, basis, method, basis_set, potential) in CRYSTALS.items():
        all_cells = [(crystal, c, v) for c, v in SUPERCELLS.items()] + [(crystal + "_8_atoms", c, v) for c, v in SMALL_CELLS.items()] \
            + [(crystal + "_8_atoms_displaced", c, v) for c, v in SMALL_CELLS.items()] \
            + [(crystal + "_64_atoms_displaced", "cubic", SUPERCELLS["cubic"])]
        for name, cname, cell in all_cells:
            for g in GAUGES if "_8_atoms" in name and "displaced" not in name else ["R"]:
                atoms = crystal_atoms(a, basis, cell)
                if name.endswith("displaced"):  # the same atoms in all cells, moved by up to 0.1 Angstrom along x, y, z
                    rnd = random.Random(2221)
                    atoms = [(el, *[x + rnd.uniform(-0.1, 0.1) for x in r]) for el, *r in
                             crystal_atoms(a, basis, SMALL_CELLS["cubic"] if "_8_" in name else SUPERCELLS["cubic"])]
                text = cp2k_input(atoms, [[a * x for x in v] for v in cell], g)
                text = text.replace("METHOD GAPW", f"METHOD {method}").replace("BASIS_SET 6-31Gx", f"BASIS_SET {basis_set}")
                text = text.replace("POTENTIAL ALL", f"POTENTIAL {potential}").replace("EPS 1.0E-10", "EPS 1.0E-8")
                text = text.replace(OT, "")  # diagonalisation: OT converges slowly for the crystals
                if method == "GPW":
                    text = text.replace("EMSL_BASIS_SETS", "GTH_BASIS_SETS").replace("FILE_NAME POTENTIAL", "FILE_NAME GTH_POTENTIALS")
                if crystal == "lih":
                    text = text.replace("GTH_BASIS_SETS", "BASIS_MOLOPT")
                cases[f"{name}__{cname}__{g}"] = text
    # H2O with the H-H axis along y in a box of 3 x 6 x 3 Angstrom^3: half of the box is shorter than the H-H distance along x and z
    for cname, cell in SMALL_BOX_CELLS.items():
        for g in GAUGES:
            cases[f"h2o_small_box__{cname}__{g}"] = cp2k_input(H2O_ALONG_Y, cell, g)
    # GPW has no one-centre currents: GAUGE R and R_AND_STEP_FUNCTION give the same numbers there, so only R is used
    small = [("neon", c, v) for c, v in {**SUPERCELLS, "hexagonal": HEXAGONAL}.items()] \
        + [("neon_atom_centers", c, v) for c, v in {**SUPERCELLS, "hexagonal": HEXAGONAL}.items()] \
        + [(n, c, v) for n in ("neon_8_atoms", "lih_16_atoms", "neon_8_atoms_displaced", "lih_16_atoms_displaced")
           for c, v in LONG_CRYSTAL_CELLS.items()] \
        + [("neon_displaced", c, SUPERCELLS[c]) for c in ("cubic", "cubic_skewed_vectors", "cubic_strongly_skewed_vectors")]
    for name, cname, cell in small:
        a, basis = NEON if "neon" in name else CRYSTALS["lih"][:2]
        atoms = crystal_atoms(a, basis, cell)
        if "displaced" in name:  # no distance is exactly half of the cell; the same atoms in all cells
            rnd = random.Random(2221)
            atoms = [(el, *[x + rnd.uniform(-0.1, 0.1) for x in r]) for el, *r in
                     crystal_atoms(a, basis, LONG_CRYSTAL_CELLS["aligned"] if "_atoms_" in name else SUPERCELLS["cubic"])]
        text = cp2k_input(atoms, [[a * x for x in v] for v in cell], "R")
        if "atom_centers" in name:
            text = text.replace("      &CURRENT\n", "      &CURRENT\n        ORBITAL_CENTER ATOM\n")
        for old, new in (("METHOD GAPW", "METHOD GPW"), ("BASIS_SET 6-31Gx", "BASIS_SET DZVP-MOLOPT-SR-GTH"),
                         ("POTENTIAL ALL", "POTENTIAL GTH-BLYP"), ("EPS 1.0E-10", "EPS 1.0E-8"), ("CUTOFF 250", "CUTOFF 400"),
                         ("EMSL_BASIS_SETS", "BASIS_MOLOPT"), ("FILE_NAME POTENTIAL", "FILE_NAME GTH_POTENTIALS")):
            text = text.replace(old, new)
        if name == "neon_displaced":  # the SCF does not converge with OT
            text = text.replace(OT, BROYDEN)
        cases[f"{name}__{cname}__R"] = text
    # susceptibility and orbital centres that do not depend on the choice of the lattice vectors: CHI_PBC T, ORBITAL_CENTER ATOM
    for cname, cell in SMALL_CELLS.items():
        if "strongly" in cname:
            continue
        rnd = random.Random(2221)
        atoms = [(el, *[x + rnd.uniform(-0.1, 0.1) for x in r]) for el, *r in crystal_atoms(*NEON, SMALL_CELLS["cubic"])]
        a, new = NEON[0], cases["neon_displaced__cubic__R"]
        new = new[:new.index("    &CELL\n")] + "    &CELL\n" \
            + "".join("      %s %.8f %.8f %.8f\n" % (n, *[a * x for x in v]) for n, v in zip("ABC", cell)) + "    &END CELL\n    &COORD\n" \
            + "".join("      %-2s %12.8f %12.8f %12.8f\n" % atom for atom in atoms) + new[new.index("    &END COORD\n"):]
        cases[f"neon_4_atoms_displaced_chi_pbc__{cname}__R"] = new.replace("CUTOFF 400", "CUTOFF 1600")
        cases[f"lih_8_atoms_displaced_chi_pbc__{cname}__R"] = cases[f"lih_8_atoms_displaced__{cname}__R"]
        for name in ("neon_4_atoms_displaced_chi_pbc", "lih_8_atoms_displaced_chi_pbc"):
            key = f"{name}__{cname}__R"
            cases[key] = cases[key].replace("      &CURRENT\n", "      &CURRENT\n        ORBITAL_CENTER ATOM\n        CHI_PBC T\n")
    for name, text in cases.items():
        os.makedirs(f"{PATH}/{name}", exist_ok=True)
        with open(f"{PATH}/{name}/run.inp", "w", encoding="utf-8") as f:
            f.write(text)
    print(len(cases), "cases")


if __name__ == "__main__":
    main()
