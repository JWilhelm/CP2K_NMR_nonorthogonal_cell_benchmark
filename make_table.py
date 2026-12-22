#!/usr/bin/env python3
"""Compares the shielding tensors of every case with those of the same molecule or crystal in the reference cell; writes table_all_cases.md.

A case is wrong if a tensor element differs by more than 1 ppm (a molecule in the orthorhombic box, always right, differs by up to
0.91 ppm from the cubic box) or if the run stops without a message that names the problem."""
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOLERANCE = 1.0  # ppm
REFERENCE = {name: "aligned" for name in ("butadiyne", "h2o_trimer", "h2o_small_box", "neon_8_atoms", "lih_16_atoms",
                                   "neon_8_atoms_displaced", "lih_16_atoms_displaced")}
CLEAR_MESSAGE = "GAUGE ATOM is implemented only"


def tensors(folder):
    """SIGMA TOTAL of all atoms as [[xx, xy, ...], ...]; None if the run stopped; numbers printed as **** are infinite."""
    files = glob.glob(f"{folder}/nmr-SHIFT-*.data")
    if not files:
        return None
    blocks = open(files[0], encoding="utf-8").read().split("SIGMA TOTAL")[1:]
    return [[float("inf") if "*" in x else float(x) for x in re.findall(r"[XYZ][XYZ] =\s*(-?\d+\.\d+|\*+)", b.split("ISOTROPY")[0])]
            for b in blocks]


def turned_back(t):
    """Tensor in the axes of the box that is not rotated: R^T t R, R = rotation by 45 degrees about z."""
    c = 0.5**0.5
    r = [[c, -c, 0], [c, c, 0], [0, 0, 1]]
    return [sum(r[k][i] * t[3 * k + m] * r[m][j] for k in range(3) for m in range(3)) for i in range(3) for j in range(3)]


def iso(t):
    return (t[0] + t[4] + t[8]) / 3


def error(name, cell, gauge, version):
    root = f"{HERE}/runs/{version}"
    ref_name = name.replace("_at_half_cell", "")
    a = tensors(f"{root}/{name}__{cell}__{gauge}")
    b = tensors(f"{root}/{ref_name}__{REFERENCE.get(name, 'cubic')}__{gauge}")
    if a is None:
        out = f"{root}/{name}__{cell}__{gauge}/run.out"
        text = open(out, encoding="utf-8", errors="replace").read() if os.path.exists(out) else ""
        text = re.sub(r"[*\s]+", " ", text)
        return "abort with a clear message" if CLEAR_MESSAGE in text else \
            "CPASSERT failed" if "CPASSERT" in text else "not run" if not text else "stopped"
    if b is None:
        return "no reference"
    if "rotated" in cell:
        a = [turned_back(t) for t in a]
    if len(a) != len(b):  # other number of atoms: all atoms of an element are equivalent
        a, b = [a[0]], [b[0]]
    return max(abs(x - y) if max(abs(x), abs(y)) < 1e9 else float("inf") for t, u in zip(a, b) for x, y in zip(t, u))


def main():
    versions = sys.argv[1:] or ["current_CP2K_master", "pull_request"]
    lines = ["| molecule or crystal | cell | gauge | " + " | ".join(f"largest error (ppm), {v}" for v in versions) + " |",
             "|" + "---|" * (3 + len(versions))]
    shifts = {v: [] for v in versions}  # wrong shifts with GAUGE R and R_AND_STEP_FUNCTION
    asserts = {v: [] for v in versions}  # GAUGE ATOM: stopped by CPASSERT after the response calculation
    n_shifts = n_atom_gauge = 0
    for case in sorted(os.listdir(f"{HERE}/cases")):
        name, cell, gauge = case.split("__")
        if cell == REFERENCE.get(name, "cubic") and name != "h2o_at_half_cell":
            continue
        results = {v: error(name, cell, gauge, v) for v in versions}
        only_aborts = gauge == "ATOM" and all(isinstance(e, str) for e in results.values())
        n_atom_gauge += only_aborts
        n_shifts += not only_aborts
        row = []
        for v, e in results.items():
            text = e if isinstance(e, str) else f"{e:.3f}"
            bad = e != "abort with a clear message" if isinstance(e, str) else e > TOLERANCE
            if bad:
                (asserts if only_aborts else shifts)[v].append(case)
            row.append(f"**{text}**" if bad else text)
        lines.append(f"| {name} | {cell} | {gauge} | " + " | ".join(row) + " |")
    lines.append("")
    for v in versions:
        lines += [f"{v}, shifts: wrong in {len(shifts[v])} of {n_shifts} cases: " + ", ".join(shifts[v]), "",
                  f"{v}, GAUGE ATOM in cells where it is not implemented: no clear message in {len(asserts[v])} of {n_atom_gauge} cases", ""]
    open(f"{HERE}/table_all_cases.md", "w", encoding="utf-8").write("\n".join(lines))
    print("\n".join(lines))


main()
