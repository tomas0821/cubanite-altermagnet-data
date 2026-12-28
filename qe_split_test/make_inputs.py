#!/usr/bin/env python3
"""Writes <set>/scf.in and <set>/bands.in for the cubanite splitting test. Run: python make_inputs.py

Structure: experimental, not relaxed. McCammon et al., Am. Mineral. 77, 937 (1992), 0 GPa in air (COD 9001495), Pcmn, 24 atoms.
Spin order: Fe pairs 2.80 A apart parallel, neighbouring pairs antiparallel (configuration A of 10.1103/physrevb.105.024406).
"""
import sys, pathlib, numpy as np, spglib
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/"analysis"))
from symcheck import cell, expand, order

A, B, C = 6.46, 11.10, 6.22
BASIS = [(29, (.5836, .25, .1227)), (26, (.41479, .41293, .63664)), (16, (.5857, .25, .7577)), (16, (.4116, .41545, .26703))]
# U_eff = U - J in eV (Dudarev form), J = 0.95. Published U: Fe 6, Cu 8 (2022 and 2023 papers); Fe 4.5, Cu 8 (check in 10.1002/jrs.6535)
SETS = {"u0": None, "fe45cu8": (3.55, 7.05), "fe6cu8": (5.05, 7.05)}
from kpath import P, SEGMENTS, NSEG
# scf needs disk_io 'low': with 'nowf' QE 7.2 does not save the charge density, and the bands step then silently starts from free atoms (658537, 2026-12-25)

def structure():
    h = next(h for h in range(1, 531) if spglib.get_spacegroup_type(h).hall_symbol == "-P 2n 2ac"); d = spglib.get_symmetry_from_database(h)
    L = cell(A, B, C); pos, num = expand(list(zip(d["rotations"], d["translations"])), BASIS)
    spin = order(L, pos, [i for i, n in enumerate(num) if n == 26], [2.80], [3.62, 3.77]); return L, pos, num, spin

def text(name, u, calc):
    L, pos, num, spin = structure()
    lab = ["Cu" if n == 29 else "S" if n == 16 else ("Fe1" if spin[i] > 0 else "Fe2") for i, n in enumerate(num)]
    o = [f"! cubanite CuFe2S3, altermagnetic splitting test, set {name}, written by make_inputs.py", "&CONTROL", f"   calculation = '{calc}'", f"   prefix = 'cub_{name}'",
         "   outdir = './tmp'", "   pseudo_dir = '../pseudo'", "   verbosity = 'high'", f"   disk_io = '{'low' if calc == 'scf' else 'nowf'}'", "   max_seconds = 80000"] + (["   tprnfor = .true."] if calc == "scf" else []) + ["/",
         "&SYSTEM", "   ibrav = 0", "   nat = 24", "   ntyp = 4", "   ecutwfc = 90", "   ecutrho = 1080", f"   nbnd = {150 if calc == 'scf' else 144}", "   nspin = 2", "   starting_magnetization(2) = 0.25", "   starting_magnetization(3) = -0.25",
         "   occupations = 'smearing'", "   smearing = 'gaussian'", "   degauss = 0.002", "/",
         "&ELECTRONS", "   conv_thr = 1.0d-9", "   mixing_beta = 0.3", "   electron_maxstep = 200"] + (["   diago_thr_init = 1.0d-8"] if calc == "bands" else []) + ["/",
         "ATOMIC_SPECIES", "Cu   63.546  Cu.paw.z_11.ld1.psl.v1.0.0-low.upf", "Fe1  55.845  Fe.pbe-spn-kjpaw_psl.0.2.1.UPF", "Fe2  55.845  Fe.pbe-spn-kjpaw_psl.0.2.1.UPF", "S    32.06   s_pbe_v1.4.uspp.F.UPF",
         "CELL_PARAMETERS angstrom"] + ["  ".join(f"{x:12.8f}" for x in r) for r in L] + ["ATOMIC_POSITIONS crystal"]
    for s in ("Cu", "Fe1", "Fe2", "S"): o += [f"{s:4s}" + "  ".join(f"{x:12.8f}" for x in p) for p, l in zip(pos, lab) if l == s]
    if calc == "scf": o += ["K_POINTS automatic", "6 4 6 0 0 0"]
    else:
        o += ["K_POINTS crystal", str(len(SEGMENTS)*(NSEG + 1))]
        for a, b, _ in SEGMENTS: o += ["  ".join(f"{x:11.8f}" for x in np.array(P[a]) + t/NSEG*(np.array(P[b]) - np.array(P[a]))) + "  1.0" for t in range(NSEG + 1)]
    if u: o += ["HUBBARD (ortho-atomic)", f"U Fe1-3d {u[0]}", f"U Fe2-3d {u[0]}", f"U Cu-3d {u[1]}"]
    return "\n".join(o) + "\n"

if __name__ == "__main__":
    for name, u in SETS.items():
        (HERE/name).mkdir(exist_ok=True)
        for calc in ("scf", "bands"): (HERE/name/f"{calc}.in").write_text(text(name, u, calc))
    L, pos, num, spin = structure(); print("wrote", ", ".join(SETS), "| Fe up/down:", sum(s > 0 for s in spin.values()), sum(s < 0 for s in spin.values()))
