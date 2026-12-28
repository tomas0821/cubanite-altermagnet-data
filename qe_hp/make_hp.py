#!/usr/bin/env python3
"""Hubbard U of Fe and Cu from linear response (hp.x), measured Pcmn cell.   python3 make_hp.py   (stdlib only; skips a set that already has output)

Same functional, pseudopotentials, cutoffs and projectors as the main runs (PBE, SSSP, 90/1080 Ry, ortho-atomic), because U depends on them. 4x2x4 k-points, a multiple of the q meshes.
Three steps, as the QE example 02 (HP/examples) asks for magnetic insulators:   scf1  smearing, finds the magnetic state;   scf2  fixed occupations, net moment 0, started from scf1;   hp  linear response.
in_u    U - J = 5.05 (Fe) and 7.05 eV (Cu) in the ground state: the output says whether the values used in the paper are consistent with themselves
in_0    ground state without U (1e-8 eV, so that the Hubbard shells are defined)
What hp.x returns is an effective U, to be compared with U - J. Perturbed: Cu (atom 1) and Fe1 (atom 5); Fe2 takes the value of Fe1 (skip_type, equiv_type).
q1 = 1x1x1 q mesh (test of time and memory), q2 = 2x1x2."""
import pathlib, re, sys
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/"qe_relax_split"))
from crystal import *
QMESH = {"q1": (1, 1, 1), "q2": (2, 1, 2)}
def scf(name, step, ufe, ucu, k=(4, 2, 4)):
    t = pw_input(name, "scf", EXP_CELL, build(), k, "", 150); t = re.sub(r"^! .*", f"! cubanite CuFe2S3, {name}, step {step} before hp.x. Written by qe_hp/make_hp.py", t, count=1)
    def sub(a, b):
        nonlocal t; assert t.count(a) == 1, a; t = t.replace(a, b)
    sub("   tprnfor = .true.\n", ""); sub("   tstress = .true.\n", "")
    t = t[:t.index("HUBBARD")] + "HUBBARD (ortho-atomic)\n" + f"U Fe1-3d {ufe}\nU Fe2-3d {ufe}\nU Cu-3d {ucu}\n"
    if step == 2:
        sub("   occupations = 'smearing'\n   smearing = 'gaussian'\n   degauss = 0.002\n", "   occupations = 'fixed'\n   tot_magnetization = 0\n")
        sub("   conv_thr = 1.0d-9\n", "   conv_thr = 1.0d-12\n   startingpot = 'file'\n   startingwfc = 'file'\n")
    return t
def hp(name, q, only=None):
    return "&INPUTHP\n" + "".join(f"   {a} = {b}\n" for a, b in [("prefix", f"'cub_{name}'"), ("outdir", "'./tmp'"), *((f"nq{i+1}", n) for i, n in enumerate(QMESH[q])), ("conv_thr_chi", "1.0d-6"), ("iverbosity", 2), ("max_seconds", 78000),
        ("find_atpert", 3), ("skip_type(3)", ".true."), ("equiv_type(3)", 2)] + ([(f"perturb_only_atom({only})", ".true.")] if only else [])) + "/\n"
SETS = {"in_u": (5.05, 7.05), "in_0": (1e-8, 1e-8)}
if __name__ == "__main__":
    for n, u in SETS.items():
        d = HERE/n; d.mkdir(exist_ok=True)
        if list(d.glob("*.out")): print(n + ": has output, left as it is"); continue
        for s in (1, 2): (d/f"scf{s}.in").write_text(scf(n, s, *u))
        for q in QMESH: (d/f"hp_{q}.in").write_text(hp(n, q))
        print(n)
