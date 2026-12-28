#!/usr/bin/env python3
"""Inputs for the spin-orbit runs: easy axis and canted moment.   python3 make_soc.py   (stdlib only).

soc_<structure>_<axis>/scf.in   moments start along a, b or c, order A kept (Fe1 one way, Fe2 the other); non-collinear, spin-orbit coupling, Fe 6 and Cu 8 eV (J 0.95), 4x2x4 k-points.
exp = experimental Pcmn cell, unrelaxed;  pna21 = relaxed Pna2_1 in the experimental cell (../qe_relax_split/pna21_fix).
Pseudopotentials: PseudoDojo nc-fr-04 standard, the fully relativistic partners of the ones in ../qe_hse. Compare the three axes of one structure only with each other.
lda_k646_<axis> = lda_exp_<axis> with 6x4x6 k-points, to test the energy differences and the net moment.
lda_pna21_<axis> = soc_pna21_<axis> with LDA + U;  lda_u45_<axis> = lda_exp_<axis> with U 4.5 instead of 6 eV on Fe (U - J 3.55).
lda_bands_a = bands along the path of ../qe_relax_split/kpath.py with spin-orbit coupling, from the saved density of lda_k646_a, plus the spin of each state (bands.x). job_bands.slurm
lda_exp_<axis> = the same as soc_exp_<axis> with LDA + U and the PseudoDojo LDA set: PBE does not converge here, because its density gradient is ill-defined for non-collinear spins where the moment crosses zero.
"""
import json, pathlib, re, sys
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/"qe_relax_split"))
from crystal import *
PSP = {"Cu.paw.z_11.ld1.psl.v1.0.0-low.upf": "Cu", "Fe.pbe-spn-kjpaw_psl.0.2.1.UPF": "Fe", "s_pbe_v1.4.uspp.F.UPF": "S"}
AXES = {"a": (90, 0), "b": (90, 90), "c": (0, 0)}            # angle1 from z, angle2 from x, in degrees; x, y, z = a, b, c

def text(name, atoms, axis, xc="pbe", k=(4, 2, 4), start=None, ufe=5.05):
    t = pw_input(name, "scf", EXP_CELL, atoms, k, "", 300); t = re.sub(r"^! .*", f"! cubanite CuFe2S3, {name}: spin-orbit coupling, moments along {axis}. Written by qe_soc/make_soc.py", t, count=1); th, ph = AXES[axis]
    def sub(a, b):
        nonlocal t; assert t.count(a) == 1, a; t = t.replace(a, b)
    sub("   nspin = 2\n", "   noncolin = .true.\n   lspinorb = .true.\n"); sub("ecutrho = 1080", "ecutrho = 360"); sub("conv_thr = 1.0d-9", "conv_thr = 1.0d-10")
    sub("   starting_magnetization(3) = -0.25\n", "   starting_magnetization(3) = -0.25\n" + "".join(f"   angle1({i}) = {th}\n   angle2({i}) = {ph}\n" for i in (2, 3)))
    if "   tstress = .true.\n" in t: sub("   tstress = .true.\n", "")
    if "   tprnfor = .true.\n" in t: sub("   tprnfor = .true.\n", "")
    if start: sub("conv_thr = 1.0d-10", "conv_thr = 1.0d-10\n   startingpot = 'file'"); sub("disk_io = 'low'", "disk_io = 'nowf'")      # job_dense.slurm copies the density of <start>
    if ufe != 5.05: assert t.count("-3d 5.05\n") == 2; t = t.replace("-3d 5.05\n", f"-3d {ufe:.2f}\n"); sub("Written by", f"U - J {ufe:.2f} eV on Fe. Written by")
    for a, e in PSP.items(): t = t.replace(a, e + f".nc-fr-04_{xc}_standard.upf")
    return t

def bands(name, atoms, axis, nbnd=320):
    """The scf input turned into a band run on the saved density. disk_io 'low' keeps the wavefunctions, which bands.x needs for the spins."""
    t = text(name, atoms, axis, "lda", (6, 4, 6)); path = pw_input(name, "bands", EXP_CELL, atoms).split("K_POINTS")[1].split("HUBBARD")[0]
    for a, b in (("calculation = 'scf'", "calculation = 'bands'"), ("nbnd = 300", f"nbnd = {nbnd}"), ("conv_thr = 1.0d-10", "conv_thr = 1.0d-10\n   diago_thr_init = 1.0d-8"), ("K_POINTS" + t.split("K_POINTS")[1].split("HUBBARD")[0], "K_POINTS" + path)):
        assert t.count(a) == 1, a; t = t.replace(a, b)
    return t
if __name__ == "__main__":
    j = json.loads((HERE.parent/"qe_relax_split"/"pna21_fix"/"relaxed.json").read_text())
    for s, atoms, xc in (("soc_exp", build(), "pbe"), ("soc_pna21", [(l, x) for l, x in j["atoms"]], "pbe"), ("lda_exp", build(), "lda"), ("lda_pna21", [(l, x) for l, x in j["atoms"]], "lda"), ("lda_u45", build(), "lda")):
        for ax in AXES:
            n = f"{s}_{ax}"; d = HERE/n; d.mkdir(exist_ok=True)
            if list(d.glob("*.out")): print(n + ": has output, left as it is"); continue
            (d/"scf.in").write_text(text(n, atoms, ax, xc, ufe=3.55 if s == "lda_u45" else 5.05)); print(n)
    for ax in AXES:                                          # denser mesh, started from the converged density of lda_exp_<axis>
        n = f"lda_k646_{ax}"; d = HERE/n; d.mkdir(exist_ok=True)
        if list(d.glob("*.out")): print(n + ": has output, left as it is"); continue
        (d/"scf.in").write_text(text(n, build(), ax, "lda", (6, 4, 6), f"lda_exp_{ax}")); print(n)
    n = "lda_bands_a"; d = HERE/n; d.mkdir(exist_ok=True)
    if list(d.glob("*.out")): print(n + ": has output, left as it is")
    else:
        (d/"bands.in").write_text(bands(n, build(), "a")); print(n)
        (d/"spin.in").write_text(f"&BANDS\n   prefix = 'cub_{n}'\n   outdir = './tmp'\n   filband = 'spin.dat'\n   lsym = .false.\n" + "".join(f"   lsigma({i}) = .true.\n" for i in (1, 2, 3)) + "/\n")
