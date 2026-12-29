#!/usr/bin/env python3
"""Does the distortion toward Pna2_1 depend on U? Pcmn and Pna2_1 relaxed at the measured cell with four settings of U, read from relax.out.
  python3 qe_checks/collect_distortion.py            table of the end points
  python3 qe_checks/collect_distortion.py steps      also the energy and the distance from Pcmn at every step of the Pna2_1 runs"""
import itertools, pathlib, re, sys
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path[:0] = [str(ROOT/"qe_relax_split"), str(ROOT/"qe_split_test")]
from crystal import EXP_CELL, PCMN, PNA21, dist, symmetrise
from after_relax import geometry, last, moments
RY = 13605.693/4                                                                     # meV per formula unit
SETS = {"none": ("qe_checks/x_u0_pcmn", "qe_checks/x_u0_pna21"), "4.5 / 8": ("qe_checks/x_fe45cu8_pcmn", "qe_checks/x_fe45cu8_pna21"), "6 / 0": ("qe_checks/x_fe6cu0_pcmn", "qe_checks/x_fe6cu0_pna21"), "6 / 8": ("qe_relax_split/pcmn_fix", "qe_relax_split/pna21_fix")}

def read(d):
    t = (ROOT/d/"relax.out").read_text(errors="ignore")
    assert "bfgs converged in" in t and "End final coordinates" in t and "convergence NOT" not in t, d + ": not converged"
    at = geometry(t)[1]; m = moments(t); c = EXP_CELL
    fe = [(l, x, v) for (l, x), v in zip(at, m) if l[:2] == "Fe"]; s = [x for l, x in at if l == "S"]
    near = lambda x: sum(sorted(dist(c, x, y) for y in s)[:4])/4
    pair = min((dist(c, a[1], b[1]), abs(abs(a[2]) - abs(b[2])), abs(near(a[1]) - near(b[1]))) for a, b in itertools.combinations(fe, 2) if a[0] == b[0])
    blk = t[t.rindex("Forces acting on atoms"):].split("Total force")[0]; rows = [r for r in blk.split("\n") if "force =" in r and r.split()[0] == "atom"][:24]
    return dict(t=t, E=last(r"!\s+total energy\s*=\s*(-?[\d.]+)", t)[0], away=symmetrise(c, at, PCMN)[1], pair=pair, m=(min(abs(f[2]) for f in fe), max(abs(f[2]) for f in fe)),
                kept=all((v > 0) == (l == "Fe1") for l, _, v in fe), net=last(r"total magnetization\s*=\s*(-?[\d.]+)", t)[0], F=max(abs(float(x)) for r in rows for x in r.split("force =")[1].split()), at=at)

print("measured cell, atoms relaxed; energies in meV per formula unit, lengths in angstrom, moments in muB, largest force in Ry/Bohr")
for u, (p, n) in SETS.items():
    P, N = read(p), read(n)
    print("\nU on Fe / Cu %s eV: Pna2_1 - Pcmn = %+.2f; largest distance between the two relaxed structures %.4f" % (u, RY*(N["E"] - P["E"]), max(min(dist(EXP_CELL, a[1], b[1]) for b in P["at"] if b[0] == a[0]) for a in symmetrise(EXP_CELL, N["at"], PCMN)[0])))
    for name, r in (("Pcmn", P), ("Pna2_1", N)):
        print("  %-7s from Pcmn %.4f | Fe-Fe in the pair %.3f, Fe moments differ by %.2f, mean Fe-S by %.3f | Fe %.2f to %.2f, order %s, net %.2f | force %.1e" % (name, r["away"], *r["pair"], *r["m"], "kept" if r["kept"] else "CHANGED", r["net"], r["F"]))
    if "steps" in sys.argv[1:]:
        E = [float(x) for x in re.findall(r"!\s+total energy\s*=\s*(-?[\d.]+)", N["t"])]
        g = [geometry((ROOT/n/"relax.in").read_text())[1]] + [[(q.split()[0], [float(v) for v in q.split()[1:4]]) for q in b.strip().split("\n")] for b in re.findall(r"ATOMIC_POSITIONS[^\n]*crystal[^\n]*\n((?:\s*(?:Cu|Fe1|Fe2|S)\s[^\n]+\n){24})", N["t"])]
        for i, (e, a) in enumerate(zip(E, g)): print("    step %2d  %+8.2f above relaxed Pcmn, %.4f from Pcmn" % (i, RY*(e - P["E"]), symmetrise(EXP_CELL, a, PCMN)[1]))
