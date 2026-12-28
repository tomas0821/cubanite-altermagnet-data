#!/usr/bin/env python3
"""Free-cell relaxations with another U (v_u0, v_fe45cu8): cell, Fe-Fe distances, moments and convergence, read from relax.out.
  python3 qe_checks/collect_cells.py"""
import itertools, math, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/"qe_relax_split"), str(HERE.parent/"qe_split_test")]
from crystal import EXP_CELL, PCMN, dist, symmetrise
from after_relax import geometry, last, moments
V0 = math.prod(EXP_CELL)
for s in ("v_u0", "v_fe45cu8"):
    out = HERE/s/"relax.out"
    if not out.exists(): print(s, "no output yet"); continue
    t = out.read_text(errors="ignore")
    if "End final coordinates" not in t: print(s, "not converged"); continue
    cell, at = geometry(t); V = math.prod(cell); fe = [a for a in at if a[0] != "Cu" and a[0] != "S"]; m = moments(t)
    d = lambda same: min(dist(cell, a[1], b[1]) for a, b in itertools.combinations(fe, 2) if (a[0] == b[0]) == same)
    kept = all((v > 0) == (l == "Fe1") for (l, _), v in zip(at, m) if l[:2] == "Fe")
    blk = t[t.rindex("Forces acting on atoms"):].split("Total force")[0]
    rows = [r for r in blk.split("\n") if "force =" in r and r.split()[0] == "atom"][:len(at)]          # the total forces come first; the separate contributions follow
    f = max(abs(float(x)) for r in rows for x in r.split("force =")[1].split())
    print("%-10s a %.4f b %.4f c %.4f A (%s %%), %.2f A3, %+.1f%% in volume" % (s, *cell, " ".join("%+.1f" % (100*(p/q - 1)) for p, q in zip(cell, EXP_CELL)), V, 100*(V/V0 - 1)))
    print("           Fe-Fe parallel %.3f, antiparallel %.3f A; Fe %.2f muB, net %.2f, order %s; pressure %.2f kbar; largest force %.1e Ry/Bohr; away from Pcmn %.4f A" % (d(True), d(False), max(m), last(r"total magnetization\s*=\s*(-?[\d.]+)", t)[0], "kept" if kept else "CHANGED", last(r"P=\s*(-?[\d.]+)", t)[0], f, symmetrise(cell, at, PCMN)[1]))
