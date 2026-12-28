#!/usr/bin/env python3
"""Writes <name>/relax.in for pcmn and pna21. Run: python3 make_relax.py [pcmn|pna21|pcmn_fix|pna21_fix ...] [--kmesh 4 2 4] [--from-relaxed] [--force]

pcmn, pna21: variable cell. pcmn_fix, pna21_fix: experimental cell, only the atoms move.
--from-relaxed  start from <name>/relaxed.json (written by after_relax.py); for pna21 without one, from pcmn/relaxed.json plus the polar distortion.
--force         needed when <name> already has output: everything there is moved to <name>/old_N first, nothing is deleted.
"""
import argparse, json, pathlib
from crystal import *
HERE = pathlib.Path(__file__).resolve().parent
if __name__ == "__main__":
    q = argparse.ArgumentParser(); q.add_argument("names", nargs="*", default=[]);
    q.add_argument("--kmesh", nargs=3, type=int, default=(4, 2, 4)); q.add_argument("--from-relaxed", action="store_true"); q.add_argument("--force", action="store_true"); a = q.parse_args()
    for name in a.names or list(GROUP):
        if name.startswith("p212121"): print(name + ": written by make_p212121.py, not here"); continue
        fixed = name.endswith("_fix"); parent = "pcmn_fix" if fixed else "pcmn"
        d = HERE/name; d.mkdir(exist_ok=True); used = list(d.glob("relax*.out")) + list(d.glob("scf*.out"))
        if used and not a.force: print(name + ": has output, input left as it is (--force to start again)"); continue
        cell, atoms, src = EXP_CELL, build(), "experimental Pcmn cell"; own = d/"relaxed.json"
        if a.from_relaxed:
            f = own if own.exists() else HERE/parent/"relaxed.json"; r = json.loads(f.read_text()); cell, atoms, src = r["cell"], [(l, x) for l, x in r["atoms"]], "relaxed cell of " + f.parent.name
        if name.startswith("pna21") and not (a.from_relaxed and own.exists()): atoms = polar(cell, atoms); src += " plus a polar distortion along b (crystal.polar)"
        shift = symmetrise(cell, atoms, GROUP[name])[1]; assert shift < 1e-6, "the starting structure does not have the symmetry of " + name
        if used:
            old = d/("old_%d" % (1 + len(list(d.glob("old_*"))))); old.mkdir()
            for f in list(d.iterdir()):
                if not f.name.startswith("old_"): f.rename(old/f.name)
        (d/"relax.in").write_text(pw_input(name, "relax" if fixed else "vc-relax", cell, atoms, a.kmesh, "Start: " + src + ". Written by make_relax.py"))
        fe = [x for l, x in atoms if l == "Fe1"]; print("%s: %s, %s, k %s; shortest Fe-Fe %.3f A; distance from Pcmn %.3f A" % (name, "fixed cell" if fixed else "variable cell", src, "x".join(map(str, a.kmesh)), min(dist(cell, fe[0], y) for y in fe[1:]), symmetrise(cell, atoms, PCMN)[1]))
