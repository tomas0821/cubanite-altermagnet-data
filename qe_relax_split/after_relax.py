#!/usr/bin/env python3
"""After a relaxation. The job scripts call it; standard library only.

  python3 after_relax.py split pcmn      checks the relaxed structure, then writes scf.in, bands.in and relaxed.json. Exit code 1 if a check fails.
  python3 after_relax.py restart pcmn    keeps relax.out as relax.partN.out and writes relax.in from the last geometry, for a run that hit the time limit.
"""
import json, pathlib, re, sys
from crystal import *
HERE = pathlib.Path(__file__).resolve().parent
ASYM, POLAR, NET = .005, .01, .05                            # angstrom, angstrom, muB per cell

def geometry(txt):
    """last cell and positions printed; None if there are none"""
    c = re.findall(r"CELL_PARAMETERS[^\n]*angstrom[^\n]*\n((?:[^\n]+\n){3})", txt); p = re.findall(r"ATOMIC_POSITIONS[^\n]*crystal[^\n]*\n((?:\s*(?:Cu|Fe1|Fe2|S)\s[^\n]+\n){24})", txt)
    cell = None
    if c:
        m = [[float(v) for v in r.split()] for r in c[-1].strip().split("\n")]; cell = [m[i][i] for i in range(3)]
        if max(abs(m[i][j]) for i in range(3) for j in range(3) if i != j) > 1e-5: raise SystemExit("the cell is no longer orthogonal")
    return cell, [(r.split()[0], [float(v) for v in r.split()[1:4]]) for r in p[-1].strip().split("\n")] if p else None

def last(rx, txt, n=1):
    v = re.findall(rx, txt); return [float(x) for x in v[-n:]]

def moments(txt): return last(r"atom\s+\d+\s+\(R=[^\n]*magn=\s*(-?[\d.]+)", txt, 24)

def main(cmd, name):
    d = HERE/name; out = d/"relax.out"; txt = out.read_text(errors="ignore"); inp = (d/"relax.in").read_text(); c0, a0 = geometry(inp); cell, atoms = geometry(txt); cell = cell or c0
    done = "bfgs converged in" in txt and "End final coordinates" in txt
    if cmd == "restart":
        if done: raise SystemExit(name + ": already converged, nothing to restart")
        n = 1 + len(list(d.glob("relax.part*.out"))); out.rename(d/("relax.part%d.out" % n))
        if atoms is None: print(name + ": no new geometry, starting again from relax.in"); return
        km = [int(v) for v in re.search(r"K_POINTS automatic\n([^\n]+)", inp).group(1).split()[:3]]; calc = re.search(r"calculation = '([^']+)'", inp).group(1)
        atoms, shift = symmetrise(cell, atoms, GROUP[name]); (d/"relax.in").write_text(pw_input(name, calc, cell, atoms, km, "Restarted from relax.part%d.out by after_relax.py" % n))
        print("%s: restarting from the last geometry of relax.part%d.out (symmetrised by %.4f A)" % (name, n, shift)); return
    if not done: raise SystemExit("STOP %s: the relaxation did not converge" % name)
    if (d/"scf.out").exists(): raise SystemExit("STOP %s: scf.out is already there and may belong to another geometry; move it away first" % name)
    bad = []; mag = moments(txt); tot = last(r"total magnetization\s*=\s*(-?[\d.]+)", txt); ab = last(r"absolute magnetization\s*=\s*(-?[\d.]+)", txt); en = last(r"!\s+total energy\s*=\s*(-?[\d.]+)", txt); pr = last(r"P=\s*(-?[\d.]+)", txt)
    new, shift = symmetrise(cell, atoms, GROUP[name]); parent = symmetrise(cell, atoms, PCMN)[1]
    if shift > ASYM: bad.append("the relaxed atoms are %.4f A away from %s symmetry (limit %.3f)" % (shift, name.replace("_fix", ""), ASYM))
    if GROUP[name] is not PCMN and parent < POLAR: bad.append("it fell back to Pcmn (%.4f A from it): the relaxation found no separate minimum from this start. Not proof that there is none: near Pcmn the forces along the distortion can be below the threshold. Check the mode directly" % parent)
    if not tot or abs(tot[0]) > NET: bad.append("net moment %s muB" % tot)
    if len(mag) == 24:
        w = [m for (l, _), m in zip(atoms, mag) if l == "Fe1"] + [-m for (l, _), m in zip(atoms, mag) if l == "Fe2"]
        if min(w) < 2: bad.append("an Fe moment is small or reversed: %s" % w)
    else: w = []; bad.append("site moments not found")
    rep = ["%s relaxed: a %.4f  b %.4f  c %.4f A, volume %.2f A3 (experiment %.4f %.4f %.4f, %.2f)" % tuple([name] + cell + [cell[0]*cell[1]*cell[2]] + EXP_CELL + [EXP_CELL[0]*EXP_CELL[1]*EXP_CELL[2]]),
           "energy %.6f Ry, last pressure %s kbar, net moment %s, absolute %s muB, Fe moments in the spheres %.2f to %.2f muB" % (en[0], pr[0] if pr else "-", tot[0] if tot else "-", ab[0] if ab else "-", min(w or [0]), max(w or [0])),
           "shift needed to restore %s: %.4f A; largest distance from Pcmn: %.4f A" % (name, shift, parent)]
    fe = [x for l, x in new if l == "Fe1"]; rep.append("shortest parallel Fe-Fe %.3f A; shortest antiparallel Fe-Fe %.3f A" % (min(dist(cell, fe[0], y) for y in fe[1:]), min(dist(cell, fe[0], y) for l, y in new if l == "Fe2")))
    s = [x for l, x in new if l == "S"]; rep.append("mean Fe-S of the Fe1 atoms: " + "  ".join("%.3f" % (sum(sorted(dist(cell, f, x) for x in s)[:4])/4) for f in fe) + " A   (two values = the two Fe of a pair differ)")
    rep += ["FAILED: " + b for b in bad] or ["all checks passed"]; (d/"relaxed.txt").write_text("\n".join(rep) + "\n"); print("\n".join(rep))
    if bad: sys.exit(1)
    (d/"relaxed.json").write_text(json.dumps({"cell": cell, "atoms": new, "energy_Ry": en[0]}, indent=1))
    for calc in ("scf", "bands"): (d/(calc + ".in")).write_text(pw_input(name, calc, cell, new, note="Relaxed cell. Written by after_relax.py"))
    print("wrote %s/scf.in, bands.in, relaxed.json" % name)

if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("split", "restart") or sys.argv[2] not in GROUP: raise SystemExit(__doc__)
    main(*sys.argv[1:])
