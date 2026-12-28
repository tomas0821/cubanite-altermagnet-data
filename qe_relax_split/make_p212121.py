#!/usr/bin/env python3
"""Writes p212121_fix/relax.in: the relaxed fixed-cell Pcmn structure plus its unstable Au phonon mode (326i cm-1).
Run, needs phonopy:   python make_p212121.py [--size 0.25]
--size  length of the whole displacement (root of the sum of squares over the 24 atoms), angstrom. For comparison, relaxed Pna2_1 printed below.
The sign of the mode is irrelevant: the inversion of Pcmn joins the two."""
import argparse, json, pathlib, re, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(HERE), str(HERE.parent/"qe_phonons")]
from collect_phonons import forces, irreps, load, modes, phonon
from crystal import *
AU = (-1, 1, -1, 1, -1, 1, -1)                               # inversion, 2c, mc, 2a, ma, 2b, mb
q = argparse.ArgumentParser(); q.add_argument("--size", type=float, default=.25); a = q.parse_args()
name = "p212121_fix"; d = HERE/name; d.mkdir(exist_ok=True)
if list(d.glob("*.out")): raise SystemExit(name + " already has output; nothing written")
ph = HERE.parent/"qe_phonons"/"pcmn_fix"; cell, atoms = load("pcmn_fix"); disp = json.loads((ph/"disp.json").read_text())
p = phonon(cell, atoms); p.dataset = {"natom": len(atoms), "first_atoms": [{"number": x["number"], "displacement": x["displacement"], "forces": forces(ph/(x["file"] + ".out"))} for x in disp]}
p.produce_force_constants(); p.symmetrize_force_constants(level=3); w, v = modes(p)
i = next(i for i in range(len(w)) if tuple(int(round(c)) for c in irreps(cell, atoms, v[:, i])) == AU); assert w[i] < -300, w[i]
u = np.real(v[:, i]).reshape(-1, 3)/np.sqrt(p.masses)[:, None]; u *= a.size/np.linalg.norm(u)
new = [(l, [x + dx/c for x, dx, c in zip(pos, du, cell)]) for (l, pos), du in zip(atoms, u)]
sym, shift = symmetrise(cell, new, P212121); assert shift < 2e-4, shift
near = min(dist(cell, x, y) for k, (_, x) in enumerate(sym) for _, y in sym[:k])
size = lambda A: min(np.linalg.norm([min(([fold(r - s)*c for r, s, c in zip(y, x, cell)] for m, y in [(image(g, m), act(g, y)) for m, y in A] if m == l), key=lambda t: sum(z*z for z in t)) for l, x in atoms]) for g in PCMN)
par = json.loads((HERE/"pna21_fix"/"relaxed.json").read_text()); B = [(l, x) for l, x in par["atoms"]]
E2 = .5*np.einsum("ia,ijab,jb", u, p.force_constants, u)*1000
text = pw_input(name, "relax", cell, sym, (4, 2, 4), "Start: relaxed fixed-cell Pcmn plus its %.0fi cm-1 Au mode, %.2f A in all. Written by make_p212121.py" % (-w[i], a.size))
(d/"relax.in").write_text(text)
print("mode %.1f cm-1; displacement %.3f A in all, largest atom %.3f A (relaxed Pna2_1: %.3f A in all)" % (w[i], a.size, np.linalg.norm(u, axis=1).max(), size(B)))
print("harmonic energy at the start: %.0f meV per cell; symmetrised by %.1e A; largest distance from Pcmn %.3f A, from Pna2_1 symmetry %.3f A; shortest distance between atoms %.3f A" % (E2, shift, symmetrise(cell, sym, PCMN)[1], symmetrise(cell, sym, PNA21)[1], near))
by = {}
for (l, _), du in zip(atoms, u): by.setdefault(l, []).append(np.abs(du).round(3).tolist())
for l in by: print("  %-4s |dx|,|dy|,|dz| (A): %s" % (l, sorted({tuple(x) for x in by[l]})))
