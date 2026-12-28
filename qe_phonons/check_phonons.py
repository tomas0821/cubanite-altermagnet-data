#!/usr/bin/env python3
"""Can the frequencies be trusted?  python qe_phonons/check_phonons.py pcmn_fix pna21_fix
Same electronic state in every displaced run, size of the forces in the undisplaced cell, +/- symmetry of the forces, symmetry labels of the soft modes,
and the energy the harmonic model predicts along the way from Pcmn to the relaxed Pna2_1 against the calculated one."""
import json, pathlib, re, sys
import numpy as np
from collect_phonons import HERE, forces, irreps, load, modes, phonon
from crystal import PCMN, act, dist, fold, image
# characters of the seven operations after the identity in PCMN: inversion, 2c, mc, 2a, ma, 2b, mb
LAB = {(-1, 1, -1, 1, -1, 1, -1): "Au: not polar, leads to P2_1 2_1 2_1", (-1, -1, 1, -1, 1, 1, -1): "polar along b, leads to Pna2_1", (-1, 1, -1, -1, 1, -1, 1): "polar along c", (-1, -1, 1, 1, -1, -1, 1): "polar along a"}
def num(rx, t): v = re.findall(rx, t); return float(v[-1])
def state(f):
    t = f.read_text(errors="ignore"); m = [float(x) for x in re.findall(r"atom\s+\d+\s+\(R=[^\n]*magn=\s*(-?[\d.]+)", t)[-24:]]
    return num(r"!\s+total energy\s*=\s*(-?[\d.]+)", t), num(r"total magnetization\s*=\s*(-?[\d.]+)", t), num(r"absolute magnetization\s*=\s*(-?[\d.]+)", t), m, t.count("convergence NOT")
fc = {}
for name in sys.argv[1:]:
    d = HERE/name; cell, atoms = load(name); cell = np.array(cell, float); disp = json.loads((d/"disp.json").read_text()); e0, _, ab0, m0, bad = state(d/"eq.out") if (d/"eq.out").exists() else (None,)*5
    S = [state(d/(a["file"] + ".out")) for a in disp]; F = [forces(d/(a["file"] + ".out")) for a in disp]; print("\n== " + name)
    if e0 is None: print("  no undisplaced run"); e0, m0 = S[0][0], S[0][3]
    print("  energies of the displaced runs against the undisplaced one: %+.2f to %+.2f meV per cell; net moment at most %.2f; absolute %.2f to %.2f muB; unconverged scf: %d" % (*(13605.7*(f([s[0] for s in S]) - e0) for f in (min, max)), max(abs(s[1]) for s in S), min(s[2] for s in S), max(s[2] for s in S), sum(s[4] for s in S)))
    print("  largest change of any Fe moment: %.3f muB (undisplaced Fe %s)" % (max(abs(abs(a) - abs(b)) for s in S for a, b in zip(s[3], m0)), " ".join("%.2f" % v for v in sorted({round(abs(m), 2) for m in m0 if abs(m) > 2}))))
    f0 = forces(d/"eq.out") if (d/"eq.out").exists() else None
    if f0 is not None: print("  largest force left in the undisplaced cell: %.4f eV/A" % abs(f0).max())
    odd, even = [], []
    for i, a in enumerate(disp):
        for k in range(i + 1, len(disp)):
            if disp[k]["number"] == a["number"] and np.allclose(np.array(disp[k]["displacement"]) + np.array(a["displacement"]), 0, atol=1e-6):
                odd.append(abs(F[i] - F[k]).max()/2); even.append(abs((F[i] + F[k])/2 - (f0 if f0 is not None else 0)).max())
    if odd: print("  +/- pairs: %d, force response %.3f to %.3f eV/A, part that does not change sign at most %.4f eV/A" % (len(odd), min(odd), max(odd), max(even)))
    p = phonon(list(cell), atoms); p.dataset = {"natom": len(atoms), "first_atoms": [{"number": a["number"], "displacement": a["displacement"], "forces": f} for a, f in zip(disp, F)]}
    p.produce_force_constants(); p.symmetrize_force_constants(level=3); fc[name] = p.force_constants; w, v = modes(p)
    for i in [i for i in range(len(w)) if w[i] < -5]:
        c = tuple(int(round(x)) for x in irreps(list(cell), atoms, v[:, i])); e = np.real(v[:, i]).reshape(-1, 3); part = {s: sum((e[k]**2).sum() for k, (l, _) in enumerate(atoms) if l[:2].strip() == s) for s in ("Cu", "Fe", "S")}
        print("  %7.1f cm-1: %s; weight %s" % (w[i], LAB.get(c, "characters %s" % (c,)), " ".join("%s %.0f%%" % (s, 100*x) for s, x in part.items())))
if "pcmn_fix" in fc:
    cell, A = load("pcmn_fix"); _, B = load("pna21_fix"); cell = np.array(cell, float); best = None
    for g in PCMN:
        new = [(image(g, l), act(g, x)) for l, x in B]; u = np.array([min(([fold(p - q)*c for p, q, c in zip(y, x, cell)] for m, y in new if m == l), key=lambda r: sum(t*t for t in r)) for l, x in A])
        u[:, 1] -= u[:, 1].mean(); n = np.linalg.norm(u); best = min(best or (9, None), (n, u.copy()), key=lambda t: t[0])
    n, u = best; q = .5*np.einsum("ia,ijab,jb", u, fc["pcmn_fix"], u)*1000
    print("\n  Pcmn to Pna2_1 (atoms move %.3f A in all): the harmonic model gives %+.0f meV per cell at the end point; calculated %+.0f. A simple double well (u2 and u4) would need twice the calculated value, %+.0f." % (n, q, -4*17.4, -8*17.4))
