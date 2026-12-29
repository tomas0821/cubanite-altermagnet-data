#!/usr/bin/env python3
"""Gamma-point frequencies from the finished displacements.   python collect_phonons.py [name ...] | --selftest

A negative number is an imaginary frequency: the structure is not a minimum along that mode. The three acoustic modes should come out near zero; their size without the
sum rule shows the numerical noise. Printed twice: raw, and with the acoustic sum rule and index symmetry imposed.
"""
import json, re, sys
import numpy as np
from make_phonons import HERE, load, phonon
RYBOHR = 13.605693/0.529177210903                            # Ry/bohr -> eV/angstrom
CM = 33.35641                                                # THz -> cm-1

def forces(out):
    t = out.read_text(errors="ignore")
    if "JOB DONE" not in t or "convergence has been achieved" not in t: return None
    i = t.rfind("Forces acting on atoms"); f = re.findall(r"atom\s+\d+ type\s+\d+\s+force =\s*(\S+)\s+(\S+)\s+(\S+)", t[i:t.find("The non-local contrib", i)]); return np.array(f, float)*RYBOHR
def modes(p):
    q = p.dynamical_matrix; q.run([0, 0, 0]); w, v = np.linalg.eigh(q.dynamical_matrix); u = p.unit_conversion_factor; return np.sign(w)*np.sqrt(abs(w))*u*CM, v
def irreps(cell, atoms, v):
    """character of the mode under each Pcmn operation, +1, -1, or in between if Pcmn is broken"""
    from crystal import PCMN, act, fold
    x = np.array([a for _, a in atoms]); sp = [l[:2] if l.startswith("Fe") else l for l, _ in atoms]; e = np.real(v.reshape(-1, 3)); r = []
    for g in PCMN[1:]:
        c = 0.0
        for i in range(len(atoms)):
            y = act(g, x[i]); j = min((k for k in range(len(atoms)) if sp[k] == sp[i]), key=lambda k: sum((fold(a - b)*c_)**2 for a, b, c_ in zip(y, x[k], cell))); c += np.dot(e[j], np.array(g[0])*e[i])
        r.append(c)
    return r
def own(cell, atoms):
    """which of the Pcmn operations (without the identity) the structure itself keeps"""
    from crystal import PCMN, act, fold
    x = [a for _, a in atoms]; sp = [l[:2] if l.startswith("Fe") else l for l, _ in atoms]
    return [all(min(sum((fold(a - b)*c)**2 for a, b, c in zip(act(g, x[i]), x[k], cell)) for k in range(len(x)) if sp[k] == sp[i]) < 1e-4 for i in range(len(x))) for g in PCMN[1:]]
def report(name, F=None):
    d = HERE/name; cell, atoms = load(name); disp = json.loads((d/"disp.json").read_text()); F = F or [forces(d/(a["file"] + ".out")) if (d/(a["file"] + ".out")).exists() else None for a in disp]
    miss = [a["file"] for a, f in zip(disp, F) if f is None]; print("\n== %s: %d of %d displacements finished" % (name, len(disp) - len(miss), len(disp)))
    if miss: return None
    p = phonon(cell, atoms); p.dataset = {"natom": len(atoms), "first_atoms": [{"number": a["number"], "displacement": a["displacement"], "forces": f} for a, f in zip(disp, F)]}
    p.produce_force_constants(); w, v = modes(p); trans = np.zeros((3, 3*len(atoms))); m = p.masses
    for k in range(3): trans[k, k::3] = np.sqrt(m/m.sum())
    ac = [float(np.sum((trans @ v[:, i])**2).real) for i in range(len(w))]
    print("  raw, lowest eight:            " + " ".join("%7.1f" % x for x in w[:8]) + " cm-1;  modes that are mostly rigid shifts: " + " ".join("%.1f" % x for x, a in zip(w, ac) if a > .5))
    p.symmetrize_force_constants(level=3); w, v = modes(p); print("  sum rule imposed, lowest ten: " + " ".join("%7.1f" % x for x in w[:10]) + " cm-1;  highest %.1f" % w[-1])
    optical = [i for i in range(len(w)) if np.sum(abs(trans @ v[:, i])**2) < .5]; imag = [i for i in optical if w[i] < -5]
    for i in (imag or optical[:1]):
        c = irreps(cell, atoms, v[:, i]); print("  %s mode %7.1f cm-1: %s inversion %+.2f, polar axis b %s" % ("IMAGINARY" if w[i] < -5 else "softest optical", w[i], "", c[0], "kept (Pna2_1 type)" if all(abs(a - b) < .3 for a, b in zip([1 if g[0][1] == 1 else -1 for g in __import__("crystal").PCMN[1:]], c)) else "characters " + " ".join("%+.1f" % a for a in c)))
    keep = own(cell, atoms); sym = [w[i] for i in optical if all(c > .9 for c, k in zip(irreps(cell, atoms, v[:, i]), keep) if k)]      # Sec. S5
    print("  fully symmetric modes (%d; %d operations kept besides the identity): " % (len(sym), sum(keep)) + " ".join("%.1f" % x for x in sym if x < 100) + " ... cm-1")
    print("  VERDICT: " + ("NOT a minimum at Gamma: %d imaginary mode(s)" % len(imag) if imag else "a true minimum at Gamma (experimental cell held fixed)")); return w

def selftest():
    """random symmetric springs with one built-in soft polar mode: the frequencies must come back"""
    for name in ("pna21_fix", "pcmn_fix"):
        cell, atoms = load(name); p = phonon(cell, atoms); n = len(atoms); rng = np.random.default_rng(1); from crystal import dist, fold
        x = np.array([a for _, a in atoms]); K = np.zeros((n, n, 3, 3))
        for i in range(n):
            for j in range(i + 1, n):
                for s in np.ndindex(3, 3, 3):
                    r = (np.array([fold(b - a) for a, b in zip(x[i], x[j])]) + np.array(s) - 1)*cell; dd = np.linalg.norm(r)
                    if dd < 4.2: k = 12*np.exp(-(dd - 2.2)*1.7); h = k*np.outer(r, r)/dd**2 - .03*k*np.eye(3); K[i, j] -= h; K[j, i] -= h; K[i, i] += h; K[j, j] += h
        p.force_constants = K; ref, _ = modes(p); disp = json.loads((HERE/name/"disp.json").read_text())
        F = [-np.einsum("jab,b->ja", K[:, a["number"]], np.array(a["displacement"])) + rng.normal(0, 2e-5, (n, 3)) for a in disp]
        w = report(name, F); print("  selftest %s: largest error %.2f cm-1 (noise 2e-5 eV/A added), reference lowest five %s" % (name, abs(np.sort(w) - np.sort(ref)).max(), " ".join("%.1f" % v for v in ref[:5])))

if __name__ == "__main__":
    if "--selftest" in sys.argv: selftest()
    else:
        for n in sys.argv[1:] or ["pna21_fix", "pcmn_fix"]: report(n)
