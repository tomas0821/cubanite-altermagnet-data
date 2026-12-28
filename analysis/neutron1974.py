#!/usr/bin/env python3
"""How much of the Pna2_1 or P2_1 2_1 2_1 distortion do the 1974 neutron data allow?   python analysis/neutron1974.py
Data: the 47 purely nuclear reflections of Table 4 in 10.1002/pssa.2210260113 (room temperature, corrected for extinction), typed from the page image.
Model: Pcmn + a distortion of fixed total length (root of the sum of squares over the 24 atoms). Refined each time: scale, four thermal factors and, in the second column, the ten free
Pcmn coordinates. A static distortion can hide in the thermal factors, so the fit is repeated with them held at the X-ray values of the paper.
Errors are not given in the paper: sigma = 2.5% of I plus 0.06, which makes the undistorted fit about as good as the authors' own. Read the result as a rough limit, not a refinement."""
import json, pathlib, sys
import numpy as np; from scipy.optimize import least_squares
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path[:0] = [str(ROOT/"qe_phonons"), str(ROOT/"qe_relax_split")]
from collect_phonons import forces, irreps, load, modes, phonon
from crystal import EXP_CELL, EXP_SITES, PCMN, act, dist, fold, image
T4 = """0 4 4 1.58 1.54;1 0 2 4.11 4.37;0 3 4 2.02 2.06;0 4 2 .54 .50;0 10 2 .48 .54;0 9 4 1.46 1.47;0 2 6 2.33 2.32;0 6 0 174.55 167.74;0 6 2 16.35 15.94;0 1 6 34.56 34.12;1 3 1 14.64 13.96;1 0 3 15.43 15.96
1 3 3 56.77 56.94;0 11 2 11.59 11.24;0 3 6 15.96 16.78;0 6 4 33.79 32.95;1 3 0 49.21 49.05;1 9 1 9.63 9.35;1 9 3 41.85 41.05;1 3 5 72.21 72.45;1 9 0 36.09 35.28;0 9 2 13.00 12.46;0 0 4 40.83 39.88;0 3 2 15.57 15.95
0 1 2 40.30 40.70;0 0 2 18.07 18.37;1 3 4 9.64 9.37;1 6 1 5.73 5.67;0 7 2 41.76 41.23;0 5 2 27.29 26.86;0 10 0 4.85 4.51;1 3 2 4.69 4.76;1 0 6 4.37 4.64;1 0 4 .58 .53;1 0 1 6.09 6.40;0 4 6 2.93 2.98;2 3 1 6.31 6.57
2 3 2 3.34 3.35;2 0 3 58.57 60.02;2 0 1 13.25 13.79;2 0 4 9.24 9.44;2 0 5 74.19 76.31;2 3 3 15.43 16.03;2 6 0 35.93 36.21;2 6 1 11.25 11.28;2 6 3 51.83 50.98;2 6 5 59.82 64.94"""
D = np.array([[float(v) for v in r.split()] for r in T4.replace("\n", ";").split(";")]); assert D.shape == (47, 5); H, OBS, CALC = D[:, :3], D[:, 3], D[:, 4]
L = np.array(EXP_CELL); b = {"Cu": .76, "Fe": .951, "S": .285}; BX = np.array([1.38, .89, .95, .96])     # X-ray thermal factors quoted there: Cu, Fe, S_I, S_II
site, op = [], []; cell, atoms = load("pcmn_fix")
for l, x in atoms:                                          # which experimental site and operation gives each atom of our list
    i, g = min(((i, g) for i in range(4) for g in PCMN if image(g, EXP_SITES[i][0]) == l), key=lambda t: dist(EXP_CELL, act(t[1], EXP_SITES[t[0]][1]), x)); site.append(i); op.append(g)
site = np.array(site); R = np.array([g[0] for g in op]); t = np.array([g[1] for g in op]); X0 = np.array([s[1] for s in EXP_SITES]); FREE = [(0, 0), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 2), (3, 0), (3, 1), (3, 2)]
sl = np.array([b[{0: "Cu", 1: "Fe", 2: "S", 3: "S"}[i]] for i in site]); s2 = lambda h: ((h/L)**2).sum(1)/4
def amp(h, X, B, u): return (sl*np.exp(-np.outer(s2(h), B[site]))*np.exp(2j*np.pi*h @ (R*X[site] + t + u/L).T)).sum(1)
def inten(h, X, B, u, mix=False): return abs(amp(h, X, B, u) + amp(h, X, B, -u))**2/4 if mix else abs(amp(h, X, B, u))**2      # mix: the distortion takes either sign at random, cell by cell or in time
weights = lambda rel, floor: np.sqrt((rel*OBS)**2 + floor**2)
SIG = weights(.025, .06)
def fit(u, coords, fixB, mix=False):
    def model(p):
        X = X0.copy(); q = p[1 + 4*(not fixB):]
        if coords:
            for (i, k), v in zip(FREE, q): X[i, k] += v/100
        return p[0]*inten(H, X, BX if fixB else p[1:5], u, mix), X
    p0 = [1.0] + ([] if fixB else list(BX)) + ([0.0]*10 if coords else []); lo = [.8] + ([] if fixB else [.2]*4) + ([-3]*10 if coords else []); hi = [1.25] + ([] if fixB else [4]*4) + ([3]*10 if coords else [])
    r = least_squares(lambda p: (model(p)[0] - OBS)/SIG, p0, bounds=(lo, hi)); I, X = model(r.x); return 2*r.cost, np.sqrt((((I - OBS)/SIG)**2).sum()/((OBS/SIG)**2).sum()), r.x, X
print("authors' own fit: chi2 %.0f for 47 reflections, weighted R %.3f" % ((((CALC - OBS)/SIG)**2).sum(), np.sqrt((((CALC - OBS)/SIG)**2).sum()/((OBS/SIG)**2).sum())))
d = ROOT/"qe_phonons"/"pcmn_fix"; disp = json.loads((d/"disp.json").read_text()); p = phonon(cell, atoms)
p.dataset = {"natom": 24, "first_atoms": [{"number": a["number"], "displacement": a["displacement"], "forces": forces(d/(a["file"] + ".out"))} for a in disp]}; p.produce_force_constants(); p.symmetrize_force_constants(level=3); w, v = modes(p)
pat, full = {}, {}                     # full: the exact length of each relaxed distortion (the label is rounded)
for i in range(2): u = np.real(v[:, i]).reshape(-1, 3)/np.sqrt(p.masses)[:, None]; pat["%.0fi mode (%s)" % (-w[i], "Pna2_1" if i == 0 else "P2_1 2_1 2_1")] = u/np.linalg.norm(u)
for name, tag in (("pna21_fix", "relaxed Pna2_1"), ("p212121_fix", "relaxed P2_1 2_1 2_1")):
    f = ROOT/"qe_relax_split"/name/"relaxed.json"
    if not f.exists(): continue
    B = json.loads(f.read_text())["atoms"]; c = []
    for g in PCMN: new = [(image(g, l), act(g, y)) for l, y in B]; c.append(np.array([min(([fold(q - r)*k for q, r, k in zip(y, x, cell)] for m, y in new if m == l), key=lambda s: sum(z*z for z in s)) for l, x in atoms]))
    u = min(c, key=np.linalg.norm); G = PCMN; odd = np.zeros_like(u)              # keep only the part that breaks Pcmn; the rest is a change of the ten free coordinates
    for g in G:
        for k, (l, x) in enumerate(atoms): j = min(range(24), key=lambda n: (atoms[n][0] != image(g, l), dist(cell, act(g, x), atoms[n][1]))); odd[j] += np.array(g[0])*u[k]/8
    u = u - odd; k = "%s (%.2f A)" % (tag, np.linalg.norm(u)); full[k] = np.linalg.norm(u); pat[k] = u/full[k]
A = (0, .05, .1, .15, .2, .25, .3, .35)
for tag, u in pat.items():
    print("\n%s: chi2 against the total distortion\n   A in all        " % tag + "".join("%8.2f" % a for a in A))
    for lab, kw in (("B free, coordinates fixed", (False, False)), ("B free, coordinates free ", (True, False)), ("B fixed, coordinates free", (True, True))): print("   " + lab + "".join("%8.0f" % fit(a*u, *kw)[0] for a in A))
    B = fit(.3*u, True, False)[2][1:5]; print("   thermal factors at 0.30 A: Cu %.2f Fe %.2f S_I %.2f S_II %.2f  (undistorted: %s)" % (*B, " ".join("%.2f" % z for z in fit(0*u, True, False)[2][1:5])))
print("\nWeighted R of the best fit, B and coordinates free, for three choices of the errors (relative, floor):")
for rel, fl in ((.025, .06), (.05, .06), (.025, .3)):
    SIG = weights(rel, fl); print("   %.3f %.2f:  undistorted %.3f" % (rel, fl, fit(0*u, True, False)[1]) + "".join(";  %s at %.3f A: ordered %.3f, random sign %.3f" % (k.split(" (")[0], a, fit(a*q, True, False)[1], fit(a*q, True, False, True)[1]) for k, a in full.items() for q in (pat[k],)))
SIG = weights(.025, .06)
u = pat[next(k for k in pat if "P2_1 2_1 2_1" in k and ("relaxed" in k or not any("relaxed P2_1 2_1" in q for q in pat)))]
h = np.array([(a, k, l) for a in range(5) for k in range(12) for l in range(7) if (l == 0 and (a + k) % 2) or (a == 0 and l % 2)], float); LEN = next((full[k] for k in full if "P2_1 2_1 2_1" in k), .3); I = inten(h, X0, BX, LEN*u); o = np.argsort(-I)[:8]
print("\nP2_1 2_1 2_1 would also show nuclear reflections that Pcmn and Pna2_1 forbid. Strongest at %.2f A: " % LEN + ", ".join("%d%d%d %.1f" % (*h[i].astype(int), I[i]) for i in o) + "\n(weakest reflection listed as measured in the paper: 0.30)")
print("hk0 with h + k odd, which the paper reports as absent: " + ", ".join("%d%d0 %.1f" % (*h[i][:2].astype(int), I[i]) for i in np.argsort(-I*(h[:, 2] == 0))[:6]))
