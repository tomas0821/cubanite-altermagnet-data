#!/usr/bin/env python3
"""With spin-orbit coupling, which spin axis allows a net moment and a Kerr or anomalous Hall signal?   python analysis/soc_symmetry.py

Pcmn axes (a 6.46, b 11.10, c 6.22). Order A: Fe pairs 2.80 A apart parallel, neighbouring pairs antiparallel. An operation g turns a moment along axis i into
chi_i(g) = det(R) R_ii times itself; the order has the sign s(g) = +1 (joins equal spins) or -1 (joins opposite spins). With spin-orbit coupling g survives alone if
s chi_i = +1 and only together with time reversal if s chi_i = -1. A net moment or a Hall vector along j needs s chi_i chi_j = +1 for every g.
Checked twice: with random site moments averaged over the group, and with the magnetic space group that spglib finds.
"""
import json, pathlib, sys
import numpy as np, spglib
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT/"qe_relax_split"))
from crystal import EXP_CELL, GROUP, PCMN, P212121, PNA21, act, build, dist, polar
AX = "abc"
# standard symbols of the numbers that can appear (Belov-Neronova-Smirnova), written in the standard setting
BNS = {"62.441": "Pnma", "62.443": "Pn'ma", "62.444": "Pnm'a", "62.445": "Pnma'", "62.446": "Pn'm'a", "62.447": "Pnm'a'", "62.448": "Pn'ma'", "62.449": "Pn'm'a'",
       "33.144": "Pna2_1", "33.146": "Pn'a2_1'", "33.147": "Pna'2_1'", "33.148": "Pn'a'2_1", "19.25": "P2_12_12_1", "19.27": "P2_1'2_1'2_1"}
SETTING = {"62": "Pnma (a,b,c) = our (c,b,a)", "33": "Pna2_1 (a,b,c) = our (c,a,b)", "19": "P2_12_12_1, unprimed axis named below"}
chi = lambda g, i: int(np.prod(g[0]))*g[0][i]
eta = lambda g, i: g[2]*chi(g, i)

def random_average(atoms, G, i):
    """random moments, mostly along i, made symmetric under the magnetic group; returns the net moment and the largest site moment along each axis"""
    rng = np.random.default_rng(0); m = np.array([[0, 0, 0] if not l.startswith("Fe") else rng.normal(0, .3, 3) + (3 if l == "Fe1" else -3)*np.eye(3)[i] for l, _ in atoms]); out = np.zeros_like(m)
    for g in G:
        for k, (l, x) in enumerate(atoms):
            j = min(range(len(atoms)), key=lambda n: dist(EXP_CELL, act(g, x), atoms[n][1])); out[j] += eta(g, i)*np.array([chi(g, c) for c in range(3)])*m[k]/len(G)
    return out

p21 = [(l, x) for l, x in json.loads((ROOT/"qe_relax_split/pna21_fix/relaxed.json").read_text())["atoms"]]
def p212():
    from after_relax import geometry
    return geometry((ROOT/"qe_relax_split/p212121_fix/relax.in").read_text())[1]
for name, G, atoms in (("Pcmn", PCMN, build()), ("Pna2_1", PNA21, p21), ("P2_1 2_1 2_1", P212121, p212())):
    print(f"\n== {name}")
    for i in range(3):
        allowed = [AX[j] for j in range(3) if all(eta(g, i)*chi(g, j) == 1 for g in G)]
        m = random_average(atoms, G, i); net = m.sum(0); assert [AX[j] for j in range(3) if abs(net[j]) > 1e-9] == allowed, (net, allowed)
        L = np.diag(EXP_CELL); num = [{"C": 29, "F": 26, "S": 16}[l[0]] for l, _ in atoms]; d = spglib.get_magnetic_symmetry_dataset((L, [x for _, x in atoms], num, m), symprec=1e-3)
        bns = spglib.get_magnetic_spacegroup_type(d.uni_number).bns_number; assert d.n_operations == len(G), (d.n_operations, len(G))
        print(f"  spins along {AX[i]}: net moment and Hall/Kerr vector " + (f"allowed along {allowed[0]} only" if allowed else "FORBIDDEN") + f";  magnetic group {bns} {BNS.get(bns, '?')}  [{SETTING[bns[:2]]}]")
        mirror = {"mirror/glide normal to " + AX[k]: eta(g, i) for g in G for k in range(3) if sum(v < 0 for v in g[0]) == 1 and g[0][k] < 0}; mirror.update({"2_1 along " + AX[k]: eta(g, i) for g in G for k in range(3) if sum(v < 0 for v in g[0]) == 2 and g[0][k] > 0})
        print("      with time reversal (primed): " + (", ".join(k for k, v in mirror.items() if v < 0) or "none"))
