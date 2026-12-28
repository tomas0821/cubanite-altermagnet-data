#!/usr/bin/env python3
"""On which segments of the two published band paths of cubanite can up and down bands differ (no spin-orbit coupling)?

Axes a=6.46, b=11.10, c=6.22 (Pcmn). An operation that joins opposite spins forces degeneracy at k if it maps k to +-k plus a reciprocal
lattice vector (the minus sign is allowed because a collinear order has E(k)=E(-k) for each spin). python pathcheck.py
"""
import numpy as np, spglib
from symcheck import cell, dists, expand, order, same
h = next(h for h in range(1, 531) if spglib.get_spacegroup_type(h).hall_symbol == "-P 2n 2ac"); d = spglib.get_symmetry_from_database(h)
L = cell(6.46, 11.10, 6.22); P, N = expand(list(zip(d["rotations"], d["translations"])), [(29, (.5836, .25, .1227)), (26, (.41479, .41293, .63664)), (16, (.5857, .25, .7577)), (16, (.4116, .41545, .26703))])
fe = [i for i, n in enumerate(N) if n == 26]; spin = order(L, P, fe, [2.80], [3.62, 3.77])
swap = {"Pcmn": [], "Pna2_1 (polar along b)": [], "P2_1 2_1 2_1": []}
for R, t in zip(d["rotations"], d["translations"]):
    s = {spin[i]*spin[next(j for j in fe if same(R @ P[i] + t, P[j], 5e-3))] for i in fe}
    assert len(s) == 1
    if s == {-1}:
        swap["Pcmn"].append(R)
        if R[1, 1] == 1: swap["Pna2_1 (polar along b)"].append(R)      # operations that keep the polar axis b survive in Pna2_1
        if round(np.linalg.det(R)) == 1: swap["P2_1 2_1 2_1"].append(R)      # only rotations survive in P2_1 2_1 2_1
def degenerate(k, ops): return any(np.allclose((q := s*(k @ R) - k), np.round(q)) for R in ops for s in (1, -1))
def run(title, pts, path, sg):
    print(f"\n{title}, {sg}:")
    for a, b in zip(path, path[1:]):
        ks = [np.array(pts[a]) + x*(np.array(pts[b]) - np.array(pts[a])) for x in (.13, .29, .41, .57, .83)]
        print(f"  {a}-{b}: " + ("degenerate by symmetry" if all(degenerate(k, swap[sg]) for k in ks) else "MAY SPLIT"))
o = .5
B = dict(G=(0,0,0), X=(o,0,0), Y=(0,o,0), Z=(0,0,o), S=(o,o,0), U=(o,0,o), T=(0,o,o), R=(o,o,o))                         # Pcmn axes
C = {k: (v[0], v[2], v[1]) for k, v in B.items()}                                                                        # their long axis (11.1 A) is z
D = {k: (v[1], v[2], v[0]) for k, v in B.items()}                                                                        # same with x and y exchanged
if __name__ == "__main__":
    for sg in swap: print(sg, "operations joining opposite spins:", [list(map(int, np.diag(R))) for R in swap[sg]])
    run("2022, Fig. 6a (10.1103/physrevb.105.024406)", B, "GXSYGZURTXYSR", "Pcmn")
    for name, pts in (("x along 6.46", C), ("x along 6.22", D)): run(f"2026, Fig. 4 (10.1016/j.physb.2026.418817), z along 11.10, {name}", pts, "GXSYGZURTZ", "Pna2_1 (polar along b)")
