#!/usr/bin/env python3
"""Which operations of the crystal join equal and opposite spins (needs spglib): python symcheck.py

For the published structure and spin order it lists the operations that join equal spins and those that join opposite spins.
Translation or inversion among the second kind: ordinary antiferromagnet. Only rotations, screws, mirrors, glides: altermagnet.
It also says on which k directions the bands must stay degenerate without spin-orbit coupling.
"""
import itertools, numpy as np, spglib

def ops(number, choice=None):
    for h in range(1, 531):
        t = spglib.get_spacegroup_type(h)
        if t.number == number and (choice is None or t.choice == choice):
            d = spglib.get_symmetry_from_database(h); return list(zip(d["rotations"], d["translations"]))

def cell(a, b, c, be=90, ga=90):
    be, ga = np.radians([be, ga]); cx = c*np.cos(be); cy = -c*np.cos(be)*np.cos(ga)/np.sin(ga)
    return np.array([[a, 0, 0], [b*np.cos(ga), b*np.sin(ga), 0], [cx, cy, np.sqrt(c*c - cx*cx - cy*cy)]])

def same(p, q, tol=2e-3): return np.all(np.abs((p - q + .5) % 1 - .5) < tol)

def expand(symm, basis):
    pos, num = [], []
    for z, p in basis:
        for R, t in symm:
            q = (R @ np.array(p) + t) % 1
            if not any(n == z and same(q, x) for x, n in zip(pos, num)): pos.append(q); num.append(z)
    return np.array(pos), num

def dists(L, p, q): return [np.linalg.norm((q - p + np.array(s)) @ L) for s in itertools.product((-1, 0, 1), repeat=3)]

def order(L, pos, idx, fm, afm, tol=.03):
    """Spins from bond lengths: pairs at a distance in fm are parallel, in afm antiparallel."""
    sp, todo = {idx[0]: 1}, [idx[0]]
    while todo:
        i = todo.pop()
        for j in idx:
            for d in dists(L, pos[i], pos[j]):
                r = 1 if any(abs(d - x) < tol for x in fm) else -1 if any(abs(d - x) < tol for x in afm) else 0
                if r and j in sp: assert sp[j] == r*sp[i], "bond rules contradict each other"
                elif r: sp[j] = r*sp[i]; todo.append(j)
    return sp

NAME = {(1, 3): "translation", (-1, -3): "inversion", (1, -1): "2-fold", (-1, 1): "mirror/glide", (1, 0): "3-fold", (-1, 0): "-3", (1, 1): "4-fold", (-1, -1): "-4", (1, 2): "6-fold", (-1, -2): "-6"}

def judge(name, L, pos, num, mag, spin, lines):
    d = spglib.get_symmetry((L, pos, num), symprec=1e-3); keep, swap, laue, broken = {}, {}, [], 0
    idx = [i for i, n in enumerate(num) if n == mag]
    for R, t in zip(d["rotations"], d["translations"]):
        rel = {spin[i]*spin[next(j for j in idx if same(R @ pos[i] + t, pos[j], 5e-3))] for i in idx}
        k = NAME[(round(np.linalg.det(R)), int(np.trace(R)))]
        if rel == {1}: keep[k] = keep.get(k, 0) + 1
        elif rel == {-1}: swap[k] = swap.get(k, 0) + 1; laue.append(R)
        else: broken += 1
    v = "ordinary antiferromagnet (translation)" if "translation" in swap else "ordinary antiferromagnet (inversion)" if "inversion" in swap else "ALTERMAGNET" if swap else "up and down not joined"
    n = len(spglib.find_primitive((L, pos, num))[2])
    print(f"\n{name}: {spglib.get_spacegroup((L, pos, num), symprec=1e-3)}, {n} atoms per primitive cell, net spin {sum(spin.values())}, operations broken by the order: {broken}")
    print(f"  join equal spins:    {keep}\n  join opposite spins: {swap}\n  -> {v}")
    for lab, k in lines:
        k = np.array(k, float); print(f"     k {lab}: " + ("degenerate" if any(np.allclose(k @ R, k) or np.allclose(k @ R, -k) for R in laue) else "may split"))

if __name__ == "__main__":
    # cubanite: X-ray structure COD 9001495 (Am. Mineral. 1992), Pcmn axes; dimers parallel, neighbours of a dimer antiparallel (10.1103/physrevb.105.024406)
    h = next(h for h in range(1, 531) if spglib.get_spacegroup_type(h).hall_symbol == "-P 2n 2ac"); d = spglib.get_symmetry_from_database(h)
    L = cell(6.46, 11.10, 6.22); P, N = expand(list(zip(d["rotations"], d["translations"])), [(29, (.5836, .25, .1227)), (26, (.41479, .41293, .63664)), (16, (.5857, .25, .7577)), (16, (.4116, .41545, .26703))])
    fe = [i for i, n in enumerate(N) if n == 26]
    judge("CuFe2S3", L, P, N, 26, order(L, P, fe, [2.80], [3.62, 3.77]), [("Gamma-X", (1, 0, 0)), ("Gamma-Y", (0, 1, 0)), ("Gamma-Z", (0, 0, 1)), ("(k,0,k)", (1, 0, 1)), ("(k,k,0), as X-Y", (1, 1, 0)), ("(k,k,k), as T-X", (1, 1, 1))])
