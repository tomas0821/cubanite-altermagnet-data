#!/usr/bin/env python3
"""Orbital and spin moments of the U (3d) shells from the occupation matrices that pw.x saves (occup.txt of a non-collinear run).   python3 orbital_moment.py occup.txt
Order in the file: n(m1, m2, s, atom), m1 fastest, 5x5, s = uu, ud, du, dd, 24 atoms (0 for S). QE d functions: z2, -xz, -yz, x2-y2, xy (ylmr2.f90 has a factor (-1)^m).
The conjugation convention is fixed by asking that the b component of the spin equals the one pw.x prints (it changes sign otherwise, and so does the orbital moment)."""
import sys, numpy as np
v = np.array([complex(*map(float, l.strip().strip("()").split(","))) for l in open(sys.argv[1])]); n = v.reshape(24, 4, 5, 5)      # atom, s, m2, m1
m = np.arange(-2, 3); Lzc = np.diag(m).astype(complex); Lp = np.zeros((5, 5), complex)          # complex basis |m>, m = -2..2
for k in range(4): Lp[k + 1, k] = np.sqrt(6 - m[k]*(m[k] + 1))
Lxc, Lyc = (Lp + Lp.conj().T)/2, (Lp - Lp.conj().T)/2j; r = 1/np.sqrt(2); e = np.eye(5, dtype=complex); k = lambda q: e[q + 2]
U = np.array([k(0), -r*(k(-1) - k(1)), -1j*r*(k(-1) + k(1)), r*(k(2) + k(-2)), 1j*r*(k(-2) - k(2))]).T          # columns: z2, -xz, -yz, x2-y2, xy
L = [U.conj().T@M@U for M in (Lxc, Lyc, Lzc)]
assert np.allclose(U.conj().T@U, np.eye(5)) and np.allclose(L[0]@L[1] - L[1]@L[0], 1j*L[2]) and all(np.allclose(M.real, 0) for M in L)
tot = np.zeros((2, 3))
for a in range(12):
    uu, ud, du, dd = n[a]                                                             # density matrix = complex conjugate of the file, that is, rho[m1, m2] = n[m2, m1]
    S = np.array([np.trace(ud + du).real, (1j*np.trace(du - ud)).real, np.trace(uu - dd).real]); O = np.array([np.trace((uu + dd)@M).real for M in L]); tot += [S, O]
    print(f"atom {a+1:2d} {'Cu' if a < 4 else 'Fe'}  spin a {S[0]:+.4f} b {S[1]:+.4f} c {S[2]:+.4f}   orbital a {O[0]:+.4f} b {O[1]:+.4f} c {O[2]:+.4f} muB")
print("sum over the d shells, muB per formula unit: spin", np.round(tot[0]/4, 4), " orbital", np.round(tot[1]/4, 4), " together", np.round(tot.sum(0)/4, 4))
