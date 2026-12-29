#!/usr/bin/env python3
"""Splitting with spin-orbit coupling along the band path, spins along a.   python qe_soc/analyse_soc_bands.py   (needs numpy, scipy)

lda_bands_a (non-collinear, spin of every state from bands.x) against ../qe_checks/c_lda (same path, LDA + U, no spin-orbit coupling).
With the coupling a state is no longer purely up or down, so sorting by the sign of the spin fails. Each state without the coupling is matched to one with it, by energy
(scale 20 meV, both counted from the valence band top) and spin along a (weight LAM). The result is the same for LAM 1 and 4. Window: 1 eV around the gap edges, as in ../qe_split_test/analyse.py.
"""
import pathlib, re, sys, xml.etree.ElementTree as ET
import numpy as np
from scipy.optimize import linear_sum_assignment
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/"qe_relax_split"))
from kpath import SEGMENTS, NSEG
HA, NE, NB, WINDOW, NP = 27.211386, 276, 156, 1.0, NSEG + 1

def levels(f): return np.array([[float(x)*HA for x in e.findtext("eigenvalues").split()] for e in ET.parse(f).getroot().find("output/band_structure").findall("ks_energies")])
def spin(i):                                                # expectation value of sigma_i, from -1 to 1 (bands.x writes sigma/2)
    head, body = (HERE/"lda_bands_a"/f"spin.dat.{i}").read_text().split("/", 1); nb, nk = map(int, re.search(r"nbnd=\s*(\d+),\s*nks=\s*(\d+)", head).groups()); return 2*np.array(body.split(), float).reshape(nk, nb + 3)[:, 3:]
def load():
    E = levels(HERE/"lda_bands_a"/"bands.xml"); S = np.stack([spin(i) for i in (1, 2, 3)], -1); F = levels(HERE.parent/"qe_checks"/"c_lda"/"bands.xml"); n = F.shape[1]//2; return E, S, np.sort(F[:, :n]), np.sort(F[:, n:])
def match(e0u, e0d, e, s, lam):                             # all energies from the valence band top; returns the indices of the partners of the up and the down states
    e0 = np.r_[e0u[:NB], e0d[:NB]]; sg = np.r_[np.ones(NB), -np.ones(NB)]; _, q = linear_sum_assignment(((e0[:, None] - e[None])/.02)**2 + lam*(1 - sg[:, None]*s[None])); return q[:NB], q[NB:]

if __name__ == "__main__":
    E, S, U, D = load(); h = NE//2; v, c = E[:, NE-1].max(), E[:, NE].min(); v0, c0 = max(U[:, h-1].max(), D[:, h-1].max()), min(U[:, h].min(), D[:, h].min())
    print(f"gap: {c - v:.3f} eV with the coupling, {c0 - v0:.3f} without")
    for lam in (1.0, 4.0):
        Q = []
        print(f"\nallowed lines, spin weight {lam:g}: largest splitting without the coupling, and of the same pair with it (meV)")
        for i, (a, b, kind) in enumerate(SEGMENTS):
            if kind != "test": continue
            P = []
            for k in range(i*NP, (i + 1)*NP):
                qu, qd = match(U[k] - v0, D[k] - v0, E[k] - v, S[k, :, 0], lam); mid = (U[k, :NB] + D[k, :NB])/2
                P += [(abs(U[k, m] - D[k, m])*1000, abs(E[k, qu[m]] - E[k, qd[m]])*1000, S[k, qu[m], 0], S[k, qd[m], 0], (k % NP)/NSEG, m + 1) for m in np.where((mid > v0 - WINDOW) & (mid < c0 + WINDOW))[0]]
            Q += P; p = max(P); print(f"  {a}-{b}: {p[0]:6.1f} -> {p[1]:6.1f}   spin along a {p[2]:+.2f} and {p[3]:+.2f}, at {p[4]:.2f} of the way, band {p[5]}")
        d = np.array([abs(p[1] - p[0]) for p in Q if p[0] > 50])      # the statistics of Sec. S7
        print(f"  all pairs split by more than 50 meV without the coupling: {len(d)} pairs, change: median {np.median(d):.1f} meV, above 10 meV for {100*np.mean(d > 10):.0f}%, largest {d.max():.1f} meV")
        d = np.array([abs(p[1] - p[0]) for p in Q if p[0] > 50 and abs(p[2]) > .6 and abs(p[3]) > .6])
        print(f"  of these, |spin along a| above 0.6 for both: {len(d)} pairs, change: median {np.median(d):.1f} meV, above 10 meV for {100*np.mean(d > 10):.0f}%, largest {d.max():.1f} meV")
    print("\nall lines: spin of the states in the window (end points left out), and the energy between neighbouring levels 2n-1 and 2n")
    for i, (a, b, kind) in enumerate(SEGMENTS):
        s = slice(i*NP + 1, (i + 1)*NP - 1); w = (E[s] > v - WINDOW) & (E[s] < c + WINDOW); X = abs(S[s][w]); d = (E[s][:, 1::2] - E[s][:, 0::2])*1000; mid = (E[s][:, 1::2] + E[s][:, 0::2])/2; ww = (mid > v - WINDOW) & (mid < c + WINDOW)
        print(f"  {a}-{b} {kind:8s} mean |spin| a {X[:, 0].mean():.2f} b {X[:, 1].mean():.2f} c {X[:, 2].mean():.2f}, largest a {X[:, 0].max():.2f} b {X[:, 1].max():.2f}   level pairs: median {np.median(d[ww]):.1f}, largest {d[ww].max():.1f} meV")
