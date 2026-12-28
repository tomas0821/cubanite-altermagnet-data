#!/usr/bin/env python3
"""Splitting, gap and Fe moment against U.   python qe_checks/scan_u.py   (needs numpy; band path, measured Pcmn, PBE, no spin-orbit coupling)

Per setting: the largest splitting within 1 eV of the gap edges with its line, position, band and energy; the same split into valence and conduction bands; and the mean over all states of the
allowed lines in the valence window, which does not jump from band to band. Checks: scf converged, net moment zero, bands computed with the scf density, control lines."""
import pathlib, re, sys
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(HERE.parent/"qe_split_test"), str(HERE.parent/"qe_relax_split")]
from analyse import read, printed
from kpath import SEGMENTS, NSEG
SETS = [("none", "none", HERE/"u_none"), ("3", "0", HERE/"u_fe3cu0"), ("4.5", "0", HERE/"u_fe45cu0"), ("6", "0", HERE/"u_fe6cu0"), ("3", "8", HERE/"u_fe3cu8"), ("4.5", "8", HERE.parent/"qe_split_test"/"fe45cu8"), ("6", "8", HERE.parent/"qe_split_test"/"fe6cu8")]
def row(d):
    ks, nel = read(d/"bands.xml"); h = round(nel/2); U, D = (np.array([k[i] for k in ks]) for i in (0, 1)); v, c = max(U[:, h-1].max(), D[:, h-1].max()), min(U[:, h].min(), D[:, h].min())
    test = np.repeat([k == "test" for _, _, k in SEGMENTS], NSEG + 1); mid, s = (U + D)/2, abs(U - D)*1000; val, con = (mid > v - 1) & (mid <= v + 1e-6), (mid >= c - 1e-6) & (mid < c + 1); val[:, h:] = False; con[:, :h] = False
    def top(w): x = np.where(w & test[:, None], s, 0); k, n = np.unravel_index(x.argmax(), x.shape); a, b, _ = SEGMENTS[k//(NSEG + 1)]; return x[k, n], f"{a}-{b} {(k % (NSEG + 1))/NSEG:.2f}", n + 1 - h, mid[k, n] - v
    o = (d/"scf.out").read_text(errors="ignore"); e, f = printed(o), printed((d/"bands.out").read_text(errors="ignore")); off = max(abs(x - y)*1000 for k in set(e) & set(f) for x, y in zip(e[k][:h], f[k][:h]))
    fe = [abs(float(x)) for x in re.findall(r"atom\s+(?:5|6|7|8|9|10|11|12) \(R=[\d. ]+\)\s+charge=\s*[\d.]+\s+magn=\s*(-?[\d.]+)", o[o.rfind("Magnetic moment per site"):])]
    net = float(re.findall(r"total magnetization\s*=\s*(-?[\d.]+)", o)[-1]); direct = min((D[:, h] - D[:, h-1]).min(), (U[:, h] - U[:, h-1]).min())
    return dict(gap=c - v, direct=direct, val=top(val), con=top(con), mean=s[val & test[:, None]].mean(), rms=np.sqrt((s[val & test[:, None]]**2).mean()), ctrl=s[(val | con) & ~test[:, None]].max(), fe=max(fe), net=net, off=off, ok="convergence has been achieved" in o)
if __name__ == "__main__":
    print("U Fe  Cu     gap  | largest, valence bands (band from the top)      | largest, conduction bands                  | valence mean  rms | control |  Fe   net  bands-scf")
    for fe, cu, d in SETS:
        if not (d/"bands.xml").exists(): print(fe, cu, "missing"); continue
        r = row(d); f = lambda t, z: f"{t[0]:6.1f} meV at {t[1]:9s} band {t[2]:+3d} E {t[3] - z:+.2f}"
        print(f"{fe:>4s} {cu:>4s} {r['gap']:6.2f}  | {f(r['val'], 0)} | {f(r['con'], r['gap'])} | {r['mean']:6.1f} {r['rms']:6.1f} | {r['ctrl']:.2f} | {r['fe']:.2f} {r['net']:+.2f} {r['off']:.1f} meV {'' if r['ok'] else 'SCF NOT CONVERGED'}")
