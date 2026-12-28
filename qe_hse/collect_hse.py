#!/usr/bin/env python3
"""Splitting on the shifted meshes.   python3 collect_hse.py   (stdlib only)      Same window as ../qe_split_test/analyse.py: within 1 eV of the band edges of the mesh.

'mirror' is the largest |E_up(ka,kb) - E_down(ka,-kb)| within the window: symmetry makes it zero, so it is the noise of the run.
"""
import re, sys, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(HERE.parent/"qe_split_test"), str(HERE)]
from analyse import printed, verdict, WINDOW
from make_hse import SETS
def report(n, f):
    if not f.exists(): print("%-13s no output yet" % n); return
    t = f.read_text(errors="ignore"); hse = "EXX: now go back" in t; ok = "JOB DONE" in t and "convergence has been achieved" in t and (not hse or "EXX self-consistency reached" in t)
    e = printed(t); ks = sorted({k for _, k in e}); nel = float(re.search(r"number of electrons\s*=\s*([\d.]+)", t)[1]); net = [float(x) for x in re.findall(r"total magnetization\s*=\s*(-?[\d.]+)", t)]; ab = re.findall(r"absolute magnetization\s*=\s*([\d.]+)", t)
    if not ks or not all(("UP", k) in e and ("DOWN", k) in e for k in ks): print("%-13s no bands printed yet" % n); return
    pts = [(e["UP", k], e["DOWN", k]) for k in ks]; rows, gap, v = verdict(pts, nel, [("k", "", "test")]*len(ks), 1, net[-1]); no = round(nel/2)
    vb = max(max(u[no-1], d[no-1]) for u, d in pts); cb = min(min(u[no], d[no]) for u, d in pts); lo, hi = min(vb, cb) - WINDOW, max(vb, cb) + WINDOW
    mir = [abs(a - b)*1000 for k in ks if k[:3] + (not k[3],) in ks for a, b in zip(e["UP", k], e["DOWN", k[:3] + (not k[3],)]) if lo <= (a + b)/2 <= hi]
    mo = [abs(float(x)) for x in re.findall(r"atom\s+(?:5|6|7|8|9|10|11|12) \(R=[\d. ]+\)\s+charge=\s*[\d.]+\s+magn=\s*(-?[\d.]+)", t[t.rfind("Magnetic moment per site"):])]
    print("%-13s %s  gap on the mesh %5.2f eV, net %.2f, absolute %s muB, Fe %s muB, mirror %s meV\n%14s%s" % (n, "" if ok else "NOT CONVERGED YET;", gap, net[-1], ab[-1], "%.2f" % max(mo) if mo else "-", "%.2f" % max(mir) if mir else "-", "", v))
    for k, r in zip(ks, rows): print("%14sk (2pi/a) %.4f %s%.4f %.4f   %7.1f meV, band %s of %d occupied" % ("", k[0], "-" if k[3] else " ", k[1], k[2], r[3], r[5], no))
if __name__ == "__main__":
    if len(sys.argv) > 1: report(sys.argv[1], pathlib.Path(sys.argv[1]))
    else:
        for n in SETS: report(n, HERE/n/"scf.out")
