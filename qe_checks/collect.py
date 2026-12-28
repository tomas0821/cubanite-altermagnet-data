#!/usr/bin/env python3
"""Tables from the finished side checks. Run: python3 collect.py   (stdlib only; sets without a finished output are listed as missing)

Pressures and splittings of different clusters may be compared; total energies may not (different QE versions), so o_* must all come from one cluster.
"""
import pathlib, re, sys
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/"qe_split_test"))
RY, FU = 13605.693, 4                                    # meV per Ry, formula units per cell

def out(n, f="scf.out"):
    p = HERE/n/f; t = p.read_text(errors="ignore") if p.exists() else ""
    return t if "JOB DONE" in t and "convergence NOT achieved" not in t else None
def last(rx, t): m = re.findall(rx, t); return float(m[-1]) if m else float("nan")
def moments(t): return ", ".join(sorted({"%.2f" % abs(float(x)) for x in re.findall(r"atom\s+(?:5|6|7|8|9|10|11|12) \(R=[\d. ]+\)\s+charge=\s*[\d.]+\s+magn=\s*(-?[\d.]+)", t[t.rfind("Magnetic moment per site"):])}))

def pressures():
    print("Pressure at the experimental cell (positive: the cell wants to expand)")
    for n in ("p_fe6cu8", "p_fe45cu8", "p_fe6cu0", "p_u0", "p_fe6cu8_atomic"):
        t = out(n); print("  %-16s" % n + (" missing" if not t else " %8.1f kbar   total %.2f, absolute %.2f muB   Fe %s muB" % (last(r"P=\s*(-?[\d.]+)", t), last(r"total magnetization\s*=\s*(-?[\d.]+)", t), last(r"absolute magnetization\s*=\s*([\d.]+)", t), moments(t))))

PAPER = {"o_A": 0.0, "o_B": 335.4, "o_C": 98.1, "o_AFD": 179.6}                 # meV per formula unit, Table I of 10.1103/physrevb.105.024406, Fe 6, Cu 8 eV
def orders():
    print("\nMagnetic orders at the experimental cell, energy above order A"); ref = out("o_A"); ref = last(r"!\s+total energy\s*=\s*(-?[\d.]+)", ref) if ref else None
    for n in PAPER:
        t = out(n); e = last(r"!\s+total energy\s*=\s*(-?[\d.]+)", t) if t else None
        print("  %-6s" % n + (" missing" if not t else " no reference" if ref is None else " %8.1f meV/f.u.  (2022 paper %.1f)   total %.2f muB   Fe %s muB" % ((e - ref)*RY/FU, PAPER[n], last(r"total magnetization\s*=\s*(-?[\d.]+)", t), moments(t))))

def splittings():
    from analyse import read, verdict; from kpath import SEGMENTS, NSEG
    print("\nLargest splitting within 1 eV of the gap, meV per segment"); print("  %-22s" % "" + " ".join("%7s" % f"{a}-{b}" for a, b, _ in SEGMENTS) + "    gap")
    for n, d in (("fe6cu8 (90 Ry, 6x4x6)", HERE.parent/"qe_split_test"/"fe6cu8"), ("c_ecut120", HERE/"c_ecut120"), ("c_k868", HERE/"c_k868"), ("c_lda (LDA + U)", HERE/"c_lda"), ("fe45cu8", HERE.parent/"qe_split_test"/"fe45cu8"), *((n, HERE/n) for n in ("u_fe3cu8", "u_fe6cu0", "u_fe45cu0", "u_fe3cu0", "u_none"))):
        if not (d/"bands.xml").exists(): print("  %-22s missing" % n); continue
        ks, nel = read(d/"bands.xml"); rows, gap, v = verdict(ks, nel, SEGMENTS, NSEG + 1); print("  %-22s" % n + " ".join("%7.2f" % r[3] for r in rows) + "  %5.2f eV   %s" % (gap, v))
if __name__ == "__main__": pressures(); orders(); splittings()
