#!/usr/bin/env python3
"""Easy axis and canted moment from the finished spin-orbit runs:   python3 collect_soc.py [set ...]     (standard library only)

For each run: energy, convergence, net moment along a, b, c, the Fe moments, the largest tilt away from the starting axis, and whether the net moment points where symmetry
allows it (../analysis/soc_symmetry.py: spins along a -> only b; along b -> only a; along c -> none). pw.x does not force this: it treats Fe1 and Fe2 as different atoms.
"""
import math, pathlib, re, sys
HERE = pathlib.Path(__file__).resolve().parent; ALLOWED = {"a": "b", "b": "a", "c": ""}; V = r"\s+(-?[\d.]+)"*3; RY = 13605.693
def read(n):
    f = HERE/n/"scf.out"
    if not f.exists(): return None
    t = f.read_text(errors="ignore"); L = lambda rx: (re.findall(rx, t) or [None])[-1]
    site = re.findall(r"atom(?: number)?\s+(\d+) relative position[^\n]*\n\s*charge\s*:[^\n]*\n\s*magnetization\s*:" + V, t)[-24:]
    return dict(ok="JOB DONE" in t and "convergence has been achieved" in t, E=L(r"!\s+total energy\s*=\s*(-?[\d.]+)"), net=L(r"total magnetization\s*=" + V), ab=L(r"absolute magnetization\s*=\s*([\d.]+)"), acc=L(r"estimated scf accuracy\s*<\s*(\S+)"),
                it=len(re.findall(r"iteration #", t)), site=[[float(x) for x in s[1:]] for s in site], label=[l for l in re.findall(r"^(Cu|Fe1|Fe2|S)\s+-?[\d.]+\s", (HERE/n/"scf.in").read_text(), re.M)][-24:], time=L(r"PWSCF\s*:.*CPU\s+(\S.*?)WALL"))
if __name__ == "__main__":
    R = {}
    for n in sys.argv[1:] or sorted(d.name for d in HERE.glob("*_*_?") if d.is_dir()):
        r = read(n)
        if not r: print(f"{n}: no output"); continue
        print(f"\n== {n}: " + ("converged" if r["ok"] else "NOT finished") + f", {r['it']} iterations, accuracy {r['acc']} Ry, time {r['time']}")
        if not r["net"]: continue
        ax = n[-1]; k = "abc".index(ax); net = [float(v) for v in r["net"]]; print(f"  energy {r['E']} Ry; net moment a {net[0]:+.3f}  b {net[1]:+.3f}  c {net[2]:+.3f} muB per cell (8 Fe); absolute {r['ab']}")
        fe = [(l, m) for l, m in zip(r["label"], r["site"]) if l.startswith("Fe")]
        if len(fe) == 8:
            for l, m in fe: print(f"    {l}  a {m[0]:+.3f}  b {m[1]:+.3f}  c {m[2]:+.3f}   size {math.hypot(*m):.3f}   away from {ax}: {math.degrees(math.acos(min(1, abs(m[k])/math.hypot(*m)))):.2f} deg")
            if any((m[k] > 0) != (l == "Fe1") for l, m in fe): print("  WARNING: an Fe moment has turned; the magnetic order is not the starting one")
        else: print("  site moments not found")
        bad = [x for x, v in zip("abc", net) if abs(v) > .01 and x != ALLOWED[ax]]
        print("  symmetry: " + ("OK, " + (f"net moment only along {ALLOWED[ax]}, {abs(net['abc'.index(ALLOWED[ax])])/8:.4f} muB per Fe" if ALLOWED[ax] else "no net moment") if not bad else "WARNING: net moment along " + ", ".join(bad) + ", which symmetry forbids: wrong state or not converged"))
        if r["ok"]: R[n] = float(r["E"])
    for s in ("soc_exp", "soc_pna21", "lda_exp"):
        e = {n[-1]: v for n, v in R.items() if n.startswith(s)}
        if len(e) > 1: m = min(e.values()); print(f"\n{s}: energy above the lowest axis, meV per formula unit: " + "  ".join(f"{a} {(v - m)*RY/4:.4f}" for a, v in sorted(e.items())) + "   (one k-mesh only: check a denser one before trusting the easy axis)")
