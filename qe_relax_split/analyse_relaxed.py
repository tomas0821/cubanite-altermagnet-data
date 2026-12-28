#!/usr/bin/env python3
"""Verdict of the splitting test on the relaxed cells: python3 analyse_relaxed.py pcmn pna21   (stdlib only; uses ../qe_split_test/analyse.py)

Same rules and limits as the first test. Two differences: the b/a ratio comes from the output (analyse.py has the experimental one built in), and the dense scf is
used to check the relaxation, which was done with fewer k-points.
"""
import pathlib, re, sys
HERE = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(HERE), str(HERE.parent/"qe_split_test")]
import analyse
from after_relax import last, moments
analyse.HERE = HERE

def mesh(out, nel, net):
    r = float(re.search(r"a\(2\) = \(\s*-?[\d.]+\s+([\d.]+)", out).group(1)); e = analyse.printed(out); half = lambda x: min(x % .5, .5 - x % .5) < 2e-3; seg, pts = [], []
    for k in sorted({k for _, k in e}): seg.append(("k", "", "control" if half(k[0]) or half(k[1]*r) else "test")); pts.append((e["UP", k], e["DOWN", k]))
    rows, gap, v = analyse.verdict(pts, nel, seg, 1, net); return sum(s[2] == "test" for s in seg), len(seg), gap, v
analyse.mesh = mesh

if __name__ == "__main__":
    for name in sys.argv[1:] or ["pcmn", "pna21"]:
        d = HERE/name
        if not (d/"scf.out").exists(): print("\n== %s: no scf.out yet" % name); continue
        t = (d/"scf.out").read_text(errors="ignore"); analyse.main([name])
        if (d/"relaxed.txt").exists(): print("  structure: " + (d/"relaxed.txt").read_text().strip().replace("\n", "\n             "))
        i = t.rfind("Forces acting on atoms"); f = re.findall(r"atom\s+\d+ type\s+\d+\s+force =\s*(\S+)\s+(\S+)\s+(\S+)", t[i:t.find("The non-local contrib", i)]) if i > 0 else []
        fm = max((max(abs(float(v)) for v in r) for r in f), default=float("nan")); p = last(r"P=\s*(-?[\d.]+)", t); ax = re.findall(r"P=\s*-?[\d.]+\s*\n((?:[^\n]+\n){3})", t); m = moments(t)
        print("  relaxation check with 6x4x6 k-points: largest force component %.1e Ry/bohr (relaxed to 4.0e-04), pressure %s kbar, along a, b, c %s" % (fm, p[0] if p else "-", [float(l.split()[3 + i]) for i, l in enumerate(ax[-1].strip().split("\n"))] if ax else "-"))
        if not fm < 1.2e-3 or not name.endswith("_fix") and (not p or abs(p[0]) > 5): print("  WARNING: that is not small enough; relax again from this geometry with --kmesh 6 4 6")
        if m: print("  Fe moments (muB, spheres): " + " ".join("%.2f" % x for x in m if abs(x) > .5))
        e, r = last(r"!\s+total energy\s*=\s*(-?[\d.]+)", t), last(r"energy (-?[\d.]+) Ry", (d/"relaxed.txt").read_text()) if (d/"relaxed.txt").exists() else []
        if e and r: print("  energy, scf minus relaxation: %.1f mRy" % (1000*(e[0] - r[0])) + ("   WARNING: too large for k-points alone; the scf may be in another DFT+U state" if abs(e[0] - r[0]) > .01 else ""))
    en = {n: last(r"!\s+total energy\s*=\s*(-?[\d.]+)", (HERE/n/"scf.out").read_text(errors="ignore")) for n in ("pcmn", "pna21", "pcmn_fix", "pna21_fix", "p212121_fix") if (HERE/n/"scf.out").exists()}
    for x, what in (("", "variable cell"), ("_fix", "experimental cell")):
        if en.get("pcmn" + x) and en.get("pna21" + x): print("\nPna2_1 minus Pcmn, %s: %.1f meV per formula unit (valid only if both ran on the same cluster)" % (what, (en["pna21" + x][0] - en["pcmn" + x][0])*13605.693/4))
    if en.get("p212121_fix"):
        for x, what in (("pna21_fix", "Pna2_1"), ("pcmn_fix", "Pcmn")):
            if en.get(x): print("P2_1 2_1 2_1 minus %s, experimental cell: %+.1f meV per formula unit" % (what, (en["p212121_fix"][0] - en[x][0])*13605.693/4) + (" (Pcmn ran on Kabre, the others on UCR)" if x == "pcmn_fix" else ""))
