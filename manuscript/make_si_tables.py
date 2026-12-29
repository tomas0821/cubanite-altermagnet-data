#!/usr/bin/env python3
"""Writes the tables of the Supplemental Material (si_*.tex) from the output files of the runs.   python make_si_tables.py"""
import json, pathlib, re, sys, numpy as np
sys.dont_write_bytecode = True; H = pathlib.Path(__file__).resolve().parent; R = H.parent; sys.path[:0] = [str(R/d) for d in ("qe_split_test", "qe_relax_split", "qe_checks", "qe_hse")]
from analyse import read, verdict, printed; from kpath import SEGMENTS, NSEG; from crystal import GROUP, act, image, dist
SEGS = [("G", "S"), ("X", "Y"), ("T", "X"), ("Z", "R")]
def tab(name, spec, head, rows): (H/f"si_{name}.tex").write_text("\\begin{tabular}{" + spec + "}\n\\hline\\hline\n" + head + " \\\\\n\\hline\n" + "\n".join(r if r.startswith("\\hline") else r + " \\\\" for r in rows) + "\n\\hline\\hline\n\\end{tabular}\n"); print(name, len(rows), "rows")
def line(label, d):
    ks, nel = read(d/"bands.xml"); rows, gap, v = verdict(ks, nel, SEGMENTS, NSEG + 1); q = {r[:2]: r[3] for r in rows}; c = max(r[3] for r in rows if r[2] == "control"); U, D = (np.array([k[i] for k in ks]) for i in (0, 1)); h = round(nel/2)
    top = max(U[:, h-1].max(), D[:, h-1].max()); mid = (U + D)/2; w = (mid > top - 1) & np.repeat([s[2] == "test" for s in SEGMENTS], NSEG + 1)[:, None]; w[:, h:] = False
    assert v.startswith("PASS"), (label, v); return f"{label} & " + " & ".join(f"{q[s]:.0f}" for s in SEGS) + f" & {(abs(U - D)*1000)[:, h-1].max():.0f} & {c:.2f} & {(abs(U - D)*1000)[w].mean():.0f} & {gap:.2f}"
C, S, X = R/"qe_checks", R/"qe_split_test", R/"qe_relax_split"
tab("splittings", "lrrrrcccc", "Run & \\G--$S$ & $X$--$Y$ & $T$--$X$ & $Z$--$R$ & Top band & Control & Mean & Gap (eV)",
    ["\\multicolumn{9}{l}{\\emph{Convergence, PBE+$U$, 6/8~eV}}", line("90 Ry, $6\\times4\\times6$ (main setting)", S/"fe6cu8"), line("120 Ry, $6\\times4\\times6$", C/"c_ecut120"), line("90 Ry, $8\\times6\\times8$", C/"c_k868"), "\\hline",
     "\\multicolumn{9}{l}{\\emph{$U$ on Fe / Cu (eV), PBE}}", *(line(l, d) for l, d in (("none", C/"u_none"), ("3 / 0", C/"u_fe3cu0"), ("4.5 / 0", C/"u_fe45cu0"), ("6 / 0", C/"u_fe6cu0"), ("3 / 8", C/"u_fe3cu8"), ("4.5 / 8", S/"fe45cu8"), ("6 / 8", S/"fe6cu8"))), "\\hline",
     line("LDA+$U$, 6 / 8", C/"c_lda"), "\\hline", "\\multicolumn{9}{l}{\\emph{Relaxed structures, PBE+$U$, 6/8~eV}}",
     *(line(l, X/d) for l, d in (("\\pcmn, atoms relaxed", "pcmn_fix"), ("\\pna, atoms relaxed", "pna21_fix"), ("\\ptt, atoms relaxed", "p212121_fix"), ("\\pcmn, cell and atoms relaxed", "pcmn"), ("\\pna, cell and atoms relaxed", "pna21")))])
rows = []
for d, l in (("pcmn_fix", "\\pcmn, measured cell"), ("pna21_fix", "\\pna, measured cell"), ("p212121_fix", "\\ptt, measured cell"), ("pcmn", "\\pcmn, relaxed cell"), ("pna21", "\\pna, relaxed cell")):
    j = json.loads((X/d/"relaxed.json").read_text()); cell, at = j["cell"], j["atoms"]; left = list(range(len(at))); reps = []
    while left:
        i = left[0]; orb = {min(range(len(at)), key=lambda m: dist(cell, act(g, at[i][1]), at[m][1]) if at[m][0] == image(g, at[i][0]) else 99) for g in GROUP[d]}; reps.append((at[i], len(orb))); left = [k for k in left if k not in orb]
    rows += ([] if not rows else ["\\hline"]) + [f"\\multicolumn{{5}}{{l}}{{{l}: $a={cell[0]:.3f}$, $b={cell[1]:.3f}$, $c={cell[2]:.3f}$~\\AA}}"] + [f"{a.rstrip('12')} & {n} & " + " & ".join(f"{v:.5f}" for v in x) for (a, x), n in reps]; assert sum(n for _, n in reps) == 24, d
tab("coordinates", "lcccc", "Atom & Atoms per cell & $x$ & $y$ & $z$", rows)
