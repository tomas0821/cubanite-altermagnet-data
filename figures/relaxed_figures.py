#!/usr/bin/env python3
"""Relaxed structures.   python relaxed_figures.py      Uses whatever is finished in ../qe_relax_split.

fig_compare        largest splitting on each segment of the path, all structures (Fe 6, Cu 8 eV)
fig_bands_fix      bands of the two fixed-cell structures;  fig_bands_free: the two free-cell ones
"""
import json, sys, pathlib, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, bands_figure as B
from analyse import read, verdict; from kpath import SEGMENTS, NSEG
R = B.H.parent/"qe_relax_split"; INK, MUT = B.INK, B.MUT
SETS = [("fe6cu8", B.Q/"fe6cu8", "Pcmn, experiment, unrelaxed", "#8a9099", "o"), ("pcmn_fix", R/"pcmn_fix", "Pcmn, atoms relaxed", "#0b7a75", "o"), ("pna21_fix", R/"pna21_fix", "Pna2$_1$, atoms relaxed", "#c2410c", "s"),
        ("pcmn", R/"pcmn", "Pcmn, cell and atoms relaxed", "#0b7a75", "D"), ("pna21", R/"pna21", "Pna2$_1$, cell and atoms relaxed", "#c2410c", "^")]
def cell(d): return json.loads((d/"relaxed.json").read_text())["cell"] if (d/"relaxed.json").exists() else list(B.L)
def compare():
    have = [s for s in SETS if (s[1]/"bands.xml").exists()]; f, a = plt.subplots(figsize=(7.0, 3.2), gridspec_kw=dict(left=.08, right=.985, bottom=.1, top=.8)); order = [("G", "S"), ("X", "Y"), ("T", "X"), ("Z", "R"), ("G", "X"), ("Y", "G"), ("G", "Z")]
    for i, (n, d, lab, col, mk) in enumerate(have):
        ks, nel = read(d/"bands.xml"); rows, gap, v = verdict(ks, nel, SEGMENTS, NSEG + 1); val = {r[:2]: r[3] for r in rows}; x = np.arange(len(order)) + (i - (len(have) - 1)/2)*.15; y = [val[o] for o in order]; hollow = n in ("pcmn", "pna21")
        a.plot(x, y, ls="", marker=mk, ms=6, mfc="white" if hollow else col, mec=col, mew=1.3 if hollow else .6, label=lab, zorder=3); a.vlines(x, 0, y, color=col, lw=.8, alpha=.5, zorder=2); print("%-10s" % n, " ".join("%s-%s %.2f" % (*o, val[o]) for o in order), "gap %.2f" % gap, v)
    a.axvspan(-.5, 3.5, color="#e3efec", lw=0, zorder=0); a.axvspan(3.5, 6.5, color="#f3f4f1", lw=0, zorder=0); a.axhline(10, color=MUT, lw=.9, ls=(0, (5, 3)), zorder=1); a.text(6.45, 14, "limit, 10 meV", ha="right", fontsize=7, color=MUT)
    top = 1.0; a.text(1.5, top, "splitting allowed", fontsize=7, va="bottom", ha="center", color="#0b7a75", transform=a.get_xaxis_transform()); a.text(5, top, transform=a.get_xaxis_transform(), s= "forbidden by symmetry: at most 0.05 meV", fontsize=7, va="bottom", ha="center", color=MUT)
    a.set(xlim=(-.5, 6.5), ylim=(-4, None), xticks=range(7), xticklabels=["Γ–S", "X–Y", "T–X", "Z–R", "Γ–X", "Y–Γ", "Γ–Z"], ylabel="largest |E$_{up}$ − E$_{down}$| (meV)"); a.spines[["top", "right"]].set_visible(False); a.tick_params(axis="x", length=0)
    f.legend(loc="upper left", bbox_to_anchor=(.07, 1.0), ncol=3, frameon=False, fontsize=7, handletextpad=.2, columnspacing=1.4); [f.savefig(B.H/f"fig_compare.{e}", dpi=300) for e in ("png", "pdf")]; plt.close(f)
if __name__ == "__main__":
    plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "text.color": INK, "axes.edgecolor": MUT, "xtick.color": INK, "ytick.color": MUT, "axes.labelcolor": INK, "pdf.fonttype": 42, "mathtext.default": "regular"}); compare()
    for tag, a, b, t in (("fix", "pcmn_fix", "pna21_fix", "atoms relaxed"), ("free", "pcmn", "pna21", "free cell")):
        if (R/a/"bands.xml").exists() and (R/b/"bands.xml").exists(): B.main(((R/a, "(a) Pcmn, " + t), (R/b, "(b) Pna2$_1$, " + t)), "fig_bands_" + tag, (cell(R/a), cell(R/b)))
