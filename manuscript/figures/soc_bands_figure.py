#!/usr/bin/env python3
"""Bands with spin-orbit coupling, coloured by the spin along a (Figure 5).   python soc_bands_figure.py
Data: ../../qe_soc/lda_bands_a (LDA+U, spins along a, measured Pcmn) and ../../qe_checks/c_lda (same path without the coupling); read with ../../qe_soc/analyse_soc_bands.py."""
import pathlib, sys, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt; from matplotlib.collections import LineCollection; from matplotlib.colors import LinearSegmentedColormap, Normalize
sys.dont_write_bytecode = True; H = pathlib.Path(__file__).resolve().parent; sys.path[:0] = [str(H.parent.parent/"qe_soc")]
from analyse_soc_bands import load, SEGMENTS, NSEG, NP, NE; from kpath import P
UP, DN, INK, MUT, OK = "#d95f02", "#5b54a6", "#1c2433", "#4a5363", "#0b7a75"; CM = LinearSegmentedColormap.from_list("spin", [DN, "#a9adb5", UP]); NORM = Normalize(-1, 1)
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "text.color": INK, "axes.edgecolor": MUT, "xtick.color": INK, "ytick.color": MUT, "axes.labelcolor": INK, "pdf.fonttype": 42, "mathtext.default": "regular"})
E, S, U, D = load(); v, v0 = E[:, NE-1].max(), max(U[:, NE//2-1].max(), D[:, NE//2-1].max()); E = E - v; U, D = U - v0, D - v0; B = 1/np.array([6.46, 11.10, 6.22]); NAME = lambda s: "Γ" if s == "G" else s
seg = {s[:2]: i for i, s in enumerate(SEGMENTS)}; idx = lambda a, b: np.arange(seg[a, b]*NP, (seg[a, b] + 1)*NP); length = lambda a, b: np.linalg.norm((np.array(P[b]) - P[a])*B)
def coloured(a, x, k, lw):
    for n in range(E.shape[1]):
        y = E[k, n]
        if y.max() < a.get_ylim()[0] or y.min() > a.get_ylim()[1]: continue
        p = np.column_stack([x, y]); s = S[k, n, 0]; q = (p[:-1] + p[1:])/2      # each half of a piece takes the spin of its nearer k point
        a.add_collection(LineCollection(np.concatenate([np.stack([p[:-1], q], 1), np.stack([q, p[1:]], 1)]), array=np.concatenate([s[:-1], s[1:]]), cmap=CM, norm=NORM, lw=lw, capstyle="round", zorder=3))
f = plt.figure(figsize=(7.2, 5.5)); a = f.add_axes([.09, .455, .90, .455]); a.set_ylim(-1.0, 1.45); x0 = 0; ticks = []
for group in ([("G", "X"), ("X", "Y"), ("Y", "G"), ("G", "Z")], [("T", "X")], [("G", "S")], [("Z", "R")]):
    ticks.append((x0, NAME(group[0][0])))
    for g in group:
        w = length(*g); free = SEGMENTS[seg[g]][2] == "test"; a.axvspan(x0, x0 + w, color="#e3efec" if free else "#f3f4f1", lw=0, zorder=0); coloured(a, np.linspace(x0, x0 + w, NP), idx(*g), 1.5); x0 += w; ticks.append((x0, NAME(g[1])))
        if g != group[-1]: a.axvline(x0, color="white", lw=1.2, zorder=1)
    x0 += .017
a.set(xlim=(0, x0 - .017), xticks=[t[0] for t in ticks], xticklabels=[t[1] for t in ticks], ylabel="energy above the valence top (eV)"); a.tick_params(axis="x", length=0); a.spines[["top", "right"]].set_visible(False); a.axhline(0, color=MUT, lw=.7, ls=(0, (5, 3)), zorder=1)
f.text(.012, .955, "(a) all segments, with spin-orbit coupling", va="center"); c = f.add_axes([.665, .948, .2, .016]); cb = f.colorbar(plt.cm.ScalarMappable(NORM, CM), cax=c, orientation="horizontal", ticks=(-1, 0, 1)); cb.outline.set_visible(False); c.tick_params(length=0, labelsize=8, pad=2); f.text(.655, .956, "spin along $a$", ha="right", va="center", fontsize=8)
for (g, y, box, t) in ((("G", "S"), (-640, -40), [.09, .07, .385, .27], "(b) Γ–S: the splitting survives"), (("G", "X"), (-560, 10), [.605, .07, .385, .27], "(c) Γ–X: bands separate, no spin along $a$")):
    b = f.add_axes(box); k = idx(*g); x = np.linspace(0, 1, NP); b.set(xlim=(0, 1), ylim=np.array(y)/1000); b.set_facecolor("#e3efec" if g == ("G", "S") else "#f3f4f1")
    for n in range(NE//2 - 16, NE//2):
        for M in (U, D): b.plot(x, M[k, n], color=INK, lw=.7, ls=(0, (3, 2)), zorder=4, label=None)
    coloured(b, x, k, 2.2); b.set(xticks=(0, 1), xticklabels=[NAME(s) for s in g], yticks=[q/1000 for q in range(-600, 1, 200) if y[0] <= q <= y[1]]); b.set_yticklabels([f"{q*1000:.0f}".replace("-", "−") for q in b.get_yticks()]); b.set_ylabel("energy (meV)"); b.tick_params(axis="x", length=0); b.spines[["top", "right"]].set_visible(False); f.text(box[0] - .078, .375, t, va="center")
f.legend(handles=[plt.Line2D([], [], color=INK, lw=.8, ls=(0, (3, 2)), label="without the coupling")], loc="lower center", bbox_to_anchor=(.53, -.012), frameon=False, fontsize=8)
[f.savefig(H/f"fig5.{e}", dpi=400) for e in ("png", "pdf")]
