#!/usr/bin/env python3
"""fig_bands: spin-resolved bands along the path, both U sets. python bands_figure.py   Needs ../qe_split_test/<set>/bands.xml."""
import sys, pathlib, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parent; Q = H.parent/"qe_split_test"; sys.path.insert(0, str(Q)); sys.dont_write_bytecode = True
from analyse import read; from kpath import P, SEGMENTS, NSEG
L = np.array([6.46, 11.10, 6.22]); NOCC = 122; n = NSEG + 1; UP, DN, OK, NO, INK, MUT = "#d95f02", "#5b54a6", "#0b7a75", "#8a9099", "#1c2433", "#4a5363"
ORDER = [("G", "X"), ("X", "Y"), ("Y", "G"), ("G", "Z"), ("T", "X"), ("G", "S"), ("Z", "R")]; GREEK = {"G": "Γ"}      # the first four join up
def load(s, L=L):
    """{(a, b): (length in 1/A, up[k, band], down[k, band])} in eV from the valence top, plus the gap; reversed segments are not needed"""
    ks, _ = read((Q/s if isinstance(s, str) else s)/"bands.xml"); A = np.array(ks); v, c = A[:, :, NOCC - 1].max(), A[:, :, NOCC].min()
    return {(a, b): (np.linalg.norm((np.array(P[b]) - P[a])/L), A[i*n:(i + 1)*n, 0] - v, A[i*n:(i + 1)*n, 1] - v) for i, (a, b, _) in enumerate(SEGMENTS)}, c - v
def main(sets=(("fe45cu8", "(a) Fe 4.5, Cu 8 eV"), ("fe6cu8", "(b) Fe 6, Cu 8 eV")), out="fig_bands", cells=(L, L)):
    """sets: (folder, title); a name means ../qe_split_test/<name>. cells: a, b, c of each set in angstrom"""
    plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "text.color": INK, "axes.edgecolor": MUT, "xtick.color": INK, "ytick.color": MUT, "axes.labelcolor": INK, "pdf.fonttype": 42, "mathtext.default": "regular"})
    kind = {(a, b): k for a, b, k in SEGMENTS}; f, axs = plt.subplots(2, 1, figsize=(7.2, 6.6), gridspec_kw=dict(left=.085, right=.985, top=.905, bottom=.05, hspace=.2))
    for ax, (s, t), cell in zip(axs, sets, cells):
        D, gap = load(s, np.array(cell)); lo, hi = -1.0, gap + 1.0; x = 0; tick, lab = [], []
        for i, sg in enumerate(ORDER):
            w, u, d = D[sg]
            if i and sg[0] != ORDER[i - 1][1]: x += .012; tick.append(x); lab.append(GREEK.get(sg[0], sg[0]))
            elif not i: tick.append(x); lab.append("Γ")
            X = np.linspace(x, x + w, n); test = kind[sg] == "test"; ax.axvspan(x, x + w, color="#e3efec" if test else "#f3f4f1", lw=0, zorder=0)
            for b in range(u.shape[1]):
                if max(u[:, b].max(), d[:, b].max()) < lo or min(u[:, b].min(), d[:, b].min()) > hi: continue
                ax.plot(X, u[:, b], color=UP, lw=1.5, zorder=2); ax.plot(X, d[:, b], color=DN, lw=.75, zorder=3)
            m = max(((abs(p - q)*1000, k, b) for b in range(u.shape[1]) for k, (p, q) in enumerate(zip(u[:, b], d[:, b])) if lo <= (p + q)/2 <= hi))
            ax.text(x + w/2, hi + .03, f"{m[0]:.0f}" if test else f"{m[0]:.2f}", ha="center", va="bottom", fontsize=8, color=OK if test else MUT); x += w; tick.append(x); lab.append(GREEK.get(sg[1], sg[1]))
        for q in tick: ax.axvline(q, color="#ffffff" if 0 < q < x else MUT, lw=1, zorder=1)
        ax.axhline(0, color=MUT, lw=.6, ls=(0, (5, 3)), zorder=1); ax.set(xlim=(0, x), ylim=(lo, hi), xticks=tick, ylabel="E − E$_{valence\\ top}$ (eV)"); ax.set_xticklabels(lab); ax.set_title(t, loc="left", fontsize=8, pad=15)
        for a, b in zip(ax.get_xticklabels(), tick):      # two labels at a break: push them apart
            j = tick.index(b)
            if j and b - tick[j - 1] < .02: a.set_ha("left")
            elif j + 1 < len(tick) and tick[j + 1] - b < .02: a.set_ha("right")
        ax.tick_params(axis="x", length=0); ax.spines[["top", "right"]].set_visible(False)
    f.legend(handles=[plt.Line2D([], [], color=UP, lw=1.5, label="spin up"), plt.Line2D([], [], color=DN, lw=.9, label="spin down"), plt.Rectangle((0, 0), 1, 1, color="#e3efec", label="splitting allowed"), plt.Rectangle((0, 0), 1, 1, color="#f3f4f1", label="forbidden; numbers: largest split (meV)")], loc="upper right", bbox_to_anchor=(.99, .995), ncol=4, frameon=False, fontsize=8, handlelength=1.4, columnspacing=1.2)
    [f.savefig(H/f"{out}.{e}", dpi=300) for e in ("png", "pdf")]
if __name__ == "__main__": main()
