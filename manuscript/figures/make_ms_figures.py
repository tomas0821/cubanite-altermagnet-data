#!/usr/bin/env python3
"""Figures 1, 3 and 4 of the manuscript; Figure 2 is ../../figures/fig_bands_fix (relaxed_figures.py).   python make_ms_figures.py
Needs r_*.png and r_*.json (render_ms.py), ../../figures/mirror.png (render_ovito.py mirror) and the outputs of the runs."""
import json, pathlib, shutil, sys, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt; from PIL import Image
H = pathlib.Path(__file__).resolve().parent; ROOT = H.parent.parent; F = ROOT/"figures"; sys.path.insert(0, str(ROOT/"qe_split_test")); sys.dont_write_bytecode = True
from analyse import printed, read, verdict; from kpath import SEGMENTS, NSEG
UP, DN, OK, INK, MUT = "#d95f02", "#5b54a6", "#0b7a75", "#1c2433", "#4a5363"; L = np.array([6.46, 11.10, 6.22]); NOCC = 122
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "text.color": INK, "axes.edgecolor": MUT, "xtick.color": MUT, "ytick.color": MUT, "axes.labelcolor": INK, "pdf.fonttype": 42, "mathtext.default": "regular"})
save = lambda f, n: [f.savefig(H/f"{n}.{e}", dpi=400) for e in ("png", "pdf")]
def image(a, folder, name):
    im = Image.open(folder/f"{name}.png").convert("RGBA"); bg = Image.new("RGBA", im.size, "white"); bg.alpha_composite(im); j = json.load(open(folder/f"{name}.json")); a.imshow(bg.convert("RGB")); a.axis("off")
    def px(q): v = np.array(q, float) - j["center"]; return im.size[0]/2 + v@j["right"]*j["px_per_A"], im.size[1]/2 - v@j["up"]*j["px_per_A"]
    return im.size, px
def dots(f, items, **k): P = plt.Line2D; f.legend(handles=[P([], [], marker="o", ls="", ms=6, mfc=c, mec="none", label=t) for c, t in items], frameon=False, fontsize=8, handletextpad=.1, columnspacing=1.0, **k)
def fig1():
    f = plt.figure(figsize=(7.2, 5.3)); a = f.add_axes([.0, .50, .50, .43]); (w, h), px = image(a, H, "r_order"); o = -.2501*L
    for q, t, dx, dy in (([L[0]/2, 0, 0], "$a$", -26, 0), ([0, L[1]*.55, L[2]], "$b$", 0, 60), ([0, 0, L[2]/2], "$c$", -45, 30)): x, y = px(o + q); a.text(x + dx, y + dy, t, fontsize=9, ha="center", va="center")
    b = f.add_axes([.505, .50, .49, .43]); (w, h), px = image(b, F, "mirror")
    for y, t in ((.25, "$b$/4"), (.75, "3$b$/4")): x = px([0, y*L[1], 0])[0]; b.plot([x]*2, [-10, h + 10], color=INK, lw=.9, ls=(0, (5, 3)), clip_on=False); b.text(x, h + 30, f"mirror, {t}", ha="center", va="top", fontsize=8, color=MUT)
    b.set(xlim=(0, w), ylim=(h, 0)); dots(f, ((UP, "Fe, spin up"), (DN, "Fe, spin down"), ("#b8a58a", "Cu"), ("#e3cf6a", "S")), loc="upper left", bbox_to_anchor=(.03, .515), ncol=4)
    f.text(.01, .965, "(a) magnetic order", va="center"); f.text(.505, .965, "(b) spin density seen along $c$", va="center"); f.text(.01, .42, "(c) sign of the splitting, $k_c$ = 0", va="center"); f.text(.505, .42, "(d) top valence bands", va="center")
    c = f.add_axes([.07, .075, .36, .325]); e = printed((ROOT/"qe_checks/c_k868/scf.out").read_text(errors="ignore")); r = L[1]/L[0]
    for v in (-.5, 0, .5): c.axvline(v, color=INK, lw=1.1, zorder=1); c.axhline(v, color=INK, lw=1.1, zorder=1)
    c.plot([0, .5, .5, 0, 0], [0, 0, .5, .5, 0], color="#9aa1aa", lw=5, alpha=.65, solid_joinstyle="round", zorder=2); c.plot([.5, 0], [0, .5], color=OK, lw=1.6, zorder=2); c.plot([0, .5], [0, .5], color=OK, lw=1.6, ls=(0, (4, 2)), zorder=2); d = {}
    for (s, k) in e:
        if s == "UP" and k[2] < 1e-3: d[round(k[0], 3), round(k[1]*r, 3), k[3]] = (e["UP", k][NOCC - 1] - e["DOWN", k][NOCC - 1])*1000
    mx = max(abs(v) for v in d.values())
    for (x, y, neg), v in d.items():
        if min(x % .5, .5 - x % .5) < 2e-3 or min(y % .5, .5 - y % .5) < 2e-3: assert abs(v) < 1; continue
        for sx in (1, -1):
            for sy in (1, -1):
                if (sx*sy < 0) == neg: c.scatter(sx*x, sy*y, s=10 + 110*abs(v)/mx, color=UP if v > 0 else DN, ec="white", lw=.7, zorder=4)
    for x, y, t, ha, va in ((0, 0, "Γ", "right", "top"), (.5, 0, "X", "left", "top"), (0, .5, "Y", "right", "bottom"), (.5, .5, "S", "left", "bottom")): c.annotate(t, (x, y), (3 if ha == "left" else -3, 3 if va == "bottom" else -3), textcoords="offset points", ha=ha, va=va, weight="bold", zorder=6)
    c.set(xlim=(-.58, .58), ylim=(-.58, .58), xticks=(-.5, 0, .5), yticks=(-.5, 0, .5), xlabel="$k_a$ (reciprocal lattice units)", ylabel="$k_b$"); c.set_aspect("equal", anchor="W"); c.spines[:].set_visible(False); c.tick_params(length=0, labelsize=8); c.yaxis.labelpad = -4
    g = f.add_axes([.595, .105, .385, .285]); ks, _ = read(ROOT/"qe_split_test/fe6cu8/bands.xml"); A = np.array(ks); top = A[:, :, NOCC - 1].max(); n = NSEG + 1; i = [s[:2] for s in SEGMENTS].index(("G", "S")); A = (A[i*n:(i + 1)*n] - top)*1000; x = np.linspace(0, 1, n)
    for q in range(NOCC - 6, NOCC): g.plot(x, A[:, 0, q], color=UP, lw=1.6, label="spin up" if q == NOCC - 1 else None); g.plot(x, A[:, 1, q], color=DN, lw=.9, label="spin down" if q == NOCC - 1 else None)
    g.set(xlim=(0, 1), ylim=(-700, 0), xticks=(0, 1), xticklabels=("Γ", "S"), ylabel="energy above the\nvalence top (meV)"); g.spines[["top", "right"]].set_visible(False); g.tick_params(labelsize=8); g.legend(frameon=False, fontsize=8, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, handlelength=1.4, columnspacing=1.0, borderaxespad=0)
    k = int(np.abs(A[:, 0, NOCC - 1] - A[:, 1, NOCC - 1]).argmax()); u, v = A[k, 0, NOCC - 1], A[k, 1, NOCC - 1]; g.annotate("", (x[k], u), (x[k], v), arrowprops=dict(arrowstyle="<->", color=INK, lw=.8, shrinkA=0, shrinkB=0)); g.text(x[k] - .02, (u + v)/2 - 8, "%.0f meV" % abs(u - v), fontsize=8, va="center", ha="right"); j = NOCC - 3; m = int(np.abs(A[:, 0, j] - A[:, 1, j]).argmax()); u2, v2 = A[m, 0, j], A[m, 1, j]; g.annotate("", (x[m], u2), (x[m], v2), arrowprops=dict(arrowstyle="<->", color=INK, lw=.8, shrinkA=0, shrinkB=0)); g.text(x[m] - .02, (u2 + v2)/2 + 6, "%.0f meV" % abs(u2 - v2), fontsize=8, va="center", ha="right"); print("fig 1d: third band splits by %.1f meV at x = %.2f, %.2f eV below the top" % (abs(u2 - v2), x[m], -(u2 + v2)/2000)); print("fig 1d: top band splits by %.1f meV at x = %.2f" % (abs(u - v), x[k]))
    f.legend(handles=[plt.Line2D([], [], color="#9aa1aa", lw=5, alpha=.65, label="Γ–X–S–Y–Γ"), plt.Line2D([], [], color=OK, lw=1.6, label="X–Y"), plt.Line2D([], [], color=OK, lw=1.6, ls=(0, (4, 2)), label="Γ–S")], loc="center left", bbox_to_anchor=(.325, .25), frameon=False, fontsize=8, handlelength=1.8); save(f, "fig1")
def fig3():
    f = plt.figure(figsize=(7.2, 2.95)); E = {"pna21": (.0, "(a) Pna2$_1$: shifts add up along $b$"), "p212121": (.505, "(b) P2$_1$2$_1$2$_1$: shifts cancel")}
    for n, (x0, t) in E.items(): a = f.add_axes([x0, .13, .495, .76]); image(a, H, "r_" + n); f.text(x0 + .01, .95, t, va="center")
    q = f.add_axes([.005, .0, .05, .13]); q.set(xlim=(-.2, 1.4), ylim=(-.2, 1.4)); q.axis("off"); q.set_aspect("equal")
    for v, t, ha, va in (((1, 0), "$b$", "left", "center"), ((0, 1), "$a$", "center", "bottom")): q.annotate("", v, (0, 0), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9, shrinkA=0, shrinkB=0, mutation_scale=6)); q.text(v[0]*1.1, v[1]*1.1, t, ha=ha, va=va)
    dots(f, ((UP, "Fe, spin up"), (DN, "Fe, spin down"), ("#b8a58a", "Cu"), ("#e3cf6a", "S")), loc="lower center", bbox_to_anchor=(.40, -.02), ncol=4); f.text(.66, .055, "black arrows: shift of each Fe pair, ×24", fontsize=8, va="center"); save(f, "fig3")
def fig4():
    R = ROOT/"qe_relax_split"; SETS = [("measured structure", ROOT/"qe_split_test/fe6cu8", "#8a9099", "o", 0), ("Pcmn, atoms relaxed", R/"pcmn_fix", OK, "o", 0), ("Pna2$_1$, atoms relaxed", R/"pna21_fix", "#c2410c", "s", 0), ("P2$_1$2$_1$2$_1$, atoms relaxed", R/"p212121_fix", "#2f6db3", "D", 0), ("Pcmn, cell and atoms relaxed", R/"pcmn", OK, "o", 1), ("Pna2$_1$, cell and atoms relaxed", R/"pna21", "#c2410c", "s", 1)]
    order = [("G", "S"), ("X", "Y"), ("T", "X"), ("Z", "R"), ("G", "X"), ("Y", "G"), ("G", "Z")]; f, a = plt.subplots(figsize=(7.2, 3.1), gridspec_kw=dict(left=.08, right=.985, bottom=.09, top=.79)); worst = 0
    for i, (lab, d, col, mk, hollow) in enumerate(SETS):
        ks, nel = read(d/"bands.xml"); rows, gap, v = verdict(ks, nel, SEGMENTS, NSEG + 1); val = {r[:2]: r[3] for r in rows}; y = [val[o] for o in order]; worst = max(worst, *y[4:]); x = np.arange(7) + (i - 2.5)*.13; print("%-34s" % lab, " ".join("%7.2f" % q for q in y), "gap %.2f" % gap)
        a.vlines(x, 0, y, color=col, lw=.8, alpha=.5, zorder=2); a.plot(x, y, ls="", marker=mk, ms=5.5, mfc="white" if hollow else col, mec=col, mew=1.2, label=lab, zorder=3)
    a.axvspan(-.5, 3.5, color="#e3efec", lw=0, zorder=0); a.axvspan(3.5, 6.5, color="#f3f4f1", lw=0, zorder=0); a.text(1.5, 1.0, "splitting allowed", fontsize=8, va="bottom", ha="center", color=OK, transform=a.get_xaxis_transform()); a.text(5, 1.0, "forbidden by symmetry: at most %.2f meV" % worst, fontsize=8, va="bottom", ha="center", color=MUT, transform=a.get_xaxis_transform())
    a.set(xlim=(-.5, 6.5), ylim=(-5, 225), xticks=range(7), xticklabels=["Γ–S", "X–Y", "T–X", "Z–R", "Γ–X", "Y–Γ", "Γ–Z"], ylabel="largest splitting (meV)"); a.spines[["top", "right"]].set_visible(False); a.tick_params(axis="x", length=0)
    f.legend(loc="upper left", bbox_to_anchor=(.07, 1.0), ncol=3, frameon=False, fontsize=8, handletextpad=.2, columnspacing=1.4); save(f, "fig4")
fig1(); fig3(); fig4(); [shutil.copy(F/f"fig_bands_fix.{e}", H/f"fig2.{e}") for e in ("png", "pdf")]; [shutil.copy(F/f"fig_bands.{e}", H/f"figS1.{e}") for e in ("png", "pdf")]
