#!/usr/bin/env python3
"""Orbital character of the split bands from projwfc.x.   python3 analyse_proj.py   (stdlib only, reads the energies from *.out and the weights from *.projwfc_up.gz and *.projwfc_down.gz)

Weights are Loewdin projections on the atomic functions of the pseudopotentials, in per cent of each state. Pairs of up and down states have the same band index, as in the paper.
"""
import gzip, re, sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent; NOCC = 138; WIN = 1.0; ALAT = (1.0, 6.46/11.10, 6.46/6.22)
KEYS = ("Cu 3d", "Cu 4s", "Fe 3d", "S 3p", "S 3s")
def weights(f):
    L = gzip.open(f, "rt").read().split("\n"); i = next(i for i, l in enumerate(L) if l.split()[1:] == ["16", "160"]); nw, nk, nb = map(int, L[i].split()); i += 2; W = [[{} for _ in range(nb)] for _ in range(nk)]
    for _ in range(nw):
        h = L[i].split(); el, sh = h[2], h[3].lower()
        for l in L[i + 1:i + 1 + nk*nb]:
            k, b, w = l.split(); d = W[(int(k) - 1) % nk][int(b) - 1]; w = float(w)
            for key in {el[:2] + " " + sh, "all"} | ({el} if el[:2] + sh == "Fe3d" else set()): d[key] = d.get(key, 0) + w
        i += 1 + nk*nb
    return W
def read(s):
    t = (HERE/(s + ".out")).read_text(errors="ignore"); assert "JOB DONE" in t, s; B = re.split(r"\n k = ", t)[1:]; assert len(B) == 32; out = []
    for h, x in enumerate(("up", "down")):
        W = weights(HERE/f"{s}.projwfc_{x}.gz"); out.append([([float(a)/r for a, r in zip(b.split("\n", 1)[0].split(), ALAT)], list(zip([float(e) for e in re.findall(r"==== e\(\s*\d+\) =\s*(-?[\d.]+) eV", b)], w))) for b, w in zip(B[16*h:16*h + 16], W)])
    assert all(max(abs(a - b) for a, b in zip(u[0], d[0])) < 1e-6 for u, d in zip(*out)); return out
def fmt(w): return "  ".join("%s %3.0f" % (k, 100*w.get(k, 0)) for k in KEYS) + "   (Fe1 %2.0f, Fe2 %2.0f; sum %.0f)" % tuple(100*w.get(x, 0) for x in ("Fe1", "Fe2", "all"))
def mean(ws): return {k: sum(w.get(k, 0) for w in ws)/len(ws) for k in KEYS + ("Fe1", "Fe2", "all")}
def report(s):
    up, dn = read(s); top = max(B[NOCC - 1][0] for _, B in up + dn); print("\n%s   (highest occupied level on this mesh = 0)" % s)
    print(" mean over all states 0 to 0.5 eV below: " + fmt(mean([w for _, B in up + dn for e, w in B[:NOCC] if top - e < .5]))); print(" mean over all states 0 to 1.0 eV below: " + fmt(mean([w for _, B in up + dn for e, w in B[:NOCC] if top - e < WIN])))
    print(" mean of the highest valence band:       " + fmt(mean([B[NOCC - 1][1] for _, B in up + dn]))); print(" mean of the lowest conduction band:     " + fmt(mean([B[NOCC][1] for _, B in up + dn])))
    P = [(abs(U[i][0] - D[i][0])*1000, k, i, U[i], D[i]) for (k, U), (_, D) in zip(up, dn) for i in range(NOCC) if top - (U[i][0] + D[i][0])/2 < WIN]
    big = [p for p in P if p[0] > 50]; print(" mean of the %d pairs split by > 50 meV:  " % len(big) + fmt(mean([x[1] for p in big for x in p[3:]])))
    print(" sum of the weights, valence states of the window: %.3f to %.3f" % (lambda v: (min(v), max(v)))([w["all"] for _, B in up + dn for e, w in B[:NOCC] if top - e < WIN]))
    k0 = next(i for i, (k, _) in enumerate(up) if max(abs(a - b) for a, b in zip(k, (.35, .35, 0))) < 1e-3)
    for i in range(NOCC - 1, NOCC - 5, -1):
        a, b = up[k0][1][i], dn[k0][1][i]; print("  k (0.35, 0.35, 0), band %d, split %4.0f meV\n     up   %6.3f eV  %s\n     down %6.3f eV  %s" % (i + 1, abs(a[0] - b[0])*1000, a[0] - top, fmt(a[1]), b[0] - top, fmt(b[1])))
if __name__ == "__main__":
    for s in sys.argv[1:] or ("pbeu", "pbeu_cu0", "hse"): report(s) if (HERE/(s + ".out")).exists() else print(s, "no output yet")
