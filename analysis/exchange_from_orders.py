"""Feasibility: can the energies of the four magnetic orders fix the exchange constants? E = -sum_pairs J_ij s_i s_j (unit spins), experimental Pcmn cell."""
import re, numpy as np, pathlib, itertools
R = pathlib.Path("qe_checks")
def read(d):
    t = (R/d/"scf.in").read_text(); c = np.array([[float(x) for x in l.split()] for l in re.search(r"CELL_PARAMETERS[^\n]*\n((?:.*\n){3})", t)[1].splitlines()])
    at = [l.split() for l in re.search(r"ATOMIC_POSITIONS[^\n]*\n(.*?)(?:\n\s*\n|K_POINTS|CELL|HUBBARD|\Z)", t, re.S)[1].splitlines() if l.strip()]
    sp = re.findall(r"starting_magnetization\((\d+)\)\s*=\s*([-\d.]+)", t); names = [l.split()[0] for l in re.search(r"ATOMIC_SPECIES[^\n]*\n((?:.*\n)+?)(?=[A-Z&]{4,}|\s*\n)", t)[1].splitlines() if l.strip()]
    s = {names[int(i)-1]: np.sign(float(v)) for i, v in sp}; fe = [(a[0], np.array(a[1:4], float)) for a in at if a[0].startswith("Fe")]
    return c, np.array([p for _, p in fe]), np.array([s.get(n, 0) for n, _ in fe])
sets = {}; c, P, sA = read("o_A"); print("cell", np.round(np.diag(c), 3), "Fe", len(P))
sh = {}
for i, j in itertools.product(range(len(P)), repeat=2):
    for n in itertools.product((-1, 0, 1), repeat=3):
        d = np.linalg.norm((P[j] + n - P[i]) @ c)
        if 0.1 < d < 6.3: sh.setdefault(round(d, 2), []).append((i, j))
ds = sorted(sh); print("shells (A): neighbours per Fe", {d: len(sh[d]) / len(P) for d in ds})
S = {}
for o in ("o_A", "o_C", "o_AFD", "o_B"):
    _, Q, q = read(o); S[o] = np.array([q[int(np.argmin([np.linalg.norm((x - p + .5) % 1 - .5) for x in Q]))] for p in P]); row = {o: [sum(S[o][i] * S[o][j] for i, j in sh[d]) / 2 for d in ds] for o in S}
for o in S: print(o, S[o].astype(int), [int(x) for d, x in zip(ds, row[o]) if d < 4.1])
E = {"o_A": 0.0, "o_C": 123.4 * 4, "o_AFD": 247.8 * 4, "o_B": 402 * 4}   # meV per cell (4 formula units)
M = np.array([[row["o_A"][k] - row[o][k] for k in range(len(ds))] for o in ("o_C", "o_AFD", "o_B")]); print("rank with all shells", np.linalg.matrix_rank(M), "of 3; differences\n", M)
b = np.array([E["o_C"], E["o_AFD"], E["o_B"]]); use = [d for d in ds if d < 4.1]; m = M[:, [ds.index(d) for d in use]]
print("shells below 4.1 A", [float(d) for d in use], "rank", np.linalg.matrix_rank(m))
for k in range(len(use)):
    keep = [i for i in range(len(use)) if i != k]; mm = m[:, keep]
    if np.linalg.matrix_rank(mm) == 3: J = np.linalg.solve(mm, b); print("without", float(use[k]), {float(use[i]): round(float(x), 1) for i, x in zip(keep, J)})
    else: print("without", float(use[k]), "rank", np.linalg.matrix_rank(mm))
# mean field: field on one spin in order A, E = -sum J s s, S absorbed; kT = (1/3) * |sum_j J_ij s_i s_j|
mm = m; J = np.linalg.pinv(mm) @ b; f = sum(J[i] * 2 * row["o_A"][ds.index(d)] / len(P) for i, d in enumerate(use)); print("least-norm J", {float(d): round(float(x), 1) for d, x in zip(use, J)}, "mean-field T_N (K), unit classical spins:", round(f / 3 / 0.08617))
# Superseded by exchange_fit.py: the model fails when tested against a sixth order.
print("\n-- which extra orders help (24-atom cell)"); near = [d for d in ds if d < 4.1]; seen = {}
for bits in itertools.product((1, -1), repeat=7):
    s = np.array((1,) + bits); r = tuple(int(sum(s[i] * s[j] for i, j in sh[d]) / 2) for d in near); seen.setdefault(r, []).append(s)
base = [[sum(S[o][i] * S[o][j] for i, j in sh[d]) / 2 for d in near] for o in S]
full = lambda extra: np.linalg.matrix_rank(np.array([list(x) + [1] for x in base + extra]))
print("rank now", full([]), "of 5 (4 couplings + reference)")
one = [r for r in seen if full([list(r)]) == 5]; print("orders that complete the set:", len(one)); 
for r in sorted(one, key=lambda r: (abs(sum(seen[r][0])), r))[:5]: print("  counts", r, "net spin", int(sum(seen[r][0])), "signs", seen[r][0])
for EB in (335.4, 402, 435):
    b2 = np.array([E["o_C"], E["o_AFD"], EB * 4]); J = np.linalg.pinv(m) @ b2; f = sum(J[i] * 2 * row["o_A"][ds.index(d)] / len(P) for i, d in enumerate(use)); print("order B at", EB, "->", [round(float(x), 1) for x in J], "mean field", round(f / 3 / 0.08617), "K")
print("\n-- without order B: pairs of new orders that fix all four couplings (net spin 0)"); b3 = [x for x, o in zip(base, S) if o != "o_B"]
rk = lambda ex: np.linalg.matrix_rank(np.array([list(x) + [1] for x in b3 + ex])); z = [r for r in seen if any(v.sum() == 0 for v in seen[r])]
pr = [(np.linalg.cond(np.array([list(x) + [1] for x in b3 + [list(p), list(q)]])), p, q) for p, q in itertools.combinations(z, 2) if rk([list(p), list(q)]) == 5]
print(len(pr), "pairs; best conditioned:"); [print("  cond %.1f" % c0, p, q) for c0, p, q in sorted(pr)[:4]]
B0 = tuple(int(x) for x in base[3]); q2 = [t for t in sorted(pr) if B0 not in t[1:]]; print("without order B itself:", len(q2), "pairs"); [print("  cond %.1f" % c0, p, q) for c0, p, q in q2[:3]]
