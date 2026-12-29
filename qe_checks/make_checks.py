#!/usr/bin/env python3
"""Inputs for the side checks at the experimental Pcmn cell. Run: python3 make_checks.py   (stdlib only; skips a set that already has output)

p_*  pressure at the experimental cell, one scf with stress, 4x2x4 k-points like the relaxations. Reference: p_fe6cu8 (75.80 kbar on Kabre, 658632, first step).
c_*  convergence of the splitting: scf + bands on the path of ../qe_split_test. Reference: ../qe_split_test/fe6cu8 (90/1080 Ry, 6x4x6).
o_*  other magnetic orders of 10.1103/physrevb.105.024406, Fig. 5: scf energy only. Reference: o_A. Compare energies only between runs of the same cluster.
     o_FM (all Fe parallel) and o_D (neighbours up to 4.1 A antiparallel, except those at 4.02 A) are not in that paper: with A, C and AFD they fix the four nearest exchange constants (../analysis/exchange_from_orders.py).
u_*  splitting against U: scf + bands with the settings of ../qe_split_test (the reference points are its fe45cu8 and fe6cu8). u_fe3cu0 = U 3 eV on Fe, none on Cu.
x_*  Pcmn and Pna2_1 at the experimental cell, atoms relaxed with other U (x_u0_*: no U; x_fe6cu0_*: U 6 eV on Fe only). Start: the atoms relaxed with U = 6/8 (pcmn_fix, pna21_fix), so Pna2_1 starts from the full distortion.
v_*  free-cell relaxation of Pcmn with other U, settings of ../qe_relax_split/pcmn. Run only if the pressures do not settle the question.
"""
import json, pathlib, re, sys
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/"qe_relax_split"))
from crystal import *

def sub(t, *pairs):
    for a, b in pairs: assert t.count(a) == 1, a; t = t.replace(a, b)
    return t
def hubbard(t, fe, cu, proj="ortho-atomic"):          # U_eff = U - 0.95 eV; None = no U on that element
    head = t[:t.index("HUBBARD")]; u = ([f"U Fe1-3d {fe}", f"U Fe2-3d {fe}"] if fe else []) + ([f"U Cu-3d {cu}"] if cu else [])
    return head + ("\n".join([f"HUBBARD ({proj})"] + u) + "\n" if u else "")
def base(name, calc, atoms=None, k=(6, 4, 6), nbnd=None, note=""):
    t = pw_input(name, calc, EXP_CELL, atoms or build(), k, note, nbnd); t = re.sub(r"^! .*", f"! cubanite CuFe2S3, {name}, {calc}. {note} Written by qe_checks/make_checks.py", t, count=1)
    return t if calc in ("bands", "vc-relax", "relax") else sub(t, ("   tprnfor = .true.\n", ""), ("   tstress = .true.\n", ""))

def spins(kind):
    """Fe labels for the orders of Fig. 5 (drawn with our c axis vertical and b horizontal). Pair centres (a, b): 1 (.5,.5)  2 (0,0)  3 (0,.5)  4 (.5,0); order A = 1,2 up and 3,4 down."""
    up = {"A": {(.5, .5), (0, 0)}, "B": {(.5, 0), (0, 0)}, "C": {(0, .5), (0, 0)}}; at = build(); fe = [x for l, x in at if l.startswith("Fe")]; lab = {}
    for x in fe:
        y = min((z for z in fe if z is not x), key=lambda z: dist(EXP_CELL, x, z)); c = tuple(round((p + fold(q - p)/2) % 1, 3) % 1 for p, q in zip(x, y))
        db, dc = fold(x[1] - c[1]), fold(x[2] - c[2])
        if kind != "AFD": s = c[:2] in up[kind]
        elif c[1] == 0: s = (db > 0) == (c[0] == 0)     # pairs at b = 0: right atom up for the pair at the origin, left atom up for the pair at c = 1/2
        else: s = db < 0                                # pairs at b = 1/2: left atom up
        lab[tuple(x)] = "Fe1" if s else "Fe2"
    new = [(lab.get(tuple(x), l), x) for l, x in at]; assert sum(l == "Fe1" for l, _ in new) == 4
    return sorted(new, key=lambda t: ["Cu", "Fe1", "Fe2", "S"].index(t[0]))

def spins_d():
    """Order D: from one Fe, flip the sign for every neighbour at 2.80, 3.62 and 3.77 A and keep it at 4.02 A. The assert proves that this closes without contradiction."""
    at = build(); fe = [x for l, x in at if l.startswith("Fe")]; s = {0: 1}; todo = [0]; done = set()
    near = lambda i, j: [d for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) if .1 < (d := sum(((fe[j][q] - fe[i][q] + n)*EXP_CELL[q])**2 for q, n in enumerate((a, b, c)))**.5) < 4.1]
    while todo:
        i = todo.pop()
        for j in range(8):
            for d in near(i, j):
                w = s[i]*(1 if d > 3.9 else -1); assert s.setdefault(j, w) == w, "order D is frustrated"
                if j not in todo and j not in done: todo.append(j)
        done.add(i)
    lab = {tuple(x): "Fe1" if s[i] > 0 else "Fe2" for i, x in enumerate(fe)}; new = [(lab.get(tuple(x), l), x) for l, x in at]; assert sum(l == "Fe1" for l, _ in new) == 4
    return sorted(new, key=lambda t: ["Cu", "Fe1", "Fe2", "S"].index(t[0]))

def stress(t): return sub(t, ("   max_seconds = 80000\n", "   max_seconds = 80000\n   tstress = .true.\n"))
SETS = {}
for n, fe, cu, pr in (("p_fe6cu8", 5.05, 7.05, "ortho-atomic"), ("p_u0", None, None, ""), ("p_fe45cu8", 3.55, 7.05, "ortho-atomic"), ("p_fe6cu0", 5.05, None, "ortho-atomic"), ("p_fe6cu8_atomic", 5.05, 7.05, "atomic")):
    SETS[n] = {"scf": hubbard(stress(base(n, "scf", k=(4, 2, 4), nbnd=134, note="Pressure at the experimental cell.")), fe, cu, pr)}
for n, k, e in (("c_ecut120", (6, 4, 6), 120), ("c_k868", (8, 6, 8), 90)):
    SETS[n] = {c: sub(base(n, c, k=k, note="Convergence of the splitting."), ("   ecutwfc = 90\n", f"   ecutwfc = {e}\n"), ("   ecutrho = 1080\n", f"   ecutrho = {12*e}\n")) for c in ("scf", "bands")}
for n, o in (("o_A", "A"), ("o_B", "B"), ("o_C", "C"), ("o_AFD", "AFD")): SETS[n] = {"scf": base(n, "scf", spins(o), note=f"Magnetic order {o}.")}
def lda(t):
    for a, e in (("Cu.paw.z_11.ld1.psl.v1.0.0-low.upf", "Cu"), ("Fe.pbe-spn-kjpaw_psl.0.2.1.UPF", "Fe"), ("s_pbe_v1.4.uspp.F.UPF", "S")): t = t.replace(a, e + ".nc-sr-04_lda_standard.upf")
    return sub(t, ("   ecutrho = 1080\n", "   ecutrho = 360\n"))
SETS["c_lda"] = {c: lda(base("c_lda", c, nbnd=166, note="Splitting with LDA + U; scalar-relativistic partners of the pseudopotentials in ../qe_soc.")) for c in ("scf", "bands")}
SETS["o_D"] = {"scf": base("o_D", "scf", spins_d(), note="Magnetic order D.")}
SETS["o_FM"] = {"scf": sub(base("o_FM", "scf", note="All Fe parallel."), ("   starting_magnetization(3) = -0.25\n", "   starting_magnetization(3) = 0.25\n"))}
for n, fe, cu in (("v_u0", None, None), ("v_fe45cu8", 3.55, 7.05)): SETS[n] = {"relax": hubbard(base(n, "vc-relax", k=(4, 2, 4), note="Free cell, other U."), fe, cu)}

for n, fe, cu in (("u_none", None, None), ("u_fe3cu0", 2.05, None), ("u_fe45cu0", 3.55, None), ("u_fe6cu0", 5.05, None), ("u_fe3cu8", 2.05, 7.05)):
    SETS[n] = {c: hubbard(base(n, c, note="Splitting against U."), fe, cu) for c in ("scf", "bands")}

for u, fe, cu in (("fe45cu8", 3.55, 7.05), ("u0", None, None), ("fe6cu0", 5.05, None)):
    for s in ("pcmn", "pna21"):
        r = json.loads((HERE.parent/"qe_relax_split"/f"{s}_fix"/"relaxed.json").read_text()); assert max(abs(p - q) for p, q in zip(r["cell"], EXP_CELL)) < 1e-6
        SETS[f"x_{u}_{s}"] = {"relax": hubbard(base(f"x_{u}_{s}", "relax", [(l, x) for l, x in r["atoms"]], k=(4, 2, 4), note=f"Start: atoms of {s}_fix (U = 6/8)."), fe, cu)}

if __name__ == "__main__":
    assert spins("A") == build(), "order A must reproduce the order used so far"
    for n, f in SETS.items():
        d = HERE/n; d.mkdir(exist_ok=True)
        if list(d.glob("*.out")): print(n + ": has output, left as it is"); continue
        for c, t in f.items(): (d/f"{c}.in").write_text(t)
        print(n, "+".join(f), "|", re.search(r"HUBBARD.*", list(f.values())[0], re.S).group(0).replace("\n", "; ") if "HUBBARD" in list(f.values())[0] else "no U")
