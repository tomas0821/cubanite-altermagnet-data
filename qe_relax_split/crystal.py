"""Structures, symmetry and pw.x input text for the relaxations. Standard library only: it also runs on the compute nodes.

Pcmn axes throughout (a 6.46, b 11.10, c 6.22). Atoms are (label, [x, y, z]) in crystal coordinates; Fe1 is spin up, Fe2 spin down.
"""
import itertools, math
from kpath import P, SEGMENTS, NSEG

BOHR = 0.529177210903
# (signs of x, y, z), (translation), +1 joins equal spins / -1 joins opposite spins. Pcmn, Hall symbol -P 2n 2ac.
PCMN = [((1, 1, 1), (0, 0, 0), 1), ((-1, -1, -1), (0, 0, 0), 1), ((-1, -1, 1), (.5, .5, .5), 1), ((1, 1, -1), (.5, .5, .5), 1),
        ((1, -1, -1), (.5, 0, .5), -1), ((-1, 1, 1), (.5, 0, .5), -1), ((-1, 1, -1), (0, .5, 0), -1), ((1, -1, 1), (0, .5, 0), -1)]
PNA21 = [g for g in PCMN if g[0][1] == 1]                    # the four that keep the polar axis b
P212121 = [g for g in PCMN if g[0][0]*g[0][1]*g[0][2] == 1]    # the four proper rotations: no inversion, no mirrors, not polar (Au mode of Pcmn, 326i cm-1)
GROUP = {"pcmn": PCMN, "pna21": PNA21, "pcmn_fix": PCMN, "pna21_fix": PNA21, "p212121_fix": P212121}      # _fix: experimental cell kept, only the atoms move
# experiment: McCammon et al., Am. Mineral. 77, 937 (1992), COD 9001495
EXP_CELL = [6.46, 11.10, 6.22]
EXP_SITES = [("Cu", (.5836, .25, .1227)), ("Fe1", (.41479, .41293, .63664)), ("S", (.5857, .25, .7577)), ("S", (.4116, .41545, .26703))]
FLIP = {"Fe1": "Fe2", "Fe2": "Fe1"}
MASS = {"Cu": 63.546, "Fe1": 55.845, "Fe2": 55.845, "S": 32.06}

def fold(d): return d - math.floor(d + .5)
def act(g, x): return [s*v + t for s, v, t in zip(g[0], x, g[1])]
def image(g, lab): return FLIP.get(lab, lab) if g[2] < 0 else lab
def dist(cell, p, q): return min(math.sqrt(sum(((fold(b - a) + n)*c)**2 for a, b, n, c in zip(p, q, s, cell))) for s in itertools.product((-1, 0, 1), repeat=3))

def build(sites=EXP_SITES):
    at = []
    for lab, x in sites:
        for g in PCMN:
            q, l = [v % 1 for v in act(g, x)], image(g, lab)
            if not any(l == m and dist(EXP_CELL, q, y) < .01 for m, y in at): at.append((l, q))
    order = ["Cu", "Fe1", "Fe2", "S"]; return sorted(at, key=lambda t: order.index(t[0]))

def symmetrise(cell, atoms, group):
    """Average over the group (spin labels included). Returns the symmetric atoms and the largest shift needed, in angstrom."""
    y0 = 0.0
    for final in (False, True):                              # first pass: origin along b, which Pna2_1 leaves free
        new, dy, worst = [], [], 0.0
        for lab, x in atoms:
            x = [x[0], x[1] - y0, x[2]]; tot = [0.0]*3
            for g in group:
                best = min(((dist(cell, x, act(g, [v[0], v[1] - y0, v[2]])), v) for m, v in atoms if image(g, m) == lab), key=lambda t: t[0])
                if best[0] > .8: raise SystemExit("symmetrise: no partner within 0.8 A; the structure or the spin labels changed")
                d = [fold(a - b) for a, b in zip(act(g, [best[1][0], best[1][1] - y0, best[1][2]]), x)]
                if g[0][1] < 0: dy.append(d[1])
                tot = [a + b/len(group) for a, b in zip(tot, d)]
            new.append((lab, [a + b for a, b in zip(x, tot)])); worst = max(worst, math.sqrt(sum((a*b)**2 for a, b in zip(tot, cell))))
        if not final and dy: y0 = -sum(dy)/len(dy)/2
        if not dy: break
    return new, worst

def polar(cell, atoms, fe=.04, s=.07):
    """Pcmn to Pna2_1 (B2u of Pcmn): both Fe of a pair move together along the pair (fe, angstrom), the S atoms bridging them move the other way (s).
    Follows the words of 10.1016/j.physb.2026.418817, whose Table S2 (the exact mode) is not at hand. The sign is irrelevant: inversion joins the two."""
    i = next(k for k, (l, x) in enumerate(atoms) if l == "Fe1"); a = atoms[i][1]
    j = min((k for k, (l, x) in enumerate(atoms) if l == "Fe1" and k != i), key=lambda k: dist(cell, a, atoms[k][1])); b = atoms[j][1]
    ax = [fold(q - p)*c for p, q, c in zip(a, b, cell)]; n = math.sqrt(sum(v*v for v in ax)); ax = [v/n for v in ax]
    k = next(k for k, (l, x) in enumerate(atoms) if l == "S" and dist(cell, x, a) < 2.6 and dist(cell, x, b) < 2.6)
    u = [None]*len(atoms)
    for src, amp in ((i, fe), (k, -s)):
        for g in PCMN:
            q = act(g, atoms[src][1]); t = min(range(len(atoms)), key=lambda m: dist(cell, q, atoms[m][1]) if atoms[m][0] == image(g, atoms[src][0]) else 99)
            u[t] = [g[0][1]*sg*amp*v for sg, v in zip(g[0], ax)]
    u = [v or [0.0]*3 for v in u]; m = [MASS[l] for l, _ in atoms]; drift = sum(w*v[1] for w, v in zip(m, u))/sum(m)
    return [(l, [p + (v - (drift if c == 1 else 0))/cell[c] for c, (p, v) in enumerate(zip(x, d))]) for (l, x), d in zip(atoms, u)]

def pw_input(name, calc, cell, atoms, kmesh=(6, 4, 6), note="", nbnd=None, nstep=100):
    rel = calc in ("relax", "vc-relax"); o = ["! cubanite CuFe2S3, %s, %s, Fe 6 and Cu 8 eV (J 0.95). %s" % (name, calc, note), "&CONTROL", "   calculation = '%s'" % calc, "   prefix = 'cub_%s'" % name,
         "   outdir = './tmp'", "   pseudo_dir = '../pseudo'", "   verbosity = 'high'", "   disk_io = '%s'" % ("nowf" if calc == "bands" else "low"), "   max_seconds = 80000"]
    if calc != "bands": o += ["   tprnfor = .true."] + ([] if calc == "relax" or name.endswith("_fix") else ["   tstress = .true."])
    if rel: o += ["   nstep = %d" % nstep, "   forc_conv_thr = 4.0d-4", "   etot_conv_thr = 1.0d-5"]
    o += ["/", "&SYSTEM", "   ibrav = 0", "   nat = %d" % len(atoms), "   ntyp = 4", "   ecutwfc = 90", "   ecutrho = 1080", "   nbnd = %d" % (nbnd or {"scf": 150, "bands": 144}.get(calc, 134)), "   nspin = 2",
          "   starting_magnetization(2) = 0.25", "   starting_magnetization(3) = -0.25", "   occupations = 'smearing'", "   smearing = 'gaussian'", "   degauss = 0.002", "/",
          "&ELECTRONS", "   conv_thr = %s" % ("1.0d-8" if rel else "1.0d-9"), "   mixing_beta = 0.3", "   electron_maxstep = 200"] + (["   diago_thr_init = 1.0d-8"] if calc == "bands" else []) + ["/"]
    if rel: o += ["&IONS", "   ion_dynamics = 'bfgs'", "   upscale = 10", "/"]
    if calc == "vc-relax": o += ["&CELL", "   cell_dynamics = 'bfgs'", "   cell_dofree = 'xyz'", "   press_conv_thr = 0.5", "/"]      # xyz: the three lengths move, the right angles stay
    o += ["ATOMIC_SPECIES", "Cu   63.546  Cu.paw.z_11.ld1.psl.v1.0.0-low.upf", "Fe1  55.845  Fe.pbe-spn-kjpaw_psl.0.2.1.UPF", "Fe2  55.845  Fe.pbe-spn-kjpaw_psl.0.2.1.UPF", "S    32.06   s_pbe_v1.4.uspp.F.UPF", "CELL_PARAMETERS angstrom"]
    o += ["  ".join("%14.10f" % (cell[i] if i == j else 0) for j in range(3)) for i in range(3)] + ["ATOMIC_POSITIONS crystal"] + ["%-4s" % l + "  ".join("%14.10f" % v for v in x) for l, x in atoms]
    if calc != "bands": o += ["K_POINTS automatic", "%d %d %d 0 0 0" % tuple(kmesh)]
    else:
        o += ["K_POINTS crystal", str(len(SEGMENTS)*(NSEG + 1))]
        for a, b, _ in SEGMENTS: o += ["  ".join("%11.8f" % (p + t/float(NSEG)*(q - p)) for p, q in zip(P[a], P[b])) + "  1.0" for t in range(NSEG + 1)]
    return "\n".join(o + ["HUBBARD (ortho-atomic)", "U Fe1-3d 5.05", "U Fe2-3d 5.05", "U Cu-3d 7.05"]) + "\n"
