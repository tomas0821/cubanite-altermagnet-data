#!/usr/bin/env python3
"""HSE06 check of the splitting at the experimental cell, Pcmn and Pna2_1.   python3 make_hse.py   (stdlib only; skips a set that already has output)

Meshes are shifted so that every k-point is off the planes where symmetry forbids a splitting (ka or kb = 0 or 1/2):  m1 = 2x2x2 shifted (points at 1/4),  m2 = 4x2x4 shifted.
paw_pbeu_m1   PBE+U (Fe 6, Cu 8 eV) with the pseudopotentials used everywhere else in this project
nc_pbeu_m1    the same with PseudoDojo norm-conserving ones (nc-sr-04, standard): tests the change of pseudopotential
nc_pbe_m1     PBE, no U
nc_hse_m1     HSE06, no U: result and timing run.    nc_pbeu_m2, nc_hse_m2: denser mesh, only if the time allows
nc_pbeu_X_m1, nc_hse_X_m1   the same two runs with the atoms relaxed with PBE+U in the experimental cell: X = pna21, pcmnfix, p212121 (../qe_relax_split/{pna21_fix, pcmn_fix, p212121_fix})
nc_pbeu_polNN_m1, nc_hse_polNN_m1   relaxed Pcmn plus NN % of the polar distortion: only the part of (relaxed Pna2_1 - relaxed Pcmn) that breaks the inversion of Pcmn, so the energy is even in the amplitude
nc_pbeu_ortNN_m1, nc_hse_ortNN_m1   the same toward relaxed P2_1 2_1 2_1
nc_pbeu_peak, nc_hse_peak   measured Pcmn on a 2x2x2 mesh that contains (0.35, 0.35, 0), where PBE+U has its largest splitting (190 meV, line G-S). Written as a list, because QE only shifts a mesh by half a step
nc_pbeu_cu0_peak   as nc_pbeu_peak, with U on Fe only (6 eV): does U on Cu cause the difference from HSE06 in the highest valence band (finding F022)
nc_pbeu120_m1, nc_pbeu120_X_m1   as nc_pbeu_m1 and nc_pbeu_X_m1 (X = pcmnfix, pna21) with cutoffs of 120/480 instead of 90/360 Ry: convergence of the norm-conserving set (finding F032)
Norm-conserving because QE cannot reduce the exchange cutoff (ecutfock) with ultrasoft or PAW pseudopotentials (INPUT_PW 7.5).
"""
import json, pathlib, re, sys
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/"qe_relax_split"))
from crystal import *
PSP = {"Cu.paw.z_11.ld1.psl.v1.0.0-low.upf": "Cu", "Fe.pbe-spn-kjpaw_psl.0.2.1.UPF": "Fe", "s_pbe_v1.4.uspp.F.UPF": "S"}
MESH = {"m1": (2, 2, 2), "m2": (4, 2, 4), "peak": (2, 2, 2)}; PEAK = (.35, .35, 0)

RELAXED = {"pna21": "relaxed Pna2_1", "pcmnfix": "relaxed Pcmn", "p212121": "relaxed P2_1 2_1 2_1"}; FOLDER = {"pna21": "pna21_fix", "pcmnfix": "pcmn_fix", "p212121": "p212121_fix"}
def relaxed(k): return [(l, x) for l, x in json.loads((HERE.parent/"qe_relax_split"/FOLDER[k]/"relaxed.json").read_text())["atoms"]]
STEP = {"pol25": ("pna21", 0.25), "pol50": ("pna21", 0.50), "ort25": ("p212121", 0.25), "ort50": ("p212121", 0.50)}; RELAXED.update({k: "relaxed Pcmn plus %g of the %s distortion" % (x, "polar" if e == "pna21" else "P2_1 2_1 2_1") for k, (e, x) in STEP.items()})
def breaking(end):
    """Per atom, the part of the displacement from relaxed Pcmn to relaxed Pna2_1 or P2_1 2_1 2_1 that is the same for an atom and its inversion partner."""
    w = lambda x: x - round(x); a, b = relaxed("pcmnfix"), relaxed(end); assert [l for l, _ in a] == [l for l, _ in b]
    d = [[w(q - p) for p, q in zip(x, y)] for (_, x), (_, y) in zip(a, b)]
    inv = [next(j for j, (m, y) in enumerate(a) if m == l and all(abs(w(p + q)) < 1e-6 for p, q in zip(x, y))) for l, x in a]
    return a, [[(p + q)/2 for p, q in zip(d[i], d[inv[i]])] for i in range(len(a))], d
def atoms(rel):
    if rel not in STEP: return relaxed(rel)
    a, u, _ = breaking(STEP[rel][0]); return [(l, [(p + STEP[rel][1]*q) % 1 for p, q in zip(x, v)]) for (l, x), v in zip(a, u)]
def text(name, nc, func, mesh, rel=None):
    t = pw_input(name, "scf", EXP_CELL, atoms(rel) if rel else build(), MESH[mesh], "", 160 if nc else 150); t = re.sub(r"^! .*", f"! cubanite CuFe2S3, {name}, experimental cell, {RELAXED[rel] if rel else 'Pcmn'}. Written by qe_hse/make_hse.py", t, count=1)
    def sub(a, b):
        nonlocal t; assert a in t, a; t = t.replace(a, b)
    sub("%d %d %d 0 0 0" % MESH[mesh], "%d %d %d 1 1 1" % MESH[mesh]); sub("   tstress = .true.\n", ""); sub("   tprnfor = .true.\n", "")
    if mesh == "peak":
        i = t.index("K_POINTS automatic"); j = t.index("1 1 1", i) + 5; ks = [[c + d/2 for c, d in zip(PEAK, (a, b, e))] for a in (0, 1) for b in (0, 1) for e in (0, 1)]
        t = t[:i] + "K_POINTS crystal\n8\n" + "\n".join("  %.8f %.8f %.8f 1.0" % tuple(k) for k in ks) + t[j:]
    if nc:
        sub("ecutrho = 1080", "ecutrho = 360")
        for a, e in PSP.items(): sub(a, e + ".nc-sr-04_pbe_standard.upf")
    if func == "pbeu120": sub("ecutwfc = 90\n", "ecutwfc = 120\n"); sub("ecutrho = 360\n", "ecutrho = 480\n")
    if func == "pbeu_cu0": sub("U Cu-3d 7.05\n", "")
    elif not func.startswith("pbeu"): t = t[:t.index("HUBBARD")]
    if func == "hse":
        sub("   nspin = 2\n", "   nspin = 2\n   input_dft = 'hse'\n   ecutfock = 180\n   nqx1 = 2\n   nqx2 = 2\n   nqx3 = 2\n")
        sub("   conv_thr = 1.0d-9\n", "   conv_thr = 1.0d-7\n   adaptive_thr = .true.\n   conv_thr_init = 1.0d-5\n")
    return t
SETS = {"paw_pbeu_m1": (False, "pbeu", "m1"), "nc_pbeu_m1": (True, "pbeu", "m1"), "nc_pbe_m1": (True, "pbe", "m1"), "nc_hse_m1": (True, "hse", "m1"), "nc_pbeu_m2": (True, "pbeu", "m2"), "nc_hse_m2": (True, "hse", "m2"), "nc_pbeu_peak": (True, "pbeu", "peak"), "nc_hse_peak": (True, "hse", "peak"), "nc_pbeu_cu0_peak": (True, "pbeu_cu0", "peak"),
        **{f"nc_{f}_{k}_m1": (True, f, "m1", k) for k in RELAXED for f in ("pbeu", "hse")}}
SETS["nc_pbeu120_m1"] = (True, "pbeu120", "m1"); SETS.update({f"nc_pbeu120_{k}_m1": (True, "pbeu120", "m1", k) for k in ("pcmnfix", "pna21")})
if __name__ == "__main__":
    for n, a in SETS.items():
        d = HERE/n; d.mkdir(exist_ok=True)
        if list(d.glob("*.out")): print(n + ": has output, left as it is"); continue
        (d/"scf.in").write_text(text(n, *a)); print(n)
