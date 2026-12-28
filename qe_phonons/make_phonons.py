#!/usr/bin/env python3
"""Inputs for the Gamma-point phonons at the experimental cell (finite displacements).   python make_phonons.py   (needs phonopy)

<name>/eq.in     the relaxed structure of ../qe_relax_split/<name>, same settings as its relaxation (4x2x4 k-points) but conv_thr 1e-10
<name>/dNNN.in   the same with one atom moved by STEP; starts from the density of eq (run.sh puts it in place)
<name>/disp.json which atom moved and how. Both signs are run, so residual forces and cubic terms cancel.

phonopy sees Fe1 and Fe2 as the same species: without spin-orbit coupling the forces keep the full space group, because reversing all spins changes no force.
"""
import json, pathlib, sys, warnings
import numpy as np
from phonopy import Phonopy
from phonopy.structure.atoms import PhonopyAtoms
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent/"qe_relax_split"))
from crystal import pw_input
STEP = .015                                                  # angstrom

def load(name):
    j = json.loads((HERE.parent/"qe_relax_split"/name/"relaxed.json").read_text()); return j["cell"], [(l, x) for l, x in j["atoms"]]
def phonon(cell, atoms):
    c = PhonopyAtoms(symbols=[l[:2] if l.startswith("Fe") else l for l, _ in atoms], cell=np.diag(cell), scaled_positions=[x for _, x in atoms])
    return Phonopy(c, supercell_matrix=np.eye(3, dtype=int), primitive_matrix="P", symprec=1e-4)
def text(name, atoms, cell, file):
    t = pw_input(name, "scf", cell, atoms, (4, 2, 4), "Gamma phonons, written by qe_phonons/make_phonons.py.", 134)
    for a, b in (("conv_thr = 1.0d-9", "conv_thr = 1.0d-10"),) + ((("   mixing_beta = 0.3\n", "   mixing_beta = 0.3\n   startingpot = 'file'\n"),) if file else ()):
        assert t.count(a) == 1; t = t.replace(a, b)
    return t

if __name__ == "__main__":
    for name in ("pna21_fix", "pcmn_fix", "p212121_fix"):
        d = HERE/name; d.mkdir(exist_ok=True)
        if list(d.glob("*.out")): print(name + ": has output, left as it is"); continue
        cell, atoms = load(name); p = phonon(cell, atoms); p.generate_displacements(distance=STEP, is_plusminus=True, is_diagonal=False)
        assert np.allclose(p.supercell.scaled_positions, np.array([x for _, x in atoms]) % 1, atol=1e-9) or np.allclose((p.supercell.scaled_positions - np.array([x for _, x in atoms]) + .5) % 1, .5, atol=1e-9), "atom order changed"
        (d/"eq.in").write_text(text(name, atoms, cell, False)); fa = p.dataset["first_atoms"]
        for i, a in enumerate(fa, 1):
            new = [(l, list(x)) for l, x in atoms]; k = int(a["number"]); new[k] = (new[k][0], [v + u/c for v, u, c in zip(new[k][1], a["displacement"], cell)])
            (d/("d%03d.in" % i)).write_text(text(name, new, cell, True))
        (d/"disp.json").write_text(json.dumps([{"file": "d%03d" % (i + 1), "number": int(a["number"]), "displacement": [float(v) for v in a["displacement"]]} for i, a in enumerate(fa)], indent=1))
        print(name, len(p.symmetry.symmetry_operations["rotations"]), "operations,", len(fa), "displacements of atoms", sorted({int(a["number"]) + 1 for a in fa}))
