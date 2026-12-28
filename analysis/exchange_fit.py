#!/usr/bin/env python3
"""Do pair exchange constants describe the six magnetic orders?   python analysis/exchange_fit.py
E = E0 - sum_d J_d * sum_pairs(d) s_i s_j, unit spins, meV; J < 0 is antiferromagnetic. Energies: qe_checks/o_*/scf.out, UCR, meV per formula unit above A (4 per cell)."""
import contextlib, io, itertools, sys, pathlib, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
with contextlib.redirect_stdout(io.StringIO()): from exchange_from_orders import read, P, sh, ds
E = dict(o_A=0.0, o_C=123.38, o_AFD=247.78, o_D=317.53, o_B=402.06, o_FM=285.7)      # o_B +-1 (not converged), o_FM about +-10 (not converged)
S = {}
for o in E:
    _, Q, q = read(o); S[o] = np.array([q[int(np.argmin([np.linalg.norm((x - p + .5) % 1 - .5) for x in Q]))] for p in P])
S["o_FM"] = np.ones(8)                                                                # labels Fe1, Fe2 both start up
cnt = {o: {d: sum(S[o][i]*S[o][j] for i, j in sh[d])/2 for d in ds} for o in E}
near = [d for d in ds if d < 4.1]; far = [d for d in ds if d < 6.3]
print("counts per cell"); print("       ", [float(d) for d in far]); [print(f"{o:6s}", [int(cnt[o][d]) for d in far], E[o]) for o in E]
def fit(orders, shells):
    M = np.array([[-cnt[o][d] for d in shells] + [1] for o in orders]); b = np.array([4*E[o] for o in orders]); r = np.linalg.matrix_rank(M); x = np.linalg.lstsq(M, b, rcond=None)[0]; return x, r, (M@x - b)/4
x, r, _ = fit([o for o in E if o != "o_FM"], near); print("\nfive orders without FM, rank", r, "of 5:", {float(d): round(float(v), 1) for d, v in zip(near, x)})
print("   predicts FM at %.0f meV per formula unit; calculated %.0f" % ((x[-1] - sum(v*cnt["o_FM"][d] for d, v in zip(near, x)))/4, E["o_FM"]))
kT = -sum(v*cnt["o_A"][d]*2/8 for d, v in zip(near, x))*-1/3; print("   mean-field T_N, unit classical spins: %.0f K" % (kT/0.08617))
x, r, res = fit(list(E), near); print("all six, rank", r, {float(d): round(float(v), 1) for d, v in zip(near, x)}, "misfit meV/f.u.", dict(zip(E, np.round(res, 0))))
for o in ("o_B",): 
    x, r, _ = fit([q for q in E if q != o], near); print(f"five orders without {o}, rank {r}:", {float(d): round(float(v), 1) for d, v in zip(near, x)}, "predicts it at %.0f, calculated %.0f" % ((x[-1] - sum(v*cnt[o][d] for d, v in zip(near, x)))/4, E[o]))
