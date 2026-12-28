#!/usr/bin/env python3
"""Verdict of the splitting test from the bands XML. Run in this folder: python3 analyse.py u0 fe45cu8 fe6cu8   (stdlib only)

Splitting = |E_up(n,k) - E_down(n,k)|, bands sorted by energy at each k, counted within WINDOW eV of the band edges.
KILL if no test segment exceeds LIMIT. Control segments and the net moment must stay near zero, or the run itself is wrong (pw.x does not enforce the compensation).
"""
import sys, re, pathlib, xml.etree.ElementTree as ET
HA, WINDOW, LIMIT, NOISE, NET, SAME = 27.211386, 1.0, 10.0, 2.0, 0.05, 20.0      # eV, eV, meV, meV, muB per cell, meV
HERE = pathlib.Path(__file__).resolve().parent

def read(xml):
    """per k-point: (up energies, down energies) in eV; number of electrons; total magnetization"""
    b = ET.parse(xml).getroot().find("output/band_structure"); assert b.findtext("lsda").strip() == "true", "not a spin-polarised run"
    nel = float(b.findtext("nelec")); ks = []
    for e in b.findall("ks_energies"):
        v = [float(x)*HA for x in e.findtext("eigenvalues").split()]; n = len(v)//2; ks.append((sorted(v[:n]), sorted(v[n:])))
    return ks, nel

def printed(out):
    """{(spin, k)}: energies printed in a verbosity='high' output, k in units of 2 pi/a"""
    t = out[out.rfind("End of"):]; parts = re.split(r"-+ SPIN (UP|DOWN) -+", t); r = {}
    for s, body in zip(parts[1::2], parts[2::2]):
        for m in re.finditer(r"k =\s*(-?\d\.\d{4})\s*(-?\d\.\d{4})\s*(-?\d\.\d{4}).*?\n\s*\n(.*?)(?:\n\s*\n|\Z)", body, re.S):
            r[s, tuple(abs(float(m[i])) for i in (1, 2)) + (abs(float(m[3])),) + (float(m[1])*float(m[2]) < 0,)] = [float(x) for x in re.findall(r"-?\d+\.\d{4}", m[4])]
    return r

def mesh(out, nel, net):
    """the same verdict from the scf k-points alone: control = ka or kb equal to 0 or 1/2, test = all others"""
    e = printed(out); ks = {k for _, k in e}; half = lambda x: min(x % .5, .5 - x % .5) < 2e-3; seg, pts = [], []
    for k in sorted(ks): seg.append(("k", "", "control" if half(k[0]) or half(k[1]*11.10/6.46) else "test")); pts.append((e["UP", k], e["DOWN", k]))
    rows, gap, v = verdict(pts, nel, seg, 1, net); return sum(s[2] == "test" for s in seg), len(seg), gap, v

def verdict(ks, nel, segments, npts, net=0.0):
    nocc = round(nel/2); assert len(ks) == len(segments)*npts, f"{len(ks)} k-points, expected {len(segments)*npts}"
    vbm = max(max(u[nocc-1], d[nocc-1]) for u, d in ks); cbm = min(min(u[nocc], d[nocc]) for u, d in ks); rows = []; lo, hi = min(vbm, cbm) - WINDOW, max(vbm, cbm) + WINDOW      # min/max: in a metal cbm lies below vbm
    for i, (a, b, kind) in enumerate(segments):
        best = (0.0, None, None)
        for j, (u, d) in enumerate(ks[i*npts:(i+1)*npts]):
            for n, (x, y) in enumerate(zip(u, d)):
                if lo <= (x + y)/2 <= hi and abs(x - y)*1000 > best[0]: best = (abs(x - y)*1000, j/max(npts - 1, 1), n + 1)
        rows.append((a, b, kind, *best))
    ctrl = max((r[3] for r in rows if r[2] == "control"), default=0.0); test = max((r[3] for r in rows if r[2] == "test"), default=0.0)
    v = f"INVALID: net moment {net:.2f} muB; the run left the antiferromagnetic state" if abs(net) > NET else f"INVALID: control segments split by {ctrl:.1f} meV; check the spin order and convergence" if ctrl > NOISE else f"KILL: largest splitting {test:.1f} meV" if test < LIMIT else f"PASS: largest splitting {test:.0f} meV"
    return rows, cbm - vbm, v

def main(names):
    from kpath import SEGMENTS, NSEG
    for name in names:
        d = HERE/name; print(f"\n== {name}")
        out = (d/"scf.out").read_text(errors="ignore") if (d/"scf.out").exists() else ""
        ok = "convergence has been achieved" in out; m = re.findall(r"(total|absolute) magnetization\s*=\s*(-?[\d.]+)", out)[-2:]
        print(f"  scf converged: {ok}; " + ", ".join(f"{a} magnetization {b} muB" for a, b in m) + "  (expected: total 0, absolute about 25 to 32)")
        net = next((float(b) for a, b in m if a == "total"), 0.0)
        if ok: nt, n, gap, v = mesh(out, float(re.search(r"number of electrons\s*=\s*([\d.]+)", out)[1]), net); print(f"  scf k-points ({nt} test, {n - nt} control): gap {gap:.2f} eV, {v}")
        if not (d/"bands.xml").exists(): print("  no bands.xml yet"); continue
        bout = (d/"bands.out").read_text(errors="ignore"); e, f = printed(out), printed(bout); common = set(e) & set(f)
        off = max((abs(x - y)*1000 for k in common for x, y in zip(e[k][:122], f[k][:122])), default=float("inf")); print(f"  bands against scf at {len(common)} shared points: {off:.1f} meV")
        if "Cannot read rho" in bout or off > SAME: print("  NO VERDICT from the bands: they were not computed with the scf density"); continue
        ks, nel = read(d/"bands.xml"); rows, gap, v = verdict(ks, nel, SEGMENTS, NSEG + 1, net)
        for a, b, kind, s, x, n in rows: print(f"  {a}-{b:2s} {kind:8s} {s:8.2f} meV" + (f"  at {x:.2f} of the way, band {n}" if n else ""))
        print(f"  gap on this path {gap:.2f} eV" + ("  (no gap: the window is approximate)" if gap <= 0 else "")); print("  " + (v if ok else "NO VERDICT: scf not converged"))

if __name__ == "__main__": main(sys.argv[1:] or ["u0", "fe45cu8", "fe6cu8"])
