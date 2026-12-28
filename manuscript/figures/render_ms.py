#!/usr/bin/env python3
"""OVITO renders for the manuscript (needs OVITO):
  python render_ms.py <order|pna21|p212121>
order: experimental cell, moments along a.  pna21, p212121: relaxed structure at the experimental cell; one black arrow per Fe pair = shift of the pair against its two bridging S,
taken from the part of the displacement from relaxed Pcmn that breaks the inversion symmetry, times SCALE (pair_shift).
Writes r_<scene>.png (transparent) and r_<scene>.json (position in Angstrom -> pixel)."""
import sys, json, pathlib, itertools, numpy as np
from ovito.data import DataCollection, ParticleType
from ovito.pipeline import Pipeline, StaticSource
from ovito.vis import Viewport, TachyonRenderer, VectorVis
H = pathlib.Path(__file__).resolve().parent; R = H.parent.parent/"qe_relax_split"; scene = sys.argv[1]; SCALE = 24
rgb = lambda h: tuple(int(h[i:i+2], 16)/255 for i in (1, 3, 5)); COL = {"Fe1": "#d95f02", "Fe2": "#5b54a6", "Cu": "#b8a58a", "S": "#e3cf6a"}
def load(n):
    j = json.loads((R/n/"relaxed.json").read_text()); return np.array(j["cell"], float), [a[0] for a in j["atoms"]], np.array([a[1] for a in j["atoms"]], float)
if scene == "order":
    t = (H.parent.parent/"qe_split_test/fe6cu8/scf.in").read_text().split("ATOMIC_POSITIONS crystal\n")[1].split("K_POINTS")[0].split("\n"); rows = [l.split() for l in t if l.strip()]
    L, lab, X = np.array([6.46, 11.10, 6.22]), [r[0] for r in rows], np.array([r[1:4] for r in rows], float); U = np.zeros_like(X)
else:
    L, l0, X0 = load("pcmn_fix"); L, lab, X = load(scene + "_fix"); assert l0 == lab
def pair_shift():
    w = lambda d: d - np.round(d); U = w(X - X0)*L; inv = [int(np.argmin(np.linalg.norm(w(-X0[i] - X0)*L, axis=1))) for i in range(24)]; odd = (U + U[inv])/2; out, seen = [], set()      # an inversion-odd shift is equal on inversion partners
    fe = [i for i in range(24) if lab[i][0] == "F"]; su = [i for i in range(24) if lab[i] == "S"]
    for i in fe:
        if i in seen: continue
        j = min((k for k in fe if k != i), key=lambda k: np.linalg.norm(w(X0[k] - X0[i])*L)); seen |= {i, j}; c = X0[i] + w(X0[j] - X0[i])/2; b = sorted(su, key=lambda k: np.linalg.norm(w(X0[k] - c)*L))[:2]
        out.append((c, (odd[i] + odd[j] - odd[b[0]] - odd[b[1]])/2, lab[i]))
    return out
win = np.array([(-.2501, .7499)]*3) if scene == "order" else np.array([(-.12, 1.12), (-.12, 1.12), (-.25, .75)]); P, T, V = [], [], []
def put(i, s): P.append((X[i] % 1 + s)*L); T.append(lab[i]); V.append([1.15*{"Fe1": 1, "Fe2": -1}.get(lab[i], 0)*2, 0, 0] if scene == "order" else [0, 0, 0])
for i in range(24):
    for s in itertools.product((-1, 0, 1), repeat=3):
        q = X[i] % 1 + s
        if np.all(q > win[:, 0]) and np.all(q < win[:, 1]): put(i, np.array(s))
if scene != "order":
    for c, v, l in pair_shift():
        print(l, "pair at", np.round(c % 1, 2), "shift", np.round(v, 3), "size %.3f A" % np.linalg.norm(v))
        for s in itertools.product((-1, 0, 1), repeat=2):
            q = c % 1; q[2] = 0; q = q + np.array([*s, 0])
            if np.all(q[:2] > -.05) and np.all(q[:2] < 1.05): P.append(q*L + [0, 0, -6]); T.append("x"); V.append([v[0]*SCALE, v[1]*SCALE, 0])      # drawn in front of the atoms; the camera looks along +c
P, V = np.array(P), np.array(V); data = DataCollection(); data.create_cell(np.c_[np.diag(L), win[:, 0]*L if scene == "order" else np.zeros(3)], pbc=(False,)*3); data.cell_.vis.line_width = .05; data.cell_.vis.rendering_color = rgb("#8a8f86")
p = data.create_particles(count=len(P)); p.create_property("Position", data=P); p.create_property("Color", data=[rgb(COL.get(t, "#1c2433")) for t in T]); p.create_property("Radius", data=[{"F": .42, "C": .30, "S": .26, "x": .01}[t[0]] for t in T])
for name, sel, c in (("a1", "Fe1", "#9c4300"), ("a2", "Fe2", "#38327a"), ("a3", "rest", "#1c2433")):
    v = np.where(np.array([(t == sel) if sel != "rest" else t == "x" for t in T])[:, None], V, 0.); pr = p.create_property(name, data=v)
    if scene != "order": pr[...] = v
    pr.vis = VectorVis(alignment=VectorVis.Alignment.Center if scene == "order" else VectorVis.Alignment.Center, width=.17 if scene == "order" else .2, color=rgb(c), shading=VectorVis.Shading.Normal)
D = np.linalg.norm(P[:, None] - P[None], axis=2); top, col, wid = [], [], []
for i, j in zip(*np.where(np.triu(D < 2.95, 1))):
    if "x" in (T[i], T[j]): continue
    a, b = T[i], T[j]; pair = a == b and a[0] == "F"
    if pair or ((a == "S") != (b == "S") and D[i, j] < 2.6): top.append((i, j)); col.append(rgb(COL[a] if pair else "#b9bcb2")); wid.append(.30 if pair else .12)
bd = data.particles_.create_bonds(count=len(top)); bd.create_property("Topology", data=top); bd.create_property("Color", data=col); bd.create_property("Width", data=wid)
pipe = Pipeline(source=StaticSource(data=data)); pipe.add_to_scene(); d = np.array((.30, -.24, 1.) if scene == "order" else (0, 0, 1.)); d /= np.linalg.norm(d); up = np.array((1., 0, 0)); half, size = (4.75, (2000, 1340)) if scene == "order" else (4.55, (1950, 1240))
c = win.mean(1)*L if scene == "order" else L/2; vp = Viewport(type=Viewport.Type.Ortho, camera_dir=tuple(d), camera_pos=tuple(c - 80*d), fov=half); vp.camera_up = tuple(up)
vp.render_image(size=size, filename=str(H/f"r_{scene}.png"), background=(1, 1, 1), alpha=True, renderer=TachyonRenderer(ambient_occlusion=True, ambient_occlusion_brightness=.85, ambient_occlusion_samples=12, antialiasing_samples=7, shadows=False, direct_light_intensity=.95))
r = np.cross(d, up); r /= np.linalg.norm(r); u = np.cross(r, d); json.dump(dict(center=c.tolist(), right=r.tolist(), up=u.tolist(), px_per_A=size[1]/2/half, size=size), open(H/f"r_{scene}.json", "w")); print(scene, len(P), "atoms shown,", len(top), "bonds")
