#!/usr/bin/env python3
"""OVITO renders of cubanite. Run (needs OVITO):
  python render_ovito.py <cover|order|mirror> [--draft] [--mag mag.npy]
mag.npy: spin density rho_up - rho_down (e/bohr^3) on the FFT grid, from spin_density.py and the scf charge-density.dat. mirror.png uses data/mag_fe6cu8.npy (qe_checks/c_k868); cover.png used fe45cu8.
Writes <scene>.png (transparent) and <scene>.json: how to turn a position in Angstrom into a pixel. Positions: experimental cell, as in make_inputs.py.
"""
import sys, json, itertools, pathlib, numpy as np
from ovito.data import DataCollection, VoxelGrid, SimulationCell
from ovito.pipeline import Pipeline, StaticSource
from ovito.modifiers import CreateIsosurfaceModifier
from ovito.vis import Viewport, TachyonRenderer, VectorVis
HERE = pathlib.Path(__file__).resolve().parent; scene = sys.argv[1]; draft = "--draft" in sys.argv
rgb = lambda h: tuple(int(h[i:i+2], 16)/255 for i in (1, 3, 5))
L = np.array([6.46, 11.10, 6.22]); ISO = 0.02          # Angstrom; e/bohr^3
UP, DN = ("#e76624", "#9887ef") if scene == "cover" else ("#d95f02", "#5b54a6"); CU, S = "#b8a58a", "#e3cf6a"
FE = {(.4148, .4129, .6366): 1, (.5852, .5871, .3634): 1, (.0852, .0871, .1366): 1, (.9148, .9129, .8634): 1, (.9148, .5871, .8634): -1, (.0852, .4129, .1366): -1, (.5852, .9129, .3634): -1, (.4148, .0871, .6366): -1}
CUS = [(.5836, .25, .1227), (.4164, .75, .8773), (.9164, .25, .6227), (.0836, .75, .3773)]
SS = [(.5857, .25, .7577), (.4143, .75, .2423), (.9143, .25, .2577), (.0857, .75, .7423), (.4116, .4154, .267), (.5884, .5846, .733), (.0884, .0846, .767), (.9116, .9154, .233), (.9116, .5846, .233), (.0884, .4154, .767), (.5884, .9154, .733), (.4116, .0846, .267)]
# window in cell units, camera direction, up, half height (A), pixels
CFG = {"cover": ([(-.3, 1.3), (-.3, 1.3), (-.25, .75)], (-.55, .42, .72), (0, 0, 1), 8.6, (1440, 1620)),
       "order": ([(-.2501, .7499)]*3, (-1, .32, -.24), (0, 0, 1), 5.6, (1800, 1300)),
       "mirror": ([(-.2, 1.2), (-.2, 1.2), (-.25, .75)], (0, 0, 1), (1, 0, 0), 5.35, (1920, 1200))}
win, d, up, half, size = CFG[scene]; win = np.array(win); d = np.array(d, float); d /= np.linalg.norm(d)
P, T, SP = [], [], []
def add(lst, typ, sp=0):
    for q in lst:
        for s in itertools.product((-1, 0, 1), repeat=3):
            p = np.array(q) + s
            if np.all(p >= win[:, 0]) and np.all(p < win[:, 1]): P.append(p*L); T.append(typ); SP.append(sp)
for q, s in FE.items(): add([q], 1 if s > 0 else 2, s)
add(CUS, 3); nfe = sum(t < 3 for t in T)
if scene == "order": add(SS, 4)
else:                                                   # only the S atoms bonded to an Fe that is shown
    fe = np.array(P)[np.array(T) < 3]
    for q in SS:
        for s in itertools.product((-2, -1, 0, 1, 2), repeat=3):
            p = (np.array(q) + s)*L
            if np.linalg.norm(fe - p, axis=1).min() < 2.5: P.append(p); T.append(4); SP.append(0)
P, T, SP = np.array(P), np.array(T), np.array(SP)
data = DataCollection(); lo, hi = win[:, 0]*L, win[:, 1]*L
data.create_cell(np.c_[np.diag(hi - lo), lo], pbc=(False,)*3); data.cell_.vis.enabled = scene == "order"; data.cell_.vis.line_width = .05; data.cell_.vis.rendering_color = rgb("#8a8f86")
p = data.create_particles(count=len(P)); p.create_property("Position", data=P)
rad = {1: .42, 2: .42, 3: .26, 4: .24} if scene == "order" else {1: .2, 2: .2, 3: .2, 4: .17}
p.create_property("Color", data=[rgb({1: UP, 2: DN, 3: CU, 4: S}[t]) for t in T]); p.create_property("Radius", data=[rad[t] for t in T])
tp = p.create_property("Particle Type", data=T)
for i, n in ((1, "Fu"), (2, "Fd"), (3, "Cu"), (4, "S")): tp.types.append(__import__("ovito").data.ParticleType(id=i, name=n, color=rgb({1: UP, 2: DN, 3: CU, 4: S}[i]), radius=rad[i]))
if scene == "order":
    for s, name, c in ((1, "Spin up", "#9c4300"), (-1, "Spin down", "#38327a")):
        v = np.zeros((len(P), 3)); v[SP == s] = [0, 0, 2.3*s]; pr = p.create_property(name, data=v); pr.vis = VectorVis(alignment=VectorVis.Alignment.Center, width=.15, color=rgb(c), shading=VectorVis.Shading.Normal)
else:
    m = np.load(sys.argv[sys.argv.index("--mag") + 1])[::2, ::2, ::2]; n = np.array(m.shape); k0 = np.round((win[:, 0] - 1.3/L)*n).astype(int); k1 = np.round((win[:, 1] + 1.3/L)*n).astype(int)
    sub = m[np.ix_(*[np.arange(a, b) % N for a, b, N in zip(k0, k1, n)])]; org = k0/n*L
    ax = [(a + np.arange(b - a))/N*l for a, b, N, l in zip(k0, k1, n, L)]; near = np.zeros(sub.shape, bool)      # keep only the density around the Fe atoms shown, so no surface is cut at the edge
    for q in P[T < 3]: near |= sum((x - c).reshape([-1 if i == j else 1 for j in range(3)])**2 for i, (x, c) in enumerate(zip(ax, q))) < 1.45**2
    print("largest |spin density| outside the kept spheres and inside the window: %.4f e/bohr^3" % abs(sub[~near & (sum(np.meshgrid(*[((x >= a*l) & (x < b*l)).astype(int) for x, (a, b), l in zip(ax, win, L)], indexing="ij")) == 3)]).max()); sub = np.where(near, sub, 0); ext = (k1 - k0)/n*L
    g = VoxelGrid(identifier="spin", shape=sub.shape, domain=SimulationCell(pbc=(False,)*3)); g.domain_[:, :3] = np.diag(ext); g.domain_[:, 3] = org
    for name, sign in (("up", 1), ("down", -1)): g.create_property(name, data=sign*sub.ravel(order="F").astype(np.float64))
    g.vis.enabled = False if g.vis else None; data.objects.append(g)
D = np.linalg.norm(P[:, None] - P[None], axis=2); top, col, wid = [], [], []
for i, j in zip(*np.where(np.triu(D < 2.9, 1))):
    a, b = sorted((T[i], T[j])); pair = a == b and a < 3
    if pair or (a < 4 and b == 4 and D[i, j] < 2.5): top.append((i, j)); col.append(rgb({1: UP, 2: DN}[a] if pair else "#b9bcb2")); wid.append((.34 if scene == "order" else .26) if pair else .12)
bd = data.particles_.create_bonds(count=len(top)); bd.create_property("Topology", data=top); bd.create_property("Color", data=col); bd.create_property("Width", data=wid)
pipe = Pipeline(source=StaticSource(data=data))
if scene != "order":
    for name, c in (("up", UP), ("down", DN)):
        iso = CreateIsosurfaceModifier(operate_on="voxels:spin", property=name, isolevel=ISO); iso.vis.surface_color = rgb(c); iso.vis.surface_transparency = 0 if draft or scene == "cover" else .25; iso.vis.show_cap = False; pipe.modifiers.append(iso)
pipe.add_to_scene(); ctr = (lo + hi)/2
if scene == "cover": r0 = np.cross(d, np.array(up, float)); ctr = ctr - 1.35*r0/np.linalg.norm(r0)      # so that no lobe is cut on the text side
vp = Viewport(type=Viewport.Type.Ortho, camera_dir=tuple(d), camera_pos=tuple(ctr - 80*d), fov=half); vp.camera_up = tuple(map(float, up))
r = TachyonRenderer(ambient_occlusion=not draft, ambient_occlusion_brightness=.85, ambient_occlusion_samples=14, antialiasing_samples=4 if draft else 9, shadows=False, direct_light_intensity=.95)
if draft: size = tuple(x//2 for x in size)
vp.render_image(size=size, filename=str(HERE/f"{scene}.png"), background=(1, 1, 1), alpha=True, renderer=r)
right = np.cross(d, np.array(up, float)); right /= np.linalg.norm(right); u = np.cross(right, d)
json.dump(dict(center=ctr.tolist(), right=right.tolist(), up=u.tolist(), px_per_A=size[1]/2/half, size=size, fe=[[*map(float, x), int(s)] for x, s in zip(P[T < 3], SP[T < 3])]), open(HERE/f"{scene}.json", "w"))
print(scene, "atoms: Fe up", int((SP > 0).sum()), "Fe down", int((SP < 0).sum()), "Cu", int((T == 3).sum()), "S", int((T == 4).sum()))
