"""How to read the character of the S1 and S2 transitions of trans-azobenzene from the ZINDO/S orbitals.

The MOs are built on a grid from the coefficients printed in 06-orbitals/trans.out (%output print[p_mos])
with Slater-type valence orbitals (H 1s zeta 1.2; C 2s2p 1.625; N 2s2p 1.95), so no cube files and no ORCA
run are needed. This is a qualitative picture for the shape and sign of the orbitals.
Each orbital is shown from above (onto the molecular plane) and edge-on (molecular plane = dashed line).
Run from the repository root: python scripts/plot_transitions.py  ->  06-orbitals/transitions.png
"""
import re
from math import factorial, pi, sqrt
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from skimage.measure import marching_cubes

R = Path(__file__).resolve().parents[1]
OUT = R / '06-orbitals/trans.out'
BOHR = 0.529177  # Å per bohr
ZETA = {'H': 1.2, 'C': 1.625, 'N': 1.95}
ISO = 0.03  # isovalue (a.u.), same as 06-orbitals/orbitals.png
POS, NEG = '#2a78d6', '#eb6834'
INK = '#1d2733'
plt.rcParams.update({'font.family': 'Inter', 'font.size': 10})

txt = OUT.read_text()

# geometry (Å)
block = txt.split('CARTESIAN COORDINATES (ANGSTROEM)')[1].split('\n\n')[0].split('\n')[2:]
el = [l.split()[0] for l in block if l.strip()]
xyz = np.array([[float(v) for v in l.split()[1:4]] for l in block if l.strip()])

# MO coefficients: rows "<i><El>   1s|1pz|1px|1py", columns in blocks of 6
mo_txt = txt.split('MOLECULAR ORBITALS (RHF, ROHF)')[1].split('\n\n\n')[0]
coef, labels = {}, []
for blk in re.split(r'\n\s+(?=(?:\d+\s+){5}\d+\s*\n)', mo_txt)[1:]:
    lines = blk.split('\n')
    idx = [int(v) for v in lines[0].split()]
    rows = [l for l in lines[4:] if re.match(r'\s*\d+[A-Z][a-z]?\s+\d[spd]', l)]
    if not labels:
        labels = [tuple(re.match(r'\s*(\d+)([A-Z][a-z]?)\s+(\d\w+)', l).groups()) for l in rows]
    for k, i in enumerate(idx):
        coef[i] = np.array([float(l.split()[2 + k]) for l in rows])
assert len(labels) == 66 and all(len(c) == 66 for c in coef.values())

# frame: X = long molecular axis, Y = in plane, Z = normal of the molecular plane (Å)
heavy = xyz[[e != 'H' for e in el]]
center = (xyz[0] + xyz[1]) / 2
_, _, vt = np.linalg.svd(heavy - heavy.mean(0))
rot = vt  # rows: long axis, second in-plane axis, normal
pos = (xyz - center) @ rot.T

# grid in the molecular frame
g = np.arange(-6.0, 6.0001, 0.16)
gz = np.arange(-3.2, 3.2001, 0.16)
X, Y, Z = np.meshgrid(g, g, gz, indexing='ij')
P = np.stack([X, Y, Z], -1)


def mo(i):
    psi = np.zeros(X.shape)
    for c, (iat, e, ao) in zip(coef[i], labels):
        if abs(c) < 1e-4:
            continue
        a = int(iat)
        # basis axes are the original x, y, z -> express them in the molecular frame
        d = (P - pos[a]) / BOHR  # bohr
        r = np.linalg.norm(d, axis=-1) + 1e-12
        z = ZETA[e]
        if e == 'H':
            f = z ** 1.5 / sqrt(pi) * np.exp(-z * r)
        else:
            rad = (2 * z) ** 2.5 / sqrt(factorial(4)) * r * np.exp(-z * r)
            if ao.endswith('s'):
                f = rad / sqrt(4 * pi)
            else:
                axis = rot[:, 'xyz'.index(ao[-1])]  # original Cartesian axis in the molecular frame
                f = rad * sqrt(3 / (4 * pi)) * (d @ axis) / r
        psi += c * f
    return psi


def bonds():
    out = []
    for i in range(len(el)):
        for j in range(i):
            if np.linalg.norm(pos[i] - pos[j]) < (1.2 if 'H' in (el[i], el[j]) else 1.6):
                out.append((i, j))
    return out


BONDS = bonds()


def draw(ax, psi, view):
    for level, color in [(ISO, POS), (-ISO, NEG)]:
        verts, faces, _, _ = marching_cubes(psi, level)
        verts = verts * 0.16 + np.array([g[0], g[0], gz[0]])
        ax.add_collection3d(Poly3DCollection(verts[faces], color=color, alpha=0.55, linewidth=0))
    for i, j in BONDS:
        ax.plot(*pos[[i, j]].T, color='0.3', lw=1.1)
    col = {'H': '0.8', 'C': '0.35', 'N': '#1f3fbf'}
    ax.scatter(*pos.T, c=[col[e] for e in el], s=[6 if e == 'H' else 16 for e in el], depthshade=False)
    if view == 'side':
        ax.plot([-5.4, 5.4], [0, 0], [0, 0], color=INK, lw=0.8, ls=(0, (4, 3)))
    ax.set(xlim=(-5.4, 5.4), ylim=(-5.4, 5.4), zlim=(-5.4, 5.4))
    ax.set_box_aspect((1, 1, 1), zoom=1.45)
    ax.set_proj_type('ortho')
    ax.view_init(elev=90, azim=-90) if view == 'top' else ax.view_init(elev=0, azim=-90)
    ax.set_axis_off()


orb = {k: mo(k) for k in (29, 33, 34)}
name = {29: 'n (MO 29)', 33: 'π (MO 33, HOMO)', 34: 'π* (MO 34, LUMO)'}
states = [('S$_1$', 29, 34, '2,42 eV', '0,000', '0,85', 'n → π*',
           'n leží v rovině, π* je k ní kolmý:\npřekryv a přechodový dipól = 0\n→ zakázaný, slabý pás'),
          ('S$_2$', 33, 34, '3,66 eV', '0,876', '0,96', 'π → π*',
           'oba orbitaly kolmé na rovinu,\ndelokalizované přes celou molekulu\n→ povolený, intenzivní pás')]

fig = plt.figure(figsize=(13.5, 8.6))
gs = fig.add_gridspec(3, 6, width_ratios=[1, 1, 0.32, 1, 1, 1.25], height_ratios=[0.95, 1, 1],
                      left=0.01, right=0.99, top=0.97, bottom=0.02, wspace=0.02, hspace=0.0)

# guide on top
guide = fig.add_subplot(gs[0, :])
guide.set_axis_off()
guide.text(0, 0.98, 'Jak z orbitalů určit charakter přechodu (trans-azobenzen, ZINDO/S)', fontsize=14,
           fontweight='bold', color=INK, va='top')
guide.text(0, 0.62,
           '1  Ve výstupu CIS najdi dominantní excitaci i → a a její váhu (S$_1$: 29 → 34, 0,85;  S$_2$: 33 → 34, 0,96).\n'
           '2  Urči typ obou orbitalů z pohledu z boku (rovina molekuly = čárkovaná čára):\n'
           '      n: laloky leží V rovině, soustředěné na dusících (volné páry)     π: laloky NAD a POD rovinou, rovina je uzlová\n'
           '      π*: jako π, navíc změna znaménka (uzel) mezi atomy N=N → antivazebný\n'
           '      (shora u π a π* vidíš jen horní lalok jedné barvy – znaménko se mění pod rovinou)\n'
           '3  Charakter přechodu = typ(i) → typ(a). Intenzitu napoví překryv: orbital v rovině × orbital kolmý na rovinu → f ≈ 0.',
           fontsize=10.2, color=INK, va='top', linespacing=1.45)

for r, (st, i, a, de, f, w, char, why) in enumerate(states, start=1):
    for c, (k, view) in enumerate([(i, 'top'), (i, 'side'), (a, 'top'), (a, 'side')]):
        ax = fig.add_subplot(gs[r, c if c < 2 else c + 1], projection='3d')
        draw(ax, orb[k], view)
        ax.text2D(0.5, 0.97, ('shora' if view == 'top' else 'z boku'), transform=ax.transAxes,
                  ha='center', va='top', fontsize=9, color='0.35')
        if view == 'top':
            ax.text2D(1.0, 1.06, name[k], transform=ax.transAxes, ha='center', va='bottom',
                      fontsize=11, fontweight='bold', color=INK)
    # arrow occupied -> virtual
    axa = fig.add_subplot(gs[r, 2])
    axa.set_axis_off()
    axa.add_patch(FancyArrowPatch((0.05, 0.5), (0.95, 0.5), arrowstyle='-|>', mutation_scale=22,
                                  color=INK, lw=2, transform=axa.transAxes))
    axa.text(0.5, 0.58, f'váha {w}', ha='center', fontsize=9.5, color=INK, transform=axa.transAxes)
    # verdict
    axt = fig.add_subplot(gs[r, 5])
    axt.set_axis_off()
    axt.text(0.04, 0.78, f'{st} = {char}', fontsize=17, fontweight='bold', color=INK, transform=axt.transAxes)
    axt.text(0.04, 0.63, f'ΔE = {de},  f = {f}', fontsize=11, color=INK, transform=axt.transAxes)
    axt.text(0.04, 0.52, why, fontsize=10, color=INK, va='top', linespacing=1.4, transform=axt.transAxes)

fig.text(0.99, 0.005, 'Izoplocha ±0,03 a.u. (modrá +, oranžová −); orbitaly z koeficientů ZINDO/S a Slaterových funkcí, '
         'kvalitativní obrázek.', ha='right', fontsize=8, color='0.35')
fig.savefig(R / '06-orbitals/transitions.png', dpi=200)
print('ok')
