from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from plot_style import GREEN, ROSE, WIDTH, save
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from skimage.measure import marching_cubes

D = f'{Path(__file__).resolve().parents[1]}/06-orbitals/'  # cube files and output
BOHR = 0.529177  # bohr -> Å
ISO = 0.03  # isosurface value


def read_cube(path):
    # Gaussian cube: atoms (Å), values on the grid, grid origin and step vectors (Å)
    lines = open(path).read().split('\n')
    p = lines[2].split()
    nat, origin = int(p[0]), np.array([float(v) for v in p[1:4]])  # nat < 0 means an extra MO line follows
    axes = [lines[3 + i].split() for i in range(3)]
    n = [int(a[0]) for a in axes]  # grid points per axis
    step = np.array([[float(v) for v in a[1:4]] for a in axes])
    atoms = [lines[6 + i].split() for i in range(abs(nat))]
    z = [int(a[0]) for a in atoms]  # atomic numbers
    xyz = np.array([[float(v) for v in a[2:5]] for a in atoms]) * BOHR
    start = 6 + abs(nat) + (1 if nat < 0 else 0)  # first line with grid values
    vals = np.array(' '.join(lines[start:]).split(), float).reshape(n)
    return z, xyz, vals, origin * BOHR, step * BOHR


def frame(xyz):
    # x along N=N, z along the normal of the C2-N0=N1 plane
    ex = xyz[1] - xyz[0]
    ex /= np.linalg.norm(ex)
    ez = np.cross(xyz[2] - xyz[0], xyz[1] - xyz[0])  # N0->C2 and N1->C13 are antiparallel in trans
    ez -= (ez @ ex) * ex  # make z orthogonal to x
    ez /= np.linalg.norm(ez)
    return np.array([ex, np.cross(ez, ex), ez]), (xyz[0] + xyz[1]) / 2  # rotation rows, centre of N=N


def draw(ax, iso, mo):
    # one panel: +/- isosurfaces of one MO with the molecule
    z, xyz, vals, origin, step = read_cube(f'{D}{iso}_mo{mo}.cube')
    rot, center = frame(xyz)
    tr = lambda p: (p - center) @ rot.T  # to the molecular frame
    for level, color in [(ISO, GREEN), (-ISO, ROSE)]:
        verts, faces, _, _ = marching_cubes(vals, level)  # vertices in grid-index units
        verts = tr(origin + verts @ step)
        ax.add_collection3d(Poly3DCollection(verts[faces], color=color, alpha=0.55, linewidth=0, rasterized=True))  # raster keeps the PDF small
    pos = tr(xyz)
    for i in range(len(z)):
        for j in range(i):
            # bond if shorter than 1.2 Å (with H) or 1.6 Å (heavy atoms)
            if np.linalg.norm(pos[i] - pos[j]) < (1.2 if 1 in (z[i], z[j]) else 1.6):
                ax.plot(*pos[[i, j]].T, color='0.3', lw=1.2)
    colors = {1: '0.85', 6: '0.35', 7: '#1f3fbf'}  # H, C, N
    ax.scatter(*pos.T, c=[colors[k] for k in z], s=[8 if k == 1 else 18 for k in z], depthshade=False)
    r = np.abs(pos).max() + 0.5  # same range on all axes
    ax.set(xlim=(-r, r), ylim=(-r, r), zlim=(-r, r))
    ax.set_box_aspect((1, 1, 1), zoom=1.35)  # whole molecule inside the panel
    ax.set_proj_type('ortho')
    ax.view_init(elev=25, azim=-15)
    ax.set_axis_off()
    ax.text2D(0.02, 0.92, f'{iso.split("_")[0]}, MO {mo}', transform=ax.transAxes)


# rows: MOs 29 (n), 33 (HOMO), 34 (LUMO); columns: trans, cis minimum
fig = plt.figure(figsize=(0.75 * WIDTH, 0.75 * WIDTH * 10 / 9))  # 0.75 of text width, as in the report
for row, mo in enumerate([29, 33, 34]):
    for col, iso in enumerate(['trans', 'cis_min']):
        draw(fig.add_subplot(3, 2, 2 * row + col + 1, projection='3d'), iso, mo)
fig.subplots_adjust(left=0, right=1, bottom=0, top=1, wspace=0, hspace=0)
save(fig, f'{D}orbitals')
