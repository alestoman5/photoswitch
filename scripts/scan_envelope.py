import glob
import re
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from plot_style import GREEN, ROSE, GREEN_FILL, PINK_FILL, WIDTH, save

SCAN = f'{Path(__file__).resolve().parents[1]}/03-scan/'  # scan directory, repo-relative
EH = 2625.4996  # Eh -> kJ/mol
BS = f'{Path(__file__).resolve().parents[1]}/07-ts/torsion_bs_scan/'  # BS single points on torsion envelope


def read_allxyz(name):
    # all frames of an ORCA relaxed scan: list of (energy, atom rows)
    frames = []
    for block in open(f'{SCAN}{name}/{name}.allxyz').read().split('>'):  # frames are separated by '>'
        lines = block.strip().split('\n')
        n = int(lines[0])  # number of atoms
        e = float(lines[1].split()[-1])  # energy is the last word of the comment line
        atoms = [l.split() for l in lines[2:2 + n]]
        frames.append((e, atoms))
    return frames


def xyz(atoms):
    # coordinates as an (n, 3) array
    return np.array([[float(v) for v in a[1:4]] for a in atoms])


def angle(x, a, b, c):
    # bond angle a-b-c in degrees
    u, v = x[a] - x[b], x[c] - x[b]
    return np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))


def dihedral(x, a, b, c, d):
    # dihedral a-b-c-d in degrees (-180, 180]
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1  # projections perpendicular to the central bond
    return np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w))


def read_bs():
    # (CNNC/deg, E/Eh, <S2>) of the broken-symmetry singlet for every point t050 ... t130
    rows = []
    for out in sorted(glob.glob(f'{BS}t*.out')):
        txt = open(out).read()
        assert 'ORCA TERMINATED NORMALLY' in txt
        e = float(re.findall(r'FINAL SINGLE POINT ENERGY\s+(\S+)', txt)[-1])  # BS singlet incl. D3
        s2 = float(re.search(r'<S\*\*2>\(BrokenSym\) =\s+(\S+)', txt).group(1))
        rows.append((float(Path(out).stem[1:]), e, s2))  # angle from the file name
    return rows


def branch(name, coord):
    # (coordinate measured from the geometry, energy, run name, atoms) for every scan point
    return [(round(coord(xyz(a)), 1), e, name, a) for e, a in read_allxyz(name)]


def envelope(points):
    # keep the lowest energy for each coordinate value
    best = {}
    for p in points:
        if p[0] not in best or p[1] < best[p[0]][1]:
            best[p[0]] = p
    return [best[q] for q in sorted(best)]


def write(env, tag, ref):
    # envelope energies (.dat) and geometries (.xyz)
    with open(f'{SCAN}{tag}_envelope.dat', 'w') as f:
        f.write('# coordinate/deg  E-E(trans)/kJmol-1  E/Eh  source\n')
        for q, e, src, _ in env:
            f.write(f'{q:8.1f} {(e - ref) * EH:10.2f} {e:16.9f}  {src}\n')
    with open(f'{SCAN}{tag}_envelope.xyz', 'w') as f:
        for q, e, src, a in env:
            f.write(f'{len(a)}\n{tag} {q:.1f} E {e:.9f} {src}\n' + '\n'.join(' '.join(r) for r in a) + '\n')


torsion = lambda x: abs(dihedral(x, 2, 0, 1, 13))  # CNNC dihedral, C2-N0=N1-C13
cnn_trans = lambda x: angle(x, 2, 0, 1)  # CNN angle C2-N0=N1
cnn_cis = lambda x: 360 - angle(x, 2, 0, 1)  # cis side mapped to 180-235 so the path runs trans -> linear -> cis

# all branches of both scans
tors = {n: branch(n, torsion) for n in ['torsion', 'torsion_from75']}
inv = {n: branch(n, cnn_trans) for n in ['inversion_trans', 'inversion_trans_from160']}
inv['inversion_cis'] = branch('inversion_cis', cnn_cis)

ref = tors['torsion'][0][1]  # trans energy (torsion 180°) is the zero
env_t = envelope(sum(tors.values(), []))[::-1]  # torsion from 180° down to 0°
env_i = envelope(sum(inv.values(), []))
write(env_t, 'torsion', ref)
write(env_i, 'inversion', ref)

styles = [('o', '-'), ('s', '--'), ('^', ':')]  # RKS branches: one colour, marker + line tell them apart
labels = {'torsion': 'RKS, from trans', 'torsion_from75': 'RKS, from 75°', 'inversion_trans': 'from trans',
          'inversion_trans_from160': 'from 160°', 'inversion_cis': 'from cis'}
bs = read_bs()
unstable = [b[0] for b in bs if b[2] > 0.01]  # BS below RKS (<S2> > 0)


def plot_branches(ax, branches, env):
    # pale green band = lower envelope, lines = individual RKS branches
    ax.plot([p[0] for p in env], [(p[1] - ref) * EH for p in env], color=GREEN_FILL, lw=7, label='lower envelope')
    for (m, ls), (name, pts) in zip(styles, branches.items()):
        pts = sorted(pts)
        ax.plot([p[0] for p in pts], [(p[1] - ref) * EH for p in pts], color=GREEN, marker=m, ls=ls, label=labels[name])
    ax.set_ylabel('$E - E$(trans) / kJ mol$^{-1}$')


# torsion: energy profile + <S2> of the BS solution below
fig, (ax1, ax3) = plt.subplots(2, 1, figsize=(WIDTH, 3.6), height_ratios=[3, 1], sharex=True)
plot_branches(ax1, tors, env_t)
for ax in (ax1, ax3):
    ax.axvspan(min(unstable), max(unstable), color=PINK_FILL, lw=0, zorder=0, label=r'$\langle S^2 \rangle > 0$')  # region with <S2> > 0
ax1.plot([b[0] for b in bs], [(b[1] - ref) * EH for b in bs], color=ROSE, marker='D', ls='-.', label='BS singlet (UKS)')
ax1.legend(loc='upper right')
ax3.plot([b[0] for b in bs], [b[2] for b in bs], color=ROSE, marker='D', ls='-.')
ax3.set_ylabel(r'$\langle S^2 \rangle$')
ax3.set_xlim(180, 0)
ax3.set_xlabel('CNNC dihedral / °')
fig.align_ylabels()
fig.tight_layout()
save(fig, f'{SCAN}torsion_profile')

# inversion: energy profile only
fig, ax2 = plt.subplots(figsize=(WIDTH, 2.8))
plot_branches(ax2, inv, env_i)
ax2.legend(loc='upper right')
ax2.set_xticks([120, 140, 160, 180, 200, 220], ['120', '140', '160', '180', '160', '140'])  # cis side labelled as real CNN
ax2.set_xlabel('CNN angle / °  (trans → linear → cis)')
fig.tight_layout()
save(fig, f'{SCAN}inversion_profile')
print(len(env_t), len(env_i))  # number of envelope points (37, 25)
