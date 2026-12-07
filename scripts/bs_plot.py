import re
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# torsion profile: RKS scan branches + UKS broken-symmetry singlet, triplet and Yamaguchi-projected singlet
R = Path(__file__).resolve().parents[1]  # repo root
EH = 2625.4996  # Eh -> kJ/mol
E_TRANS = -572.789576541  # RKS trans, torsion 180° (03-scan)


def dihedral(x, a, b, c, d):
    # dihedral a-b-c-d in degrees, absolute value
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return abs(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def parse(out):
    # E(BS) incl. D3, E(T) incl. D3, <S2>(T), <S2>(BS); None if the job is missing or unfinished
    if not out.exists():
        return None
    txt = out.read_text()
    if 'ORCA TERMINATED NORMALLY' not in txt:
        return None
    s2 = [float(v) for v in re.findall(r'Expectation value of <S\*\*2>\s+:\s+([\d.]+)', txt)]
    d3 = float(re.findall(r'Dispersion correction\s+(-?[\d.]+)', txt)[-1])
    e_hs = float(re.search(r'E\(High-Spin\)\s+=\s+(-?[\d.]+) Eh', txt).group(1))  # SCF only, no D3
    e_bs = float(re.findall(r'FINAL SINGLE POINT ENERGY\s+(-?[\d.]+)', txt)[-1])  # incl. D3
    return e_bs, e_hs + d3, s2[0], s2[-1]  # first <S2> = triplet, last = BS singlet


rows = []
for name in ['torsion', 'torsion_from75']:
    for xyz in sorted((R / '08-bs' / name).glob('p*.xyz')):
        lines = xyz.read_text().split('\n')
        x = np.array([[float(v) for v in l.split()[1:4]] for l in lines[2:2 + int(lines[0])]])
        e_rks = float(lines[1].split()[-1])
        res = parse(xyz.with_suffix('.out'))
        if res is None:
            rows.append((name, round(dihedral(x, 2, 0, 1, 13), 1), e_rks) + (np.nan,) * 5)
            continue
        e_bs, e_t, s2_t, s2_bs = res
        # Yamaguchi projection; for a closed-shell BS solution (<S2> ~ 0) it gives E(BS)
        e_s = e_bs + s2_bs / (s2_t - s2_bs) * (e_bs - e_t)
        rows.append((name, round(dihedral(x, 2, 0, 1, 13), 1), e_rks, e_bs, e_t, e_s, s2_bs, s2_t))

with open(R / '08-bs' / 'torsion_bs.dat', 'w') as f:
    f.write('# branch  CNNC/deg  E-E(trans)/kJmol-1: RKS  BS  triplet  projected singlet  <S2>BS  <S2>T\n')
    for r in rows:
        f.write(f'{r[0]:15s} {r[1]:6.1f} ' + ' '.join(f'{(e - E_TRANS) * EH:8.2f}' for e in r[2:6])
                + f' {r[6]:6.3f} {r[7]:6.3f}\n')

plt.rcParams['font.size'] = 11
fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7, 7), sharex=True, height_ratios=[2.2, 1])
markers = {'torsion': ('o', '-'), 'torsion_from75': ('s', '--')}
curves = [(2, 'RKS', '#000000'), (3, 'UKS BS singlet', '#0072B2'), (5, 'singlet, Yamaguchi proj.', '#009E73'),
          (4, 'UKS triplet', '#D55E00')]
for name, (m, ls) in markers.items():
    pts = sorted((r for r in rows if r[0] == name), key=lambda r: r[1])
    q = [r[1] for r in pts]
    for k, label, c in curves:
        ax.plot(q, [(r[k] - E_TRANS) * EH for r in pts], color=c, marker=m, ls=ls, ms=4, lw=1.3,
                label=f'{label} ({name.replace("_", " ")})')
    ax2.plot(q, [r[6] for r in pts], color='#0072B2', marker=m, ls=ls, ms=4, lw=1.3, label=f'BS singlet ({name.replace("_", " ")})')
    ax2.plot(q, [r[7] for r in pts], color='#D55E00', marker=m, ls=ls, ms=4, lw=1.3, label=f'triplet ({name.replace("_", " ")})')
ax.set_ylabel('$E - E$(trans) / kJ mol$^{-1}$')
ax.legend(frameon=False, fontsize=7, ncol=2)
ax2.set_ylabel(r'$\langle S^2\rangle$')
ax2.set_xlim(180, 0)
ax2.set_xlabel('CNNC dihedral / °')
ax2.legend(frameon=False, fontsize=7, ncol=2)
fig.tight_layout()
fig.savefig(R / '08-bs' / 'torsion_bs.png', dpi=200)
print(sum(not np.isnan(r[3]) for r in rows), 'of', len(rows), 'points finished')
