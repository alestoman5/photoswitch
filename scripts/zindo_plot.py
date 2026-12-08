import glob
import re
from pathlib import Path
import matplotlib.pyplot as plt
from plot_style import GREEN, ROSE, INK, WIDTH, save

R = f'{Path(__file__).resolve().parents[1]}/'  # repo root
EV = 27.211386  # Eh -> eV


def parse(out):
    # first two CIS singlets: (dE/eV, dominant i->a, weight) and oscillator strengths
    txt = open(out).read()
    assert 'ORCA TERMINATED NORMALLY' in txt
    states = []
    for block in re.split(r'\nSTATE\s+\d+:', txt.split('CIS-EXCITED STATES (SINGLETS)')[1])[1:3]:
        de = float(re.search(r'E=\s+([\d.]+) au', block).group(1)) * EV  # excitation energy
        exc = re.findall(r'(\d+)a ->\s+(\d+)a\s+:\s+([\d.]+)', block.split('\n\n')[0])  # i -> a : weight
        i, a, w = max(exc, key=lambda t: float(t[2]))  # dominant excitation
        states.append((de, f'{i}->{a}', float(w)))
    spec = txt.split('ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS')[1]
    f = [float(m) for m in re.findall(r'0-1A\s+->\s+\d-1A\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+([\d.]+)', spec)[:2]]
    return states, f


def coord_dft(out):
    # coordinate and wB97X-D3/def2-TZVP energy (Eh) of the envelope point, from the xyz comment
    w = open(out.replace('.out', '.xyz')).read().split('\n')[1].split()
    return float(w[1]), float(w[3])


ref = coord_dft(f'{R}05-zindo/torsion/p000.out')[1]  # trans (torsion 180°), same zero as 03-scan
data = {}
for scan in ['torsion', 'inversion']:
    rows = []
    for out in sorted(glob.glob(f'{R}05-zindo/{scan}/p*.out')):
        q, e = coord_dft(out)
        st, f = parse(out)
        rows.append((q, (e - ref) * EV, st, f))  # S0 = DFT energy, eV relative to trans
    data[scan] = rows
    with open(f'{R}05-zindo/{scan}_zindo.dat', 'w') as fh:
        fh.write('# coord/deg  S0(wB97X-D3)  S1  S2 (eV, rel. to trans; S_n = S0(wB97X-D3) + dE_n(ZINDO/S))  '
                 'dE1  dE2 (eV)  f1  f2  main excitation S1, S2 (weight)\n')
        for q, e0, st, (f1, f2) in rows:
            fh.write(f'{q:7.1f} {e0:8.3f} {e0 + st[0][0]:8.3f} {e0 + st[1][0]:8.3f} {st[0][0]:7.3f} {st[1][0]:7.3f} '
                     f'{f1:7.4f} {f2:7.4f}  {st[0][1]} ({st[0][2]:.2f})  {st[1][1]} ({st[1][2]:.2f})\n')

styles = [(INK, 'o', '-'), (GREEN, 's', '--'), (ROSE, '^', ':')]  # S0, S1, S2: colour + marker + line
fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 5), sharex='col', sharey='row')
for col, scan in enumerate(['torsion', 'inversion']):
    rows = data[scan]
    q = [r[0] for r in rows]
    top, bottom = axes[0, col], axes[1, col]
    c, m, ls = styles[0]
    top.plot(q, [r[1] for r in rows], color=c, marker=m, ls=ls, label='S$_0$ (ωB97X-D3)')
    for k in range(2):
        c, m, ls = styles[k + 1]
        # top: state energies on the S0 scale, bottom: vertical excitation energies alone
        top.plot(q, [r[1] + r[2][k][0] for r in rows], color=c, marker=m, ls=ls,
                 label=f'S$_{k + 1}$ = S$_0$ + Δ$E_{k + 1}$(ZINDO/S)')
        bottom.plot(q, [r[2][k][0] for r in rows], color=c, marker=m, ls=ls, label=f'Δ$E_{k + 1}$ (ZINDO/S)')
    top.legend(loc='upper left')
    bottom.legend()
axes[0, 0].set_ylabel('$E - E_{S_0}$(trans) / eV')
axes[0, 0].set_ylim(top=8.6)  # free space for the legend above S2
axes[1, 0].set_ylabel('vertical excitation energy / eV')
axes[1, 0].set_xlim(180, 0)
axes[1, 0].set_xlabel('CNNC dihedral / °')
axes[1, 1].set_xticks([120, 140, 160, 180, 200, 220], ['120', '140', '160', '180', '160', '140'])  # cis side as real CNN
axes[1, 1].set_xlabel('CNN angle / °  (trans → linear → cis)')
fig.tight_layout()
save(fig, f'{R}05-zindo/zindo_states')
