"""Compact figures with Czech labels for report/protokol.tex (reads the .dat files, runs nothing)."""
import glob
import re
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from plot_style import GREEN, ROSE, INK, PINK_FILL, WIDTH

plt.rcParams.update({'font.family': 'DejaVu Sans',  # ships with matplotlib
                     'pdf.fonttype': 3})  # Type 42 subsets reference .notdef, which PDF/A forbids
R = Path(__file__).resolve().parents[1]
EH = 2625.4996  # Eh -> kJ/mol
REF = -572.789576541  # trans (torsion 180°), same zero as 03-scan


def load(path, cols):
    # numeric columns of a .dat file
    return np.array([[float(l.split()[c]) for c in cols] for l in open(path) if not l.startswith('#')])


def energy(out):
    # last FINAL SINGLE POINT ENERGY, kJ/mol relative to trans
    return (float(re.findall(r'FINAL SINGLE POINT ENERGY\s+(\S+)', open(out).read())[-1]) - REF) * EH


def label_axes(axes, ylabel):
    # torsion on the left (180 -> 0), inversion on the right (trans -> linear -> cis, real CNN as tick labels)
    axes[0].set(xlim=(182, -2), xticks=range(0, 181, 30), xlabel='dihedrální úhel CNNC / °', ylabel=ylabel)
    axes[1].set_xticks([120, 140, 160, 180, 200, 220], ['120', '140', '160', '180', '160', '140'])
    axes[1].set_xlabel(r'úhel CNN / °  (trans $\rightarrow$ lineární $\rightarrow$ cis)')
    for ax, tag in zip(axes, ['a) rotace', 'b) inverze']):
        ax.set_title(tag, loc='left', fontsize=9)


# ground state along both coordinates
fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.35), sharey=True)
tors = load(R / '03-scan/torsion_envelope.dat', (0, 1))
inv = load(R / '03-scan/inversion_envelope.dat', (0, 1))
bs, s2 = [], []
for out in sorted(glob.glob(f'{R}/07-ts/torsion_bs_scan/t*.out')):
    bs.append((float(Path(out).stem[1:]), energy(out)))
    s2.append(float(re.search(r'<S\*\*2>\(BrokenSym\) =\s+(\S+)', open(out).read()).group(1)))
bs = np.array(bs)
unstable = bs[np.array(s2) > 0.01, 0]
axes[0].axvspan(unstable.min(), unstable.max(), color=PINK_FILL, lw=0, zorder=0)
axes[0].plot(*tors.T, color=GREEN, marker='o', ms=3, label='RKS')
axes[0].plot(*bs.T, color=ROSE, marker='D', ms=3, ls='-.', label='BS singlet')
axes[0].plot(90, energy(R / '07-ts/torsion90_opt/triplet.out'), color=INK, marker='^', ms=6, ls='', label='triplet (opt.)')
axes[1].plot(*inv.T, color=GREEN, marker='o', ms=3, label='RKS')
axes[1].plot(180, energy(R / '07-ts/inversion/inversion.out'), color=INK, marker='*', ms=9, ls='', label='tranzitní stav')
label_axes(axes, '$E - E$(trans) / kJ mol$^{-1}$')
for ax in axes:
    ax.set_ylim(-8, 270)
    ax.legend(loc='upper right', borderaxespad=0)
fig.tight_layout(pad=0.3)
fig.savefig(R / 'report/fig_scans.pdf')

# S0, S1, S2
fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.35), sharey=True)
for ax, scan in zip(axes, ['torsion', 'inversion']):
    d = load(R / f'05-zindo/{scan}_zindo.dat', (0, 1, 2, 3))
    for k, (c, m, ls) in enumerate([(INK, 'o', '-'), (GREEN, 's', '--'), (ROSE, '^', ':')]):
        ax.plot(d[:, 0], d[:, k + 1], color=c, marker=m, ms=3, ls=ls, label=f'$S_{k}$')
label_axes(axes, '$E - E_{S_0}$(trans) / eV')
axes[0].set_ylim(-0.2, 7.2)
for ax in axes:
    ax.legend(loc='upper right', ncols=3, borderaxespad=0)
fig.tight_layout(pad=0.3)
fig.savefig(R / 'report/fig_states.pdf')
