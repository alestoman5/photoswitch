import matplotlib.pyplot as plt

# lines/markers: palette hues darkened in OKLCH (contrast >= 3:1 on white, green/rose pass the CVD check)
GREEN, ROSE, INK = '#3C6C1F', '#DD667F', '#222222'
# areas: original palette tones
GREEN_FILL, PINK_FILL = '#A8DF8E', '#FFD8DF'
WIDTH = 6.3  # inch = 16 cm, text width of the report (A4, 2.5 cm margins) -> no scaling in LaTeX

plt.rcParams.update({'font.size': 9, 'legend.fontsize': 8, 'legend.frameon': False,
                     'lines.linewidth': 1.5, 'lines.markersize': 4,
                     'axes.spines.top': False, 'axes.spines.right': False,  # recessive frame
                     'pdf.fonttype': 42})  # embed TrueType fonts, text stays searchable


def save(fig, stem):
    # vector PDF for the report, PNG for NOTES.html
    fig.savefig(f'{stem}.pdf')
    fig.savefig(f'{stem}.png', dpi=300)
