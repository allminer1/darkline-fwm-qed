"""figstyle.py -- one style for all manuscript figures (PRD: 8.6 cm single / 17.8 cm double column).
Font ladder (pt): 9 labels/titles, 8 legends/annotations, 8 ticks; panel letters 10 pt bold.
8 pt text has a cap height of ~2.0 mm at final size."""
import matplotlib as mpl

CM = 1/2.54
W1, W2 = 8.6*CM, 17.8*CM
COL = dict(c1='#0072B2',      # one-colour dark line / QED
           c3='#CC79A7',      # three-colour dark line
           bi='#D55E00',      # Born-Infeld
           ratio='#E69F00',   # polarization-ratio method
           absy='#6E6E6E',    # absolute yield
           candA='#56B4E9',   # candidate A
           grey='#9A9A9A', light='#C8C8C8', ink='#222222')


def apply():
    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
        'mathtext.fontset': 'dejavusans',
        'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'axes.titlelocation': 'left',
        'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
        'axes.linewidth': 0.6, 'axes.spines.right': False, 'axes.spines.top': False,
        'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.minor.size': 1.8, 'ytick.minor.size': 1.8, 'xtick.direction': 'out', 'ytick.direction': 'out',
        'lines.linewidth': 1.2, 'patch.linewidth': 0.6, 'legend.frameon': False,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.dpi': 300, 'figure.dpi': 150,
        'savefig.bbox': None})


def letter(ax, s, dx=-0.02, dy=0.0, fig=None):
    """Bold panel letter at the top-left corner of the axes' tight box (figure coordinates)."""
    fig = fig or ax.figure
    bb = ax.get_position()
    fig.text(bb.x0+dx, bb.y1+dy, s, fontsize=10, fontweight='bold', ha='right', va='bottom')


def save(fig, name, outdir):
    import os
    fig.savefig(os.path.join(outdir, name+'.pdf'))
    fig.savefig(os.path.join(outdir, name+'.png'), dpi=300)
