"""Shared figure style. Vector output (PDF for the papers, SVG for the web app)."""
import pathlib, matplotlib as mpl
mpl.use('Agg'); import matplotlib.pyplot as plt
C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
INK, MUT, GRID = '#191919', '#666666', '#e4e4e4'
mpl.rcParams.update({'font.size': 8.5, 'axes.titlesize': 9, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.edgecolor': MUT, 'axes.labelcolor': INK, 'xtick.color': MUT, 'ytick.color': MUT, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': .6, 'axes.axisbelow': True,
    'lines.linewidth': 1.6, 'legend.frameon': False, 'legend.fontsize': 7.5, 'figure.constrained_layout.use': True, 'pdf.fonttype': 42, 'svg.fonttype': 'path', 'svg.hashsalt': 'fpt', 'axes.prop_cycle': mpl.cycler(color=C)})
OUT = pathlib.Path(__file__).resolve().parents[2]/'results/figures'
def fig(nx=2, ny=1, w=6.6, h=2.6, **k): return plt.subplots(ny, nx, figsize=(w, h*ny), **k)
def tidy(f):
    """Readable log ticks (no colliding minor labels) and smaller titles on three-panel figures."""
    from matplotlib.ticker import LogLocator, NullFormatter, FuncFormatter
    import numpy as np
    for ax in f.axes:
        for a, l in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            if a.get_scale() != 'log' or min(l) <= 0: continue
            d = abs(np.log10(l[1]/l[0]))
            if d >= 1.3: a.set_minor_formatter(NullFormatter())
            else: a.set_minor_locator(LogLocator(subs=(2, 3, 5) if d > .5 else (1.5, 2, 3, 4, 6, 8))); a.set_minor_formatter(FuncFormatter(lambda x, _: f'{x:g}' if 1e-3 <= x < 1e4 else f'{x:.0e}'.replace('e+', 'e')))
    if len(f.axes) >= 3 and f.get_figheight() < 4:
        for ax in f.axes: ax.set_title(ax.get_title(loc='left'), fontsize=7.4, loc='left')
def save(f, name):
    OUT.mkdir(parents=True, exist_ok=True); tidy(f)
    f.savefig(OUT/f'{name}.pdf', metadata={'CreationDate': None}); f.savefig(OUT/f'{name}.svg', metadata={'Date': None}); plt.close(f)
