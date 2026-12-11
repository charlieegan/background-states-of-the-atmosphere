'''
Locations and plotting style shared by the life-cycle (LC1, LC2) figure scripts of the implementation paper.

DATA_DIR holds the data the figures need (published on Zenodo; DOI to be added):
    integrals_dth1/, integrals_dth2/   mass_circ_<exp>_<date>.nc, the input of the OT solve (theta levels every 1 K, 2 K)
    mlm_dth1/, mlm_dth2/               mlm_nh_<exp>_<date>.nc, the NH MLM states
    model_fields/                      <exp>_model_fields_days0-5.nc, zonal means and u at 850 hPa of the IGCM runs
Default: <repository>/output/implementation_paper/lifecycles; set BGS_LC_DATA to use another directory.
Figures go to <repository>/figures/implementation_paper/lifecycles, or to BGS_LC_FIGS if set.
'''
import os
import shutil

import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
DATA_DIR = os.environ.get('BGS_LC_DATA', os.path.join(REPO, 'output', 'implementation_paper', 'lifecycles'))
FIG_DIR = os.environ.get('BGS_LC_FIGS', os.path.join(REPO, 'figures', 'implementation_paper', 'lifecycles'))
EXPS = ('lc1', 'lc2')
DATES = [f'200101{d:02d}00' for d in range(6)]     # Days 0-5


def mlm_path(exp, date, dth=1):
    return os.path.join(DATA_DIR, f'mlm_dth{dth}', f'mlm_nh_{exp}_{date}.nc')


def model_fields_path(exp):
    return os.path.join(DATA_DIR, 'model_fields', f'{exp}_model_fields_days0-5.nc')


def fig_path(name):
    os.makedirs(FIG_DIR, exist_ok=True)
    return os.path.join(FIG_DIR, name)


USETEX = shutil.which('latex') is not None


def journal_style():
    '''Journal figure style: LaTeX Computer Modern if available, 8-10 pt.'''
    plt.rcParams.update({"text.usetex": USETEX, "font.family": "serif",
                         "font.serif": ["Computer Modern Roman"] if USETEX else ["DejaVu Serif"],
                         "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 10, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "legend.fontsize": 7.5, "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 3,
                         "ytick.major.size": 3, "lines.linewidth": 1.0, "savefig.dpi": 300})


def label_panels(fig, axs, labels):
    '''Panel labels above the top-left corner of each panel, right-aligned left of the y tick marks and tick labels
    (each column aligned with its leftmost tick label). axs: 2-D array (rows, columns); labels: same shape.'''
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    for j in range(axs.shape[1]):
        lefts = [min([t.get_window_extent(r).x0 for t in a.get_yticklabels() if t.get_visible() and t.get_text()]
                     or [a.get_window_extent(r).x0]) for a in axs[:, j]]
        for i, a in enumerate(axs[:, j]):
            bb = a.get_window_extent(r)
            a.annotate(labels[i][j], xy=((min(lefts) - bb.x0)/bb.width, 1), xycoords='axes fraction',
                       xytext=(-5, 3), textcoords='offset points', ha='right', va='bottom')
