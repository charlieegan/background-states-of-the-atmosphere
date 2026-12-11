'''
Data preparation for the OT solve: the Laguerre cells in (s, p) and the seeds in (Z, theta), coloured by PV, without
and with interpolation of the mass integrals. The state is LC1 at Day 0 on theta levels every 2 K, with the mass
integrals reduced to 10 equal-mass PV bins per level (every 4th of the 40 PV contours; the integrals are cumulative,
so this is exact), northern hemisphere.
  (a, b) without interpolation (atmosphere_bgs.DataLoader(interpolate_onto_grid=False)): one seed per PV bin and theta
         level, with the PV level of its bin, and no seeds above the data (the domain is cut at the mean pressure
         on the top theta level);
  (c, d) with interpolation (interpolate_onto_grid=True, skip=5, pmin = 50 hPa): mass interpolated onto about 50 nodes
         in pseudo-s per level, with the PV levels interpolated to the seeds, and a row of seeds above the data
         (grey: they have no PV).
The PV of a cell is the PV of its seed (DataLoader.q), Ertel PV in PVU.
The pressure axis of the cells is logarithmic (1050 to 45 hPa).

Formatted for a journal: full text width (6.7 in), Computer Modern serif at 8-10 pt, panel labels (a)-(d).

Data: <DATA_DIR>/integrals_dth2/mass_circ_lc1_2001010000.nc (see ../lifecycles/paths.py). The two OT solves take
a few minutes; their cells are cached in <repository>/output/implementation_paper/data_preparation (--resolve to redo).
Usage: python data_prep_cells_seeds.py [--resolve]
Output: <repository>/figures/implementation_paper/data_preparation/data_prep_cells_seeds.{pdf,png}
'''
import os
import sys
import pickle
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import BoundaryNorm
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
import atmosphere_bgs

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lifecycles'))
from paths import DATA_DIR, REPO, journal_style, label_panels   # noqa: E402

journal_style()
EXP, DATE = 'lc1', '2001010000'
BIN_STRIDE = 4                                   # keep every 4th of the 40 PV contours -> 10 bins
SKIP = 5                                         # interpolation nodes: every 5th of the 256 NH latitudes
P_MIN_INTERP = 5000.                             # Pa; top of the domain in the interpolated solve
CACHE_DIR = os.path.join(REPO, 'output', 'implementation_paper', 'data_preparation')
FIG_DIR = os.path.join(REPO, 'figures', 'implementation_paper', 'data_preparation')
Q_LEV = np.array([0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 12, 15, 20.])   # PVU, as in the 8-panel MLM figure
CMAP = plt.get_cmap('YlOrRd')
TOP_COLOUR = '0.82'                              # cells/seeds above the data
EDGE_LW = .15
P_BOT, P_TOP = 1050., 45.                        # hPa; log-p axis of the cells
P_TICKS = [1000, 700, 500, 300, 200, 100, 50]


def densify(poly, n=12):
    '''Polygon with n points per edge, so that its edges (straight in (s, p)) are drawn correctly on the log-p axis.'''
    nxt = np.roll(poly, -1, axis=0)
    t = np.linspace(0., 1., n, endpoint=False)[None, :, None]
    return (poly[:, None, :] + t*(nxt - poly)[:, None, :]).reshape(-1, 2)


def northern_half(full):
    '''As in ENM figures_scripts/lifecycles/compute_mlm_lc_equalmass.py.'''
    pv = full.pvlev.values; lat = full.latitude.values
    return full.isel(pvlev=np.where(pv >= 0)[0], latitude=np.where(lat >= 0)[0]).sortby('latitude', ascending=False)


def cells(interpolate):
    '''Solve the OT problem and return the cells (polygons in (s, p [Pa])), seeds, seed PV and domain.'''
    full = xr.load_dataset(os.path.join(DATA_DIR, 'integrals_dth2', f'mass_circ_{EXP}_{DATE}.nc'))
    full = full.isel(pvlev=np.where(full.pvlev.values % BIN_STRIDE == 0)[0])
    if interpolate:
        dl = atmosphere_bgs.DataLoader(ds_integrals=northern_half(full), pmin=P_MIN_INTERP, interpolate_onto_grid=True, skip=SKIP)
    else:
        dl = atmosphere_bgs.DataLoader(ds_integrals=northern_half(full), interpolate_onto_grid=False)
    solv = atmosphere_bgs.OTSolver(dl)
    solv.ot_tol = 1e-4
    solv.get_bgs(verbose=False, max_its=500)
    if not solv.runstats.get('converged'):
        raise RuntimeError('OT solve did not converge')
    return dict(polys=[np.asarray(solv.ld.get_poly(i), dtype=float) for i in range(len(dl.y))],
                y=np.asarray(dl.y), q=np.asarray(dl.q), is_top=np.asarray(dl.is_top),
                smin=dl.smin, smax=dl.smax, pmin=dl.pmin)


def load(interpolate, resolve):
    path = os.path.join(CACHE_DIR, f'cells_{EXP}_{DATE}_{"interp" if interpolate else "raw"}.pkl')
    if resolve or not os.path.isfile(path):
        c = cells(interpolate)
        os.makedirs(CACHE_DIR, exist_ok=True)
        with open(path, 'wb') as f:
            pickle.dump(c, f)
        return c
    with open(path, 'rb') as f:
        return pickle.load(f)


resolve = '--resolve' in sys.argv[1:]
rows = [load(False, resolve), load(True, resolve)]
for c in rows:
    print(f'{len(c["y"])} seeds ({c["is_top"].sum()} above the data), '
          f'{len(np.unique(c["y"][:, 1]))} theta levels', flush=True)

norm = BoundaryNorm(Q_LEV, CMAP.N, extend='max')
fig, axs = plt.subplots(2, 2, figsize=(6.7, 5.4), layout='constrained')
th_lim = (min(c['y'][:, 1].min() for c in rows) - 3, max(c['y'][:, 1].max() for c in rows) + 4)
z_max = max(c['y'][:, 0].max() for c in rows)/1e9*1.02

for i, c in enumerate(rows):
    qpvu = c['q']*1e6
    top = c['is_top']
    # (a, c) Laguerre cells in (s, p)
    a = axs[i, 0]
    polys = [densify(p/np.array([1., 100.])) for p in c['polys']]    # p in hPa
    face = np.where(top[:, None], matplotlib.colors.to_rgba(TOP_COLOUR), CMAP(norm(np.nan_to_num(qpvu))))
    a.add_collection(PolyCollection(polys, facecolors=face, edgecolors='k', linewidths=EDGE_LW))
    a.set_xlim(0, 1)
    a.set_yscale('log')
    a.set_ylim(P_BOT, P_TOP)
    a.yaxis.set_major_locator(FixedLocator(P_TICKS))
    a.yaxis.set_major_formatter(FixedFormatter([str(t) for t in P_TICKS]))
    a.yaxis.set_minor_locator(NullLocator())
    a.set_ylabel(r'$p$ [hPa]')
    # (b, d) seeds in (Z, theta)
    b = axs[i, 1]
    sc = b.scatter(c['y'][~top, 0]/1e9, c['y'][~top, 1], c=qpvu[~top], cmap=CMAP, norm=norm, s=3,
                   edgecolors='0.3', linewidths=.12)
    if top.any():
        b.scatter(c['y'][top, 0]/1e9, c['y'][top, 1], s=4, facecolors='none', edgecolors='0.45', linewidths=.4,
                  label='above the data')
        b.legend(loc='lower left', frameon=False, handletextpad=.2, borderaxespad=.3)
    b.set_xlim(z_max, 0)
    b.set_ylim(*th_lim)
    b.set_ylabel(r'$\theta$ [K]')

axs[1, 0].set_xlabel(r'$s = \sin\phi$')
axs[1, 1].set_xlabel(r'$Z$ [$10^9$ m$^2$ s$^{-1}$]')
for a in axs[0]:
    a.tick_params(labelbottom=False)
axs[0, 0].set_title('Laguerre cells', pad=15)
axs[0, 1].set_title('Seeds', pad=15)
for i, t in enumerate(['Without interpolation', 'Interpolated, with seeds above the data']):
    axs[i, 1].annotate(t, xy=(1.03, .5), xycoords='axes fraction', rotation=-90, ha='left', va='center')
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=CMAP), ax=axs, location='right', shrink=.85, pad=.06,
                  ticks=Q_LEV[[0, 2, 3, 5, 7, 9, 11, 13]])
cb.set_label('PV [PVU]')
label_panels(fig, axs, [['(a)', '(b)'], ['(c)', '(d)']])

os.makedirs(FIG_DIR, exist_ok=True)
for ext in ('pdf', 'png'):
    out = os.path.join(FIG_DIR, f'data_prep_cells_seeds.{ext}')
    fig.savefig(out)
    print('saved', out)
