'''
Data preparation for the OT solve: the Laguerre cells in (s, p) and the seeds in (Z, theta), coloured by PV, without
and with interpolation of the mass integrals. The state is LC1 at Day 0 on theta levels every 4 K (--dth), with the mass
integrals reduced to 10 equal-mass PV bins per level (every 4th of the 40 PV contours; the integrals are cumulative,
so this is exact), northern hemisphere.
  (a, b) without interpolation (atmosphere_bgs.DataLoader(interpolate_onto_grid=False)): one seed per PV bin and theta
         level, with the PV level of its bin, and no seeds above the data (the domain is cut at the mean pressure
         on the top theta level);
  (c, d) with interpolation (interpolate_onto_grid=True, skip=5, pmin = 50 hPa): mass interpolated onto about 50 nodes
         in pseudo-s per level, with the PV levels interpolated to the seeds, and a row of seeds above the data
         (grey: they have no PV). In (d) only every other Z level (--z_stride) and theta level of the seeds is plotted, plus all
         surface seeds (see seeds_shown).
The PV of a cell is the PV of its seed (DataLoader.q), Ertel PV in PVU.
The pressure axis of the cells is logarithmic (1050 to 50 hPa).

Formatted for a journal: full text width (6.7 in), Computer Modern serif at 8-10 pt, panel labels (a)-(d).

Data: <DATA_DIR>/integrals_dth<DTH>/mass_circ_lc1_2001010000.nc (see ../lifecycles/paths.py). The two OT solves take
a few minutes; their cells are cached in <repository>/output/implementation_paper/data_preparation (--resolve to redo).
Usage: python data_prep_cells_seeds.py [--resolve] [--dth=K] [--skip=N --z_stride=M]
  --dth=K: theta spacing of the integrals (default 4; 2 and 8 also available, 8 K from 248 to 400 K)
  --skip=N: interpolation onto every N-th latitude node (default 5, about 50 Z levels); e.g. --skip=10 halves the
            resolution in Z (about 25 Z levels).
  --z_stride=M: in (d), plot every M-th Z level (default 2; e.g. 1 with --skip=10).
Output: <repository>/figures/implementation_paper/data_preparation/data_prep_cells_seeds[_dth<K>][_skip<N>].{pdf,png}
        (suffixes _dth<K> if --dth is not 4, _skip<N> if --skip is not 5)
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
_flag = lambda name, default: int(next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith(name + '=')), default))
SKIP = _flag('--skip', 5)                        # interpolation nodes: every SKIP-th of the 256 NH latitudes
Z_STRIDE = _flag('--z_stride', 2)                # seeds plotted in (d): every Z_STRIDE-th Z level
DTH = _flag('--dth', 4)                          # theta spacing [K] of the integrals (integrals_dth<DTH>)
TAG = ('' if DTH == 4 else f'_dth{DTH}') + ('' if SKIP == 5 else f'_skip{SKIP}')
P_MIN_INTERP = 5000.                             # Pa; top of the domain in the interpolated solve
CACHE_DIR = os.path.join(REPO, 'output', 'implementation_paper', 'data_preparation')
FIG_DIR = os.path.join(REPO, 'figures', 'implementation_paper', 'data_preparation')
Q_LEV = np.array([0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 12, 15, 20.])   # PVU, as in the 8-panel MLM figure
CMAP = plt.get_cmap('YlOrRd')
TOP_COLOUR = '0.82'                              # cells/seeds above the data
EDGE_LW = .1
EDGE_COLOUR = (.2, .2, .2, .45)                  # cell boundaries: thin, dark grey, semi-transparent
P_BOT, P_TOP = 1050., 50.                        # hPa; log-p axis of the cells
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


def data_loader(interpolate):
    full = xr.load_dataset(os.path.join(DATA_DIR, f'integrals_dth{DTH}', f'mass_circ_{EXP}_{DATE}.nc'))
    full = full.isel(pvlev=np.where(full.pvlev.values % BIN_STRIDE == 0)[0])
    if interpolate:
        return atmosphere_bgs.DataLoader(ds_integrals=northern_half(full), pmin=P_MIN_INTERP, interpolate_onto_grid=True,
                                         skip=SKIP)
    return atmosphere_bgs.DataLoader(ds_integrals=northern_half(full), interpolate_onto_grid=False)


def seeds_shown(interpolate, y):
    '''Seeds plotted in (Z, theta). With interpolation, for visibility: every Z_STRIDE-th Z level (grid row, from the pole)
    and every other theta level (from the top data level), plus all surface seeds (the lowest seed of each Z level)
    and the seeds above the data on the kept Z levels. Without interpolation, all seeds.'''
    if not interpolate:
        return np.ones(len(y), dtype=bool)
    dl = data_loader(True)
    if not np.array_equal(np.asarray(dl.y), y):
        raise RuntimeError('cached seeds differ from the DataLoader; rerun with --resolve')
    row, col = np.nonzero(~np.isnan(dl.zam_grid))          # same order as dl.y
    top = np.asarray(dl.is_top)
    surface = np.zeros(len(y), dtype=bool)
    for r in np.unique(row[~top]):
        i = np.where((row == r) & ~top)[0]
        surface[i[np.argmax(col[i])]] = True                # columns run from high to low theta
    return ((row % Z_STRIDE == 0) & ((col % 2 == 1) | top)) | surface


def cells(interpolate):
    '''Solve the OT problem and return the cells (polygons in (s, p [Pa])), seeds, seed PV and domain.'''
    dl = data_loader(interpolate)
    solv = atmosphere_bgs.OTSolver(dl)
    solv.ot_tol = 1e-4
    solv.get_bgs(verbose=False, max_its=500)
    if not solv.runstats.get('converged'):
        raise RuntimeError('OT solve did not converge')
    return dict(polys=[np.asarray(solv.ld.get_poly(i), dtype=float) for i in range(len(dl.y))],
                y=np.asarray(dl.y), q=np.asarray(dl.q), is_top=np.asarray(dl.is_top),
                smin=dl.smin, smax=dl.smax, pmin=dl.pmin)


def load(interpolate, resolve):
    path = os.path.join(CACHE_DIR, f'cells_{EXP}_{DATE}_dth{DTH}_{f"interp_skip{SKIP}" if interpolate else "raw"}.pkl')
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
fig, axs = plt.subplots(2, 2, figsize=(6.7, 4.2), layout='constrained')
th_lim = (min(c['y'][:, 1].min() for c in rows) - 3, max(c['y'][:, 1].max() for c in rows) + 4)
z_max = max(c['y'][:, 0].max() for c in rows)/1e9*1.02

for i, c in enumerate(rows):
    qpvu = c['q']*1e6
    top = c['is_top']
    shown = seeds_shown(i == 1, c['y'])
    # (a, c) Laguerre cells in (s, p)
    a = axs[i, 0]
    polys = [densify(p/np.array([1., 100.])) for p in c['polys']]    # p in hPa
    face = np.where(top[:, None], matplotlib.colors.to_rgba(TOP_COLOUR), CMAP(norm(np.nan_to_num(qpvu))))
    a.add_collection(PolyCollection(polys, facecolors=face, edgecolors=[EDGE_COLOUR], linewidths=EDGE_LW))
    a.set_xlim(0, 1)
    a.set_yscale('log')
    a.set_ylim(P_BOT, P_TOP)
    a.yaxis.set_major_locator(FixedLocator(P_TICKS))
    a.yaxis.set_major_formatter(FixedFormatter([str(t) for t in P_TICKS]))
    a.yaxis.set_minor_locator(NullLocator())
    a.set_ylabel(r'$p$ [hPa]')
    # (b, d) seeds in (Z, theta)
    b = axs[i, 1]
    d, t = shown & ~top, shown & top
    b.scatter(c['y'][d, 0]/1e9, c['y'][d, 1], c=qpvu[d], cmap=CMAP, norm=norm, s=3,
              edgecolors=[EDGE_COLOUR], linewidths=EDGE_LW)
    if t.any():
        b.scatter(c['y'][t, 0]/1e9, c['y'][t, 1], s=3, facecolors=TOP_COLOUR, edgecolors=[EDGE_COLOUR], linewidths=EDGE_LW)
    b.set_xlim(z_max, 0)
    b.set_ylim(*th_lim)
    b.set_ylabel(r'$\theta$ [K]')

axs[1, 0].set_xlabel(r'$s = \sin\phi$')
axs[1, 1].set_xlabel(r'$Z$ [$10^9$ m$^2$ s$^{-1}$]')
for a in axs[0]:
    a.tick_params(labelbottom=False)
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=CMAP), ax=axs, location='right', shrink=.85, pad=.03,
                  ticks=Q_LEV[[0, 2, 3, 5, 7, 9, 11, 13]])
cb.set_label('PV [PVU]')
label_panels(fig, axs, [['(a)', '(b)'], ['(c)', '(d)']])

os.makedirs(FIG_DIR, exist_ok=True)
for ext in ('pdf', 'png'):
    out = os.path.join(FIG_DIR, f'data_prep_cells_seeds{TAG}.{ext}')
    fig.savefig(out)
    print('saved', out)
