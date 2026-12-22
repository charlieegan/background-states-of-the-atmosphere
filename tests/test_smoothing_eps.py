'''Smoothing in the PostProcessor (docs/post_processing_smoothing.md), on a small LC1 Day-0 solve (every 3rd theta level,
every 4th PV contour, interpolated onto every 5th latitude node):

    eps = 2 k^2 Q(Delta)/(g H) from the nearest-neighbour score gaps (resolve_eps);
    threshold neighbourhoods (neighbourhoods.build_threshold_nbs) against a brute-force search;
    balance of the smooth fields (apply_smoothing_local) and the batched evaluation (_smooth_points) against it;
    gauge invariance; ghost seeds below the ground;
    the full PostProcessor: mass below the smooth surface, and the debiasing with the scores of the smoothing.
'''
import pathlib

import numpy as np
import pytest
import xarray as xr

import atmosphere_bgs
import _atmosphere_bgs
from atmosphere_bgs import physical_params
from atmosphere_bgs.neighbourhoods import build_threshold_nbs, cell_test_points, point_coefs, seed_features
from atmosphere_bgs.post_processor import PostProcessor

INPUT = pathlib.Path(__file__).parent.resolve() / '../input_data/mass_circ_lc1_2001010000.nc'
K, QUANTILE, PMIN, NB_T = 2., 90., 2e4, 10.     # the PostProcessor defaults


def northern_half(full):
    pv, lat = full.pvlev.values, full.latitude.values
    return full.isel(pvlev=np.where(pv >= 0)[0], latitude=np.where(lat >= 0)[0]).sortby('latitude', ascending=False)


@pytest.fixture(scope='module')
def solv():
    full = xr.load_dataset(INPUT).isel(pvlev=slice(None, None, 4), thlev=slice(None, None, 3))
    dl = atmosphere_bgs.DataLoader(ds_integrals=northern_half(full), pmin=5000., interpolate_onto_grid=True, skip=5)
    s = atmosphere_bgs.OTSolver(dl)
    s.get_bgs(verbose=False, max_its=500)
    assert s.runstats.get('converged')
    s.test_data = dl          # for the full PostProcessor
    return s


def bare_pp(solv, ld=None):
    '''A PostProcessor with what the smoothing needs (eps and ghost seeds as in __init__, no gridding).'''
    pp = PostProcessor.__new__(PostProcessor)
    pp.ld, pp.pp, pp.sp = (ld or solv.ld), solv.pp, solv.sp
    pp.physical_params = physical_params.from_pp(solv.pp)
    pp.is_top = getattr(solv, 'is_top', None)
    pp.g, pp.H = pp.physical_params['g'], pp.physical_params['H']
    pp.nb_T = NB_T
    pp.eps = pp.resolve_eps(k=K, quantile=QUANTILE, pmin=PMIN)
    pp._ys_ext, pp._psi_ext = np.asarray(pp.ld.ys), np.asarray(pp.ld.duals)[:-1]
    pp.make_ghost_seeds()
    return pp


@pytest.fixture(scope='module')
def pp(solv):
    return bare_pp(solv)


@pytest.fixture(scope='module')
def nbs(pp):
    return build_threshold_nbs(pp.ld, pp._ys_ext, pp._psi_ext, pp.pp, pp.eps*pp.g*pp.H, pp._cell_centroids(), T=NB_T)[0]


def sample_cells(pp, n=12, seed=0):
    '''Some genuine cells and points near their centroids.'''
    cen = pp._cell_centroids()
    ok = np.where(pp._genuine_mask() & np.isfinite(cen[:, 0]))[0]
    i = np.random.default_rng(seed).choice(ok, n, replace=False)
    return i, cen[i, 0]*(1 - 1e-3), cen[i, 1]*(1 + 2e-3)


def test_eps_from_score_gaps(pp):
    gh, gv = pp.neighbour_score_gaps()
    genuine = pp._genuine_mask()
    assert np.nanmin(gh) >= -1e-8 and np.nanmin(gv) >= -1e-8
    assert np.isfinite(np.fmax(gh, gv)[genuine]).mean() > 0.95
    assert np.isnan(gh[~genuine]).all()
    g = np.fmax(gh, gv)
    sel = np.isfinite(g) & (pp._cell_centroids()[:, 1] >= PMIN)
    assert np.isclose(pp.eps, 2*K**2*np.percentile(g[sel], QUANTILE)/(pp.g*pp.H), rtol=1e-12)


def test_neighbourhoods_match_brute_force(pp, nbs):
    '''Every seed (real or ghost) whose score deficit is below T eps g H at a vertex or the centroid of the cell, and
    only those (plus the cell itself); the boxes of the pruning only change the speed.'''
    eh = pp.eps*pp.g*pp.H
    F = seed_features(np.asarray(pp._ys_ext, float), np.asarray(pp._psi_ext, float), pp.pp)
    cells, _, _ = sample_cells(pp, n=40, seed=1)
    pts, starts = cell_test_points(pp.ld, cells, pp._cell_centroids())
    ends = np.r_[starts[1:], len(pts)]
    for c, a, b in zip(cells, starts, ends):
        S = point_coefs(pts[a:b, 0], pts[a:b, 1], pp.pp) @ F.T
        d = (S.max(1, keepdims=True) - S).min(0)
        expected = np.union1d(np.flatnonzero(d < NB_T*eh), [c])
        assert np.array_equal(nbs[c], expected)
    for kw in (dict(n_box=(120, 120)), dict(cells_per_box=1), dict(cells_per_box=64)):
        other = build_threshold_nbs(pp.ld, pp._ys_ext, pp._psi_ext, pp.pp, eh, pp._cell_centroids(), T=NB_T, **kw)[0]
        assert all(np.array_equal(x, y) for x, y in zip(nbs, other))


def test_balance_by_finite_differences(pp, solv):
    '''theta, d(theta)/dp and Z^2 of the smoothing are the balanced fields of its Phi.'''
    P = solv.pp
    _, s, p = sample_cells(pp)
    f = lambda s_, p_: pp.apply_smoothing_local(s_, p_)
    Phi, Z, th, r = f(s, p)
    dPi = (P.kappa*P.cp/P.p00**P.kappa)*p**(P.kappa - 1)

    hp = 1e-3*p
    dPhi_dp = (f(s, p + hp)[0] - f(s, p - hp)[0])/(2*hp)
    assert np.allclose(-dPhi_dp/dPi, th, rtol=1e-6)

    dth_dp = (f(s, p + hp)[2] - f(s, p - hp)[2])/(2*hp)
    assert np.allclose(dth_dp, -1/pp.g/r, rtol=1e-4)

    hs = 1e-6
    dPhi_ds = (f(s + hs, p)[0] - f(s - hs, p)[0])/(2*hs)
    c2 = 1 - s**2
    Z2 = P.Omega**2*P.a**4*c2**2 - P.a**2*c2**2/s*dPhi_ds
    assert np.allclose(Z2, Z**2, rtol=1e-5)


def test_batched_matches_local(pp, nbs):
    '''_smooth_points (all points at once, segmented sums, in chunks) = apply_smoothing_local cell by cell.'''
    cells, s, p = sample_cells(pp, n=30, seed=2)
    cells = np.repeat(cells, 3)                      # several points per cell, in no particular order
    s = np.repeat(s, 3)*np.tile([1., 1 - 1e-3, 1 + 1e-3], 30)
    p = np.repeat(p, 3)*np.tile([1., 1 + 1e-3, 1 - 1e-3], 30)
    perm = np.random.default_rng(3).permutation(len(cells))
    cells, s, p = cells[perm], s[perm], p[perm]
    for max_pairs in (4_000_000, 1000):              # one chunk; many chunks
        Phi, Z, th, r, Smax = pp._smooth_points(s, p, cells, nbs, max_pairs=max_pairs)
        for k, c in enumerate(cells):
            ref = pp.apply_smoothing_local(s[k:k+1], p[k:k+1], isub=nbs[c])
            assert np.allclose([Phi[k], Z[k], th[k]], ref[:3], rtol=1e-11, atol=0)
            assert np.isclose(r[k], ref[3], rtol=1e-7)      # d(theta)/dp loses digits to cancellation
            S = pp._psi_ext[nbs[c]] - pp.get_cost(s[k:k+1], p[k:k+1], pp._ys_ext[nbs[c], 0], pp._ys_ext[nbs[c], 1])[0]
            assert Smax[k] == S.max()


def test_gauge_invariance(pp, solv):
    '''Adding a constant to all duals leaves the diagram unchanged: Phi shifts by it, theta, Z and r do not change.'''
    C = 1234.5
    duals = np.array(solv.ld.duals, dtype=float) + C
    ld2 = _atmosphere_bgs.LaguerreDiagram(np.asarray(solv.ld.ys), duals, solv.pp, solv.sp)
    pp2 = bare_pp(solv, ld2)
    assert np.isclose(pp2.eps, pp.eps, rtol=1e-5)    # gaps are differences of psi ~ 1e5 J/kg: round-off only
    pp2.eps = pp.eps
    pp2._ys_ext, pp2._psi_ext = pp._ys_ext, pp._psi_ext + C
    _, s, p = sample_cells(pp)
    a, b = pp.apply_smoothing_local(s, p), pp2.apply_smoothing_local(s, p)
    assert np.allclose(b[0] - a[0], C, rtol=1e-8)
    for x, y in zip(a[1:], b[1:]):
        assert np.allclose(x, y, rtol=1e-7)


def test_ghost_seeds_stay_below_ground(pp):
    '''Ghost seeds (reflection below the surface) are colder than their surface cell and never outscore the owner at
    the cell centroids.'''
    n = len(pp.ld.ys)
    assert len(pp._ys_ext) > n and len(pp._ghost_parent) == len(pp._ys_ext) - n
    assert np.all(pp._ys_ext[n:, 1] < pp._ys_ext[pp._ghost_parent, 1])
    cen = pp._cell_centroids()
    ok = np.where(pp._genuine_mask() & np.isfinite(cen[:, 0]))[0]
    S = pp._psi_ext[None, :] - pp.get_cost(cen[ok, 0], cen[ok, 1], pp._ys_ext[:, 0], pp._ys_ext[:, 1])
    assert np.all(S[:, :n].max(1) > S[:, n:].max(1))


class LoopDebias(PostProcessor):
    '''_debias recomputing the largest scores cell by cell, as before they were taken from the smoothing.'''
    def _debias(self, *args, **kwargs):
        self._Smax_grid = None
        return super()._debias(*args, **kwargs)


def run_pp(solv, cls):
    dl = solv.test_data
    return cls(solv, dl.bscirc, dl.pvlevs, dl.thlevs, dl.data_dict['pvmaxth'], res=[96, 96])


@pytest.fixture(scope='module')
def post(solv):
    return run_pp(solv, PostProcessor)


def test_smooth_surface_conserves_mass(post):
    '''The geopotential offset puts the mean smooth surface pressure at that of the Laguerre diagram.'''
    mean_p = post._mean_lower_pressure(post.p_lower_eps)
    assert abs(mean_p - post.p_lower_target) <= 1e-6*post.p_lower_target
    assert np.isfinite(post.u_eps).any() and np.isfinite(post.q_isentropic).any()


def test_debias_uses_smoothing_scores(solv, post):
    '''Taking S_max from the smoothing gives the same debiased fields as recomputing it per cell.'''
    loop = run_pp(solv, LoopDebias)
    for k in ('B', 'Phi_eps', 'Z_eps', 'th_eps', 'r_eps'):
        a, b = getattr(post, k), getattr(loop, k)
        assert np.array_equal(np.isnan(a), np.isnan(b))
        assert np.allclose(a, b, rtol=1e-12, atol=0, equal_nan=True)
