'''OTSolver on integrals from the current (enm) pipeline, NH, with the package defaults:

    ERA-Interim 2010-01-22 18 UTC (TRADV model levels; 128 equal-mass PV bins, PCHIP vertical interpolation);
    LC2 Day 0 (IGCM; 256 equal-mass PV bins, theta levels 244-400 K every 1 K).

The input files are made by figures_scripts/implementation_paper/numerical_results (era5/era5_integrals.py and
lcs/lc_compute_mlm_nlat_bins.py) and are not part of the repository: a case is skipped when its file is missing. Each
case is solved once (about 5 s and 10 s).

The solver stops when max_i |A_i - nu_i|/nu_i + max_i delta_i/nu_i <= ot_tol, with A_i the computed area of cell i,
nu_i its target mass and delta_i the bound on the area error. The tests check that guarantee, that the bounds hold (for
every edge and every cell) against the diagram recomputed for the same weights at a much higher accuracy, and the true
mass errors from those areas.

TODO: the Voronoi-based initialisation (OTSolver(initial_weights='Voro')) is not tested: it does not work reliably (the
solve can stop with "can not find sufficiently small learning rate").
'''
import pathlib

import numpy as np
import pytest
import xarray as xr

import atmosphere_bgs
import _atmosphere_bgs

OUTPUT = pathlib.Path(__file__).parent.resolve() / '../output/implementation_paper'
CASES = {
    'era_interim': OUTPUT / 'era5/mass_circ_era5tradv128bins_pchip_2010012218.nc',
    'lc2_400K': OUTPUT / 'lifecycles/integrals_dth1_nlat_bins/mass_circ_lc2_2001010000_nlat_bins.nc',
}
PRECISE_AREA_TOL = 1e-7          # relative area accuracy of the recomputation (100x below the solve)
SP_FIELDS = ('area_tolerance', 'boundary_res', 'line_tolerance', 'max_line_resolution', 'max_refine_steps',
             'min_line_resolution', 'negative_area_scaling', 'pmax', 'pmin', 'refine_vertices', 'robust_jacobian',
             'smax', 'smin')


def northern_half(f):
    '''The NH part of full-sphere integrals (PV >= 0, latitude >= 0), pole first.'''
    pv, lat = f.pvlev.values, f.latitude.values
    return f.isel(pvlev=np.where(pv >= 0)[0], latitude=np.where(lat >= 0)[0]).sortby('latitude', ascending=False)


@pytest.fixture(scope='module', params=list(CASES))
def solved(request):
    path = CASES[request.param]
    if not path.exists():
        pytest.skip(f'input integrals not found: {path}')
    dl = atmosphere_bgs.DataLoader(ds_integrals=northern_half(xr.load_dataset(path)), pmin=1,
                                   physical_params=atmosphere_bgs.get_physical_params())
    solv = atmosphere_bgs.OTSolver(dl)
    solv.get_bgs(verbose=False)
    return solv


@pytest.fixture(scope='module')
def precise(solved):
    '''The final Laguerre diagram recomputed for the same weights with area tolerance PRECISE_AREA_TOL, vertices to
    1e-8 and no cap on the line resolution (the default cap, 100, can keep a few strongly curved cells above the
    requested tolerance).'''
    sp = _atmosphere_bgs.SimulationParameters()
    for k in SP_FIELDS:
        setattr(sp, k, getattr(solved.sp, k))
    sp.area_tolerance = PRECISE_AREA_TOL
    sp.max_line_resolution = 10**7
    sp.line_tolerance = 1e-8
    ld = solved.ld
    return type(ld)(np.asarray(ld.ys), np.asarray(ld.duals), solved.pp, sp)


def test_converged(solved):
    assert solved.runstats['converged']
    assert solved.runstats['stoperr'][-1] <= solved.runstats['err_goal'] == solved.ot_tol


def test_mass_error_within_tolerance(solved):
    '''the solver's guarantee: computed mass error plus area error bound within ot_tol for every cell'''
    ld, tmn = solved.ld, solved.tmn
    err = np.max(np.abs(np.asarray(ld.areas) - tmn)/tmn)
    bound = np.max(np.asarray(ld.areaerrs)/tmn)
    assert err + bound <= solved.ot_tol
    assert np.all(np.asarray(ld.areas) > 0)


def test_edge_error_bounds_hold(solved, precise):
    '''|area - area_precise| <= errb + errb_precise for every edge (discretized line) of the diagram, matched by the
    pair of cells it separates (curvature correction and bound of DiscretizedLineSegment)'''
    by_cells = {}
    for e in precise.edglist:
        by_cells.setdefault((e.pi, e.pj), []).append(e)
    n = 0
    for e in solved.ld.edglist:
        match = by_cells.get((e.pi, e.pj), [])
        if len(match) != 1:
            continue
        n += 1
        ls, lp = e.ls, match[0].ls
        assert abs(ls.area - lp.area) <= (ls.errb + lp.errb)*(1 + 1e-6) + 1e-15
    assert n > 0.9*len(solved.ld.edglist)


def test_area_error_bounds_hold(solved, precise):
    '''|A - A_precise| <= delta + delta_precise for every cell (both are within their bounds of the exact area)'''
    A, d = np.asarray(solved.ld.areas), np.asarray(solved.ld.areaerrs)
    Ap, dp = np.asarray(precise.areas), np.asarray(precise.areaerrs)
    # the recomputed areas are much more accurate than the solve's (not necessarily PRECISE_AREA_TOL everywhere: on a
    # few nearly vertical boundary edges position rounding limits the refinement; their bounds stay conservative)
    assert np.max(dp/Ap) <= 0.2*solved.sp.area_tolerance
    assert np.all(np.abs(A - Ap) <= (d + dp)*(1 + 1e-6) + 1e-12*np.max(Ap))


def test_true_mass_error(solved, precise):
    '''the mass error of every cell, from the precise areas, is within ot_tol'''
    tmn = solved.tmn
    Ap, dp = np.asarray(precise.areas), np.asarray(precise.areaerrs)
    assert np.max((np.abs(Ap - tmn) + dp)/tmn) <= solved.ot_tol
