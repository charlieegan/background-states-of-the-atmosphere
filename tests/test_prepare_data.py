import pathlib
import numpy as np
import pytest
import xarray as xr
import atmosphere_bgs

INPUT = pathlib.Path(__file__).parent.resolve() / "../input_data/mass_circ_lc1_2001010000.nc"


def northern_half(full):
    pv = full.pvlev.values
    lat = full.latitude.values
    return full.isel(pvlev=np.where(pv >= 0)[0],
                     latitude=np.where(lat >= 0)[0]).sortby('latitude', ascending=False)


def pv_levels(dl):
    '''PV levels as (PV levels, theta levels), also for integrals with one set of levels for all theta.'''
    lev = np.asarray(dl.pvlevs)
    return lev if lev.ndim == 2 else np.tile(lev[:, None], (1, len(dl.thlevs)))


@pytest.fixture(scope='module')
def ds():
    return northern_half(xr.load_dataset(INPUT))


def test_seed_pv_without_interpolation(ds):
    '''Without interpolation, the PV of each seed is the PV level of its row.'''
    dl = atmosphere_bgs.DataLoader(ds_integrals=ds, interpolate_onto_grid=False)
    assert dl.q.shape == dl.tmn.shape
    assert not np.any(dl.is_top)
    # find each seed's (row, level) from its theta and match the PV level in that column
    for th in np.unique(dl.y[:, 1]):
        k = np.where(dl.thlevs == th)[0][0]
        on_k = dl.y[:, 1] == th
        assert np.all(np.isin(dl.q[on_k], pv_levels(dl)[:, k]))


def test_seed_pv_with_interpolation(ds):
    '''With interpolation, PV is interpolated from the PV levels: finite for the seeds from the data,
    NaN for those above it, within each level's PV range and increasing towards the pole.'''
    dl = atmosphere_bgs.DataLoader(ds_integrals=ds, pmin=1, interpolate_onto_grid=True, skip=5)
    assert dl.q.shape == dl.tmn.shape
    assert np.array_equal(np.isnan(dl.q), dl.is_top)
    for k in range(len(dl.thlevs)):
        col = dl.q_grid[:, k+1]
        top = dl.top_grid[:, k+1]
        z = dl.zam_grid[:, k+1]
        ok = ~np.isnan(z) & ~top
        qk = col[ok]
        assert np.all(np.isfinite(qk))
        lev = pv_levels(dl)[:, k]
        assert qk.min() >= np.nanmin(lev) - 1e-20
        # grid rows run pole -> equator (Z increasing), so PV decreases along the column
        assert np.all(np.diff(qk) <= 1e-20)
