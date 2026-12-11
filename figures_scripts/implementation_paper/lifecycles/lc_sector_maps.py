'''
Helpers for maps of the IGCM life cycles on sectors of whole wavelengths (north polar stereographic wedges).

The LC data hold one wavelength (60 degrees) of the wavenumber-6 flow. sector_field repeats that wavelength to cover
nwave wavelengths (and closes the sector), so the maps show the flow's 6-fold symmetry correctly.
'''
import numpy as np
import xarray as xr
from matplotlib.path import Path
from matplotlib.colors import BoundaryNorm, ListedColormap
import matplotlib.pyplot as plt
import cartopy.crs as ccrs

PC = ccrs.PlateCarree()


def tile_sector(da, n, sector_deg):
    '''Repeat a (..., longitude) DataArray of one periodic sector n times round the circle.'''
    parts = [da.assign_coords(longitude=da.longitude.values + k*sector_deg) for k in range(n)]
    return xr.concat(parts, dim='longitude', coords='minimal', compat='override')


def sector_field(da, sector_deg, nwave):
    '''(lat, lon) DataArray of one wavelength -> lat, lon, values over nwave wavelengths, closed at the far edge.'''
    t = tile_sector(da, nwave + 1, sector_deg).sel(longitude=slice(0., sector_deg*nwave + 1e-6))
    return da.latitude.values, t.longitude.values, t.values


def field_on_pressure(ds, var, p_hPa):
    '''Model-level field (time 0) interpolated linearly in log p to p_hPa in each column -> (lat, lon) DataArray.
    (Used by extract_lc_model_fields.py on the raw data.)'''
    p = ds.p.values[0]                                                # (lev, lat, lon), top -> surface
    x = ds[var].values[0]
    lp, lt = np.log(p), np.log(p_hPa*100.)
    k = np.clip((lp < lt).sum(axis=0), 1, p.shape[0] - 1)             # first level at or below the target
    take = lambda a, i: np.take_along_axis(a, i[None], 0)[0]
    l0, l1, x0, x1 = take(lp, k - 1), take(lp, k), take(x, k - 1), take(x, k)
    out = x0 + (x1 - x0)*(lt - l0)/(l1 - l0)
    out = np.where(take(lp, np.full_like(k, p.shape[0] - 1)) >= lt, out, np.nan)   # below the ground -> NaN
    return ds[var].isel(time=0, model_level=0).copy(data=out)


class SectorAxes:
    '''Projection and outline of a wedge of nwave wavelengths from lat0 to lat1 (default: the pole).'''
    def __init__(self, sector_deg, nwave, lat0, lat1=90.):
        self.lon0, self.lon1, self.lat0, self.lat1 = 0., sector_deg*nwave, lat0, lat1
        self.proj = ccrs.NorthPolarStereo(central_longitude=0.5*(self.lon0 + self.lon1))
        ll = np.linspace(self.lon0, self.lon1, 200)
        blon = np.concatenate([ll, ll[::-1]])
        blat = np.concatenate([np.full(200, lat0), np.full(200, lat1)])
        bxy = self.proj.transform_points(PC, blon, blat)[:, :2]
        self.bxy = np.vstack([bxy, bxy[:1]])

    def setup(self, a, dlat=20., dlon=30.):
        xmin, ymin = self.bxy.min(0); xmax, ymax = self.bxy.max(0)
        a.set_xlim(xmin, xmax); a.set_ylim(ymin, ymax)
        a.set_boundary(Path(self.bxy), transform=a.transData)
        ll = np.linspace(self.lon0, self.lon1, 200)
        for L in np.arange(dlat*(np.floor(self.lat0/dlat) + 1), self.lat1 - 1e-6, dlat):   # latitude circles inside
            a.plot(ll, np.full_like(ll, L), c='0.25', lw=.5, ls=':', transform=PC)
        for L in np.arange(self.lon0, self.lon1 + 1e-6, dlon):
            a.plot([L, L], [self.lat0, self.lat1], c='0.25', lw=.5, ls=':', transform=PC)


def centred_levels(fields, step, centre=0., cmap='RdBu_r'):
    '''Contour levels every step over the range of the fields, with colours from cmap on a scale symmetric about
    centre (white), so the colour change per unit is the same above and below it.'''
    lo = step*np.floor((min(np.nanmin(f) for f in fields) - centre)/step) + centre
    hi = step*np.ceil((max(np.nanmax(f) for f in fields) - centre)/step) + centre
    lev = np.arange(lo, hi + step/2, step)
    half = max(centre - lo, hi - centre)
    mid = 0.5*(lev[1:] + lev[:-1])
    cmap = ListedColormap(plt.get_cmap(cmap)((mid - (centre - half))/(2*half)))
    return lev, cmap, BoundaryNorm(lev, cmap.N)
