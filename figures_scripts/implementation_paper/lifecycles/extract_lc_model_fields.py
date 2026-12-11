'''
Extract the IGCM life-cycle fields that the figures compare with the MLM states, from the raw TRADV files, into
<DATA_DIR>/model_fields/<exp>_model_fields_days0-5.nc (see paths.py). Needs the raw data (enm.io.read_lc_tradv; the
directory can be set with the environment variable LC_DIR) and the empirical-normal-modes package (enm); the figure
scripts then only read the extracted files.

The LC files hold one 60-degree wavelength of the wavenumber-6 flow (enm.io.igcm_lifecycles). Per day:
    p_zm, u_zm (level, latitude)   zonal means of pressure and zonal wind on the model (sigma) levels
    ps_zm (latitude)               zonal-mean surface pressure
    theta_low_zm, u_low_zm         zonal means of theta and u on the lowest model level
    u850 (latitude, longitude)     u at 850 hPa (linear in log p in each column, NaN below the ground), one wavelength

Usage: python extract_lc_model_fields.py [lc1|lc2 ...]
'''
import os
import sys

import numpy as np
import xarray as xr
import enm
from enm.io import read_lc_tradv

from paths import EXPS, DATES, model_fields_path
from lc_sector_maps import field_on_pressure

P_MAP = 850.    # hPa


def extract(exp):
    pp = enm.get_physical_params()
    days = []
    for date in DATES:
        ds = read_lc_tradv(exp, date, physical_params=pp)
        p, u, th = ds.p.values[0], ds.u.values[0], ds.theta.values[0]      # (level, lat, lon), top -> surface
        low = int(np.argmax(p.mean(axis=(1, 2))))                         # lowest model level
        u850 = field_on_pressure(ds, 'u', P_MAP)
        days.append(xr.Dataset(
            {'p_zm': (('model_level', 'latitude'), p.mean(axis=-1), dict(units='Pa', long_name='zonal-mean pressure')),
             'u_zm': (('model_level', 'latitude'), u.mean(axis=-1), dict(units='m s-1', long_name='zonal-mean zonal wind')),
             'ps_zm': ('latitude', ds.ps.values[0].mean(axis=-1), dict(units='Pa', long_name='zonal-mean surface pressure')),
             'theta_low_zm': ('latitude', th[low].mean(axis=-1),
                              dict(units='K', long_name='zonal-mean potential temperature on the lowest model level')),
             'u_low_zm': ('latitude', u[low].mean(axis=-1),
                          dict(units='m s-1', long_name='zonal-mean zonal wind on the lowest model level')),
             'u850': (('latitude', 'longitude'), u850.values,
                      dict(units='m s-1', long_name=f'zonal wind at {P_MAP:g} hPa'))},
            coords={'latitude': ds.latitude.values, 'longitude': ds.longitude.values,
                    'model_level': np.arange(p.shape[0])}))
        print(exp, date, flush=True)
    out = xr.concat(days, dim='day').assign_coords(day=np.arange(len(DATES)), date=('day', [int(d) for d in DATES]))
    out.longitude.attrs.update(units='degrees_east', note='one wavelength of the wavenumber-6 flow (periodic over 60 deg)')
    out.attrs.update(experiment=exp, zonal_sector_deg=60., zonal_repeats=6, lowest_model_level=low,
                     source='IGCM life-cycle TRADV files (lc<n>head/out<date>), read with enm.io.read_lc_tradv')
    path = model_fields_path(exp)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    out.to_netcdf(path)
    print('saved', path)


if __name__ == '__main__':
    for exp in (sys.argv[1:] or EXPS):
        extract(exp)
