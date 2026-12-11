'''
The NH MLM states of the IGCM life cycles LC1 (left column) and LC2 (right column) at Day 0, computed on theta levels
every 1 K, against latitude:
  (a, b) potential temperature Theta (colour; black contours every 10 K) and zonal angular momentum Z (dashed contours
         every 3e8 m^2 s^-1, labelled in units of 1e9 m^2 s^-1), against pressure;
  (c, d) zonal wind u (colour; black contours every 5 m/s, dashed u < 0, no zero line) and geopotential Phi (dotted
         contours every 2e4 m^2 s^-2, labelled in units of 1e4 m^2 s^-2), against pressure;
  (e, f) isentropic density r = -(1/g) dp/dtheta (colour and contours), against potential temperature;
  (g, h) potential vorticity q (colour and contours, PVU), against potential temperature. This is the MLM's
         isentropic_ertel_potential_vorticity: Ertel PV below the Lait reference theta and Lait-modified PV above it.
Pressure axes are logarithmic (1030 to 100 hPa); the thin black line is the MLM surface pressure. Each row has one
colour scale for both life cycles.

Formatted for a journal: full text width (6.7 in), Computer Modern serif at 8-10 pt, panel labels (a)-(h).

Data (paths.py): <DATA_DIR>/mlm_dth1/mlm_nh_<exp>_2001010000.nc.
Usage: python lc_day0_mlm_state_8panel.py
Output: <FIG_DIR>/lc1_lc2_MLM_state_day0.{pdf,png}
'''
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
from matplotlib.ticker import FixedLocator, NullLocator, FixedFormatter

from paths import EXPS, mlm_path, fig_path, journal_style, label_panels

journal_style()
CONTOUR_LW = .3                                              # line width of all contours
DATE = '2001010000'
P_BOT, P_TOP = 1030., 100.                                   # hPa
P_TICKS = [1000, 850, 700, 500, 300, 200, 100]
TH_LIM = (255., 400.)
TH_LEV = np.arange(255., 400.1, 5.)                          # colour bands of Theta [K]
Z_LEV = np.arange(3e8, 3e9, 3e8)                             # Z contours [m^2 s^-1]
U_STEP = 2.5                                                 # colour bands of u [m/s]; contours every 5 m/s
PHI_LEV = np.arange(2e4, 2e5, 2e4)                           # Phi contours [m^2 s^-2]
R_LEV = np.array([10, 15, 20, 30, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000.])   # kg m^-2 K^-1
Q_LEV = np.array([0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 12, 15, 20.])                   # PVU

mlm = {e: xr.open_dataset(mlm_path(e, DATE, 1)).sortby('latitude') for e in EXPS}


def pfield(m, name):
    '''(pressure [hPa], latitude) grid and field on pressure levels.'''
    lat, p = np.meshgrid(m.latitude.values, m.pressure.values/100.)
    return lat, p, m[name].transpose('pressure', 'latitude').values


def thfield(m, name, scale=1.):
    lat, th = np.meshgrid(m.latitude.values, m.potential_temperature.values)
    return lat, th, m[name].transpose('potential_temperature', 'latitude').values*scale


def band_norm(lev, cmap):
    return BoundaryNorm(lev, plt.get_cmap(cmap).N, extend='neither')


fig, axs = plt.subplots(4, 2, figsize=(6.7, 8.6), sharex=True, sharey='row', layout='constrained')

# (a, b) Theta and Z
for j, e in enumerate(EXPS):
    a = axs[0, j]; m = mlm[e]
    lat, p, th = pfield(m, 'potential_temperature_field')
    cf_th = a.contourf(lat, p, th, levels=TH_LEV, cmap='RdYlBu_r', norm=band_norm(TH_LEV, 'RdYlBu_r'))
    a.contour(lat, p, th, levels=np.arange(260., 400.1, 10.), colors='k', linewidths=CONTOUR_LW)
    cz = a.contour(lat, p, pfield(m, 'zonal_angular_momentum')[2], levels=Z_LEV, colors='k', linewidths=CONTOUR_LW,
                   linestyles='--')
    a.clabel(cz, fontsize=6, fmt=lambda v: f'${v/1e9:.1f}$', inline_spacing=2)

# (c, d) u and Phi
u_all = np.concatenate([mlm[e].zonal_wind.values.ravel() for e in EXPS])
u_lo, u_hi = U_STEP*np.floor(np.nanmin(u_all)/U_STEP), U_STEP*np.ceil(np.nanmax(u_all)/U_STEP)
U_LEV = np.arange(u_lo, u_hi + U_STEP/2, U_STEP)
half = max(-u_lo, u_hi)
mid = 0.5*(U_LEV[1:] + U_LEV[:-1])
u_cmap = matplotlib.colors.ListedColormap(plt.get_cmap('RdBu_r')((mid + half)/(2*half)))   # white at u = 0
for j, e in enumerate(EXPS):
    a = axs[1, j]; m = mlm[e]
    lat, p, u = pfield(m, 'zonal_wind')
    cf_u = a.contourf(lat, p, u, levels=U_LEV, cmap=u_cmap, norm=BoundaryNorm(U_LEV, u_cmap.N))
    ulev = [v for v in np.arange(5*np.floor(u_lo/5), u_hi + 1e-6, 5.) if v != 0]
    cu = a.contour(lat, p, u, levels=ulev, colors='k', linewidths=CONTOUR_LW,
                   linestyles=['--' if v < 0 else '-' for v in ulev])
    cp = a.contour(lat, p, pfield(m, 'geopotential')[2], levels=PHI_LEV, colors='0.2', linewidths=CONTOUR_LW,
                   linestyles=':')
    a.clabel(cp, fontsize=6, fmt=lambda v: f'${v/1e4:.0f}$', inline_spacing=2)

for i in (0, 1):
    for j, e in enumerate(EXPS):
        a = axs[i, j]
        a.plot(mlm[e].latitude.values, mlm[e].surface_pressure.values/100., c='k', lw=.7)
        a.set_yscale('log')
        a.set_ylim(P_BOT, P_TOP)
        a.yaxis.set_major_locator(FixedLocator(P_TICKS))
        a.yaxis.set_major_formatter(FixedFormatter([f'${t}$' for t in P_TICKS]))
        a.yaxis.set_minor_locator(NullLocator())
    axs[i, 0].set_ylabel(r'$p\,[\mathrm{hPa}]$')

# (e, f) r and (g, h) q
for j, e in enumerate(EXPS):
    m = mlm[e]
    lat, th, r = thfield(m, 'isentropic_density')
    a = axs[2, j]
    cf_r = a.contourf(lat, th, r, levels=R_LEV, cmap='YlGnBu', norm=band_norm(R_LEV, 'YlGnBu'), extend='both')
    a.contour(lat, th, r, levels=R_LEV, colors='k', linewidths=CONTOUR_LW)
    lat, th, q = thfield(m, 'isentropic_ertel_potential_vorticity', 1e6)
    a = axs[3, j]
    cf_q = a.contourf(lat, th, q, levels=Q_LEV, cmap='YlOrRd', norm=band_norm(Q_LEV, 'YlOrRd'), extend='max')
    a.contour(lat, th, q, levels=Q_LEV[1:], colors='k', linewidths=CONTOUR_LW)
for i in (2, 3):
    axs[i, 0].set_ylim(*TH_LIM)
    axs[i, 0].set_ylabel(r'$\theta\,[\mathrm{K}]$')

for j, e in enumerate(EXPS):
    axs[0, j].set_title(e.upper(), pad=15)
    axs[-1, j].set_xlabel(r'$\phi\,[\mathrm{degrees}]$')
for a in axs.ravel():
    a.set_xlim(0, 90); a.set_xticks(range(0, 91, 15))

cb = dict(aspect=25, pad=0.02)
fig.colorbar(cf_th, ax=axs[0, :], label=r'$\Theta\,[\mathrm{K}]$', ticks=np.arange(260, 401, 20), **cb)
fig.colorbar(cf_u, ax=axs[1, :], label=r'$u\,[\mathrm{m\,s^{-1}}]$',
             ticks=[v for v in U_LEV if np.isclose(v % 10, 0) or np.isclose(v % 10, 10)], **cb)
fig.colorbar(cf_r, ax=axs[2, :], label=r'$r\,[\mathrm{kg\,m^{-2}\,K^{-1}}]$', ticks=R_LEV[::2],
             format=lambda v, _: f'${v:g}$', spacing='uniform', **cb)
fig.colorbar(cf_q, ax=axs[3, :], label=r'$q\,[\mathrm{PVU}]$', ticks=Q_LEV[::2],
             format=lambda v, _: f'${v:g}$', spacing='uniform', **cb)
label_panels(fig, axs, [[f'({"abcdefgh"[2*i + j]})' for j in range(2)] for i in range(4)])

p = fig_path('lc1_lc2_MLM_state_day0')
for ext in ('pdf', 'png'):
    fig.savefig(f'{p}.{ext}', bbox_inches='tight', pad_inches=0.02); print('saved', f'{p}.{ext}')
plt.close(fig)
