'''
Surface variables of the IGCM life cycles LC1 (left column) and LC2 (right column) at Day 0 against latitude: surface
pressure p_s (top), surface potential temperature theta_s (middle) and surface zonal wind u_s (bottom). Each panel
compares the model zonal mean (p_s, and theta and u on the lowest model level; translucent red) with the NH MLM states
computed on theta levels every 1 K (blue) and every 2 K (grey dashed), drawn back to front in that order. Only the
columns are titled (LC1, LC2); both columns share the axis limits of each row.

Formatted for a journal: full text width (6.7 x 4.9 in), Computer Modern serif at 8-10 pt, panel labels (a)-(f).

Data (paths.py): <DATA_DIR>/mlm_dth1/, mlm_dth2/ and model_fields/.
Usage: python lc_surface_vars_lc1_lc2.py
Output: <FIG_DIR>/lc1_lc2_surface_vars_MLM_1K_2K_vs_zonal-mean_day0.{pdf,png}
'''
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from paths import EXPS, mlm_path, model_fields_path, fig_path, journal_style, label_panels

journal_style()
DATE, DAY = '2001010000', 0
# back to front: zonal mean (translucent red), 1 K (blue), 2 K (grey dashed)
ZM_KW = dict(c='tab:red', alpha=0.35, lw=2.4, zorder=1)
RUNS = ((1, r'MLM state, $\Delta\theta = 1$ K', dict(c='tab:blue', lw=1.0, zorder=2)),
        (2, r'MLM state, $\Delta\theta = 2$ K', dict(c='0.35', lw=0.8, ls=(0, (3.5, 2)), zorder=3)))
VARS = (('surface_pressure', 'ps_zm', 0.01, r'$p_s\,[\mathrm{hPa}]$'),
        ('surface_potential_temperature', 'theta_low_zm', 1., r'$\theta_s\,[\mathrm{K}]$'),
        ('surface_zonal_wind', 'u_low_zm', 1., r'$u_s\,[\mathrm{m\,s^{-1}}]$'))

fig, axs = plt.subplots(3, 2, figsize=(6.7, 4.9), sharex=True, sharey='row', layout='constrained')   # same limits per row
for j, exp in enumerate(EXPS):
    zm = xr.load_dataset(model_fields_path(exp)).isel(day=DAY)
    mlm = [(xr.open_dataset(mlm_path(exp, DATE, dth)).sortby('latitude'), lab, kw) for dth, lab, kw in RUNS]
    for i, (name, zname, sc, ylab) in enumerate(VARS):
        a = axs[i, j]
        a.plot(zm.latitude.values, zm[zname].values*sc, label='zonal mean', **ZM_KW)
        for m, lab, kw in mlm:
            a.plot(m.latitude.values, m[name].values*sc, label=lab, **kw)
        if name == 'surface_zonal_wind':
            a.axhline(0, c='k', lw=.4, zorder=0)
        if j == 0:
            a.set_ylabel(ylab)                                            # shared rows: label the left column only
        a.set_xlim(0, 90); a.set_xticks(range(0, 91, 15))
        a.grid(lw=.3, alpha=.5)
    axs[0, j].set_title(exp.upper(), pad=15)
    axs[-1, j].set_xlabel(r'$\phi\,[\mathrm{degrees}]$')
axs[0, 0].legend(loc='upper left', handlelength=2.2, borderpad=0.4, labelspacing=0.3, framealpha=1)
label_panels(fig, axs, [[f'({"abcdef"[2*i + j]})' for j in range(2)] for i in range(3)])
p = fig_path(f'lc1_lc2_surface_vars_MLM_1K_2K_vs_zonal-mean_day{DAY}')
for ext in ('pdf', 'png'):                                                  # vector for the paper, raster for viewing
    fig.savefig(f'{p}.{ext}', bbox_inches='tight', pad_inches=0.02); print('saved', f'{p}.{ext}')
plt.close(fig)
