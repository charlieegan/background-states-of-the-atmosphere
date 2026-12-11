'''
Compact evolution figure of an IGCM baroclinic life cycle (default LC1) over Days 0-5, formatted for a journal (full
text width, 6.7 in; Computer Modern serif at 8-10 pt; panel labels (a)-(c); no overall title).

Top (a: 'Zonal mean zonal wind', b: 'MLM state zonal wind'): zonal wind contours (every 5 m/s; solid u > 0, dashed u < 0, no zero line; each positive multiple of 10 m/s labelled once) against latitude and
pressure for all days overlaid, coloured by Day: the model zonal mean (left) and the NH MLM state (right; theta levels every 1 K by
default). Dash-dotted lines of the same colours: zonal-mean / MLM surface pressure.
Key (heading 'Day') in the top left of the left panel.
Below (c: 'Zonal wind at 850 hPa'): the zonal wind at 850 hPa (contours every 2.5 m/s; linear in log p between model levels) on a sector of two
wavelengths (120 degrees of longitude), equator to pole (north polar stereographic), one wedge per Day. The wedges are
staggered over two rows (Days 0, 2, 4 on top; Days 1, 3, 5 below, shifted by half a wedge and nested between the top
ones). The LC data hold one 60-degree wavelength of the wavenumber-6 flow, repeated to fill the
sector, so the maps have the flow's 6-fold symmetry. Colours on a scale symmetric about 0 (white). Dotted: latitude and
longitude every 30 degrees.

Data (paths.py): the MLM states <DATA_DIR>/mlm_dth<K>/ (default K = 1; --dth=2 for theta levels every 2 K, which adds the
suffix _dth2 to the file name; only Day 0 of the 2 K states is part of the published data) and the model fields
<DATA_DIR>/model_fields/ (extract_lc_model_fields.py).

Usage: python lc_u850_evolution.py [lc1|lc2] [--dth=K]
Output: <FIG_DIR>/<lc>_MLM_vs_zonal-mean_u850_evolution[_dth<K>].{pdf,png}
'''
import os
import sys
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from lc_sector_maps import SectorAxes, sector_field, centred_levels, PC
from paths import mlm_path, model_fields_path, fig_path, journal_style, label_panels

journal_style()
DTH = next((a.split('=')[1] for a in sys.argv[1:] if a.startswith('--dth=')), '1')   # default: theta levels every 1 K
args = [a for a in sys.argv[1:] if not a.startswith('--dth=')]
EXP = args[0] if args else 'lc1'
SUFFIX = '' if DTH == '1' else f'_dth{DTH}'
DAYS = range(6)
DATES = [f'200101{d:02d}00' for d in DAYS]
day_col = plt.get_cmap('viridis')(np.linspace(0, 0.92, len(DATES)))
ULEV = np.array([v for v in np.arange(-60., 61., 5.) if v != 0])   # every 5 m/s (..., -10, -5, 5, 10, ...), no zero line
P_TOP = 100.                                                     # hPa
NWAVE, LAT0, P_MAP, USTEP = 2, 0., 850., 2.5                     # 2 wavelengths, equator to pole; level (hPa); contour step

zm, mlm, maps = [], [], []
mf = xr.load_dataset(model_fields_path(EXP))
sector = float(mf.attrs['zonal_sector_deg'])
for k, date in enumerate(DATES):
    d = mf.isel(day=k)
    zm.append((d.latitude.values, d.p_zm.values/100, d.u_zm.values, d.ps_zm.values/100))
    maps.append(sector_field(d.u850, sector, NWAVE))
    m = xr.open_dataset(mlm_path(EXP, date, DTH)).sortby('latitude')
    mlm.append((m.latitude.values, m.pressure.values/100, m.zonal_wind.values.T, m.surface_pressure.values/100))
    print(f'{EXP} {date}: u{P_MAP:.0f} [{np.nanmin(maps[-1][2]):6.1f}, {np.nanmax(maps[-1][2]):5.1f}] m/s')

# ---- layout (inches): top cross-sections, then the staggered wedges, all placed explicitly -------------------------
sa = SectorAxes(sector, NWAVE, LAT0)
(bx0, by0), (bx1, by1) = sa.bxy.min(0), sa.bxy.max(0)
wr = (bx1 - bx0)/(by1 - by0)                 # wedge width / height (2 sin 60 = 1.73 for 120 degrees)
W = 6.7                                      # full text width [in]
CB_W = 0.75                                  # colorbar block to the right of the wedges [in]
GAP = 0.05                                   # horizontal gap between neighbouring wedges [in]
W_W = (W - 0.1 - CB_W - 3*GAP)/3.5           # wedge width: 3.5 wedges across (staggered rows)
H_W = W_W/wr                                 # wedge height (apex to arc) [in]
# vertical drop of the lower row's apex below the upper row's apex: the lower wedge's side lines must clear the upper
# wedges' arcs (circle of radius H_W about each upper apex); half-angle a of the wedge, tangency gives
# drop = (H_W - (W_W + GAP)/2*cos a)/sin a, plus a small margin.
a_half = np.radians(sector*NWAVE/2)                # half-angle of the wedge
DROP = (H_W - 0.5*(W_W + GAP)*np.cos(a_half))/np.sin(a_half) + 0.05
LAB = 0.17                                   # room for the day labels above / below the wedge rows
H_MAPS = LAB + DROP + H_W + LAB
H_AX, H_XLAB, H_TITLE, H_MID = 2.3, 0.4, 0.32, 0.5
H_TOP = H_TITLE + H_AX + H_XLAB
H = H_TOP + H_MID + H_MAPS
fig = plt.figure(figsize=(W, H))
fx, fy = lambda x: x/W, lambda y: y/H        # inches -> figure fraction

# top: zonal-mean and MLM u
L, R, MID_GAP = 0.55, 0.05, 0.25
pw = (W - L - R - MID_GAP)/2
y_top0 = H - H_TITLE - H_AX                  # bottom of the cross-sections [in]
top = [fig.add_axes([fx(L), fy(y_top0), fx(pw), fy(H_AX)])]
top.append(fig.add_axes([fx(L + pw + MID_GAP), fy(y_top0), fx(pw), fy(H_AX)], sharey=top[0]))
p_bot = 1.01*max(max(z[3].max() for z in zm), max(np.nanmax(x[3]) for x in mlm))
for a, S, title in ((top[0], zm, 'Zonal mean zonal wind'), (top[1], mlm, 'MLM state zonal wind')):
    labelled, placed = set(), []
    for i_day, ((la, p, u, ps), c) in enumerate(zip(S, day_col)):
        if p.ndim == 2:                                          # zonal mean: (level, latitude)
            LA = np.broadcast_to(la, p.shape)
        else:                                                    # MLM: p (pressure,), u (pressure, latitude)
            LA, p = np.meshgrid(la, p)
        cs = a.contour(LA, p, u, levels=ULEV, colors=[c], linewidths=.55,
                       linestyles=['dashed' if v < 0 else 'solid' for v in ULEV])
        # label every positive multiple of 10 m/s once: on Day 0, or on the first Day that contour appears
        todo = [v for v in cs.levels if v > 0 and v % 10 == 0 and v not in labelled
                and max((np.ptp(sg[:, 0])/90. + np.ptp(sg[:, 1])/(p_bot - P_TOP)
                         for sg in cs.allsegs[list(cs.levels).index(v)] if len(sg) > 1), default=0) > 0.06]   # skip tiny fragments
        for v in todo:                                            # one label per level, on its longest piece, at the
            seg = max(cs.allsegs[list(cs.levels).index(v)], key=len)   # point farthest from other labels, the ground
            xn, yn = seg[:, 0]/90., (p_bot - seg[:, 1])/(p_bot - P_TOP)   # and the key (panel fractions)
            ok = (yn > 0.07) & (yn < 0.97) & (xn > 0.02) & (xn < 0.98) & ~((xn < 0.17) & (yn > 0.5))
            if not ok.any():
                ok[:] = True
            d = np.full(len(seg), 0.25)
            for qx, qy in placed:
                d = np.minimum(d, np.hypot(xn - qx, yn - qy))
            score = np.where(ok, d - 0.05*np.abs(np.arange(len(seg))/len(seg) - 0.5), -np.inf)
            i = int(np.argmax(score)); xy = seg[i]; placed.append((xn[i], yn[i]))
            for t in a.clabel(cs, levels=[v], fontsize=6.5, colors='0.15', fmt=lambda v: f'${v:.0f}$',
                              manual=[tuple(xy)]):
                t.set_bbox(dict(fc='white', ec='none', pad=0.3)); t.set_zorder(10)   # readable over later Days
            labelled.add(v)
        a.plot(la, ps, c=c, lw=.6, ls='-.')
    a.set_ylim(p_bot, P_TOP); a.set_xlim(0, 90); a.set_xticks([0, 15, 30, 45, 60, 75, 90])
    a.set_xlabel(r'$\phi\,[\mathrm{degrees}]$'); a.set_title(title, pad=15)
    a.grid(lw=.3, alpha=.5)
    if a is top[0]:                                           # key in the left panel only
        a.legend(handles=[Line2D([], [], c=c, lw=1.2, label=f'${d}$') for d, c in zip(DAYS, day_col)], title='Day',
                 loc='upper left', fontsize=6.5, title_fontsize=7, handlelength=1.3, handletextpad=0.4,
                 labelspacing=0.2, borderpad=0.35, framealpha=1.).set_zorder(20)   # opaque, above the contours
top[0].set_ylabel(r'$p\,[\mathrm{hPa}]$')
plt.setp(top[1].get_yticklabels(), visible=False)

# staggered wedges of u850
lev, cmap, norm = centred_levels([x[2] for x in maps], USTEP, 0.)
block_w = 3.5*W_W + 3*GAP
x_left = (W - CB_W - block_w)/2
y_apex_top = H_MAPS - LAB + 0.15              # apex of the upper row, from the bottom of the figure [in]
axs = []
for k, ((la, lo, f), d) in enumerate(zip(maps, DAYS)):
    row, col = k % 2, k//2                    # zigzag: even days on top, odd days below and half a wedge right
    x = x_left + col*(W_W + GAP) + row*0.5*(W_W + GAP)
    y_apex = y_apex_top - row*DROP
    a = fig.add_axes([fx(x), fy(y_apex - H_W), fx(W_W), fy(H_W)], projection=sa.proj); axs.append(a)
    sa.setup(a, dlat=30., dlon=30.)
    a.spines['geo'].set_edgecolor('k'); a.spines['geo'].set_linewidth(0.6)
    im = a.contourf(lo, la, f, levels=lev, cmap=cmap, norm=norm, transform=PC)
    a.contour(lo, la, f, levels=[v for v in lev if v != 0], colors='k', linewidths=.25, transform=PC)
    if row == 0:
        fig.text(fx(x + W_W/2), fy(y_apex + 0.04), f'Day {d}', ha='center', va='bottom', fontsize=8)
    else:
        fig.text(fx(x + W_W/2), fy(y_apex - H_W - 0.04), f'Day {d}', ha='center', va='top', fontsize=8)
cax = fig.add_axes([fx(x_left + block_w + 0.15), fy(LAB), fx(0.1), fy(DROP + H_W)])
fig.colorbar(im, cax=cax, label=r'$u\,[\mathrm{m\,s^{-1}}]$',
             ticks=[v for v in lev if np.isclose(v % 10, 0) or np.isclose(v % 10, 10)])
fig.text(fx(x_left + block_w/2), fy(H_MAPS + 0.27), f'Zonal wind at {P_MAP:.0f} hPa', ha='center', va='bottom',
         fontsize=plt.rcParams['axes.titlesize'])
label_panels(fig, np.array([top]), [['(a)', '(b)']])
fig.text(fx(L) - 5/72/W, fy(H_MAPS + 0.27), '(c)', ha='right', va='bottom')   # aligned with (a)

p = fig_path(f'{EXP}_MLM_vs_zonal-mean_u850_evolution{SUFFIX}')
for ext in ('pdf', 'png'):
    fig.savefig(f'{p}.{ext}', bbox_inches='tight', pad_inches=0.02); print('saved', f'{p}.{ext}')
plt.close(fig)
