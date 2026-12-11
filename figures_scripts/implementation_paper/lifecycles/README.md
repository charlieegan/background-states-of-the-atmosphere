# Life-cycle (LC1, LC2) figures of the implementation paper

Figures of the NH MLM (background) states of the IGCM baroclinic life cycles LC1 and LC2, and comparisons with the model
zonal means.

| Script | Figure (in `figures/implementation_paper/lifecycles/`) |
|---|---|
| `lc_day0_mlm_state_8panel.py` | `lc1_lc2_MLM_state_day0.{pdf,png}`: Θ and Z, u and Φ, r, q at Day 0 |
| `lc_surface_vars_lc1_lc2.py` | `lc1_lc2_surface_vars_MLM_1K_2K_vs_zonal-mean_day0.{pdf,png}`: p_s, θ_s, u_s at Day 0 |
| `lc_u850_evolution.py lc1` / `lc2` | `lc{1,2}_MLM_vs_zonal-mean_u850_evolution.{pdf,png}`: u over Days 0–5 |

## Data

The scripts read only the data directory (`paths.py`). It defaults to `output/implementation_paper/lifecycles/`, and you
can set `BGS_LC_DATA` to use another directory. The data are published on Zenodo (DOI to be added). Download and unpack
them into that directory.

```
integrals_dth1/mass_circ_lc{1,2}_20010100{00..05}.nc   input of the OT solve, theta levels every 1 K, Days 0-5
integrals_dth2/mass_circ_lc{1,2}_2001010000.nc         the same, every 2 K, Day 0
model_fields/lc{1,2}_model_fields_days0-5.nc           IGCM zonal means and u at 850 hPa (extract_lc_model_fields.py)
mlm_dth1/, mlm_dth2/                                   the MLM states (as published, or re-solved; see below)
```

## Re-solving the MLM states from the published integrals

The states come from the `empirical-normal-modes` package (`enm`) and this package (`atmosphere_bgs`). With both
installed, run this from `empirical-normal-modes/figures_scripts/lifecycles/`, with `D` set to the data directory:

```
python compute_mlm_lc_equalmass.py --dth=1 --from_integrals=$D/integrals_dth1 --out_dir=$D/mlm_dth1 lc1 2001010000 2001010100 2001010200 2001010300 2001010400 2001010500
python compute_mlm_lc_equalmass.py --dth=1 --from_integrals=$D/integrals_dth1 --out_dir=$D/mlm_dth1 lc2 2001010000 2001010100 2001010200 2001010300 2001010400 2001010500
python compute_mlm_lc_equalmass.py --from_integrals=$D/integrals_dth2 --out_dir=$D/mlm_dth2 lc1 2001010000
python compute_mlm_lc_equalmass.py --from_integrals=$D/integrals_dth2 --out_dir=$D/mlm_dth2 lc2 2001010000
```

Without `--from_integrals` (and `--out_dir`), the script computes the integrals from the raw IGCM TRADV files. Their
directory is set with the environment variable `LC_DIR`. `extract_lc_model_fields.py` also needs the raw files.

Then run the figure scripts from this directory, e.g. `python lc_day0_mlm_state_8panel.py`.
