# Data-preparation figure (implementation paper)

`data_prep_cells_seeds.py` plots the Laguerre cells in (s, p) and the seeds in (Z, θ), coloured by PV, for LC1 at
Day 0. The top row is without interpolation of the mass integrals and the bottom row is with interpolation (about 50
seeds per θ level plus a row of seeds above the data). The PV of each seed (and cell) is `atmosphere_bgs.DataLoader.q`.

Input: `integrals_dth4/mass_circ_lc1_2001010000.nc` (θ levels every 4 K; `--dth=2` uses `integrals_dth2`) from the life-cycle data (see `../lifecycles/README.md`; set
`BGS_LC_DATA` if it is not in `output/implementation_paper/lifecycles`). The script keeps every 4th of the 40 PV
contours, which gives exactly the 10-bin integrals, and solves the two OT problems (under a minute). The cells are
cached in `output/implementation_paper/data_preparation/`; pass `--resolve` to recompute them.

    python data_prep_cells_seeds.py [--resolve]

Output: `figures/implementation_paper/data_preparation/data_prep_cells_seeds.{pdf,png}`.
