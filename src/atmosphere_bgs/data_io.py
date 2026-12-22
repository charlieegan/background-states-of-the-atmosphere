from matplotlib.pyplot import grid
import numpy as np
import xarray as xr
import os
import _atmosphere_bgs
from atmosphere_bgs import physical_params as _physical_params

'''
Script with helper functions for data input and output for background state code.
Main functions are

    get_mlm_data_dict - defines a dictionary of variables from the output of the post-processing step
    save_bgs_to_netCDF - truns the dictionary output by get_mlm_data_dict into an xarray dataset and saves it in netCDF
    join_hemispheres - joins the northern and (mirrored) southern hemisphere datasets into one global state
    reconstruct_laguerre_diagram - reconstructs Laguerre diagram from generators and domain information saved in the netCDF file
    save_rasterized_sdot_bgs_to_netCDF - rasterizes semi-dicrete optimal transport solution and saves it to netCDF
'''

def save_bgs_to_netCDF(data_dict,experiment_type=None,file_path=None):
    """Creates an xarray.Dataset for the background state.

    All numpy data arrays are passed as explicit inputs.
 
    file_path : str
        Optional path to save the dataset as a NetCDF file. If None, the dataset is returned without saving.
    """
    if experiment_type is None:
        experiment_type = 'unspecified'
        
    # Helper function to fall back to zeros if an input array is missing
    def _get_data(arr, shape=0):
        return np.nan*np.zeros(shape) if arr is None else arr

    # Store long double arrays (e.g. from a long double OT solve) as float64: netCDF has no long
    # double type
    def _to_float64(v):
        if isinstance(v, np.ndarray) and np.issubdtype(v.dtype, np.floating) and v.dtype.itemsize > 8:
            return v.astype(np.float64)
        return v
    data_dict = {k: _to_float64(v) for k, v in data_dict.items()}
    
    # -------------------------------------------------------------------------
    # 0. Extract coordinate levels and Laguerre cell seed indices from the dictionary (Defaults to None if missing)
    # -------------------------------------------------------------------------
    latitude_levels = data_dict.get("latitude_levels")
    pressure_levels = data_dict.get("pressure_levels")
    potential_temperature_levels = data_dict.get("potential_temperature_levels")
    eta_levels = data_dict.get("eta_levels")
    ld_duals = data_dict.get("ld_duals")

    # Calculate sizes from vector lengths (safely defaults to None if vector is missing)
    n_lat = len(latitude_levels) if latitude_levels is not None else 0
    n_pres = len(pressure_levels) if pressure_levels is not None else 0
    n_theta = len(potential_temperature_levels) if potential_temperature_levels is not None else 0
    n_eta = len(eta_levels) if eta_levels is not None else 0
    n_duals = len(ld_duals) if ld_duals is not None else 1

    # -------------------------------------------------------------------------
    # 1. Define Coordinates Dictionary
    # -------------------------------------------------------------------------
    coords_dict = dict()
    if latitude_levels is not None:
        coords_dict["latitude"] = latitude_levels
    if pressure_levels is not None:
        coords_dict["pressure"] = pressure_levels
    if potential_temperature_levels is not None:
        coords_dict["potential_temperature"] = potential_temperature_levels
    if eta_levels is not None:
        coords_dict["eta"] = eta_levels
    if ld_duals is not None:
        coords_dict["ld_seed_index"] = np.arange(n_duals-1)
        coords_dict["ld_dual_index"] = np.arange(n_duals)
        coords_dict["ld_lim_index"] = np.arange(2)
        coords_dict["ld_p00_index"] = np.arange(1)

    # -------------------------------------------------------------------------
    # 2. Define Data Variables
    # -------------------------------------------------------------------------
    data_vars_dict = {
        # Zonal Angular Momentum
        "zonal_angular_momentum": (
            ("latitude", "pressure"),
            _get_data(data_dict.get("zonal_angular_momentum"), shape=(n_lat, n_pres)),
            {"units": "m2 s-1"},
        ),
        "isentropic_zonal_angular_momentum": (
            ("latitude", "potential_temperature"),
            _get_data(data_dict.get("isentropic_zonal_angular_momentum"), shape=(n_lat, n_theta)),
            {"units": "m2 s-1"},
        ),
        "eta_level_zonal_angular_momentum": (
                    ("latitude", "eta"),
                    _get_data(data_dict.get("eta_level_zonal_angular_momentum"), shape=(n_lat, n_eta)),
                    {"units": "m2 s-1"},
                ),
        "surface_zonal_angular_momentum": (
            ("latitude",),
            _get_data(data_dict.get("surface_zonal_angular_momentum"), shape=(n_lat,)),
            {"units": "m2 s-1"},
        ),
        # Zonal Wind
        "zonal_wind": (
            ("latitude", "pressure"),
            _get_data(data_dict.get("zonal_wind"), shape=(n_lat, n_pres)),
            {"units": "m s-1"},
        ),
        "isentropic_zonal_wind": (
            ("latitude", "potential_temperature"),
            _get_data(data_dict.get("isentropic_zonal_wind"), shape=(n_lat, n_theta)),
            {"units": "m s-1"},
        ),
        "eta_level_zonal_wind": (
            ("latitude", "eta"),
            _get_data(data_dict.get("eta_level_zonal_wind"), shape=(n_lat, n_eta)),
            {"units": "m s-1"},
        ),
        "surface_zonal_wind": (
            ("latitude",),
            _get_data(data_dict.get("surface_zonal_wind"), shape=(n_lat,)),
            {"units": "m s-1"},
        ),
        # Potential temperature
        "potential_temperature_field": (
            ("latitude", "pressure"),
            _get_data(data_dict.get("potential_temperature"), shape=(n_lat, n_pres)),
            {"units": "Kelvin"},
        ),
        "eta_level_potential_temperature_field": (
            ("latitude", "eta"),
            _get_data(data_dict.get("eta_level_potential_temperature"), shape=(n_lat, n_eta)),
            {"units": "Kelvin"},
        ),
        "surface_potential_temperature": (
            ("latitude",),
            _get_data(data_dict.get("surface_potential_temperature"), shape=(n_lat,)),
            {"units": "Kelvin"},
        ),
        # Potential Vorticity
        "ertel_potential_vorticity": (
            ("latitude", "pressure"),
            _get_data(data_dict.get("ertel_potential_vorticity"), shape=(n_lat, n_pres)),
            {"units": "PVU"},
        ),
        "isentropic_ertel_potential_vorticity": (
            ("latitude", "potential_temperature"),
            _get_data(data_dict.get("isentropic_ertel_potential_vorticity"), shape=(n_lat, n_theta)),
            {"units": "K m2 kg-1 s-1",
             "long_name": "Lait-modified potential vorticity on isentropic levels (equal to Ertel "
                          "PV below the Lait reference theta; 1 PVU = 1e-6 K m2 kg-1 s-1)"},
        ),
        "eta_level_ertel_potential_vorticity": (
            ("latitude", "eta"),
            _get_data(data_dict.get("eta_level_ertel_potential_vorticity"), shape=(n_lat, n_eta)),
            {"units": "PVU"},
        ),
        # Isentropic Density
        "isentropic_density": (
            ("latitude", "potential_temperature"),
            _get_data(data_dict.get("isentropic_density"), shape=(n_lat, n_theta)),
            {"units": "kg m-2 K-1", "long_name": "isentropic density, -(1/g) dp/dtheta"},
        ),
        "surface_isentropic_density": (
            ("latitude",),
            _get_data(data_dict.get("surface_isentropic_density"), shape=(n_lat,)),
            {"units": "kg m-2 K-1", "long_name": "isentropic density, -(1/g) dp/dtheta"},
        ),
        # Geopotential
        "geopotential": (
            ("latitude", "pressure"),
            _get_data(data_dict.get("geopotential"), shape=(n_lat, n_pres)),
            {"units": "m2 s-2"},
        ),
        "isentropic_geopotential": (
            ("latitude", "potential_temperature"),
            _get_data(data_dict.get("isentropic_geopotential"), shape=(n_lat, n_theta)),
            {"units": "m2 s-2"},
        ),
        # Pressure
        "isentropic_pressure": (
            ("latitude", "potential_temperature"),
            _get_data(data_dict.get("isentropic_pressure"), shape=(n_lat, n_theta)),
            {"units": "Pascals"},
        ),
        "surface_pressure": (
            ("latitude",),
            _get_data(data_dict.get("surface_pressure"), shape=(n_lat,)),
            {"units": "Pascals"},
        ),
        "eta_level_pressure": (
            ("latitude", "eta"),
            _get_data(data_dict.get("eta_level_pressure"), shape=(n_lat, n_eta)),
            {"units": "Pascals"},
        ),
        # Variables for reconstructing Laguerre diagram
        "ld_duals": (
                    ("ld_dual_index",),
                    _get_data(data_dict.get("ld_duals"), shape=(n_duals,)),
                    {"units": "m2 s-2"}
                ),
        "ld_zonal_angular_momentum": (
            ("ld_seed_index",),
            _get_data(data_dict.get("ld_seeds"), shape=(n_duals-1, 2))[:,0],
            {"units": "m2 s-1"}
        ),
        "ld_potential_temperature": (
                    ("ld_seed_index",),
                    _get_data(data_dict.get("ld_seeds"), shape=(n_duals-1, 2))[:,1],
                    {"units": "K"}
                ),
        "ld_eps": (
                    ("ld_seed_index",),
                    _get_data(data_dict.get("ld_eps"), shape=(n_duals-1,)),
                    {"units": "dimensionless",
                     "long_name": "smoothing parameter of each seed (softmax temperature / (g H))"}
                ),
        "ld_slims": (
            ("ld_lim_index",),
            _get_data(data_dict.get("ld_slims"), shape=(2,)),
            {"units": "dimensionless"}
        ),
        "ld_plims": (
            ("ld_lim_index",),
            _get_data(data_dict.get("ld_plims"), shape=(2,)),
            {"units": "Pascals"}
        ),
        "ld_pbounds": (
                    ("ld_lim_index",),
                    _get_data(data_dict.get("ld_pbounds"), shape=(2,)),
                    {"units": "Pascals"}
                ),
        "ld_p00": (
                    ("ld_p00_index",),
                    _get_data(data_dict.get("ld_p00"), shape=(1,)),
                    {"units": "Pascals"}
                )
    }
    
    if data_dict.get("ld_boundary_res") is not None:
        data_vars_dict["ld_boundary_res"] = (("ld_p00_index",), np.asarray(data_dict["ld_boundary_res"]).reshape(1),
                                             {"description": "OTSolver boundary_res of the solve (negative: exact lower boundary)"})

    if data_dict.get("ld_ertel_potential_vorticity") is not None:
        data_vars_dict["ld_ertel_potential_vorticity"] = (
                                                            ("ld_seed_index",),
                                                            _get_data(data_dict.get("ld_ertel_potential_vorticity"), shape=(n_duals-1,)),
                                                            {"units": "PVU"}
                                                        )
    
    # Per-variable attribute overrides supplied with the data (e.g. units that depend on where
    # the data came from), as data_dict['attrs'] = {variable name: {attribute: value}}
    for var_name, attrs in data_dict.get("attrs", {}).items():
        if var_name in data_vars_dict:
            dims, values, var_attrs = data_vars_dict[var_name]
            data_vars_dict[var_name] = (dims, values, {**var_attrs, **attrs})

    # Delete data variables that have missing dimensions (i.e., if the corresponding coordinate is None)
    data_vars_dict_filtered = dict()
    for var_name, var_tuple in data_vars_dict.items():
        if all(dim in coords_dict for dim in var_tuple[0]):
            data_vars_dict_filtered[var_name] = var_tuple

    # -------------------------------------------------------------------------
    # 3. Assemble Dataset
    # -------------------------------------------------------------------------
    ds = xr.Dataset(data_vars=data_vars_dict_filtered, coords=coords_dict)
    ds.attrs["experiment_type"] = experiment_type
    # physical constants used throughout the calculation (physical_params_<key>)
    if data_dict.get("physical_params") is not None:
        ds.attrs.update(_physical_params.to_attrs(data_dict["physical_params"]))
    
    if file_path is not None:
        # Create parent directories if they do not exist
        output_dir = os.path.dirname(file_path)
        if output_dir and not os.path.exists(output_dir):
            os.makedirs(output_dir)

        # Export to netCDF
        ds.to_netcdf(file_path)
        print(f"Successfully saved dataset to: {file_path}")
    else:
        print("No file path specified. Dataset generated in memory only.")

    return ds

def get_mlm_data_dict(mlm):
    '''Function to define data dictionary from smooth MLM solution that is formatted to be saved as a netCDF file'''
    data_dict = dict()
    
    ## Coordinates
    data_dict['latitude_levels'] = np.unique(mlm.lg)
    data_dict['pressure_levels'] = np.unique(mlm.pg)
    data_dict['potential_temperature_levels'] = np.sort(mlm.thlevs)
    
    ## Interior variables in latitude/pressure coordinates
    surf_mask = mlm.surf_mask.T
    data_dict['zonal_angular_momentum'] = surf_mask*mlm.Z_eps.T
    data_dict['zonal_wind'] = surf_mask*mlm.u_eps.T
    data_dict['potential_temperature'] = surf_mask*mlm.th_eps.T
    data_dict['geopotential'] = surf_mask*mlm.Phi_eps.T
    
    ## Interior variables in latitude/theta coordinates
    data_dict['isentropic_zonal_angular_momentum'] = np.flip(mlm.Z_isentropic.T,axis=1)
    data_dict['isentropic_zonal_wind'] = np.flip(mlm.u_isentropic.T,axis=1)
    # Lait-modified PV in SI units: q_isentropic is interpolated from the input PV contour levels
    # (both the legacy IDL files and the Python integrals); see save_bgs_to_netCDF for the label
    data_dict['isentropic_ertel_potential_vorticity'] = np.flip(mlm.q_isentropic.T,axis=1)
    data_dict['isentropic_density'] = np.flip(mlm.r_isentropic.T,axis=1)
    data_dict['isentropic_pressure'] = np.flip(mlm.p_isentropic.T,axis=1)
    
    ## Surface variables
    data_dict['surface_zonal_angular_momentum'] = mlm.Z_lower_eps
    data_dict['surface_zonal_wind'] = mlm.u_lower_eps
    data_dict['surface_pressure'] = mlm.p_lower_eps
    data_dict['surface_potential_temperature'] = mlm.th_lower_eps
    data_dict['surface_isentropic_density'] = mlm.r_lower_eps

    ## Physical and simulation parameters needed for reconstructing Laguerre diagrams
    data_dict['ld_slims'] = np.array([mlm.sp.smin,mlm.sp.smax])
    data_dict['ld_plims'] = np.array([mlm.sp.pmin,mlm.sp.pmax]) # limits for generating Laguerre tessellation
    data_dict['ld_pbounds'] = np.array([mlm.pmin,mlm.pmax]) # bounds for defining grid
    data_dict['ld_p00'] = np.array([mlm.pp.p00])
    data_dict['ld_boundary_res'] = np.array([mlm.sp.boundary_res])
    data_dict['physical_params'] = dict(mlm.physical_params) # saved as global attributes
    
    ## Seeds and weights for Laguerre diagram
    data_dict['ld_seeds'] = mlm.ld.ys
    data_dict['ld_duals'] = mlm.ld.duals
    data_dict['ld_eps'] = np.broadcast_to(np.asarray(mlm.eps, dtype=float), (len(mlm.ld.ys),)).copy()
    
    return data_dict

def join_hemispheres(ds_nh, ds_sh, pressure_levels=None, file_path=None):
    '''Join two hemispheric background states into one global state.

    ds_nh, ds_sh : Datasets from save_bgs_to_netCDF for the northern and southern hemisphere.
        ds_sh is the solution of the mirrored problem (latitudes as |lat|, PV levels as |PV|),
        as obtained by flipping the sign of PV and latitude of the southern hemisphere input data.
    pressure_levels : 1-d array of pressure levels (Pa) for the joined state. Default: as many
        levels as the finer of the two inputs, evenly spaced in log(p) (i.e. in pseudo-height, as
        the PostProcessor grid is) between the smallest and largest pressure levels of the two.
    file_path : optional path to save the joined Dataset as netCDF.

    The southern hemisphere is mapped back by latitude -> -latitude and Ertel PV -> -PV. Zonal
    angular momentum (and hence zonal wind), potential temperature, density, pressure and
    geopotential are unchanged by the mirroring, as absolute angular momentum
    (u + Omega a cos(lat)) a cos(lat) is symmetric about the equator.

    The PostProcessor puts each hemisphere on its own pressure grid and its own theta levels:
        - (latitude, pressure) fields are interpolated linearly in log(p) onto pressure_levels,
          with NaN outside each hemisphere's own pressure range. NaN (below ground) propagates to
          interpolated points next to it, so the masked region can grow by up to one level.
        - (latitude, potential_temperature) fields are put on the union of the two sets of theta
          levels, with NaN on levels a hemisphere does not have.
    Each hemisphere's Laguerre diagram is kept separately, as the ld_* variables with suffix _nh
    or _sh (and dimensions ld_*_index_nh/_sh), so reconstruct_laguerre_diagram can be applied to
    either after renaming them back.
    '''
    def is_ld(name):
        return name.startswith('ld_')

    halves = {}
    for hem, ds in (('nh', ds_nh), ('sh', ds_sh)):
        if np.any(ds['latitude'].values < 0):
            raise ValueError(f'ds_{hem} must have latitudes >= 0 (the southern hemisphere as |lat|).')
        ds = ds.copy()
        if hem == 'sh':
            ds = ds.assign_coords(latitude=-ds['latitude'].values)
            for name in ds.data_vars:
                if 'ertel_potential_vorticity' in name:
                    ds[name] = -ds[name]
        halves[hem] = ds.sortby('latitude')

    # Common pressure grid, interpolating linearly in log(p)
    if 'pressure' in ds_nh.dims and 'pressure' in ds_sh.dims:
        if pressure_levels is None:
            p_lo = min(float(ds['pressure'].min()) for ds in halves.values())
            p_hi = max(float(ds['pressure'].max()) for ds in halves.values())
            n_p = max(ds.sizes['pressure'] for ds in halves.values())
            pressure_levels = np.exp(np.linspace(np.log(p_lo), np.log(p_hi), n_p))
        log_p = np.log(np.asarray(pressure_levels, dtype=float))
        for hem, ds in halves.items():
            p_vars = [name for name in ds.data_vars if 'pressure' in ds[name].dims]
            interp = (ds[p_vars].assign_coords(log_pressure=('pressure', np.log(ds['pressure'].values)))
                      .swap_dims(pressure='log_pressure').drop_vars('pressure')
                      .interp(log_pressure=log_p, method='linear')
                      .swap_dims(log_pressure='pressure').drop_vars('log_pressure')
                      .assign_coords(pressure=np.asarray(pressure_levels, dtype=float)))
            halves[hem] = ds.drop_vars(p_vars + ['pressure']).merge(interp)

    # Common theta levels: the union of both sets
    if 'potential_temperature' in ds_nh.dims and 'potential_temperature' in ds_sh.dims:
        th_all = np.union1d(ds_nh['potential_temperature'].values, ds_sh['potential_temperature'].values)
        for hem, ds in halves.items():
            halves[hem] = ds.reindex(potential_temperature=th_all)

    # Concatenate everything but the Laguerre-diagram variables along latitude
    gridded = {hem: ds[[n for n in ds.data_vars if not is_ld(n)]] for hem, ds in halves.items()}
    lat_nh, lat_sh = gridded['nh']['latitude'].values, gridded['sh']['latitude'].values
    if lat_sh.max() >= lat_nh.min():
        raise ValueError('The hemispheres overlap in latitude; cannot concatenate them.')
    joined = xr.concat([gridded['sh'], gridded['nh']], dim='latitude',
                       data_vars='all', coords='minimal', compat='override', join='outer')
    for name in joined.data_vars:
        joined[name].attrs = dict(ds_nh[name].attrs)

    # Keep each hemisphere's Laguerre diagram, with hemisphere suffixes
    for hem, ds in halves.items():
        ld_names = [n for n in ds.data_vars if is_ld(n)]
        ld = ds[ld_names]
        ld = ld.rename({n: f'{n}_{hem}' for n in ld_names})
        ld = ld.rename({d: f'{d}_{hem}' for d in ld.dims})
        ld = ld.drop_vars([c for c in ld.coords if c not in ld.dims])
        joined = joined.merge(ld)

    stored_nh = _physical_params.from_attrs(ds_nh.attrs)
    stored_sh = _physical_params.from_attrs(ds_sh.attrs)
    if stored_nh is not None and stored_sh is not None:
        _physical_params.check_consistent(stored_nh, stored_sh, 'northern hemisphere',
                                          'southern hemisphere')
    joined.attrs = dict(ds_nh.attrs)
    joined.attrs['hemispheres'] = ('joined: southern hemisphere (latitude < 0) from the mirrored '
                                   'solution, with latitude and Ertel PV sign-flipped; ld_*_nh/_sh '
                                   'are the two Laguerre diagrams')

    if file_path is not None:
        output_dir = os.path.dirname(file_path)
        if output_dir and not os.path.exists(output_dir):
            os.makedirs(output_dir)
        joined.to_netcdf(file_path)
        print(f"Successfully saved dataset to: {file_path}")

    return joined

def reconstruct_laguerre_diagram(filepath):
    '''Function to reconstruct the optimal Laguerre diagram from the saved netCDF file.
    Requires the netCDF file on 'filepath' to have variables
        
        ld_slims - limits of domain in sin(latitude)
        ld_plims - limits of domain in pressure
        ld_p00 - reference pressure
        ld_zonal_angular_momentum - vector of Z coordinates of all points where mass is
        ld_potential_temperature - vector of Theta coordinates of all points where mass is
        ld_duals - the vector of duals (Kantorovich potential) that generates the Laguerre diagram
    '''
    # Open the netCDF file
    ds = xr.open_dataset(filepath)
    
    # Physical parameters as saved with the solution (physical_params_* attributes); files
    # written before these were saved have only ld_p00, with the other constants the defaults
    stored = _physical_params.from_attrs(ds.attrs)
    if stored is None:
        stored = _physical_params.get_physical_params(p00=float(ds['ld_p00'].values[0]))
    pp = _physical_params.make_pp(stored)
    sp = _atmosphere_bgs.SimulationParameters()
    
    # Overwrite domain boundary parameters
    sp.smin, sp.smax = ds['ld_slims'].values
    sp.pmin, sp.pmax = ds['ld_plims'].values
    # resolution of the lower boundary the solution was computed with; files without it were solved with the
    # OTSolver default of the time, 10000 tangent halfspaces
    sp.boundary_res = int(ds['ld_boundary_res'].values[0]) if 'ld_boundary_res' in ds else 10000
    
    # Create a new instance of the LaguerreDiagram class
    y = np.vstack([ds['ld_zonal_angular_momentum'],ds['ld_potential_temperature']]).T
    ld = _atmosphere_bgs.LaguerreDiagram(y,ds['ld_duals'].values,pp,sp)
    #ld_epv = ds['ld_ertel_potential_vorticity']
    
    return ld #, ld_epv


def get_u(Z,s,pp):
    '''Compute zonal wind for zonal angular momentum Z and sin-of-lat s'''
    Omega = pp.Omega
    a = pp.a
    return Z/a/np.sqrt(1-s**2) - Omega*a*np.sqrt(1-s**2)

def save_rasterized_sdot_bgs_to_netCDF(input_path,experiment_type=None,output_path=None,res=[256,256]):
    '''Function to rasterize the semi-discrete optimal transport solution (before smoothing)
    and save the rasterized (i.e. gridded) solution in netCDF format. Grid is regular rectangular
    grtid in coordinates latitude and pseudo-height (-H*log(p/p00))
    
    input_path: string; path of input data containing generators and parameters of Laguerre tessellation
    experiment_type: string; name for experiment
    output_path: string; path on which to save output
    res: list; length 2 list specifying resolution of rasterized result 
    '''
    ds = xr.open_dataset(input_path)
    
    # reconstruct the Laguerre tessellation from the generators and paramters specified by the input path
    ld = reconstruct_laguerre_diagram(input_path)
    
    # define relevant latitude levels and pressure levels using pseudo-height coordinate
    stored = _physical_params.from_attrs(ds.attrs)
    H = stored['H'] if stored is not None else _physical_params.DEFAULT_PHYSICAL_PARAMS['H']
    p00 = ld.phys.p00
    
    s2lat = lambda s : np.rad2deg(np.arcsin(s))
    p2h = lambda p : -H*np.log(p/p00)
    lat2s = lambda lat : np.sin(np.deg2rad(lat))
    h2p = lambda h : p00*np.exp(-h/H)
        
    smin = ld.sim.smin; smax = ld.sim.smax
    pmin = ds['ld_pbounds'].values[0]; pmax = ds['ld_pbounds'].values[1]
    lg = np.linspace(s2lat(smin),s2lat(smax),res[0]+1)
    hg = np.linspace(p2h(pmin),p2h(pmax),res[1]+1)
    
    latitude_levels = lg[:-1] + np.diff(lg)/2 # midpoints
    s_levels = np.sin(np.deg2rad(latitude_levels))
    pressure_levels = h2p(hg[:-1] + np.diff(hg)/2) # midpoints

    # get rasterised zonal angular momentum and potential temperature
    grid = np.meshgrid(s_levels,pressure_levels)
    grid_pts = np.vstack([np.ravel(grid[0]),np.ravel(grid[1])]).T
    rast = ld.get_rasterizer()
    idx = np.reshape(rast.indices(grid_pts),res).T
    
    zonal_angular_momentum = np.append(ld.ys[:,0],np.nan)[idx]
    potential_temperature = np.append(ld.ys[:,1],np.nan)[idx]

    # get rasterised zonal wind from zonal angular momentum
    zonal_wind = get_u(zonal_angular_momentum,grid[0].T,ld.phys)
    #ertel_potential_vorticity = rast.rast(ld_epv,res)             ##### need cellwise epv saved to netCDF file along with seeds and weights

    # extract surface pressure and interpolate onto latitude levels
    n = len(ld.ys)
    edges = [e for e in ld.edglist if e.pj >= n+6]
    edge_pts, edge_idx = np.unique(np.vstack([e.ls.x for e in edges]),axis=0,return_index=True)
    idx = np.argsort(edge_pts[:,0])
    s_surf, p_surf = edge_pts[idx].T # Laguerre cell surface pressure
    lat_surf = s2lat(s_surf)
    surface_pressure = np.interp(latitude_levels,lat_surf,p_surf)
    
    # get surface potential temperature and zonal wind and evaluate on grid
    surf_cell_idx = np.hstack([np.ones(len(e.ls.x),dtype=int)*(e.pi-6) for e in edges])[edge_idx][idx]
    zam_surf, th_surf = ld.ys[surf_cell_idx].T
    surface_zonal_angular_momentum = np.interp(latitude_levels,lat_surf,zam_surf)
    surface_potential_temperature = np.interp(latitude_levels,lat_surf,th_surf)
    surface_zonal_wind = get_u(surface_zonal_angular_momentum,lat2s(latitude_levels),ld.phys)

    ##### need pv values on cells to be defined or need to do interpolation of pv as function of circulation so need input data...
    ##### probably best to save values of pv on cells as obtained by interpolation of pv from circulation at point of solution

    data_dict = {
        'latitude_levels' : latitude_levels,
        'pressure_levels' : pressure_levels,
        'zonal_angular_momentum' : zonal_angular_momentum,
        'potential_temperature' : potential_temperature,
        'zonal_wind' : zonal_wind,
        #'ertel_potential_vorticity' : ertel_potential_vorticity,
        'surface_pressure' : surface_pressure,
        'surface_potential_temperature' : surface_potential_temperature,
        'surface_zonal_wind' : surface_zonal_wind,
        'ld_duals' : ld.duals,
        'ld_seeds' : ld.ys,
        'ld_slims' : np.array([ld.sim.smin,ld.sim.smax]),
        'ld_plims' : np.array([ld.sim.pmin,ld.sim.pmax]),
        'ld_p00' : np.array([ld.phys.p00]),
        'ld_boundary_res' : np.array([ld.sim.boundary_res]),
        'physical_params' : _physical_params.from_pp(ld.phys, stored)
        }
    
    ds = save_bgs_to_netCDF(data_dict,experiment_type=experiment_type,file_path=output_path)
    return ds

def parse_text_file(file_path):
    '''Function for parsing generic text files containing headers and floats.
    Reads the text file and splits it into headers and lists of floats between the headers (arrays).
    '''
    headers = []
    arrays = []
    current_header = None
    current_block = []
    
    with open(file_path,'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            
            try:
                # Try parsing line as numbers
                row = [float(val) for val in line.split()]
                current_block += row
                
            except ValueError:
                if current_header and current_block:
                    headers.append(current_header)
                    arrays.append(current_block)
                
                current_header = line
                current_block = []
        if current_header and current_block:
            headers.append(current_header)
            arrays.append(current_block)                    
    
    return headers, arrays

def save_IGCM_zonal_mean_to_netCDF(input_path,experiment_type=None,output_path=None):
    '''Function for saving zonal mean lifecycle solutions output by IGCM model to netCDF'''
    # Initial parsing
    headers, arrays = parse_text_file(input_path)

    # Create dictionary of xarray DataArrays
    nlats, nlevs = [int(n) for n in arrays[0]]    
    
    # Rename the headers to match the variable names in the netCDF files and extract the units from the headers
    lat_idx = headers.index('Latitudes (degrees)')
    headers[lat_idx] = 'latitude levels (degrees)'
    eta_idx = headers.index('eta level values')
    headers[eta_idx] = 'eta levels (unitless)'
    
    variable_names = []
    units_all = []
    for k, header in enumerate(headers[1:]):
        variable_names.append(header.split('(')[0][:-1].lower().replace(' ','_'))
        units_all.append(header.split('(')[1].split(')')[0])
    
    # Create dictionary of xarray DataArrays
    arrays = arrays[1:]  # Exclude the first array containing nlats and nlevs
    dims = (variable_names[0],variable_names[1])
    coords = (np.array(arrays[0]),np.array(arrays[1]))
    
    data_dict = {variable_names[0]: np.array(arrays[0]),
                    variable_names[1]: np.array(arrays[1]),
                    variable_names[2]: np.array(arrays[2])}
    
    for k, array in enumerate(arrays[3:]):
        array = np.reshape(np.array(array),[nlevs,nlats]).T
        data_dict['eta_level_' + variable_names[k+3]] = array
    
    # Save the data to a netCDF file using the helper function
    ds = save_bgs_to_netCDF(data_dict, experiment_type=experiment_type, file_path=output_path)
    
    return ds

# Helper function to read continuous streams of formatted floats
def read_floats(file_obj, count):
    data = []
    while len(data) < count:
        line = file_obj.readline()
        if not line:
            break
        data.extend(map(float, line.split()))
    return np.array(data)

# Function for reading output of ELIPVI method
def read_ELIPVI_output(input_file_path):
    with open(input_file_path, 'r') as f:
        # Read grid dimensions
        line = f.readline()
        nlatinv, iz = map(int, line.split())
        print(f"Data dimensions: {nlatinv} {iz}")
        
        # Read values into arrays
        ttb = read_floats(f, 1)  # Reads the single introductory float element
        
        scrap = f.readline()    # Skip label/scrap line
        thlev = read_floats(f, iz)
        
        scrap = f.readline()    # Skip label/scrap line
        rlatinv = read_floats(f, nlatinv)
        
        scrap = f.readline()    # Skip label/scrap line
        print(scrap.strip())
        
        zsinv = read_floats(f, nlatinv)
        psinv = read_floats(f, nlatinv)
        tsinv = read_floats(f, nlatinv)
        usinv = read_floats(f, nlatinv)
        
        scrap = f.readline()    # Skip label/scrap line
        print(scrap.strip())
        
        ebuinv = read_floats(f, iz)
        
        scrap = f.readline()    # Skip label/scrap line
        print(scrap.strip())
        
        # Read 2D arrays (flattened in file, reshaped to (iz, nlatinv))
        total_2d_elements = nlatinv * iz
        
        # All 2-D fields are stored in the same (theta, latitude) order as the latitude and theta
        # vectors above (and the surface fields); none is reversed. (Flipping temperature, density,
        # PV and gominv in latitude, as this reader used to, put the mass and the polar-vortex PV at
        # the wrong latitudes: e.g. the lowest theta with mass then increased towards the pole.)
        prinv = read_floats(f, total_2d_elements).reshape((iz, nlatinv)).T
        tempinv = read_floats(f, total_2d_elements).reshape((iz, nlatinv)).T
        sigmainv = read_floats(f, total_2d_elements).reshape((iz, nlatinv)).T
        uthinv = read_floats(f, total_2d_elements).reshape((iz, nlatinv)).T
        pvinv = read_floats(f, total_2d_elements).reshape((iz, nlatinv)).T
        gominv = read_floats(f, total_2d_elements).reshape((iz, nlatinv)).T

    # define data dictionary with coordiantes and variables
    data_dict = {'latitude_levels': np.rad2deg(rlatinv),
        'potential_temperature_levels': thlev,
        'isentropic_ertel_potential_vorticity': pvinv,
        'isentropic_density': sigmainv,
        'isentropic_pressure': prinv,
        'isentropic_zonal_wind': uthinv,
        'surface_zonal_wind': usinv,
        'surface_zs': zsinv,    # first surface field in the file; meaning not documented (not written to netCDF)
        'surface_pressure': psinv,
        'surface_potential_temperature': tsinv
    }
    
    return data_dict