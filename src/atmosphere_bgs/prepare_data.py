import numpy as np
import _atmosphere_bgs
import re
import xarray as xr
import warnings

from atmosphere_bgs import physical_params as _physical_params

class DataLoader:
    
    def __init__(self,path=None,ds_integrals=None,pmin=None,p00=None,load_all=True,interpolate_onto_grid=True,skip=0,split_param=None,mode=None,merge_top_ratio=100.,physical_params=None,low_level_cap_lat=89.,node_latitudes=None):
        '''
        node_latitudes - latitudes (degrees, NH) whose sines are the interpolation nodes in s, i.e. the cell edges
              of the Z rows (only with interpolate_onto_grid). None uses the latitudes of the integrals. The
              pzon of the integrals stays on their own latitudes. Mass is conserved for any node set: the cells
              on each level run from its outermost contour to the pole. E.g. the N128 Gaussian latitudes,
              gaussian_latitudes(128).
        low_level_cap_lat - latitude (degrees) of the polar cap used to treat the lowest theta levels. A level
              whose area above the lower boundary is smaller than the cap poleward of low_level_cap_lat, and
              every level below it, is removed and its mass put in a new seed at the polar Z on the lowest
              kept level, which then owns the pole (see get_target_measure). 90 removes no levels.
        physical_params - dictionary of physical constants (see atmosphere_bgs.physical_params).
                          If None, the one stored in the integrals' attributes is used, or else
                          the defaults. If given and the integrals also store one, the two must
                          agree. The OT solver's PhysicalParameters (self.pp) is built from it.
        p00 - reference pressure; kept for backward compatibility. Overrides physical_params['p00']
              (with a warning if they differ). Prefer setting p00 in physical_params.
        '''
        self.mode = mode
        integral_attrs = None
        if self.mode == 'legacy':
            # parse the input data text file and make a dictionary of data arrays
            print('Reading legacy input data')
            with open(path) as f:
                self.s = f.read()
            
            self.float_pattern = r'[-+]?(\d+([.,]\d*)?|[.,]\d+)([eE][-+]?\d+)?'
            self.path = path
            self.data_dict = {}
    
            try:
                self.latitudes_cnt = int(next(re.compile(r"(\d+)\s+LATITUDES ON GAUSSIAN GRID").finditer(self.s)).group(1))
            except StopIteration:
                raise RuntimeError("did not find number of \"LATITUDES ON GAUSSIAN GRID\"")
            
            try:
                self.tracer_mixing_ratio_contour_cnt = int(next(re.compile(r"(\d+)\s+TRACER MIXING RATIO CONTOURS").finditer(self.s)).group(1))
            except StopIteration:
                raise RuntimeError("did not find number of \"TRACER MIXING RATIO CONTOURS\"")
    
            try:
                self.isentropic_level_cnt = int(next(re.compile(r"(\d+)\s+ISENTROPIC LEVELS").finditer(self.s)).group(1))
            except StopIteration:
                raise RuntimeError("did not find number of \"ISENTROPIC LEVELS\"")
    
            self.parse_block(self.latitudes_cnt, "LATITUDES ON GAUSSIAN GRID")
            self.parse_block(self.isentropic_level_cnt, "ISENTROPIC LEVELS")
            self.parse_block(self.tracer_mixing_ratio_contour_cnt, "TRACER MIXING RATIO CONTOURS")
            self.parse_block(self.isentropic_level_cnt, "FACTOR TO CONVERT FROM LAIT TO ERTEL PV")
            self.parse_block(self.isentropic_level_cnt * self.tracer_mixing_ratio_contour_cnt, "MASS INTEGRALS IN PV-THETA COORDINATES")
            self.parse_block(self.isentropic_level_cnt * self.tracer_mixing_ratio_contour_cnt, "AREA INTEGRALS IN PV-THETA COORDINATES")
            self.parse_block(self.isentropic_level_cnt * self.tracer_mixing_ratio_contour_cnt, "CIRCULATION INTEGRALS IN PV-THETA COORDINATES")
            self.parse_block(self.latitudes_cnt, "BACKGROUND PRESSURE ON TOP BOUNDARY")
    
            if load_all:
                try:
                    self.data_dict["DATA BASE TIME"] = int(next(re.compile(r"DATA BASE TIME IS\s+(\d+)").finditer(self.s)).group(1))
                except StopIteration:
                    print("WARNING: did not find \"DATA BASE TIME\"")
                    
                try:
                    self.data_dict["TOP BOUNDARY IN ISENTROPIC COORDS"] = float(next(re.compile(r"(" + self.float_pattern + r")\s+IS TOP BOUNDARY IN ISENTROPIC COORDS").finditer(self.s)).group(1))
                except StopIteration:
                    print("WARNING: did not find \"TOP BOUNDARY IN ISENTROPIC COORDS\"")
                
                try:
                    match = next(re.compile(r"(" + self.float_pattern + r")\s+(" + self.float_pattern + r")\s+MAX AND MIN VALUES OF SURFACE THETA").finditer(self.s))
                    self.data_dict["MAX VALUE OF SURFACE THETA"] = float(match.group(1))
                    self.data_dict["MIN VALUE OF SURFACE THETA"] = float(match.group(2))
                except StopIteration:
                    print("WARNING: did not find \"MAX AND MIN VALUES OF SURFACE THETA\"")
    
                try:
                    self.data_dict["TOTAL PVS ENCLOSED BY LOWEST VALUE TRACER CONTOUR"] = float(next(re.compile(r"TOTAL PVS ENCLOSED BY LOWEST VALUE TRACER CONTOUR\s+(" + self.float_pattern + r")").finditer(self.s)).group(1))
                except StopIteration:
                    print("WARNING: did not find \"TOTAL PVS ENCLOSED BY LOWEST VALUE TRACER CONTOUR\"")
                
                try:
                    self.data_dict["TOTAL ATM MASS ENCLOSED BY LOWEST VALUE TRACER CONTOUR"] = float(next(re.compile(r"TOTAL ATM MASS ENCLOSED BY LOWEST VALUE TRACER CONTOUR\s+(" + self.float_pattern + r")").finditer(self.s)).group(1))
                except StopIteration:
                    print("WARNING: did not find \"TOTAL ATM MASS ENCLOSED BY LOWEST VALUE TRACER CONTOUR\"")
            
                self.parse_block(self.isentropic_level_cnt, "MAX PV ON THETA LEVELS")
                self.parse_block(self.isentropic_level_cnt, "MIN PV ON THETA LEVELS")
                self.parse_block(self.isentropic_level_cnt, "AREA INTEGRAL OVER POLAR SHELLS THETA COORDINATES")
                self.parse_block(self.isentropic_level_cnt, "MASS INTEGRALS OVER POLAR SHELLS IN THETA COORDINATES")
                self.parse_block(self.isentropic_level_cnt, "CIRCULATION INTEGRALS OVER POLAR SHELLS IN THETA COORDINATES")
                self.parse_block(self.latitudes_cnt, "BACKGROUND SURFACE GEOPOTENTIAL")
                self.parse_block(self.isentropic_level_cnt, r"BACKGROUND u\*cos\(phi\) AT EQUATOR ON THETA LEVELS")
                
            self.data_dict['latitude'] = self.data_dict.pop('LATITUDES ON GAUSSIAN GRID')
            self.data_dict['pvlev'] = self.data_dict.pop('TRACER MIXING RATIO CONTOURS')
            self.data_dict['thlev'] = self.data_dict.pop('ISENTROPIC LEVELS')
            self.data_dict['lait2pv'] = self.data_dict.pop('FACTOR TO CONVERT FROM LAIT TO ERTEL PV')
            self.data_dict['bscirc'] = self.data_dict.pop('CIRCULATION INTEGRALS IN PV-THETA COORDINATES')
            self.data_dict['bsmass'] = self.data_dict.pop('MASS INTEGRALS IN PV-THETA COORDINATES')
            self.data_dict['pzon'] = self.data_dict.pop('BACKGROUND PRESSURE ON TOP BOUNDARY')
            self.data_dict['pvmaxth'] = self.data_dict.pop('MAX PV ON THETA LEVELS')
        
        else:
            if path is not None:
                # load the mass and circulation integral data
                ds_integrals = xr.load_dataset(path)
            elif ds_integrals is None:
                raise ValueError('Pass either an xarray dataset (ds_integrals) containing mass and circulation integral data or a path to load this data')
            integral_attrs = ds_integrals.attrs
            
            # convert into dictionary of numpy arrays 
            # this is to match format of legacy input, since the rest of the code is written using that format, but is also expected to be faster
            self.data_dict = {}
            
            for data_var in ds_integrals.data_vars.keys():
                self.data_dict[data_var] = np.squeeze(ds_integrals[data_var].values)
                
            for coord in ds_integrals.coords.keys():
                self.data_dict[coord] = np.squeeze(ds_integrals[coord].values)
        
        # get physical parameters: from the argument, else from the integrals' attributes, else
        # the defaults (the legacy text input stores none)
        self.physical_params = _physical_params.resolve(physical_params, integral_attrs,
                                                        name='the mass and circulation integrals')
        if p00 is not None and p00 != self.physical_params['p00']:
            warnings.warn(f"p00 = {p00} overrides physical_params['p00'] = "
                          f"{self.physical_params['p00']}; potential temperature in the input data "
                          f"is defined with the latter", RuntimeWarning)
            self.physical_params['p00'] = float(p00)
        self.pp = _physical_params.make_pp(self.physical_params)

        # assign minimum pressure level and reference pressure to class
        if pmin is None:
            # Define minimum pressure to be the mean value of the zonal average
            # pressure on the top isentropic level, computed as an integral over
            # [0,1] using the trapezium rule
            ptop = self.data_dict['pzon']
            ptop = np.flip(ptop) # flip to be ordered accending with latitude
            sgrid = np.sin(np.deg2rad(self.data_dict['latitude']))
            sgrid = np.flip(sgrid) # order to be acsending
            
            area_top = np.diff(sgrid)*(ptop[:-1]+ptop[1:])/2
            pmin = np.sum(area_top)
        self.pmin = pmin
        
        # get target measure
        self.get_target_measure(interpolate_onto_grid=interpolate_onto_grid,skip=skip,split_param=split_param,merge_top_ratio=merge_top_ratio,
                                low_level_cap_lat=low_level_cap_lat,node_latitudes=node_latitudes)
        
        # record whether or not interpolation has been used
        self.interpolate_onto_grid = interpolate_onto_grid
            
    def get_target_measure(self,interpolate_onto_grid=True,skip=0,split_param=None,merge_top_ratio=100.,low_level_cap_lat=89.,node_latitudes=None):
        
        '''Function that defines target measure to be used in the OT problem. 
        
        Default is to interpolate mass on each theta level linearly in the 'pseudo-s'
        coordinate
        
            spseudo = (1-Z/Omega/a**2)**(1/2).
            
        This is chosen because it is equal to s if u=0, and mass is linear in (s,p) 
        because it is proportional to area. The interpolation nodes in 
        pseudo-s are from a Gaussian grid in latitude. If the minimum speudo on
        a given theta level is greater than the minimum grid point then it is 
        used as an interpolation node and smaller interpolation nodes are discarded.
        This effectively deals with theta levels that intersect the ground.
        smin and smax that define the lateral extent of the (s,p) domain that is
        to be tessellated are also defined here.
        smax is defined to to avoid large negative pressure gradients at the pole.
        Specifically, it is chosen as the turning point of the pressure 'kernel'
        for the minimum Z value on the lowest theta level. This excludes a 
        spherical cap around the pole. smin is defined to exclude a band from the 
        equator of the same mass as this cap.
        
        Data is typically truncated at some theta level. Masses are added above
        the data to represent the missing data, on one extra theta level one level spacing
        above the top theta level: one for each cell of the top level, at the same Z
        (see get_top_seeds). The input data contains the zonal average
        pressure on the top theta level from the 3-d state as a function of latitude.
        This is used is used to approximate the mass above the top theta level
        and between sucessive grid points in s.
        For each grid point s, a corresponding mass point is added at Z satisfying

            s=(1-Z/Omega/a**2)**(1/2).

        The seeds added above the data are flagged in is_top (fictitious cells, excluded
        from the smooth fields by the PostProcessor).
        A seed above the data that lies next to a seed on the same theta level with more than
        merge_top_ratio times its mass (or less than 1/merge_top_ratio) is merged with it, see
        merge_top_neighbours (merge_top_ratio=None disables this).
        
        The lowest theta levels can cover only a small area around the pole (very cold air over a few grid
        points). Such levels give a cap of very cold seeds at the pole, which the smoothing cannot represent.
        A level is removed if its area above the lower boundary (the outermost contour of bsarea) is smaller
        than the polar cap poleward of low_level_cap_lat, (1 - sin(low_level_cap_lat))/2 of the sphere, and
        so is every level below it. Their mass is put in one new seed on the lowest kept theta level, at the
        smallest Z of the data seeds (the polar row), appended after the gridded seeds, so that this level
        owns the pole; if the lowest kept level already has a seed there (its cells reach the polar row), the
        mass is added to that seed instead (polar_seed['appended'] False). smax is then set by that Z. The seed
        is described in polar_seed (index, theta, Z, mass, the removed levels, appended); for an appended seed the OT solver initialises
        its dual from the seed at the same Z on the
        level above. Only with interpolate_onto_grid.

        If mass is not interpolated then point masses are defined directly from
        input data by differencing cumulative mass integrals to get masses and
        by differencing and rescaling circulation integrals to get zonal angular
        momentum values. Theta levels are retained.
        
        To do:
            - interpolate PV and laitPV and assign these variables to the class instance
            - add masses for top boundary to non-interpolant version
        
        Inputs:
            
            interpolate_onto_grid - boolean; determines whether or not input data is interpolated onto a grid
            skip - integer; number of nodes to skip in interpolation in order to reduce the resolution of the interpolation
            split_param - float or None; number between 0 and 1 used to force mass 
                          and circulation integrals to be strictly decreasing with 
                          PV on every theta level; bigger value means bigger enforced increase
                          
        Outputs (assigned to class instance):
            
            if interpolate_onto_grid is True:
                zam_grid - (nnodes,(nthlev+1)) numpy array; gridded zonal angular momentum values; constant along each row (except at estimated intersection with ground) and increasing with column index
                th_grid - (nnodes,(nthlev+1)) numpy array; gridded theta values; constant along each column and decreasing with row index
                mass_grid - (nnodes,(nthlev+1)) numpy array; gridded masses
                top_grid - (nnodes,(nthlev+1)) boolean array; True where the seed is above the data
                q_grid - (nnodes,(nthlev+1)) numpy array; PV of the gridded seeds (see q)
            in any case:
                smin - float; minimum s
                smax - float; maximum s
                y - (N,2) numpy array; 2-d locations of point masses in (Z,theta)
                tmn - (N,) numpy array; target masses associated to points y normalised to sum to area of (s,p) domain [smin,smax]x[pmin,pmax]
                is_top - (N,) boolean array; True for the seeds added above the data
                q - (N,) numpy array; Ertel PV of each seed and its Laguerre cell. Without interpolation,
                    the PV level (contour value) of the seed's row; with interpolation, the PV levels
                    interpolated linearly in pseudo-s to the seed (with the maximum PV of the level at the
                    pole), NaN for the seeds above the data. Not updated if y, tmn are re-gridded outside
                    this function (e.g. by merging seeds).
        '''
        
        # extract input data from the dictionary
        latitudes = self.data_dict['latitude']  # previously 'LATITUDES ON GAUSSIAN GRID'
        pvlev = self.data_dict['pvlev']         # previously 'TRACER MIXING RATIO CONTOURS'
        thlev = self.data_dict['thlev']         # previously 'ISENTROPIC LEVELS'
        lait2pv = self.data_dict['lait2pv']     # previously 'FACTOR TO CONVERT FROM LAIT TO ERTEL PV'
        bscirc = self.data_dict['bscirc']       # previously 'CIRCULATION INTEGRALS IN PV-THETA COORDINATES'
        bsmass = self.data_dict['bsmass']       # previously 'MASS INTEGRALS IN PV-THETA COORDINATES'

        # warmest isentropic level that intersects the ground (its area above the ground, psarea, is less
        # than that of the levels that cover the whole domain); used by OTSolver to decide which seeds can
        # form the ground at initialisation. None if psarea is not in the data.
        self.ground_theta_max = None
        if 'psarea' in self.data_dict:
            psarea = np.ravel(self.data_dict['psarea'])
            th_all = np.ravel(thlev)
            if psarea.shape == th_all.shape and np.any(psarea < np.nanmax(psarea)):
                self.ground_theta_max = float(np.max(th_all[psarea < np.nanmax(psarea)]))
        
        # get physical and simulation parameters
        pp = self.pp
        a = pp.a
        eartharea = 4*np.pi*pp.a**2
        Omega = pp.Omega
        g = self.physical_params['g'] # gravitational acceleration (not in PhysicalParameters)

        # reshape data to have rows as pvlevels and columns as theta levels
        npvlev = pvlev.shape[0]
        nthlev = thlev.shape[0]
        if self.mode == 'legacy':
            bscirc = np.reshape(bscirc,(nthlev, npvlev)).T
            bsmass = np.reshape(bsmass,(nthlev,npvlev)).T
        
        if bsmass.shape[0] != len(pvlev) or bsmass.shape[1] != len(thlev):
            raise ValueError('Input mass matrix bsmass should have shape (number of PV levels, number of isentropic levels.)')
        
        if np.any(bsmass<0):
            raise ValueError('Some input mass in the matrix bsmass is negative. All masses must be positive.')
        
        if bscirc.shape[0] != len(pvlev) or bscirc.shape[1] != len(thlev):
            raise ValueError('Input circulation matrix bscirc should have shape (number of PV levels, number of isentropic levels.)')

        self.check_input_order(latitudes, pvlev, thlev, bsmass)

        # Layer thickness of each theta level, between the half levels (midpoints between
        # levels, extended by half a spacing at each end), as in the mass integrals. Computed
        # on the full grid before levels are dropped, so a dropped level does not widen its
        # neighbours' layers.
        thlevh = np.concatenate(([thlev[0] - 0.5*(thlev[1]-thlev[0])],
                                 0.5*(thlev[:-1] + thlev[1:]),
                                 [thlev[-1] + 0.5*(thlev[-1]-thlev[-2])]))
        dth = np.absolute(np.diff(thlevh))

        # Lowest levels covering less than the polar cap poleward of low_level_cap_lat (see the docstring): removed,
        # and their mass kept for a new polar seed on the lowest kept level
        self.polar_seed = None
        merged_mass, merged_levels = 0., np.array([])
        bsarea = self.data_dict.get('bsarea', self.data_dict.get('AREA INTEGRALS IN PV-THETA COORDINATES'))
        if bsarea is not None and interpolate_onto_grid and low_level_cap_lat is not None and low_level_cap_lat < 90:
            bsarea = np.asarray(bsarea, dtype=float)
            if self.mode == 'legacy':
                bsarea = np.reshape(bsarea, (nthlev, npvlev)).T
            cap = 0.5*(1 - np.sin(np.deg2rad(low_level_cap_lat)))
            has_mass = (bsmass[0] > 0)*(bscirc[0] > 0)
            small = has_mass & (bsarea[0] < cap)
            if small.any():
                th_cut = np.max(thlev[small])
                rm = has_mass & (thlev <= th_cut)
                merged_mass = float(np.sum(bsmass[0, rm]*eartharea*dth[rm]))
                merged_levels = thlev[rm]

        # keep only theta levels that have some mass and circulation (and are not merged into the polar seed)
        lev_idx = (bsmass[0] > 0)*(bscirc[0] > 0)
        if len(merged_levels):
            lev_idx = lev_idx*(thlev > np.max(merged_levels))
        bscirc = bscirc[:,lev_idx]
        bsmass = bsmass[:,lev_idx]
        thlev = thlev[lev_idx]
        dth = dth[lev_idx]
        nthlev = thlev.shape[0]

        # Define mass scale factors on each level
        mass_scale_factor = eartharea*dth
        
        # Define angular momentum scale factor for converting circulation
        zam_scale_factor = eartharea/2/np.pi
        
        # if interpolating, make circulation integrals strictly decreasing on every theta level
        # otherwise, ignore flat parts by setting split_param to 0
        if interpolate_onto_grid:
            if split_param is None or split_param == 0:
                split_param = 1e-2
        elif split_param is None:
            split_param = 0
            
        ## force difference in cumulative masses on each theta level to be positive
        for k, mass_k in enumerate(bsmass.T):
            if np.any(np.diff(mass_k)>0):
                idx = np.where(np.diff(mass_k)>0)[0]
                for i in np.flip(idx):
                    mass_k[idx] = mass_k[idx+1]
            bsmass[:,k] = mass_k
            
        ## force difference in circulations on each theta level to be positive
        for k, circ_k in enumerate(bscirc.T):
            if np.any(np.diff(circ_k)>0):
                idx = np.where(np.diff(circ_k)>0)[0]
                for i in np.flip(idx):
                    circ_k[idx] = circ_k[idx+1]
            bscirc[:,k] = circ_k
            
        ## force both mass and circulation to be strictly decreasing on each theta level
        for k, (circ_k, mass_k) in enumerate(zip(bscirc.T,bsmass.T)):
            # find where cumulative mass or circulation are flat as function of PV
            zero_mass = np.hstack([False,np.diff(mass_k) == 0])
            zero_circ = np.hstack([False,np.diff(circ_k) == 0])
            zero_mass_or_circ = np.where(zero_mass+zero_circ)[0]
            
            if len(zero_mass_or_circ)>0:
                # Could have several places on same theta level where this happens
                # Split indices into blocks of consecutive numbers
                split = np.where((zero_mass_or_circ - np.roll(zero_mass_or_circ,shift=1))>1)[0]
                zms = np.split(zero_mass_or_circ,split)
            
                # for each block of consecutive indices, share mass and circulation across them
                for zms_i in zms:
                    # only split mass where it exists
                    if zms_i[-1]<len(mass_k)-2:
                        mass_to_split = split_param*(mass_k[zms_i[0]]-mass_k[zms_i[-1]+1])
                        circ_to_split = split_param*(circ_k[zms_i[0]]-circ_k[zms_i[-1]+1])
                        
                        split_mass = mass_to_split*np.arange(1,len(zms_i)+1)/len(zms_i)
                        split_circ = circ_to_split*np.arange(1,len(zms_i)+1)/len(zms_i)
                        
                        mass_k[zms_i] = mass_k[zms_i] - split_mass
                        circ_k[zms_i] = circ_k[zms_i] - split_circ
                        
            bscirc[:,k] = circ_k
            bsmass[:,k] = mass_k
            
        self.bscirc = bscirc
        self.pvlevs = pvlev
        # Integrals with PV contours chosen per theta level (e.g. equal-mass bins) store the
        # contour PVs as pvlev_th (pvlev, thlev), with pvlev a contour index. Only the PV
        # diagnostic of the post-processing needs them; the target measure uses bsmass/bscirc.
        if self.mode != 'legacy' and 'pvlev_th' in self.data_dict:
            pvlev_th = np.asarray(self.data_dict['pvlev_th'])
            if pvlev_th.shape != (len(pvlev), len(lev_idx)):
                raise ValueError('pvlev_th should have shape (number of PV levels, number of isentropic levels)')
            self.pvlevs = pvlev_th[:, lev_idx]
        self.thlevs = thlev
        # contour PVs as a (PV levels, theta levels) matrix, and the maximum PV on each kept level
        pvlevs_mat = self.pvlevs if np.ndim(self.pvlevs) == 2 else np.tile(np.asarray(self.pvlevs)[:,None], (1, nthlev))
        pvmaxth = np.asarray(self.data_dict['pvmaxth'], dtype=float)[lev_idx] if 'pvmaxth' in self.data_dict else None
        
        if not interpolate_onto_grid:
            # define matrix of theta values
            th = np.vstack(npvlev*[thlev])
            # define masses by differencing cumulative mass and rescaling
            mass = np.vstack([-np.diff(bsmass,axis=0),bsmass[-1][None,:]])*mass_scale_factor
            # define zonal angular momentum by rescaling circulation
            bscirc_diff = np.diff(bscirc,axis=0)
            bscirc_diff = np.vstack([bscirc_diff,bscirc_diff[-1]])
            zam = zam_scale_factor*(bscirc + .5*bscirc_diff)
            # define smin and smax
            smin = np.min(np.sin(np.deg2rad(latitudes)))
            smax = np.max(np.sin(np.deg2rad(latitudes)))
            # define vectorised seeds, masses and normalised masses to be used in OT routine
            y = np.vstack([np.ravel(zam),np.ravel(th)]).T
            tm = np.ravel(mass)
            # PV of each seed: the PV level (contour value) of its row
            q = np.ravel(pvlevs_mat)
            # convert masses to areas in the (s,p) cross-section (see the interpolated case)
            tmn = tm*g/(eartharea/2)*(smax - smin)
            # Retain only points where mass and zonal angular momentum are positive
            idx = np.where((tmn>0)*(y[:,0]>0))
            y = y[idx]
            tm = tm[idx]
            tmn = tmn[idx]
            q = q[idx]
            is_top = np.zeros(len(tmn),dtype=bool) # no seeds above the data in this case
            self.n_merged_top = 0
        else:
            
            # Interpolate mass linearly in pseudo-s coordinate onto Gaussian grid of latitudes
            ## Get maximum of Omega*a**2 and maximum zonal angular momentum from the data
            bscirc_max = np.max([np.max(bscirc),Omega*a**2/zam_scale_factor])
                
            ## Define pseudo-s coordinate
            spseudo = np.sqrt(1-(bscirc/bscirc_max))
            
            ## Define interpolation nodes to be sine of the given latitudes in ascending order
            snodes = np.sort(np.sin(np.deg2rad(latitudes if node_latitudes is None else np.asarray(node_latitudes, float))))
            if skip>0:
                snodes = snodes[::skip]
            # Only interior nodes: s = 1 is appended below as the pole edge of every level (a node there would
            # give an empty cell at Z = 0, and smax = 1), and the cells start at each level's outermost contour,
            # so a node at or below the equator is never used.
            snodes = snodes[(snodes > 0) & (snodes < 1)]
                
            ## set up matrices to store angmom and mass with one extra level for theta above the data
            nnodes = len(snodes)+1
            zam_grid = np.nan*np.zeros([nnodes,nthlev+1])
            mass_grid = np.nan*np.zeros([nnodes,nthlev+1])
            q_grid = np.nan*np.zeros([nnodes,nthlev+1])
            snodes_by_level = [] # cell edges in s on each theta level (ascending, ending at 1)

            ## do interpolation on each theta level
            for k, cum_mass_k in enumerate(bsmass.T):
                # Get points in pseudo-s on k-th theta level, select interpolation
                # nodes that are above the minimum and append the minimium.
                # If the gap to the minimum node is small, this can create 
                # prohibitively small masses. In case, discard the minimum node.
                spseudo_k = spseudo[:,k]
                sk_min = spseudo_k[0]
                # PV levels of this theta level at their pseudo-s, with the maximum PV at the pole
                # (as in PostProcessor), for interpolating PV to the seeds
                fin = np.isfinite(pvlevs_mat[:,k])
                s_q_k = spseudo_k[fin]
                q_lev_k = pvlevs_mat[fin,k]
                if pvmaxth is not None:
                    s_q_k = np.append(s_q_k, 1.)
                    q_lev_k = np.append(q_lev_k, pvmaxth[k])
                idx = snodes>sk_min
                snodes_k = snodes[idx]
                if len(snodes_k) < 2:
                    # The outermost contour lies poleward of all but at most one interpolation
                    # node (e.g. a nearly-underground theta level whose layer covers only a
                    # tiny polar cap): keep all of its mass in a single cell between sk_min
                    # and the pole.
                    snodes_k = np.array([sk_min])
                elif (snodes_k[0]-sk_min)/(snodes_k[1]-snodes_k[0])>.1:
                    snodes_k = np.hstack([sk_min,snodes_k])
                else:
                    snodes_k = snodes_k[1:] # discard minimum node
                    snodes_k = np.hstack([sk_min,snodes_k])
                    
                # append zero mass at pole for interpolation and differencing
                spseudo_k = np.append(spseudo_k,1)
                cum_mass_k = np.append(cum_mass_k,0)
                snodes_k = np.append(snodes_k,1)
                snodes_by_level.append(snodes_k)

                # interpolate cumulative mass linearly in s onto interpolation nodes and
                # difference cumulative mass and rescale to get mass density
                cm_interp_k = np.interp(snodes_k,spseudo_k,cum_mass_k)
                mass_k = -mass_scale_factor[k]*np.diff(cm_interp_k)
                
                # get midpoints in s and define corresponding angular momentum values
                smids_k = .5*(snodes_k + np.roll(snodes_k,shift=1))[1:]
                zam_k = zam_scale_factor*bscirc_max*(1-smids_k**2)
                # PV of each seed: the PV levels interpolated linearly in pseudo-s to the seed
                q_k = np.interp(smids_k, s_q_k, q_lev_k)
                
                # flip angmom and mass vectors to be ordered increasing in zonal angular
                # momentum (effectively from pole to equator) and assign to matrices
                nk = len(mass_k)
                zam_grid[:nk,k+1] = np.flip(zam_k)
                mass_grid[:nk,k+1] = np.flip(mass_k)
                q_grid[:nk,k+1] = np.flip(q_k)
                
                # check that no mass is lost
                rel_mass_loss_k = (np.sum(mass_k)/mass_scale_factor[k] - cum_mass_k[0])/cum_mass_k[0]
                if np.abs(rel_mass_loss_k) > 1e-11:
                    raise ValueError('Some mass is lost during interpolation on level '+str(k))

            # define theta value of the extra top column to be the maximum theta value plus a level depth
            th_top = thlev[0] + (thlev[0]-thlev[1])

            # define theta matrix such that each column corresponds to a theta level and
            # each row corresponds (roughly) to a Z-level
            th_grid = np.vstack(nnodes*[np.hstack([th_top,thlev])])

            # Seeds representing the mass above the data (between the top theta surface and
            # pmin), one per column of data (row of the grid), all on a single theta level one
            # level spacing above the top theta level (the extra top column)
            top_rows, top_cols, zam_top, mass_top = self.get_top_seeds(
                mass_grid, snodes_by_level, zam_scale_factor*bscirc_max)
                    
            # check total mass is conserved
            total_mass = np.sum(bsmass[0]*mass_scale_factor)
            masses = mass_grid[:,1:][~np.isnan(mass_grid[:,1:])]
            rel_mass_loss = np.abs((total_mass - np.sum(masses))/total_mass)
            
            if rel_mass_loss > 1e-11:
                raise ValueError('Some mass is lost during interpolation')
            
            # Define smin and smax such that smax is at turning point of p-surface
            # corresponding to minimal zonal angular momentum on lowest theta level
            idx = ~np.isnan(zam_grid[:,-1])
            zmin = np.min(zam_grid[idx,-1])
            if merged_mass > 0:
                # the new polar seed (lowest kept level, smallest Z of the data seeds) sets smax
                z_polar = np.nanmin(zam_grid[:,1:])
                zmin = min(zmin, z_polar)
            smax = np.sqrt(1-zmin/Omega/a**2)
            
            # Define smin so that areas in (s,p) excluded at pole and equator are the same
            smin = 1-smax
            
            # Convert masses to areas in the (s,p) cross-section: a strip of width ds has area
            # 2*pi*a**2*ds = (eartharea/2)*ds, so g*mass/(eartharea/2) is the integral of the
            # pressure thickness over s (for a hemisphere, s in [0,1], its area-mean pressure
            # thickness). The factor (smax - smin) accounts for the regions excluded at the
            # equator and pole. The top seeds (areas in (s,p) between pzon and pmin over s in
            # [0,1]) are scaled by (smax - smin) in the same way.
            mass_grid = mass_grid*g/(eartharea/2)*(smax - smin)
            mass_top = mass_top*(smax - smin)
            mass_grid[top_rows,top_cols] = mass_top
            zam_grid[top_rows,top_cols] = zam_top
            top_grid = np.zeros(zam_grid.shape,dtype=bool)
            top_grid[top_rows,top_cols] = True
            
            # merge seeds above the data into a much heavier neighbouring seed on the same theta level
            self.n_merged_top = 0
            if merge_top_ratio is not None:
                self.n_merged_top = self.merge_top_neighbours(zam_grid, mass_grid, top_grid, merge_top_ratio, q_grid=q_grid)

            # Define vectorised seeds, masses and normalised masses to be used in OT routine
            idx = ~np.isnan(zam_grid)
            zam = zam_grid[idx]
            th = th_grid[idx]

            y = np.vstack([zam,th]).T
            tmn = mass_grid[idx]
            is_top = top_grid[idx]
            q_grid[top_grid] = np.nan # no PV above the data
            q = q_grid[idx]

            # Polar seed holding the mass of the removed lowest levels: a new seed appended after the gridded seeds,
            # or, if the lowest kept level reaches the polar row (it then has a seed at exactly (z_polar, th_polar),
            # e.g. when that level's cells reach the pole), that seed with the mass added, so that no two seeds
            # coincide (which would make the Newton system singular)
            if merged_mass > 0:
                m_polar = merged_mass*g/(eartharea/2)*(smax - smin)
                th_polar = thlev[-1]
                same = np.where((y[:,0] == z_polar) & (y[:,1] == th_polar))[0]
                if len(same):
                    i_polar = int(same[0])
                    tmn[i_polar] += m_polar
                    mass_grid[(zam_grid == z_polar) & (th_grid == th_polar)] += m_polar
                else:
                    q_col = q_grid[~np.isnan(q_grid[:,-1]), -1]
                    y = np.vstack([y, [[z_polar, th_polar]]])
                    tmn = np.append(tmn, m_polar)
                    is_top = np.append(is_top, False)
                    q = np.append(q, np.max(q_col) if len(q_col) else np.nan)
                    i_polar = len(tmn) - 1
                self.polar_seed = dict(index=i_polar, theta=float(th_polar), Z=float(z_polar),
                                       mass=float(m_polar), merged_levels=merged_levels, appended=not len(same))

            # Assign variables to the class
            self.zam_grid = zam_grid
            self.th_grid = th_grid
            self.mass_grid = mass_grid
            self.top_grid = top_grid
            self.q_grid = q_grid
        
        # Assign variables to the class
        self.smin = smin
        self.smax = smax
        self.y = y
        self.tmn = tmn
        self.is_top = is_top # seeds representing the mass above the data (fictitious cells)
        self.q = q # PV of each seed (and its Laguerre cell); NaN for the seeds above the data

        if np.any(tmn<0):
            raise ValueError('Some mass is negative after interpoltion and normalisation.')
        
        if y.shape[1]!=2:
            raise ValueError('Seed vector y should have shape (num_seeds,2) but has shape '+str(y.shape))
        
        if y.shape[0]!=len(tmn):
            raise ValueError('Seed vector and mass vector have different lengths '+str(y.shape[0])+' and '+str(len(tmn)))
        
        return y, tmn
    
    def get_top_seeds(self, mass_grid, snodes_by_level, zam_scale):
        '''Seeds representing the mass above the data, one for each column of data.

        mass_grid - (nnodes,(nthlev+1)) array of data masses (column 0, the extra top column, is
                    empty); rows are cells in pseudo-s counted from the pole, columns 1.. are the
                    theta levels in descending order
        snodes_by_level - list of the cell edges in s on each theta level (ascending, ending at 1);
                          row r of level k is the cell [s[nk-1-r], s[nk-r]] with nk = len(s)-1
        zam_scale - zonal angular momentum of a cell at s = 0, i.e. Z = zam_scale*(1-s**2)

        All top seeds are on a single theta level, the extra top column (theta =
        thlev[0] + (thlev[0]-thlev[1])), and take their cells in s, and so their zonal angular
        momenta, from the top data level (thlev[0]) only: one top seed per cell of the top level,
        in the same row, with the same s-interval and Z = zam_scale*(1 - s_mid**2) at the cell
        midpoint, i.e. the Z of the top-level seed below it. No other theta level is used.

        The mass of a top seed is the area between the zonal-mean pressure on the top theta surface
        (pzon, a function of latitude, linear in s between the data latitudes) and pmin over its cell,
        integrated exactly, with the cell edges
        taken as sines of latitude in the top level's own pseudo-s,
            s~ = (1 - C/C_top)**(1/2) = (1 - (1 - s**2)/(1 - s_out**2))**(1/2),
        where C is the circulation enclosed by the edge, C_top the circulation of the whole
        hemisphere on the top level, s the pseudo-s of the grid (normalised by the largest
        circulation of all levels, so the top level's cells only run from its outermost contour,
        s_out = s0[0] > 0, to the pole) and s~ runs from 0 at the outermost contour to 1 at the
        pole. The top seeds thus cover the hemisphere and hold all the mass above the data.

        Returns row indices, column indices (into mass_grid), zonal angular momenta and masses.
        '''
        # zonal average pressure on the top theta surface, ascending in s
        ptop = np.flip(self.data_dict['pzon'])   # previously 'BACKGROUND PRESSURE ON TOP BOUNDARY'
        sgrid = np.flip(np.sin(np.deg2rad(self.data_dict['latitude'])))  # previously 'LATITUDES ON GAUSSIAN GRID'

        # the cells of the top data level: row r is [s0[n0-1-r], s0[n0-r]]
        s0 = snodes_by_level[0]
        n0 = len(s0) - 1
        rows = np.where(~np.isnan(mass_grid[:n0, 1]))[0]
        s_hi = s0[n0 - rows]
        s_lo = s0[n0 - 1 - rows]
        zam_top = zam_scale*(1 - (.5*(s_hi + s_lo))**2)    # the top level's own Z (same formula and nodes)
        cols = np.zeros(len(rows), dtype=int)               # the extra top column
        # cell edges in the top level's own pseudo-s (0 at its outermost contour, 1 at the pole)
        own = lambda x: np.sqrt(np.clip(1 - (1 - x**2)/(1 - s0[0]**2), 0., 1.))
        t_hi, t_lo = own(s_hi), own(s_lo)
        # exact integral of the piecewise-linear pzon - pmin (linear in s between the data latitudes, constant
        # beyond them), so that the top seeds hold exactly the mass above the data
        knots = np.unique(np.concatenate([[0., 1.], np.clip(sgrid, 0., 1.)]))
        pk = np.interp(knots, sgrid, ptop) - self.pmin
        Fk = np.concatenate([[0.], np.cumsum(np.diff(knots)*(pk[1:] + pk[:-1])/2)])
        def F(x):
            j = np.clip(np.searchsorted(knots, x, side='right') - 1, 0, len(knots) - 2)
            return Fk[j] + (x - knots[j])*(pk[j] + np.interp(x, knots, pk))/2
        mass_top = F(t_hi) - F(t_lo)

        keep = mass_top > 0
        return rows[keep], cols[keep].astype(int), zam_top[keep], mass_top[keep]

    @staticmethod
    def merge_top_neighbours(zam_grid, mass_grid, top_grid, ratio, q_grid=None):
        '''Merge seeds above the data into a much heavier neighbouring seed on the same theta level.
        
        A seed above the data can land on an existing theta level directly next to that level's
        last data seed (adjacent row, i.e. neighbouring Z) with a much smaller mass. Such a pair of
        Laguerre cells is hard for the OT solver (the small cell keeps emptying). For every pair
        of seeds in adjacent rows of the same column where at least one is a seed above the data
        and the masses differ by more than the factor ratio, the smaller seed is merged into the
        larger: masses are summed and Z is the mass-weighted mean (so mass and total zonal angular
        momentum are conserved); theta is unchanged. The merged seed keeps the larger seed's
        top_grid flag (and, if q_grid is given, its PV). Repeated until no pair qualifies. Modifies the arrays in place and returns
        the number of merges.
        '''
        n_merged = 0
        merged = True
        while merged:
            merged = False
            for c in range(mass_grid.shape[1]):
                rows = np.where(~np.isnan(mass_grid[:,c]))[0]
                for a, b in zip(rows[:-1], rows[1:]):
                    # only a seed above the data next to a data seed (never two top seeds)
                    if b != a + 1 or top_grid[a,c] == top_grid[b,c]:
                        continue
                    ma, mb = mass_grid[a,c], mass_grid[b,c]
                    if max(ma, mb) <= ratio*min(ma, mb):
                        continue
                    big, small = (a, b) if ma >= mb else (b, a)
                    m = ma + mb
                    zam_grid[big,c] = (ma*zam_grid[a,c] + mb*zam_grid[b,c])/m
                    mass_grid[big,c] = m
                    zam_grid[small,c] = np.nan
                    mass_grid[small,c] = np.nan
                    top_grid[small,c] = False
                    if q_grid is not None:
                        q_grid[small,c] = np.nan
                    n_merged += 1
                    merged = True
                    break # rows of this column changed: rescan
        return n_merged
    
    @staticmethod
    def check_input_order(latitudes, pvlev, thlev, bsmass, rtol=1e-6):
        '''Check that the input data is ordered as get_target_measure assumes, and raise a
        ValueError saying what is wrong if not:

            latitudes - strictly decreasing (pole -> equator for a single hemisphere), as the
                        latitude grid and pzon are flipped to ascending order before use
            pvlev     - strictly increasing, so that row 0 of bsmass/bscirc is the outermost
                        contour (whole hemisphere) and rows move towards the pole
            thlev     - strictly decreasing (top -> bottom), as the extra theta level above the
                        data is placed above thlev[0]
            bsmass    - cumulative masses, so on every theta level row 0 holds the largest mass
                        (up to a relative tolerance rtol, as the masses are made monotonic later)
        '''
        latitudes, pvlev, thlev = (np.atleast_1d(x) for x in (latitudes, pvlev, thlev))
        problems = []
        if latitudes.size > 1 and not np.all(np.diff(latitudes) < 0):
            problems.append('latitudes must be strictly decreasing (pole -> equator); '
                            f'got {latitudes[0]:g} ... {latitudes[-1]:g}')
        if pvlev.size > 1 and not np.all(np.diff(pvlev) > 0):
            problems.append('pvlev must be strictly increasing, so that row 0 is the outermost '
                            f'(whole-hemisphere) contour; got {pvlev[0]:g} ... {pvlev[-1]:g}')
        if thlev.size > 1 and not np.all(np.diff(thlev) < 0):
            problems.append('thlev must be strictly decreasing (top -> bottom); '
                            f'got {thlev[0]:g} ... {thlev[-1]:g}')
        if bsmass.ndim == 2 and bsmass.shape[0] > 1:
            colmax = np.max(bsmass, axis=0)
            bad = np.where(bsmass[0] < colmax*(1 - rtol))[0]
            if bad.size > 0:
                problems.append('bsmass must be cumulative from row 0 (the outermost contour holds '
                                f'the most mass), but row 0 is not the largest on {bad.size} of '
                                f'{bsmass.shape[1]} theta levels (first: column {bad[0]}); is the '
                                'PV order reversed?')
        if problems:
            raise ValueError('Input data is not ordered as expected:\n  - ' + '\n  - '.join(problems))

    ###################################################################################################################
    # Legacy code for parsing output of IDL mass an circulation integral computations
    
    def legacy__init__(self,path,pmin=None,p00=None,load_all=True,interpolate_onto_grid=True,skip=0,split_param=None,physical_params=None):
            
        # parse the input data text file and make a dictionary of data arrays
        with open(path) as f:
            self.s = f.read()
        
        self.float_pattern = r'[-+]?(\d+([.,]\d*)?|[.,]\d+)([eE][-+]?\d+)?'
        self.path = path
        self.data_dict = {}

        try:
            self.latitudes_cnt = int(next(re.compile(r"(\d+)\s+LATITUDES ON GAUSSIAN GRID").finditer(self.s)).group(1))
        except StopIteration:
            raise RuntimeError("did not find number of \"LATITUDES ON GAUSSIAN GRID\"")
        
        try:
            self.tracer_mixing_ratio_contour_cnt = int(next(re.compile(r"(\d+)\s+TRACER MIXING RATIO CONTOURS").finditer(self.s)).group(1))
        except StopIteration:
            raise RuntimeError("did not find number of \"TRACER MIXING RATIO CONTOURS\"")

        try:
            self.isentropic_level_cnt = int(next(re.compile(r"(\d+)\s+ISENTROPIC LEVELS").finditer(self.s)).group(1))
        except StopIteration:
            raise RuntimeError("did not find number of \"ISENTROPIC LEVELS\"")

        self.parse_block(self.latitudes_cnt, "LATITUDES ON GAUSSIAN GRID")
        self.parse_block(self.isentropic_level_cnt, "ISENTROPIC LEVELS")
        self.parse_block(self.tracer_mixing_ratio_contour_cnt, "TRACER MIXING RATIO CONTOURS")
        self.parse_block(self.isentropic_level_cnt, "FACTOR TO CONVERT FROM LAIT TO ERTEL PV")
        self.parse_block(self.isentropic_level_cnt * self.tracer_mixing_ratio_contour_cnt, "MASS INTEGRALS IN PV-THETA COORDINATES")
        self.parse_block(self.isentropic_level_cnt * self.tracer_mixing_ratio_contour_cnt, "AREA INTEGRALS IN PV-THETA COORDINATES")
        self.parse_block(self.isentropic_level_cnt * self.tracer_mixing_ratio_contour_cnt, "CIRCULATION INTEGRALS IN PV-THETA COORDINATES")
        self.parse_block(self.latitudes_cnt, "BACKGROUND PRESSURE ON TOP BOUNDARY")

        if load_all:
            try:
                self.data_dict["DATA BASE TIME"] = int(next(re.compile(r"DATA BASE TIME IS\s+(\d+)").finditer(self.s)).group(1))
            except StopIteration:
                print("WARNING: did not find \"DATA BASE TIME\"")
                
            try:
                self.data_dict["TOP BOUNDARY IN ISENTROPIC COORDS"] = float(next(re.compile(r"(" + self.float_pattern + r")\s+IS TOP BOUNDARY IN ISENTROPIC COORDS").finditer(self.s)).group(1))
            except StopIteration:
                print("WARNING: did not find \"TOP BOUNDARY IN ISENTROPIC COORDS\"")
            
            try:
                match = next(re.compile(r"(" + self.float_pattern + r")\s+(" + self.float_pattern + r")\s+MAX AND MIN VALUES OF SURFACE THETA").finditer(self.s))
                self.data_dict["MAX VALUE OF SURFACE THETA"] = float(match.group(1))
                self.data_dict["MIN VALUE OF SURFACE THETA"] = float(match.group(2))
            except StopIteration:
                print("WARNING: did not find \"MAX AND MIN VALUES OF SURFACE THETA\"")

            try:
                self.data_dict["TOTAL PVS ENCLOSED BY LOWEST VALUE TRACER CONTOUR"] = float(next(re.compile(r"TOTAL PVS ENCLOSED BY LOWEST VALUE TRACER CONTOUR\s+(" + self.float_pattern + r")").finditer(self.s)).group(1))
            except StopIteration:
                print("WARNING: did not find \"TOTAL PVS ENCLOSED BY LOWEST VALUE TRACER CONTOUR\"")
            
            try:
                self.data_dict["TOTAL ATM MASS ENCLOSED BY LOWEST VALUE TRACER CONTOUR"] = float(next(re.compile(r"TOTAL ATM MASS ENCLOSED BY LOWEST VALUE TRACER CONTOUR\s+(" + self.float_pattern + r")").finditer(self.s)).group(1))
            except StopIteration:
                print("WARNING: did not find \"TOTAL ATM MASS ENCLOSED BY LOWEST VALUE TRACER CONTOUR\"")
        
            self.parse_block(self.isentropic_level_cnt, "MAX PV ON THETA LEVELS")
            self.parse_block(self.isentropic_level_cnt, "MIN PV ON THETA LEVELS")
            self.parse_block(self.isentropic_level_cnt, "AREA INTEGRAL OVER POLAR SHELLS THETA COORDINATES")
            self.parse_block(self.isentropic_level_cnt, "MASS INTEGRALS OVER POLAR SHELLS IN THETA COORDINATES")
            self.parse_block(self.isentropic_level_cnt, "CIRCULATION INTEGRALS OVER POLAR SHELLS IN THETA COORDINATES")
            self.parse_block(self.latitudes_cnt, "BACKGROUND SURFACE GEOPOTENTIAL")
            self.parse_block(self.isentropic_level_cnt, r"BACKGROUND u\*cos\(phi\) AT EQUATOR ON THETA LEVELS")
        
        # get physical parameters (the legacy text input stores none)
        self.physical_params = _physical_params.get_physical_params(physical_params, p00=p00)
        self.pp = _physical_params.make_pp(self.physical_params)

        # assign minimum pressure level and reference pressure to class
        if pmin is None:
            # Define minimum pressure to be the mean value of the zonal average
            # pressure on the top isentropic level, copmuted as an integral over
            # [0,1] using the trapezium rule
            ptop = self.data_dict['BACKGROUND PRESSURE ON TOP BOUNDARY']
            ptop = np.flip(ptop) # flip to be ordered accending with latitude
            sgrid = np.sin(np.deg2rad(self.data_dict['LATITUDES ON GAUSSIAN GRID']))
            sgrid = np.flip(sgrid) # order to be acsending
            
            area_top = np.diff(sgrid)*(ptop[:-1]+ptop[1:])/2
            pmin = np.sum(area_top)
        self.pmin = pmin
        
        # get target measure
        self.get_target_measure(interpolate_onto_grid=interpolate_onto_grid,skip=skip,split_param=split_param)
        
        # record whether or not interpolation has been used
        self.interpolate_onto_grid = interpolate_onto_grid
        
    def _multifloat_pattern(self, mincnt, maxcnt=None):
        if maxcnt is None:
            maxcnt = mincnt
        return "(" + self.float_pattern + r"\s+){" + str(mincnt-1) + "," + str(maxcnt-1) + "}" + self.float_pattern
    
    def parse_block(self, cnt, title):
        """
        find block of `cnt` floats starting with title `title`
        """
        
        try:
            r = re.compile(title)
            match = next(r.finditer(self.s))
            
            try:
                r = re.compile(self._multifloat_pattern(1, cnt))
                vals = [float(x) for x in next(r.finditer(self.s, pos=match.end())).group(0).split()]
                self.data_dict[title] = np.array(vals)
            except StopIteration:
                print(f"WARNING: could not find values for block {title}")
                
            if self.data_dict[title].shape[0] != cnt:
                print(f"WARNING: could not find all {cnt} values for block {title}, only found {self.data_dict[title].shape[0]}")

        except StopIteration:
            print(f"WARNING: could not find block {title}")


def gaussian_latitudes(n):
    '''The n latitudes (degrees, descending) of the NH half of a Gaussian grid with 2n latitudes, e.g. n = 128 (N128,
    as in the TRADV diagnostics): the arcsines of the Gauss-Legendre roots.'''
    x, _ = np.polynomial.legendre.leggauss(2*n)
    return np.degrees(np.arcsin(x[x > 0]))[::-1]
