import numpy as np
import _atmosphere_bgs
from atmosphere_bgs import physical_params
import matplotlib.pyplot as plt
from scipy.sparse import coo_array, dia_array
from scipy.sparse.linalg import spsolve
import time
import warnings

class OTSolver:
    def __init__(self, input_data, ot_tol=5e-5, boundary_res=-1, initial_weights=None, geom_frac=0.2,
                 pmax=None):
        '''
        ot_tol -        tolerance eta on the max relative mass error max_i |m_i - nu_i|/nu_i of the solution.
                        The same error is used for the descent test and the stall detection of the long
                        double fallback. The cell areas are computed to a per-cell relative accuracy
                        geom_frac*eta (SimulationParameters.area_tolerance; kept in step when ot_tol is set),
                        and the solve stops when max_i |m_i - nu_i|/nu_i + max_i delta_i/nu_i <= eta, with
                        delta_i the bound on the area error of cell i, so that the mass error of every cell
                        is at most eta.
        boundary_res -  resolution of the lower (ground) boundary: negative (default) for the exact,
                        error-controlled boundary; n > 0 approximates it by n tangent halfspaces evenly
                        spaced in s.
        geom_frac -     fraction of eta allowed for the error of the computed areas (default 0.2).
        initial_weights -  specified how to initialise damped Newton method
                           can be None (use defualt depending on whether data
                           has been interpolated onto a grid) or 'Voro' (use 
                           translation and rescaling corresponding to Voronoi
                           tessellation).
        pmax -          pressure [Pa] of the lower edge of the domain in which the Laguerre diagram is computed
                        (the cell below the ground is cut off there). None (default): set in get_bgs from the
                        initial diagram, twice the largest pressure on the ground boundary of the genuine cells
                        (OTSolver.choose_pmax).
        '''
        
        # assign point masses and locations to solver
        self.y = input_data.y
        self.tmn = input_data.tmn
        # seeds representing the mass above the data (fictitious cells); None if not provided
        self.is_top = getattr(input_data, 'is_top', None)

        # assign physical and simulation parameters to solver
        self.pp = input_data.pp
        self.physical_params = getattr(input_data, 'physical_params', None)
        if self.physical_params is None:
            self.physical_params = physical_params.from_pp(self.pp)
        self.geom_frac = geom_frac
        self.sp = _atmosphere_bgs.SimulationParameters(area_tolerance=geom_frac*ot_tol, 
                                                      line_tolerance=1e-4,
                                                      min_line_resolution=3,
                                                      boundary_res=boundary_res,
                                                      max_refine_steps=1000, 
                                                      smin=input_data.smin,
                                                      smax=input_data.smax,
                                                      pmin=input_data.pmin,
                                                      pmax=10*self.pp.p00 if pmax is None else pmax)
        self.pmax_auto = pmax is None
        
        # if data has been interpolated onto grid then assign this to the solver
        # for use when initialising weights
        self.interpolate_onto_grid = input_data.interpolate_onto_grid
        # seed holding the mass of the lowest levels, appended after the gridded seeds (DataLoader.polar_seed)
        self.polar_seed = getattr(input_data, 'polar_seed', None)
        # warmest theta level that intersects the ground (DataLoader.ground_theta_max); None: no restriction
        self.ground_theta_max = getattr(input_data, 'ground_theta_max', None)
        if self.interpolate_onto_grid:
            self.zam_grid = input_data.zam_grid
            self.th_grid = input_data.th_grid
            self.mass_grid = input_data.mass_grid
        
        # assign solver tolerance and number of target masses to solver and
        # intialise runstats as None
        self.ot_tol = ot_tol
        self.n = self.y.shape[0]
        self.runstats = None
        self.initial_weights = initial_weights
        
    @property
    def ot_tol(self):
        return self._ot_tol

    @ot_tol.setter
    def ot_tol(self, value):
        '''set the tolerance eta and the matching area tolerance geom_frac*eta of the geometry'''
        self._ot_tol = value
        self.sp.area_tolerance = self.geom_frac*value

    def initialise_weights_grid(self,top_scale=1.01,initial_weights_perturbation=1e-14,column_widths='mixed'):
        '''Initialises weights for target measure with support on a rectangular grid.
        Initialisation corresponds to mass density in (Z,theta) being uniform
        between each successive pair of Z-levels and being uniform between each
        successive pair of theta levels.
        column_widths sets the initial s-width of each Z index j (the same on every theta level):
        'mass' -- proportional to its mass summed over all theta levels;
        'mass_per_level' -- proportional to that sum divided by the number of theta levels with mass
        at j, so that Z values present on only a few levels are not squeezed into slivers.
        Z values in the matrix should be constant along each row (except at 
        estimated intersection with ground) and increasing with column index.
        Theta values in matrix should be constant along each column and 
        decreasing with row index.
        '''
        # Get data in array-grid format
        zam_grid = self.zam_grid
        th_grid = self.th_grid
        mass_grid = self.mass_grid
        J, K = zam_grid.shape
        
        # Compute cumulative masses
        idx = np.isnan(zam_grid)
        mass_grid[idx] = 0
        mass_th = np.cumsum(np.sum(mass_grid,axis=0))
        total_mass = np.max(mass_th)
        col_mass = np.sum(mass_grid,axis=1)
        if column_widths == 'mass_per_level':
            col_mass = col_mass/np.maximum(np.sum(mass_grid > 0,axis=1),1)
        elif column_widths == 'max_share':
            level_mass = np.sum(mass_grid,axis=0)
            col_mass = np.max(mass_grid/np.where(level_mass > 0, level_mass, np.inf)[None,:],axis=1)
        elif column_widths == 'mixed':
            level_mass = np.sum(mass_grid,axis=0)
            share = np.max(mass_grid/np.where(level_mass > 0, level_mass, np.inf)[None,:],axis=1)
            with np.errstate(invalid='ignore'):
                zam_col = np.nanmean(np.where(idx, np.nan, zam_grid), axis=1)
            big = zam_col >= self.pp.Omega*self.pp.a**2
            if np.any(big) and np.sum(share[big]) > 0:
                # the Z >= Omega*a**2 columns keep their total mass-based width, shared out among them
                # in proportion to their largest share
                col_mass = np.where(big, np.sum(col_mass[big])*share/np.sum(share[big]), col_mass)
        elif column_widths != 'mass':
            raise ValueError(f"column_widths must be 'mass', 'mass_per_level', 'max_share' or 'mixed', not {column_widths!r}")
        col_frac = np.cumsum(col_mass)/np.sum(col_mass)
        
        # Initialise weights psi as a matrix with rows corresponding to Z-levels
        # and columns corresponding to Theta-level
        psi = np.zeros(zam_grid.shape)

        # A column can have empty rows between seeds (e.g. a seed above the data placed on a
        # theta level whose own data ends further poleward). Step the recursion down each column
        # across such gaps using the row's typical Z (Z is roughly constant along rows); only
        # the values at actual seeds are used. Columns without gaps are unaffected.
        with np.errstate(invalid='ignore'):
            zam_row = np.nanmean(np.where(idx, np.nan, zam_grid), axis=1)
        zam_eff = np.where(idx, zam_row[:,None], zam_grid)

        for k in np.arange(K):
            if k>0:
                p = self.sp.pmin + (mass_th[k-1]/total_mass)*(self.pp.p00-self.sp.pmin)
                psi[0,k] = psi[0,k-1] + self.c_enth(p,th_grid[0,k]) - self.c_enth(p,th_grid[0,k-1])
            for j in np.arange(J-1):
                s = self.sp.smax - col_frac[j]*(self.sp.smax - self.sp.smin)
                psi[j+1,k] = psi[j,k] + self.c_KE(s,zam_eff[j+1,k]) - self.c_KE(s,zam_eff[j,k])

        # Weight of the extra cell (the region below the ground): the min over the lowest seed of each Z index
        # (the seed on the lowest theta level with mass there) of the value that puts that seed's ground at
        # top_scale*p00 on its poleward edge (s_max for the first Z index). Only seeds on levels that
        # intersect the ground (theta <= ground_theta_max) are used: a Z index present only on upper levels
        # has its lowest seed far above the ground. Every ground seed then has its ground at or below
        # top_scale*p00, so no cell starts buried.
        psi_ext = np.inf
        for j in np.arange(J):
            ks = np.where(~np.isnan(zam_grid[j]))[0]
            if len(ks) == 0 or np.isnan(psi[j,ks[-1]]):
                continue
            k = ks[-1]
            if self.ground_theta_max is not None and th_grid[0,k] > self.ground_theta_max:
                continue
            s = self.sp.smax if j == 0 else self.sp.smax - col_frac[j-1]*(self.sp.smax - self.sp.smin)
            psi_ext = min(psi_ext, psi[j,k] - self.c_KE(s,zam_grid[j,k]) - self.pp.cp*th_grid[0,k]*top_scale**self.pp.kappa)

        # filter out weights for points with no mass or zonal angular momentum
        idx = ~np.isnan(zam_grid)
        psi = psi[idx]
        # fixed seed, so that a given input always gives the same solve
        rng = np.random.default_rng(0)
        psi = psi + .5*rng.uniform(-1,1,len(psi))*np.max(psi - np.min(psi))*initial_weights_perturbation
        if self.polar_seed is not None and self.polar_seed.get('appended', True):
            # appended polar seed (a polar seed merged into an existing seed has its dual from the grid): the dual of the seed nearest in Z on the next level above, shifted by the enthalpy
            # difference at p00 (as the recursion between levels above)
            th_p, Z_p = self.polar_seed['theta'], self.polar_seed['Z']
            yg = self.y[:len(psi)]
            above = yg[:,1] > th_p
            th_next = np.min(yg[above,1])
            cand = np.where(yg[:,1] == th_next)[0]
            j = cand[np.argmin(np.abs(yg[cand,0] - Z_p))]
            psi = np.append(psi, psi[j] + self.c_enth(self.pp.p00, th_p) - self.c_enth(self.pp.p00, yg[j,1]))
        psi = np.append(psi,psi_ext)
        
        return psi
    
    def _ground_p_max(self, ld):
        '''Largest pressure on the edges between genuine cells and the cell below the ground, and whether a genuine
        cell has an edge on the p = pmax face of the box (plane indices: 0-5 box, 6..n+5 seeds, >= n+6 ground).'''
        n = ld.n
        p_ground, touches = -np.inf, False
        for e in ld.edglist:
            a, b = sorted((e.pi, e.pj))
            if 6 <= a < n + 6 and b >= n + 6:
                p_ground = max(p_ground, float(np.max(np.asarray(e.ls.x)[:,1])))
            elif a == 4 and 6 <= b < n + 6:
                touches = True
        return p_ground, touches

    def choose_pmax(self, psi, factor=2.):
        '''Set self.sp.pmax to factor times the largest pressure at which a genuine cell meets the cell below the
        ground in the diagram for the weights psi. The probe diagram starts with pmax = 10*p00 and doubles it
        until no genuine cell reaches it.'''
        sp = _atmosphere_bgs.SimulationParameters()
        for k in ('area_tolerance', 'boundary_res', 'line_tolerance', 'max_line_resolution', 'max_refine_steps',
                  'min_line_resolution', 'negative_area_scaling', 'pmin', 'refine_vertices', 'robust_jacobian',
                  'smax', 'smin'):
            setattr(sp, k, getattr(self.sp, k))
        sp.pmax = 10*self.pp.p00
        for _ in range(20):
            ld = _atmosphere_bgs.LaguerreDiagram_float64(self.y, np.asarray(psi, dtype=np.float64), self.pp, sp)
            p_ground, touches = self._ground_p_max(ld)
            if not touches:
                break
            sp.pmax *= 2
        else:
            raise RuntimeError(f'initial diagram reaches below p = {sp.pmax:.3e} Pa')
        if not np.isfinite(p_ground):
            raise RuntimeError('initial diagram has no genuine cell on the ground')
        self.sp.pmax = factor*p_ground
        return self.sp.pmax

    def c_KE(self,s,zam):
        '''Pointwise kinetic energy as function of s=sin(lat) and zonal angular momentum'''
        a = self.pp.a
        Omega = self.pp.Omega
        return (1/(1-s**2))*(zam**2/2/a**2) - Omega*zam + (1-s**2)*Omega**2*a**2/2

    def c_enth(self,p,th):
        '''Pointwise enthalpy as function of pressure p and potential temperature theta'''
        cp = self.pp.cp
        p00 = self.pp.p00
        kappa = self.pp.kappa
        return cp*th*(p/p00)**kappa
    
    def initialise_weights_Voro(self, top_scale=1.01):
        '''
        Given an (N,2) array of seeds y in (Z,Theta) coordinates, this function returns a weight vector phi such that 
        all cells in the dot-product-Laguerre tessellation generated by phi and the transformed seeds E 
        (defined in this function) are non-empty.
        '''
        sp = self.sp
        pp=self.pp
        
        # define weights
        E = np.array([(0.5 / pp.a**2) * self.y[:,0]**2, pp.cp * self.y[:,1]]).T
        E_min, E_max = np.min(E, axis=0), np.max(E, axis=0)

        slim = np.array([sp.smin,sp.smax])
        plim = np.array([sp.pmin,pp.p00])
        x0lim = 1/(1-slim**2)
        x1lim=(plim/pp.p00)**pp.kappa

        t_0 = 0.5 * E_max
        t_1 = np.array([x0lim[0],x1lim[0]])

        lmbd = np.min(np.array([np.diff(x0lim)/(E_max[0]/2-E_min[0]/2),np.diff(x1lim)/(E_max[1]/2-E_min[1]/2)]))
        
        t = lmbd * t_0 + t_1

        phi = E @ t - lmbd * 0.25 * np.linalg.norm(E, axis=1)**2  + pp.Omega*self.y[:,0]

        # define final weight so that surface is above a multiple of plim
        thmin = np.min(self.y[:,1])
        ith = np.where(self.y[:,1]==thmin)
        iz = np.argmin(self.y[ith,0])
        ithz = ith[0][iz]
        zmin = self.y[ithz,0]
        phi_0 = phi[ithz] - self.c_KE(sp.smax,zmin) - self.c_enth(top_scale*plim[1],thmin)

        phi = np.append(phi, phi_0)
        
        # Laguerre tesselation generated by phi is equal to Voronoi 
        # tessellation generated by seeds G = -lmbd*E/2 + t, which are defined to
        # lie in the source domain. Here is a plot to check that they lie in the source domain
        plot = False
        
        if plot:
            fig, ax = plt.subplots(1,1,dpi=300)
            
            s=0.1
            
            ax.scatter(-E[:,0]/2,-E[:,1]/2,s=s,alpha=0.3)
            ax.scatter(-E[:,0]/2+t_0[0],-E[:,1]/2+t_0[1],s=s,alpha=0.3)
            ax.scatter(lmbd*(-E[:,0]/2+t_0[0]),lmbd*(-E[:,1]/2+t_0[1]),s=s,alpha=0.3)
            ax.scatter(lmbd*(-E[:,0]/2+t_0[0])+t_1[0],lmbd*(-E[:,1]/2+t_0[1])+t_1[1],s=s,alpha=0.3)
            
            
            fig, ax = plt.subplots(1,1,dpi=300)
            
            ax.scatter(lmbd*(-E[:,0]/2+t_0[0])+t_1[0],lmbd*(-E[:,1]/2+t_0[1])+t_1[1],s=s,alpha=0.3)
            ax.plot(x0lim,2*[x1lim[0]],c='k')
            ax.plot(x0lim,2*[x1lim[1]],c='k')
            ax.plot(2*[x0lim[0]],x1lim,c='k')
            ax.plot(2*[x0lim[1]],x1lim,c='k')
        
        return phi

    def _fix_empty_cells_sequentially(self, ld, LD, max_fixes=None):
        '''Reset the duals of empty Laguerre cells one at a time, so that all become non-empty.

        LaguerreDiagram.touching_dual(randomize=False) gives, for every empty cell i (and for the
        lower-boundary dual, index n, if the boundary does not touch the diagram), the midpoint
        between the dual at which its plane just touches the current polytope and the dual at
        which it would completely cut off the first existing face. Changing a single dual to a
        value strictly inside that interval makes that cell non-empty and removes no existing
        face. Taking one cell at a time (the boundary dual first, then by index) and rebuilding
        the diagram before computing the next one therefore leaves every cell non-empty, unlike
        changing all of them at once from the same diagram, where the changes interact.

        Returns the new diagram and the number of duals changed.
        '''
        n = self.n
        if max_fixes is None:
            max_fixes = n + 1
        psi = np.array(ld.duals)
        n_fixed = 0
        while True:
            psi_t = np.array(ld.touching_dual(randomize=False))
            self.timer += ld.time
            self.timer += ld.hs.time
            changed = np.where(psi_t != psi)[0]
            if len(changed) == 0:
                break
            if n_fixed >= max_fixes:
                raise RuntimeError(f'could not make all Laguerre cells non-empty in {max_fixes} '
                                   f'sequential resets ({len(changed)} still empty)')
            i = n if n in changed else changed[0]
            psi[i] = psi_t[i]
            ld = LD(ld, psi.astype(psi_t.dtype), False)
            n_fixed += 1
        return ld, n_fixed

    def get_bgs(self,
                use_long_double=False, verbose=False,
                max_its=1000, descent_accept_thresh=0.01,
                min_area=1e-12, max_lost_areas=None,
                lr_up=2.0, lr_down=0.5, lr_max=1.0, lr_min=1e-20, lr_init=1e-5,
                initial_weights_perturbation=1e-14, top_scale=1.01,
                long_double_fallback=True, fallback_lr=1e-10, fallback_max_err=100., fallback_patience=30,
                empty_cell_fix='sequential', init_column_widths='mixed'):
        """
        run the modified damped Newton solver
        
        Parameters:
        use_long_double : bool -- whether to use long double precision in critical parts of the calculation (default False)
        verbose : bool -- output information about the procedure during execution (default False)
        max_its : int -- maximal number of iterations to run the solver for (default 1000)
        descent_accept_thresh : float < 1 -- threshold of relative descent to accept step (default 0.01)
        min_area : float >= 0.0 -- minimal area to treat as non-empty (default 0)
        max_lost_areas : int >= 0 -- maximal number of cells that may be lost during an accepted step (default None, chosen based on problem size)
        lr_up : float > 1.0 -- factor by which to increase the learning rate (aka. step size) at the start of each iteration (default 2.0)
        lr_down : float < 1.0 -- factor by which to decrease the learning rate after a failed step (default 0.5)
        lr_max : float <= 1.0 -- upper bound for the learning rate (default 1.0)
        lr_min : float > 0 -- lower bound for the learning rate, when it falls below this, the solver is terminated (default 1e-20)
        lr_init : 0 < float <= 1 -- initial learning rate (default 1e-5)
        long_double_fallback : bool -- if the solve gets stuck in double precision -- no step of size
            fallback_lr or more reduces the error, the maximum relative area error does not improve
            for fallback_patience iterations, or max_its is reached -- restart it in long double
            (default True). The restart starts from the duals of the first double precision
            iteration whose maximum relative area error was below fallback_max_err (from scratch
            if there was none): continuing in long double from where double precision got stuck
            does not converge, but restarting from such an earlier point does, much faster than a
            long double solve from scratch. If that restart fails (error or no convergence), the
            solve is restarted in long double from scratch. The double precision iteration the
            successful restart starts from is recorded in runstats['long_double_from_it'] (None if
            there was no restart, 0 if the restart is from scratch or the whole solve was in long
            double).
        fallback_lr : float -- step size below which a double precision solve counts as stuck
            (default 1e-10)
        fallback_max_err : float -- maximum relative area error below which the double precision
            duals are saved as the starting point of a long double restart (default 100)
        fallback_patience : int -- number of iterations without improvement in the maximum
            relative area error after which a double precision solve counts as stuck (default 30)

        empty_cell_fix : 'sequential' or 'random' -- how duals of empty Laguerre cells are reset
            (initially, and whenever cells are lost during the iteration). 'sequential' (default):
            one empty cell at a time, each placed at the midpoint between the dual at which it
            just touches the current diagram and the dual at which it would remove the first
            existing cell, with the diagram rebuilt before the next one. Every reset cell then
            becomes non-empty and no existing cell is lost, and the solve is deterministic.
            'random': all empty cells at once, each at a random point in the middle half of its
            own interval (LaguerreDiagram.touching_dual(randomize=True); not reproducible).
        init_column_widths : 'mass', 'mass_per_level', 'max_share' or 'mixed' -- initial s-widths of the Z indices in the grid
            initialisation (see initialise_weights_grid; default 'mixed').

        A solve that reaches max_its without converging (in long double, or with the fallback
        switched off) emits a RuntimeWarning.
        """

        solver_args = dict(verbose=verbose, max_its=max_its, descent_accept_thresh=descent_accept_thresh,
                           min_area=min_area, max_lost_areas=max_lost_areas, lr_up=lr_up, lr_down=lr_down,
                           lr_max=lr_max, lr_min=lr_min, lr_init=lr_init,
                           initial_weights_perturbation=initial_weights_perturbation, top_scale=top_scale,
                           empty_cell_fix=empty_cell_fix)
        checkpoint_psi, checkpoint_it = None, 0 # restart point for a long double fallback
        best_max_err, it_best = np.inf, 0       # for detecting a stalled double precision solve

        def restart_in_long_double(reason, it):
            '''Restart the solve in long double from the saved restart point; if that fails
            (error or no convergence), restart in long double from scratch.'''
            initial_weights = self.initial_weights
            starts = ([('it ' + str(checkpoint_it), checkpoint_psi, checkpoint_it)] if checkpoint_psi is not None else [])
            starts.append(('scratch', initial_weights, 0))
            for k, (label, weights, from_it) in enumerate(starts):
                if verbose:
                    print(f'{reason} at it {it}: restarting in long double from {label}', flush=True)
                self.initial_weights = weights
                double_phase = self.runstats
                try:
                    ld_ld, psis_ld = self.get_bgs(use_long_double=True, long_double_fallback=False, **solver_args)
                    failure = None if self.runstats.get("converged") else 'did not converge'
                except RuntimeError as e:
                    if k == len(starts) - 1:
                        raise
                    failure = str(e)
                finally:
                    self.initial_weights = initial_weights
                if failure is not None and k < len(starts) - 1:
                    if verbose:
                        print(f'long double restart from {label} failed ({failure})', flush=True)
                    continue
                # runstats now describe the long double restart; record where it started from
                self.runstats["long_double_from_it"] = from_it
                self.runstats["double_its"] = it
                self.runstats["fallback_reason"] = reason
                self.runstats["double_phase"] = double_phase
                return ld_ld, psis_ld

        err_goal = self.ot_tol
        it_below_tol = np.zeros(self.y.shape[0]) # to record iteration at which each cell's relative error first falls below the tolerance

        # max relative error of the areas a1 against the target masses a0
        get_max_err = lambda a0, a1 : np.max(np.abs(a0-a1)/a0)

        def stop_err(ld):
            '''error tested against err_goal: the max relative error of the computed areas plus the max relative
            bound on their area errors, so that the mass error of every cell is at most err_goal'''
            g = np.max(np.asarray(ld.areaerrs)/self.tmn)
            return get_max_err(self.tmn, ld.areas) + g, g
        
        # maximum number of areas to allow to be lost in an accepted step
        if max_lost_areas is None:
            max_lost_areas = int(np.ceil(self.n))*1e-4
            
        lr = lr_init
        
        # initialise weights
        if self.initial_weights is None:
            if self.interpolate_onto_grid:
                psi = self.initialise_weights_grid(top_scale=top_scale,initial_weights_perturbation=initial_weights_perturbation,column_widths=init_column_widths)
            else:
                psi = self.initialise_weights_Voro(top_scale=top_scale)
        elif type(self.initial_weights) == str:
            psi = self.initialise_weights_Voro(top_scale=top_scale)
        else:
            psi = self.initial_weights

        if use_long_double:
            psi = psi.astype(np.float128)
            LD = _atmosphere_bgs.LaguerreDiagram_float128
        else:
            LD = _atmosphere_bgs.LaguerreDiagram_float64

        self.runstats = {"na" : [],  "lr" : [], "maxerr" : [], "l2err" : [], "meanerr" : [], "good" : [], "bad" : [], "tries" : [],
                         "empty" : [], "stoperr" : [], "geomerr" : [],
                         "err_goal" : err_goal,
                         "long_double_from_it" : 0 if use_long_double else None, "converged" : None,
                         "empty_cells_fixed" : [], "pmax" : None, "touches_pmax" : None}
        if empty_cell_fix not in ('sequential', 'random'):
            raise ValueError(f"empty_cell_fix must be 'sequential' or 'random', not {empty_cell_fix!r}")
        self.timer = _atmosphere_bgs.Timer([])

        if verbose:
            print(f'initial duals calculated', flush=True)
        
        if self.pmax_auto:
            self.choose_pmax(psi)
        ld = LD(self.y, psi, self.pp, self.sp)
        self.ld = ld
        
        rel_errs = np.abs(self.tmn - ld.areas)/self.tmn
        it_below_tol[rel_errs > self.ot_tol] += 1

        if verbose:
            print(f'try to fix {np.sum(ld.areas < min_area)} bad areas', flush=True)
            
        if empty_cell_fix == 'sequential':
            ld, n_fixed = self._fix_empty_cells_sequentially(ld, LD)
            psi = np.array(ld.duals)
            self.runstats["empty_cells_fixed"].append(n_fixed)
            if verbose:
                print(f'fixed {n_fixed} empty cell(s) sequentially', flush=True)
        else:
            psi = ld.touching_dual(randomize=True)
            self.timer += ld.time
            self.timer += ld.hs.time
        
        psi -= np.mean(psi)
        
        # initialise list to keep track of weights
        psis = [psi]
        
        ld = LD(ld, psi)
        self.ld = ld
        
        good_areas = (ld.areas > min_area)
        if verbose:
            print(f'it={-1}, lr={lr:.2e}, good_areas={np.sum(good_areas)}/{good_areas.shape[0]}', flush=True)

        t00 = time.time()
        for it in range(max_its):

            jac = coo_array(ld.jac_coo(), shape=(self.n+1, self.n+1)).tocsr()
            if jac[self.n, self.n] == 0:
                raise RuntimeError("ERROR: top cell became empty")
            jac = jac[:-1,:-1]
            if self.sp.negative_area_scaling <= 0:
                jac += dia_array((1.0 - good_areas[None,:], [0]), shape=(self.n, self.n))
            d = spsolve(jac, (self.tmn - ld.areas))
            if self.sp.negative_area_scaling <= 0:
                d[~good_areas] = np.mean(d[good_areas]) - 1e9

            cnt_lost_areas_prev = self.n
            lr = np.minimum(lr_max, lr_up * lr)
            cnt_tries = 0
            stuck_in_double = False
            while lr > lr_min:
                if long_double_fallback and not use_long_double and lr < fallback_lr:
                    # no step of a reasonable size reduces the error: double precision is exhausted
                    stuck_in_double = True
                    break
                cnt_tries += 1
                # calculate step given step size lr
                psi2 = psi + lr * np.concatenate([d, [0]])

                if cnt_tries > 1:
                    self.timer += ld2.time
                    self.timer += ld2.hs.time
                
                # calculate ld after step
                ld2 = LD(ld, psi2)
                
                good_areas2 = (ld2.areas > min_area)

                # if self.sp.negative_area_scaling <= 0:
                #     aerr = np.sum((err/self.tmn)[good_areas])
                #     aerr2 = np.sum((err2/self.tmn)[good_areas])
                # else:
                #     aerr = np.sum((err/self.tmn))
                #     aerr2 = np.sum((err2/self.tmn))

                cnt_lost_areas = np.sum(good_areas & ~good_areas2)
                
                if self.sp.negative_area_scaling <= 0:
                    areas_good = cnt_lost_areas <= max_lost_areas # max_loss_fraction * self.n or (cnt_lost_areas >= cnt_lost_areas_prev and cnt_lost_areas <= max_lost_areas)
                else:
                    areas_good = True
                cnt_lost_areas_prev = cnt_lost_areas

                # areas' ~= areas + lr * jac @ d
                #         = areas + lr * jac @ (jac-1 (tmn - areas))
                #         = areas + lr * (tmn - areas)
                #         = (1 - lr) * areas + lr * tmn
                # => ||areas' - tmn||_1 ~= (1 - lr) ||areas - tmn||_1
                if self.sp.negative_area_scaling <= 0:
                    err = get_max_err(self.tmn[good_areas],ld.areas[good_areas])
                    err2 = get_max_err(self.tmn[good_areas2],ld2.areas[good_areas2])
                else:
                    err = get_max_err(self.tmn,ld.areas)
                    err2 = get_max_err(self.tmn,ld2.areas)
                    
                descent_good = err2 < (1 - descent_accept_thresh * min(0.1, lr)) * err

                if areas_good and descent_good:
                    self.timer += ld.time
                    self.timer += ld.hs.time
                    # accept step
                    psi = psi2 - np.mean(psi2)
                    ld = ld2
                    ld.detach()
                    err = err2
                    good_areas = good_areas2
                    
                    psis.append(psi)
                    
                    # record which cells have fallen below the tolerance for the first time
                    rel_errs = np.abs(self.tmn - ld.areas)/self.tmn
                    it_below_tol[rel_errs > self.ot_tol] += 1
                    
                    # if some areas are lost and step is accepted, reset learning rate to its initial value
                    if cnt_lost_areas > 0:
                        lr *= lr_down
                        
                    break

                else:
                    # reject step
                    if verbose:
                        print(f"failed step at it {it}, lr {lr:.2e}, error {err:.10e} -> {err2:.10e}, areas_good: {areas_good} ({np.sum(good_areas)}, {np.sum(good_areas2)}, {np.sum(good_areas & ~good_areas2)}), descent_good: {descent_good}", flush=True)
                    lr *= lr_down
                    continue

            n_empty = int(np.sum(~good_areas))     # cells left empty by the accepted step (before the fix)
            if self.sp.negative_area_scaling <= 0 and not np.all(good_areas):
                good_areas_prev = good_areas
                if verbose:
                    print(f"try to fix {np.sum(~good_areas_prev)} bad area(s)", flush=True)
                    
                if empty_cell_fix == 'sequential':
                    ld, n_fixed = self._fix_empty_cells_sequentially(ld, LD)
                    psi = np.array(ld.duals)
                    self.runstats["empty_cells_fixed"].append(n_fixed)
                else:
                    psi = ld.touching_dual(randomize=True)
                    self.timer += ld.time
                    self.timer += ld.hs.time
                    ld = LD(ld, psi, False)
                good_areas = (ld.areas > min_area)
                lr *= lr_down**2

                if verbose:
                    print(f"managed to fix {np.sum(good_areas & ~good_areas_prev)} and broke {np.sum(good_areas_prev & ~good_areas)}", flush=True)

            if stuck_in_double:
                return restart_in_long_double(f'step size {lr:.1e}', it)

            if lr <= lr_min:
                raise RuntimeError("can not find sufficiently small learning rate")

            self.ld = ld
            
            abs_errs = np.abs(self.tmn - ld.areas)
            self.runstats["lr"] += [lr]
            self.runstats["maxerr"] += [np.max(abs_errs / self.tmn)]
            self.runstats["l2err"] += [np.sum((abs_errs / self.tmn)**2)**.5]
            self.runstats["meanerr"] += [np.mean(abs_errs / self.tmn)]
            self.runstats["good"] += [np.sum(good_areas)]
            self.runstats["bad"] += [good_areas.shape[0] - self.runstats["good"][-1]]
            self.runstats["tries"] += [cnt_tries]
            self.runstats["empty"] += [n_empty]
            max_err, geom_err = stop_err(ld)
            self.runstats["stoperr"] += [max_err]
            self.runstats["geomerr"] += [geom_err]

            if verbose:
                print(f'it={it}, lr={lr:.2e}, good_areas={self.runstats["good"][-1]}/{good_areas.shape[0]}, meanerr={self.runstats["meanerr"][-1]:.6e}, l2err = {self.runstats["l2err"][-1]:.6e}, max_err={self.runstats["maxerr"][-1]:.6e}', flush=True)
            
            if max_err <= err_goal:
                self.runstats["converged"] = True
                break

            if long_double_fallback and not use_long_double:
                # save a restart point for a long double fallback
                if checkpoint_psi is None and max_err < fallback_max_err:
                    checkpoint_psi, checkpoint_it = np.array(psi, dtype=np.float64), it
                # stuck without the step size collapsing: no progress in the maximum error
                if max_err < best_max_err*(1 - 1e-3):
                    best_max_err, it_best = max_err, it
                elif it - it_best >= fallback_patience:
                    return restart_in_long_double(f'no improvement in max error for {fallback_patience} its', it)

        else:
            # max_its reached without converging
            self.runstats["converged"] = False
            if long_double_fallback and not use_long_double:
                return restart_in_long_double(f'max_its={max_its} reached', it)
            warnings.warn(f'OT solver did not converge in {max_its} iterations: max relative area error (+ area error bound) '
                          f'{stop_err(ld)[0]:.2e}, goal {err_goal:.2e}', RuntimeWarning)

        t11 = time.time()
        if verbose:
            print(f"finished in {t11 - t00:.2f}s", flush=True)

        # a genuine cell reaching the bottom of the box would be clipped there
        self.runstats["pmax"] = self.sp.pmax
        self.runstats["touches_pmax"] = self._ground_p_max(ld)[1]
        if self.runstats["touches_pmax"]:
            warnings.warn(f'a genuine cell reaches the bottom of the domain, p = pmax = {self.sp.pmax:.3e} Pa, and is '
                          'clipped there: re-solve with a larger pmax', RuntimeWarning)

        self.timer += ld.time
        self.timer += ld.hs.time
        self.it_below_tol = it_below_tol
            
        # assign variables to class
        ld.detach()
        self.ld = ld
        return ld, psis
    
    def plot_runstats(self):
        """
        plot the behavior of the last run
        """
        
        if self.runstats is None:
            return
        
        # plot convergence behavior
        fig, axs = plt.subplots(3, 1, figsize=(10, 2*3), dpi=100, sharex=True, tight_layout=True)

        pi = 0
        axs[pi].set_yscale("log")
        axs[pi].set_ylabel("lr")
        axs[pi].plot(self.runstats["lr"], label="step size")
        axs[pi].legend(loc="upper right")

        pi += 1
        axs[pi].set_ylabel("err")
        axs[pi].plot(self.runstats["maxerr"], label="max")
        axs[pi].plot(self.runstats["l2err"], label="l2")
        axs[pi].plot(self.runstats["meanerr"], label="mean")
        axs[pi].set_yscale("log")
        axs[pi].legend(loc="upper right")

        pi += 1
        axs[pi].set_ylabel("count")
        axs[pi].plot(self.runstats["bad"], label="bad areas")
        axs[pi].plot(self.runstats["tries"], label="step tries")
        axs[pi].legend(loc="upper right")
        