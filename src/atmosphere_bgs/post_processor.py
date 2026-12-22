import math

import numpy as np
import matplotlib.pyplot as plt

from scipy import optimize
from scipy.special import softmax
from scipy import sparse
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter

from atmosphere_bgs import physical_params

class PostProcessor:
    def __init__(self,solv,bscirc,pvlevs,thlevs,pvmaxth,res=[180,180],eps_k=2.,eps_quantile=90.,eps_pmin=2e4,
                 nb_T=10.,ghost_max=30,debias_scale=1.5,verbose=False):
        '''
        Smooth the discrete (Laguerre) solution of the OT solver. The geopotential is the softmax of the seed
        scores S_j = psi_j - c(x, y_j) with temperature eps*g*H; Z and theta follow from gradient-wind and
        hydrostatic balance with it. See docs/post_processing_smoothing.md.

        res - [n_lat, n_h] grid in (latitude, pseudo-height) on which the smooth fields are computed.
        eps_k, eps_quantile, eps_pmin - the smoothing parameter is chosen from the discrete solution,
              eps = 2 eps_k^2 Q(Delta)/(g H), where Delta = max(Delta_h, Delta_v) is the per-seed
              nearest-neighbour score gap (neighbour_score_gaps) and Q its eps_quantile-th percentile over the
              genuine cells with centroid pressure >= eps_pmin. eps_k is the kernel width in seed spacings:
              a neighbour m spacings away gets weight exp(-m^2/(2 eps_k^2)) relative to the cell itself.
        nb_T - the neighbourhood of cell i is every seed, real or ghost, whose score deficit
              d_j = max_k S_k - S_j is below nb_T*eps*g*H at one or more of the vertices and the centroid of
              cell i, i.e. whose softmax weight there is more than exp(-nb_T) of the largest weight
              (neighbourhoods.py, built with an exact pruning bound).
        ghost_max - most ghost seeds per surface cell. Ghost seeds are fictitious seeds below the lower surface
              that enter only the softmax (no mass, not in the OT problem or the Laguerre diagram), so that
              the kernel is two-sided at the ground rather than averaging only over the warmer seeds above
              (see make_ghost_seeds).
        debias_scale - width, in units of the kernel's continuum widths, of the filter that separates the
              large-scale part of the smoothing bias of the geopotential, which is removed (see _debias).

        The smooth geopotential is shifted by a constant so that the smooth surface pressure (its zero level
        set) encloses the same mass as the Laguerre diagram (get_smooth_lower_surface_pressure).
        '''

        self.ld = solv.ld
        self.pp = solv.pp
        self.physical_params = getattr(solv, 'physical_params', None)
        if self.physical_params is None:
            self.physical_params = physical_params.from_pp(self.pp)
        self.sp = solv.sp
        self.is_top = getattr(solv, 'is_top', None) # seeds above the data (fictitious cells)

        self.nb_T = nb_T
        self.res = res
        self.debias_scale = debias_scale

        self.g = self.physical_params['g'] # gravitational acceleration
        self.H = self.physical_params['H'] # scale height of the pseudo-height -H*log(p/p00)

        # Smoothing parameter, from the discrete solution
        self.eps = self.resolve_eps(k=eps_k, quantile=eps_quantile, pmin=eps_pmin, verbose=verbose)

        # Seeds used in the softmax: the Laguerre seeds and the ghost seeds below the surface
        self._ys_ext = np.asarray(self.ld.ys)
        self._psi_ext = np.asarray(self.ld.duals)[:-1]
        self._ghost_parent = np.zeros(0, dtype=int)
        self.make_ghost_seeds(ghost_max=ghost_max, verbose=verbose)

        # Smooth geopotential and obtain Z and theta from balance relations
        if verbose:
            print('Obtaining smooth fields')
        self.apply_smoothing(verbose=verbose)
        
        # Define smooth u from smooth Z
        self.u_eps = self.get_u(self.Z_eps,self.sg)
        
        # Get smooth surface pressure
        if verbose:
            print('Obtaining smooth surface pressure')
        self.get_smooth_lower_surface_pressure()
        
        # Get smooth surface variables
        if verbose:
            print('Obtaining smooth lower surface variables')
        self.get_smooth_lower_surface_vars()
        
        # Push to isentropic coordinates
        self.bscirc = bscirc
        self.pvlevs = pvlevs
        self.thlevs = thlevs
        self.pvmaxth = pvmaxth
        self.push_forward_to_insentropic_coords()
        self.get_q_isentropic()
    
    def make_strictly_inc(self,x,split_param=0.1):
        '''Function to make a non-decreasing array strictly increasing by splitting the difference
        to the next value across any flat regions.'''
        
        if any(np.diff(x)<0):
            raise ValueError('Input array must be non-decreasing')
        
        # find where x is non-increasing
        i_flat = np.where(np.diff(x) == 0)[0]+1
        
        if len(i_flat)>0:
            # Split indices into blocks of consecutive numbers
            split = np.where((i_flat - np.roll(i_flat,shift=1))>1)[0]
            blocks = np.split(i_flat,split)
                
            # for each block of consecutive indices, share difference to next value across them
            for block in blocks:
                # only split values where they exist
                if block[-1]<len(x)-2:
                    val_to_split = split_param*(x[block[-1]+1]-x[block[0]])
                    split_val = val_to_split*np.arange(1,len(block)+1)/len(block)
                    x[block] = x[block] + split_val
                else:
                    # if the block is at the end of the array, use the difference to the previous value instead
                    val_to_split = split_param*(x[block[0]-1]-x[block[0]-2])
                    split_val = np.flip(val_to_split*np.arange(1,len(block)+1)/len(block))
                    x[block-1] = x[block-1] - split_val
        
        # Adjacent flat blocks can leave ties; as a last resort, separate them by a tiny ramp
        if np.any(np.diff(x) <= 0):
            span = max(x[-1] - x[0], 1.)
            x = np.maximum.accumulate(x) + 1e-9*span*np.arange(len(x))
        
        return x
        
    def get_u(self,Z,s):
        '''Compute zonal wind for zonal angular momentum Z and sin-of-lat s'''
        Omega = self.pp.Omega
        a = self.pp.a
        return Z/a/np.sqrt(1-s**2) - Omega*a*np.sqrt(1-s**2)
    
    def get_cost(self,s,p,Z,th):
        '''Evaluate cost function at ((s,p),(Z,th))'''
        cosines = np.sqrt(1-s**2)
        pp = self.pp
        return .5*(Z[None,:]/pp.a/cosines[:,None] - pp.Omega*pp.a*cosines[:,None])**2 + pp.cp*th[None,:]*(p[:,None]/pp.p00)**pp.kappa
    
    def centroid(self,p):
        """
        Compute the centroid of a polygon.

        Parameters:
        p - numpy array of shape [n, 2] representing polygon vertices

        Returns:
        c - numpy array of shape [2] representing centroid of p
        """
        p = np.concatenate((p, p[0][None,:]), axis=0)
        x0 = p[:-1,0]
        x1 = p[1:,0]
        y0 = p[:-1,1]
        y1 = p[1:,1]
        A = 0.5 * np.sum(x0 * y1 - x1 * y0)
        C = 1. / (6 * A) * np.sum((p[1:] + p[:-1]) * (x0 * y1 - x1 * y0)[:,None], axis=0)
        return C

    def _genuine_mask(self):
        '''True for the seeds that are not fictitious top seeds (mass above the data). If these are
        not flagged by the input data, they are assumed to be the seeds with the largest theta.'''
        th = self.ld.ys[:,1]
        n = len(th)
        if self.is_top is not None and len(self.is_top) == n:
            return ~np.asarray(self.is_top, dtype=bool)
        return th < np.max(th)

    def _cell_centroids(self):
        '''Centroids (s, p) of the Laguerre cells; NaN for cells with fewer than three vertices.'''
        if getattr(self, '_centroids', None) is None:
            cen = np.nan*np.zeros((len(self.ld.ys), 2))
            for i in range(len(self.ld.ys)):
                poly = np.asarray(self.ld.get_poly(i))
                if len(poly) >= 3:
                    cen[i] = self.centroid(poly)
            self._centroids = cen
        return self._centroids

    def _lag_edges(self):
        '''Pairs (i, j), i < j, of Laguerre cells that share an edge (boundary edges excluded).'''
        n = len(self.ld.ys)
        e = np.array([[ed.pi - 6, ed.pj - 6] for ed in self.ld.edglist]) # six boundary indices
        e = e[(e >= 0).all(1) & (e < n).all(1)]
        e = np.unique(np.sort(e, axis=1), axis=0)
        return e[e[:,0] != e[:,1]]

    def _surface_cells(self):
        '''True for the cells that touch the free lower surface (an edge with index >= n, as for i_lower in apply_smoothing).'''
        n = len(self.ld.ys)
        e = np.array([[ed.pi - 6, ed.pj - 6] for ed in self.ld.edglist])
        on = np.zeros(n, dtype=bool)
        for a_, b_ in ((0, 1), (1, 0)):
            m = (e[:, b_] >= n) & (e[:, a_] >= 0) & (e[:, a_] < n)
            on[e[m, a_]] = True
        return on

    def neighbour_score_gaps(self):
        '''Nearest-neighbour score gaps of the Laguerre solution. For cells i and j sharing an edge,

            Delta_ij = S_i(x_i) - S_j(x_i),  S_j(x) = psi_j - c(x, y_j),  x_i = centroid of cell i,

        is how much worse seed j scores than seed i at the centre of cell i (>= 0). It is the discrete
        version of the curvature of the dual: Delta ~ A dy^2/2 for seed spacing dy, so that a softmax
        with eps g H = 2 k^2 Delta has a Gaussian width of k seed spacings.

        Returns per-seed arrays (Delta_h, Delta_v): the smallest gap to a neighbour on the same theta
        level and on a different theta level (the smallest ignores diagonal neighbours). A seed with
        no neighbour in one direction takes the gap of the other direction. Fictitious top seeds and
        degenerate cells are NaN.
        '''
        pp = self.pp
        ld = self.ld
        Z, th = ld.ys[:,0], ld.ys[:,1]
        psi = ld.duals[:-1]
        n = len(th)
        cen = self._cell_centroids()
        ok = self._genuine_mask() & np.isfinite(cen[:,0])

        e = self._lag_edges()
        e = e[ok[e[:,0]] & ok[e[:,1]]]
        i = np.concatenate([e[:,0], e[:,1]])  # cell whose centroid is used
        j = np.concatenate([e[:,1], e[:,0]])  # competing neighbour

        def score(x_idx, y_idx):
            s, p = cen[x_idx,0], cen[x_idx,1]
            c = np.sqrt(1 - s**2)
            cost = .5*(Z[y_idx]/pp.a/c - pp.Omega*pp.a*c)**2 + pp.cp*th[y_idx]*(p/pp.p00)**pp.kappa
            return psi[y_idx] - cost

        gap = score(i, i) - score(i, j)
        same = th[i] == th[j]
        gap_h = np.full(n, np.inf)
        gap_v = np.full(n, np.inf)
        np.minimum.at(gap_h, i[same], gap[same])
        np.minimum.at(gap_v, i[~same], gap[~same])
        gap_h[np.isinf(gap_h)] = gap_v[np.isinf(gap_h)]
        gap_v[np.isinf(gap_v)] = gap_h[np.isinf(gap_v)]
        gap_h[~ok | np.isinf(gap_h)] = np.nan
        gap_v[~ok | np.isinf(gap_v)] = np.nan
        return gap_h, gap_v

    def resolve_eps(self, k=2., quantile=90., pmin=None, verbose=False):
        '''The smoothing parameter eps = 2 k^2 Q(Delta)/(g H) (see __init__). Sets self.eps_ref (the same value)
        and self.eps_diagnostics (gaps and achieved kernel widths k_h, k_v in seed spacings).'''
        gH = self.g*self.H
        gap_h, gap_v = self.neighbour_score_gaps()
        gap = np.fmax(gap_h, gap_v)
        sel = np.isfinite(gap)
        if pmin is not None:
            sel &= self._cell_centroids()[:,1] >= pmin
        eps = float(2*k**2*np.percentile(gap[sel], quantile)/gH)
        self.eps_ref = eps
        k_h = np.sqrt(eps*gH/(2*gap_h))
        k_v = np.sqrt(eps*gH/(2*gap_v))
        self.eps_diagnostics = dict(gap_h=gap_h, gap_v=gap_v, k_h=k_h, k_v=k_v,
                                    k95=np.nanpercentile(np.fmax(k_h, k_v), 95))
        if verbose:
            print(f'eps = {eps:.3e}; achieved k_h, k_v medians {np.nanmedian(k_h):.2f}, {np.nanmedian(k_v):.2f}')
        return eps

    def _vertical_neighbour_above(self):
        '''For each seed, the Laguerre neighbour with larger theta that is nearest in score at the
        seed's cell centroid (the directly adjacent cell above, not a diagonal one); -1 if none.'''
        pp = self.pp
        Z, th = self.ld.ys[:,0], self.ld.ys[:,1]
        psi = self.ld.duals[:-1]
        n = len(th)
        cen = self._cell_centroids()
        e = self._lag_edges()
        i = np.concatenate([e[:,0], e[:,1]])
        j = np.concatenate([e[:,1], e[:,0]])
        keep = (th[j] > th[i]) & np.isfinite(cen[i,0])
        i, j = i[keep], j[keep]
        s, p = cen[i,0], cen[i,1]
        c = np.sqrt(1 - s**2)
        score_j = psi[j] - (.5*(Z[j]/pp.a/c - pp.Omega*pp.a*c)**2 + pp.cp*th[j]*(p/pp.p00)**pp.kappa)
        best = np.full(n, -1)
        if len(i):
            order = np.lexsort((score_j, i))     # by seed, then by score: take the last of each seed
            i_s, j_s = i[order], j[order]
            last = np.r_[i_s[1:] != i_s[:-1], True]
            best[i_s[last]] = j_s[last]
        return best

    def _interface_Pi(self, i, j, s):
        '''Pi = (p/p00)^kappa of the interface between the cells of seeds i and j (theta_i != theta_j) at
        sin-latitude s, i.e. where their scores psi - c are equal.'''
        pp = self.pp
        Z, th = self.ld.ys[:,0], self.ld.ys[:,1]
        psi = self.ld.duals[:-1]
        c = np.sqrt(1 - s**2)
        K = lambda k: .5*(Z[k]/pp.a/c - pp.Omega*pp.a*c)**2
        return ((psi[i] - K(i)) - (psi[j] - K(j)))/(pp.cp*(th[i] - th[j]))

    def make_ghost_seeds(self, ghost_max=30, verbose=False):
        '''Fictitious seeds below the lower surface, used only in the softmax (reflection method).

        For each cell c_0 = i on the lower surface, follow the chain of cells above it, c_1, c_2, ...
        (_vertical_neighbour_above). At the latitude s_i of i's centroid, the interface between
        c_{m-1} and c_m is at Pi_m^up (Pi = (p/p00)^kappa, where their scores are equal). Ghost m is
        the mirror image of c_m about the centre of cell i:

            Z = Z_i,  theta = 2 theta_i - theta_{c_m},  interface with ghost m-1 at Pi_m = 2 Pi_c - Pi_m^up,

        with Pi_c the centroid of i, raised if needed so that Pi_1 is at least the bottom of cell i
        (no ghost competes inside it). Equal Z makes the kinetic terms cancel, so equal scores at the
        interfaces give psi_m = psi_{m-1} - c_p Pi_m (theta_{m-1} - theta_m). The column below the
        ground then mirrors the column above (thicknesses and stratification), so that the kernel
        is symmetric about cell i rather than one-sided. M = ceil(4 k_v) ghosts (achieved vertical
        kernel width k_v of cell i, at least 2, at most ghost_max and the length of the chain).
        '''
        pp, g, H = self.pp, self.g, self.H
        Z, th = self.ld.ys[:,0], self.ld.ys[:,1]
        psi = self.ld.duals[:-1]
        n = len(th)
        cen = self._cell_centroids()
        genuine = self._genuine_mask()
        surf = np.where(self._surface_cells() & genuine & np.isfinite(cen[:,0]))[0]
        up = self._vertical_neighbour_above()

        gaps = getattr(self, 'eps_diagnostics', None)
        gap_v = gaps['gap_v'] if (gaps is not None and 'gap_v' in gaps) else self.neighbour_score_gaps()[1]
        k_v = np.sqrt(self.eps*g*H/(2*gap_v[surf]))
        M = np.clip(np.ceil(4*np.nan_to_num(k_v, nan=2.)), 2, ghost_max).astype(int)

        ys, ps, parent, n_used = [], [], [], []
        for i, m_max in zip(surf, M):
            s_i = cen[i,0]
            Pi_c = (cen[i,1]/pp.p00)**pp.kappa
            Pi_bot = (np.max(np.asarray(self.ld.get_poly(i))[:,1])/pp.p00)**pp.kappa
            chain = [i]
            while len(chain) <= m_max:
                nxt = up[chain[-1]]
                if nxt < 0 or not genuine[nxt] or nxt in chain:
                    break
                chain.append(nxt)
            chain = np.array(chain)
            if len(chain) < 2:
                n_used.append(0)
                continue
            Pi_up = self._interface_Pi(chain[:-1], chain[1:], np.full(len(chain)-1, s_i))
            Pi_c = max(Pi_c, .5*(Pi_bot + Pi_up[0]))
            th_prev, psi_prev = th[i], psi[i]
            for m in range(1, len(chain)):
                th_m = 2*th[i] - th[chain[m]]
                Pi_m = 2*Pi_c - Pi_up[m-1]
                psi_prev = psi_prev - pp.cp*Pi_m*(th_prev - th_m)
                th_prev = th_m
                ys.append([Z[i], th_m]); ps.append(psi_prev); parent.append(i)
            n_used.append(len(chain) - 1)

        self._ys_ext = np.vstack([np.asarray(self.ld.ys), np.array(ys)])
        self._psi_ext = np.concatenate([np.asarray(self.ld.duals)[:-1], np.array(ps)])
        self._ghost_parent = np.array(parent, dtype=int)
        self._ghosts_of = {}
        for gidx, i in enumerate(parent):
            self._ghosts_of.setdefault(i, []).append(n + gidx)
        self.ghost_diagnostics = dict(surface_cells=surf, n_ghosts=np.array(n_used), n_wanted=M)
        if verbose:
            print(f'{len(ps)} ghost seeds below {len(surf)} surface cells')

    def _debias(self, Phi, Z, th, r, sg, pg, lg, hg, owner, inside, nbs, verbose=False):
        '''Remove the large-scale part of the smoothing bias of the geopotential.

        With eh = eps g H, the smooth geopotential is Phi_eps = S_max - eh B, where S_max(x) is the
        score of the cell containing x (the Laguerre geopotential) and B = <S_max - S>_w / eh the
        mean score deficit of the softmax. For an untruncated two-dimensional Gaussian kernel B = 1
        (equipartition), whatever its widths; B departs from 1 near boundaries (pole, equator, ground,
        top), where the kernel is cut off, and those large-scale departures act on the balanced fields
        like a spurious geopotential (e.g. u ~ (eh/(f a)) dB/dphi). The cell-scale part of B is the
        smoothing itself and is kept. B is evaluated at the grid points inside genuine cells (S_max
        over the same neighbourhood as the softmax, ghosts included) and filtered with a Gaussian (NaN-aware) of widths
        debias_scale x (the continuum kernel widths sqrt(eh)/(2 Omega a sin 60deg) in latitude and
        sqrt(eh)/N, N = 0.012 s-1, in pseudo-height), giving Bt, and

            Phi' = Phi_eps + dPhi,  dPhi = eh (Bt - 1),
            theta' = theta - (d dPhi/dp)/Pi',   Z'^2 = Z^2 - (a^2 cos^4/s) d dPhi/ds,
            d theta'/dp = d theta/dp - d/dp[(d dPhi/dp)/Pi'],

        (hydrostatic and gradient-wind balance with Phi'; Pi = cp (p/p00)^kappa). The derivatives of the correction
        are exact for Bt as defined, the NaN-aware Gaussian filter num/den of B: num and den are filtered with
        derivative-of-Gaussian kernels (gaussian_filter with order 1 and 2) and combined by the quotient rule, so no
        finite differences are used. 'reflect' in latitude makes Bt even about the equator (the grid starts half
        a spacing from it), so d Bt/d phi is odd there and the division by s in Z'^2 is well behaved. The grids
        are kept for the surface.
        '''
        pp, g, H = self.pp, self.g, self.H
        ld = self.ld
        eh = float(self.eps)*g*H
        Y = self._ys_ext
        psi = self._psi_ext

        # B on the grid, at points inside genuine cells
        ok = inside & np.isfinite(Phi)
        Smax = np.full(Phi.size, np.nan)
        okf, of_, sf, pf = ok.ravel(), owner.ravel(), sg.ravel(), pg.ravel()
        Smax_grid = getattr(self, '_Smax_grid', None)
        if Smax_grid is not None and Smax_grid.size == Smax.size:   # from apply_smoothing: same points, neighbourhoods
            Smax[okf] = Smax_grid[okf]
        else:
            for i in np.unique(of_[okf]):
                ig = np.where(okf & (of_ == i))[0]
                sub = nbs[i]
                S = psi[sub][None,:] - self.get_cost(sf[ig], pf[ig], Y[sub,0], Y[sub,1])
                Smax[ig] = S.max(axis=1)
        Smax = Smax.reshape(Phi.shape)
        B = (Smax - (Phi + ld.duals[-1]))/eh

        # large-scale part (axis 0: pseudo-height, axis 1: latitude, both uniform)
        dh = abs(hg[1,0] - hg[0,0])
        dlat = abs(lg[0,1] - lg[0,0])
        sig_lat = np.degrees(np.sqrt(eh)/(2*pp.Omega*pp.a*np.sin(np.radians(60.))))
        sig_h = np.sqrt(eh)/0.012
        sig = (self.debias_scale*sig_h/dh, self.debias_scale*sig_lat/dlat)
        mode = ('nearest', 'reflect')
        x = np.where(ok, B, 0.).astype(float)          # float64: B is float128 after a long double solve
        m = ok.astype(float)
        gf = lambda f, order: gaussian_filter(f, sig, order=order, mode=mode)
        N, D = gf(x, (0, 0)), gf(m, (0, 0))
        N_h, D_h = gf(x, (1, 0)), gf(m, (1, 0))           # per grid index along axis 0 (pseudo-height)
        N_l, D_l = gf(x, (0, 1)), gf(m, (0, 1))           # per grid index along axis 1 (latitude)
        N_hh, D_hh = gf(x, (2, 0)), gf(m, (2, 0))
        good = D > 1e-3
        Dg = np.where(good, D, 1.)
        Bt = np.where(good, N/Dg, 1.)
        Q_h = (N_h*Dg - N*D_h)/Dg**2                       # d Bt / d index (quotient rule)
        B_h = np.where(good, Q_h, 0.)
        B_l = np.where(good, (N_l*Dg - N*D_l)/Dg**2, 0.)
        B_hh = np.where(good, (N_hh*Dg - N*D_hh)/Dg**2 - 2*D_h*Q_h/Dg, 0.)
        dPhi = eh*(Bt - 1.)

        # physical derivatives (signed index spacings): h along axis 0, phi (radians) along axis 1
        h_ax = hg[:,0]
        dh_i = hg[1,0] - hg[0,0]
        dphi_i = np.radians(lg[0,1] - lg[0,0])
        Phi_h = eh*B_h/dh_i
        Phi_hh = eh*B_hh/dh_i**2
        dPhi_dphi = eh*B_l/dphi_i
        # p = p00 exp(-h/H), Pi = cp (p/p00)^kappa: dth = -(dPhi/dp)/Pi'(p) = (H p00^kappa/(kappa cp)) p^-kappa Phi_h
        kappa, cp, p00 = pp.kappa, pp.cp, pp.p00
        C = H*p00**kappa/(kappa*cp)
        dth = C*pg**(-kappa)*Phi_h
        ddth_dp = C*(-kappa*pg**(-kappa - 1)*Phi_h - pg**(-kappa)*Phi_hh*H/pg)
        cos = np.sqrt(1 - sg**2)
        dPhi_ds = dPhi_dphi/cos
        dZ2 = -(pp.a**2*cos**4/sg)*dPhi_ds

        Z2 = Z**2 + dZ2
        Z_min = pp.Omega*pp.a**2*(1-.5*(1+self.sp.smax**2))
        Zn = np.sqrt(np.maximum(Z2, Z_min**2))
        Zn = np.where(np.isnan(Z), np.nan, Zn)
        dth_dp = -1/(g*r) + ddth_dp
        rn = -(1/g)/dth_dp

        self.B = np.where(ok, B, np.nan)
        self.B_tilde = Bt
        self._debias_grids = dict(dPhi=dPhi, dth=dth, dZ2=dZ2, ddth_dp=ddth_dp, h=h_ax)
        if verbose:
            print(f'debias: filter {sig[0]:.1f} x {sig[1]:.1f} grid points; Bt range '
                  f'{np.nanmin(Bt[ok]):.2f}-{np.nanmax(Bt[ok]):.2f}')
        return Phi + dPhi, Zn, th + dth, rn

    def _debias_at(self, lat_idx, p):
        '''Corrections (dPhi, dth, dZ2, ddth_dp) of _debias at latitude-grid indices and pressures.'''
        G = self._debias_grids
        h = -self.H*np.log(np.asarray(p)/self.pp.p00)
        out = []
        for key in ('dPhi', 'dth', 'dZ2', 'ddth_dp'):
            F = G[key]
            hs = G['h']
            order = np.argsort(hs)
            out.append(np.array([np.interp(hi, hs[order], F[order, j]) for j, hi in zip(lat_idx, h)]))
        return out

    def get_Lag_cell_nbs(self):
        '''Given a Laguerre diagram, this returns a list of Laguerre cell neighourhoods,
        where the neighbourhood of cell i is the set of indices j distinct from i
        such that the intersection of the i-th and j-th cells is non-empty'''
        ld = self.ld
        
        # Set up list to store Laguerre cell neihbourhoods
        imax = np.max([e.pj for e in ld.edglist])
        nbs_Lag = [[] for _ in np.arange(imax+1)]
        
        # For each edge, record the adjacent cells as being neighbours
        for e in ld.edglist:
            nbs_Lag[e.pi].append(e.pj-6) # there are six boundary indices to be ignored
            nbs_Lag[e.pj].append(e.pi-6)
        
        # Ignore the six boundary indices
        n = len(self.ld.ys)
        nbs_Lag = [np.array(nb) for nb in nbs_Lag[6:(n+6)]]
        nbs_Lag = [nb[nb>=0] for nb in nbs_Lag]
        
        return nbs_Lag
    
    def apply_smoothing_local(self,s,p,isub=None,eps=None):
        '''Function to apply smoothing on a given set of points (s,p) using the
        Laguerre cell neighbourhood isub to compute softmax with smoothing parameter
        eps. Returns evaluation of analytic formulas for smooth variables at (s,p).
        These variables are: 
            
            Phi_eps  - geopotential
            Z_eps    - zonal angular momentum
            th_eps   - potential temperature
            r_eps    - isentropic density, r = -(1/g)/(dtheta/dp)
            
        The smooth zonal angular momentum and potential temperature are defined to
        satisfy gradient wind and hydrostatic balance with the smooth geopotential.

        eps defaults to self.eps; the seeds are the Laguerre seeds and the ghost seeds (self._ys_ext).
        '''
        if eps is None:
            eps = self.eps

        # Extract variables and parameters from the Laguerre diagram
        ld = self.ld
        ys_all = getattr(self, '_ys_ext', None)
        ys_all = self.ld.ys if ys_all is None else ys_all
        psi_all = getattr(self, '_psi_ext', None)
        psi_all = self.ld.duals[:-1] if psi_all is None else psi_all
        Z = ys_all[:,0]
        th = ys_all[:,1]
        Omega = self.pp.Omega
        a = self.pp.a
        kappa = self.pp.kappa
        cp = self.pp.cp
        p00 = self.pp.p00
        g = self.g
        H = self.H
        
        # Due to smoothing Z^2 could be negative. Define minimum positive value
        # of Z to be planetary angular momentum at midpoint between smax and 1
        # and use wherever this is the case
        Z_min = Omega*a**2*(1-.5*(1+self.sp.smax**2))
        
        # Default to using all target points to compute softmax
        if isub is None:
            isub = np.arange(len(th))
            
        # Extract relevant elements from Z, theta and duals 
        psi = psi_all[isub]
        Z = Z[isub]
        th = th[isub]
        
        # Compute kernel (psi_i - c((s,p),(Z_i,th_i)))/eps/g/H for each cell index
        # i at all (s,p)
        costs = self.get_cost(s, p, Z, th)#np.random.rand(npts,nnbs)
        ker = (psi - costs)/eps/g/H
    
        # compute the softmax of the kernels at each grid point
        sm = softmax(ker,axis=1)
    
        Z_eval = Z
        ker_eval = ker
        Phi_eps = eps*g*H*np.sum(ker_eval*sm,axis=1)
    
        # Ravel the s and p coordinate arrays
        sr = np.ravel(s)
        pr = np.ravel(p)
    
        # Define kernel derivatives
        #dk_ds = -(1/eps/g/H)*(Z[None,:]**2/a**2/(1-sr[:,None]**2)**2 - Omega**2*a**2)*sr[:,None]
        #dkeval_ds = -(1/eps/g/H)*(Z_eval[None,:]**2/a**2/(1-sr[:,None]**2)**2 - Omega**2*a**2)*sr[:,None]
        dk_dp = -(1/eps/g/H)*(kappa*cp/p00**kappa)*pr[:,None]**(kappa-1)*th[None,:]
    
        # Define softmax derivatives
        #dsm_ds = dk_ds*sm - (sm.T*np.sum(dk_ds*sm,axis=1)).T
        dsm_dp = dk_dp*sm - (sm.T*np.sum(dk_dp*sm,axis=1)).T
    
        # Define smooth theta
        fth0 = sm@th
        fth1 = 1-np.sum(ker_eval*sm,axis=1)
        th_eps = fth0*fth1 + np.sum(sm*ker_eval*th,axis=1)
    
        # Define smooth dth/dp
        dth_dp = fth1*(dsm_dp@th) - fth0*(np.sum(dk_dp*sm,axis=1) + np.sum(ker_eval*dsm_dp,axis=1)) \
                + np.sum(dsm_dp*ker_eval*th,axis=1) + np.sum(sm*dk_dp*th,axis=1)
                
        # Define smooth dth/ds (used to compute zeta)
        # dth_ds = fth1*(dsm_ds@th) - fth0*(np.sum(dk_ds*sm,axis=1) + np.sum(ker_eval*dsm_ds,axis=1)) \
        #         + np.sum(dsm_ds*ker_eval*th,axis=1) + np.sum(sm*dk_ds*th,axis=1)
    
        # Define smooth isentropic density
        r_eps = -(1/g)/dth_dp
    
        # Define smooth Z
        Z2_eval = Z_eval**2
        Z2 = Z**2
        Zp2 = Omega**2*a**4*(1-sr**2)**2
    
        fZ0 = sm@Z2
        fZ1 = np.sum(ker_eval*sm,axis=1)
        fZ2 = np.sum(sm.T*Zp2,axis=0)
        
        Z2_eps = sm@Z2_eval + (ker_eval*sm)@Z2 \
                - np.sum((ker_eval*sm).T*Zp2,axis=0) + fZ1*(fZ2 - fZ0)
    
        Z_eps = np.max([np.sqrt(Z2_eps),Z_min*np.ones(len(Z2_eps))],axis=0)
    
        # Define smooth dZ/ds. First get d(Z^2)/ds and use identity dZ/ds = .5*(d(Z^2)/ds)/Z
        # fZ3 = np.sum(dkeval_ds*sm,axis=1)
        # fZ4 = np.sum(ker_eval*dsm_ds,axis=1)
        # dZp2_ds = -4*Omega**2*a**4*(1-sr**2)*sr
    
        # dZ2_ds = dsm_ds@Z2_eval \
        #         + np.sum(dkeval_ds*sm*Z2,axis=1) + np.sum(ker_eval*dsm_ds*Z2,axis=1) \
        #         - np.sum((ker_eval*sm).T*dZp2_ds,axis=0) - np.sum((dkeval_ds*sm).T*Zp2,axis=0)- np.sum((ker_eval*dsm_ds).T*Zp2,axis=0) \
        #         - fZ1*(dsm_ds@Z2) - fZ0*(fZ3 + fZ4) \
        #         + fZ1*(np.sum(sm.T*dZp2_ds,axis=0) + np.sum(dsm_ds.T*Zp2,axis=0)) + fZ2*(fZ3 + fZ4)
    
        # dZ_ds = .5*dZ2_ds/Z_eps
        
        # The above optimised version of the code can be checked against the following simpler
        # but slower implementation using numpy.einsum
        #
        ## Compute theta
        # wth = th*(1+ker_eval[:,None,:]-ker_eval[:,:,None])
        # th_eps_einsum = np.einsum(wth,[...,1,2],sm,[...,1],sm,[...,2])
        #
        ## Compute r
        # dk_dp = -(1/eps/g/H)*(kappa*cp/p00**kappa)*pr[:,None]**(kappa-1)*th[None,:]
        # dSMSM_dp = dk_dp[:,:,None,None] + dk_dp[:,None,:,None] - 2*dk_dp[:,None,None,:] # terms in derivative of SoftMax*SoftMax
        # dth_dp_einsum = np.einsum(th,[1],dk_dp[:,:,None]-dk_dp[:,None,:],[...,1,2],sm,[...,1],sm,[...,2]) + \
        #             np.einsum(wth,[...,2,1],sm,[...,1],sm,[...,2],sm,[...,3],dSMSM_dp,[...,1,2,3])
        # r_eps_einsum = -(1/g)/dth_dp_einsum
        #
        ## Compute Z
        # wZ = Z_eval[None,None,:]**2 \
        #     + (Z[None,None,:]**2 - Omega**2*a**4*(1-sr[:,None,None]**2)**2)*(ker_eval[:,None,:]-ker_eval[:,:,None])
        # Z2_eps_einsum = np.einsum(wZ,[...,1,2],sm,[...,1],sm,[...,2])
        # Z_eps_einsum = np.max([np.sqrt(Z2_eps_einsum),Z_min*np.ones(len(Z2_eps_einsum))],axis=0)
        #
        ## Compute zeta
        # dkeval_ds = -(1/eps/g/H)*(Z_eval[None,:]**2/a**2/(1-sr[:,None]**2)**2 - Omega**2*a**2)*sr[:,None]
        # dk_ds = -(1/eps/g/H)*(Z[None,:]**2/a**2/(1-sr[:,None]**2)**2 - Omega**2*a**2)*sr[:,None]
        # dSMSM_ds = dk_ds[:,:,None,None] + dk_ds[:,None,:,None] - 2*dk_ds[:,None,None,:]
        # dZ2_ds_einsum = np.einsum(wZ,[...,2,1],sm,[...,1],sm,[...,2],sm,[...,3],dSMSM_ds,[...,1,2,3]) \
        #           - 4*Omega**2*a**4*(sr**3-sr)*np.einsum(dkeval_ds[:,:,None]-dkeval_ds[:,None,:],[...,1,2],sm,[...,1],sm,[...,2]) \
        #           + np.einsum(Z[None,:]**2 - Omega**2*a**4*(1-sr[:,None]**2)**2,[...,1],dkeval_ds[:,:,None]-dkeval_ds[:,None,:],[...,1,2],sm,[...,1],sm,[...,2])
        # dZ_ds_einsum = .5*dZ2_ds_einsum/Z_eps_einsum
        # zeta_eps_einsum = -dZ_ds_einsum/a**2
        #
        ## Compute q
        # q_eps_einsum = zeta_eps_einsum/r_eps_einsum
        
        if len(r_eps)==1:
            return Phi_eps[0], Z_eps[0], th_eps[0], r_eps[0]

        return Phi_eps, Z_eps, th_eps, r_eps

    def _smooth_points(self, s, p, cells, nbs, eps=None, max_pairs=4_000_000):
        '''apply_smoothing_local for many points at once: point k uses the neighbourhood nbs[cells[k]].

        The same formulas, evaluated over flat (point, seed) pairs, with the sums over each point's seeds as segmented
        sums (np.add.reduceat), in chunks of at most about max_pairs pairs. Returns (Phi_eps, Z_eps, th_eps, r_eps, S_max),
        S_max being the largest seed score psi_j - c(x, y_j) over the neighbourhood (used by _debias).'''
        if eps is None:
            eps = self.eps
        Ys, psi_all = self._ys_ext, self._psi_ext
        Zs, ths = Ys[:, 0], Ys[:, 1]
        Omega, a, kappa, cp, p00 = self.pp.Omega, self.pp.a, self.pp.kappa, self.pp.cp, self.pp.p00
        g, H = self.g, self.H
        Z_min = Omega*a**2*(1-.5*(1+self.sp.smax**2))

        s, p, cells = np.asarray(s), np.asarray(p), np.asarray(cells)
        lens = np.array([len(nb) for nb in nbs], dtype=np.int64)
        nb_ptr = np.r_[0, np.cumsum(lens)]
        nb_flat = np.concatenate(nbs)
        order = np.argsort(cells, kind='stable')
        L = lens[cells[order]]
        cum = np.cumsum(L)
        dtype = np.result_type(psi_all, Ys, s, p, float)
        out = [np.full(len(s), np.nan, dtype=dtype) for _ in range(5)]

        # chunk boundaries (in points, sorted by cell): at most about max_pairs pairs each, at least one point
        bounds = [0]
        while bounds[-1] < len(order):
            k0 = bounds[-1]
            base = cum[k0 - 1] if k0 > 0 else 0
            bounds.append(max(k0 + 1, int(np.searchsorted(cum, base + max_pairs, side='right'))))
        for k0, k1 in zip(bounds[:-1], bounds[1:]):
            pts = order[k0:k1]
            Lc = L[k0:k1]
            seg = np.r_[0, np.cumsum(Lc)[:-1]]
            npair = int(Lc.sum())
            ptp = np.repeat(np.arange(len(pts)), Lc)                          # point of each pair
            seed = nb_flat[np.repeat(nb_ptr[cells[pts]] - seg, Lc) + np.arange(npair)]
            R = lambda v: np.add.reduceat(v, seg)

            sr, pr = s[pts], p[pts]
            cosines = np.sqrt(1-sr**2)
            cos_q = cosines[ptp]
            Zj, thj = Zs[seed], ths[seed]
            costs = .5*(Zj/a/cos_q - Omega*a*cos_q)**2 + cp*thj*((pr/p00)**kappa)[ptp]   # get_cost
            S = psi_all[seed] - costs
            S_max = np.maximum.reduceat(S, seg)
            ker = S/eps/g/H
            e = np.exp(ker - np.maximum.reduceat(ker, seg)[ptp])                   # softmax
            sm = e/R(e)[ptp]

            ksm = ker*sm
            K1 = R(ksm)
            Phi_eps = eps*g*H*K1
            dk_dp = (-(1/eps/g/H)*(kappa*cp/p00**kappa)*pr**(kappa-1))[ptp]*thj
            D1 = R(dk_dp*sm)
            dsm_dp = dk_dp*sm - sm*D1[ptp]
            fth0 = R(sm*thj)
            fth1 = 1-K1
            th_eps = fth0*fth1 + R(sm*ker*thj)
            dth_dp = fth1*R(dsm_dp*thj) - fth0*(D1 + R(ker*dsm_dp)) + R(dsm_dp*ker*thj) + R(sm*dk_dp*thj)
            r_eps = -(1/g)/dth_dp

            Z2 = Zj**2
            Zp2 = (Omega**2*a**4*(1-sr**2)**2)[ptp]
            fZ0 = R(sm*Z2)
            fZ2 = R(sm*Zp2)
            Z2_eps = fZ0 + R(ksm*Z2) - R(ksm*Zp2) + K1*(fZ2 - fZ0)
            Z_eps = np.maximum(np.sqrt(Z2_eps), Z_min)

            for arr, val in zip(out, (Phi_eps, Z_eps, th_eps, r_eps, S_max)):
                arr[pts] = val
        return tuple(out)


    def apply_smoothing(self,verbose=False):

        ld = self.ld
        th = ld.ys[:,1]
        pp = self.pp
        res = self.res
        eps = self.eps
        n = len(th)

        # Smoothing neighbourhoods: seeds (real and ghost) within nb_T*eps*g*H of the best score at a vertex or
        # the centroid of each cell
        if verbose:
            print('Getting smoothing neighbourhoods')
        from atmosphere_bgs.neighbourhoods import build_threshold_nbs
        eh = self.eps*self.g*self.H
        nbs, _ = build_threshold_nbs(ld, self._ys_ext, self._psi_ext, pp, eh, self._cell_centroids(), T=self.nb_T)
        if verbose:
            sizes = np.array([len(nb) for nb in nbs])
            print(f'threshold neighbourhoods (T = {self.nb_T:g}): mean {sizes.mean():.0f}, max {sizes.max()} seeds')
        # Laguerre-cell adjacency, to identify the cells on the lower boundary
        nbs_Lag = self.get_Lag_cell_nbs()

        # Get indices of Laguerre cells that are on the lower boundary (these
        # are the cells whose Laguerre cell neighbourhood contains an index bigger 
        # than the number of Laguerre cells)
        i_lower = np.where([np.max(nb)>=n for nb in nbs_Lag])[0]
        
        # Define bounds of pressure such that all cells sit within them, excluding 
        # fictitious cells and redefine limits of ld
        if verbose:
            print('Setting up grid for smoothing')
            
        # Fictitious cells are the seeds representing the mass above the data. If they are not
        # flagged by the input data, assume they are the cells with the largest theta.
        if self.is_top is not None and len(self.is_top) == n:
            i_genuine = np.where(~np.asarray(self.is_top))[0]
        else:
            i_genuine = np.where(th<np.max(th))[0]
        verts = np.vstack([ld.get_poly(i) for i in i_genuine])
        pmin = 0.9*np.min(verts[:,1])
        pmax = 1.1*np.max(verts[:,1])
        pmin_orig = ld.sim.pmin
        pmax_orig = ld.sim.pmax
        ld.sim.pmin = pmin
        ld.sim.pmax = pmax
        
        self.pmax = pmax
        self.pmin = pmin

        # Define regular rectangular grid in (lat,h) and find which Laguerre cell
        # each grid point belongs to
        s2lat = lambda s : np.rad2deg(np.arcsin(s))
        p2h = lambda p : -self.H*np.log(p/pp.p00)

        lat2s = lambda lat : np.sin(np.deg2rad(lat))
        h2p = lambda h : pp.p00*np.exp(-h/self.H)

        smin = ld.sim.smin
        smax = ld.sim.smax
        
        lg = np.linspace(s2lat(smin),s2lat(smax),res[0]+1)
        hg = np.linspace(p2h(pmin),p2h(pmax),res[1]+1)
        lg = lg[:-1] + np.diff(lg)/2 # midpoints
        hg = hg[:-1] + np.diff(hg)/2 # midpoints
        sg = lat2s(lg)
        pg = h2p(hg)
        sgu = sg.copy()
        pgu = pg.copy()
        
        lg, hg = np.meshgrid(lg,hg)
        sg, pg = np.meshgrid(sg,pg)
        sg = np.ravel(sg)
        pg = np.ravel(pg)
        
        # called once per vertex from C++: scalar math, as s2lat/p2h (numpy on scalars is ~10x slower)
        H_, p00_, r2d = self.H, pp.p00, 180.0/math.pi
        transform = lambda x : [math.asin(x[0])*r2d, -H_*math.log(x[1]/p00_)]
        rast = ld.get_rasterizer(transform)
        pts = np.vstack([np.ravel(lg),np.ravel(hg)]).T
        cell_idx = rast.indices(pts)

        ld.sim.pmin = pmin_orig
        ld.sim.pmax = pmax_orig
        
        # Set up matrices to store smooth fields
        Phi_eps = np.nan*np.zeros(res[0]*res[1])
        owner = np.full(res[0]*res[1], -1)   # cell whose neighbourhood gave the value at each point
        Z_eps = np.nan*np.zeros(res[0]*res[1])
        th_eps = np.nan*np.zeros(res[0]*res[1])
        r_eps = np.nan*np.zeros(res[0]*res[1])
        zeta_eps = np.nan*np.zeros(res[0]*res[1])
        q_eps = np.nan*np.zeros(res[0]*res[1])

        # Define smooth geopotential using softmax of cost minus Kantorovich 
        # potential over cell neighbour indices, and then define smooth zonal
        # angular momentum and potential temperature substituting exact derivatives
        # of this smooth geopotential into balance equations        
        if verbose:
            print('Smoothing geopotential')
            
        # Set up list for recording Laguerre cell index as a function of latitude
        # on the lower surface
        s_lower = []

        # grid points grouped by cell (stable: ascending within each cell, as np.where(cell_idx == i))
        cell_idx = np.asarray(cell_idx)
        by_cell = np.argsort(cell_idx, kind='stable')
        g_lo = np.searchsorted(cell_idx[by_cell], i_genuine, side='left')
        g_hi = np.searchsorted(cell_idx[by_cell], i_genuine, side='right')
        is_lower = np.zeros(n, dtype=bool)
        is_lower[i_lower] = True

        # Each grid point takes its smooth values from the neighbourhood of the last cell that claims it (owner); the
        # values are computed afterwards for all points at once (_smooth_points)
        for i, k0, k1 in zip(i_genuine, g_lo, g_hi): # exclude fictitious cells

            # Get the points that are in the ith cell
            ig = by_cell[k0:k1]
            si = sg[ig]
            pi = pg[ig]

            # If a cell on the lower boundary, extend p to pmax on each selected s-level.
            # This is so that the smooth fields are defined beyond the surface pressure
            # that is given by the Laguerre cells and then a smooth surface pressure
            # can be defined by finding the 0-level set of the smooth geopotential
            if is_lower[i]:
                su = np.unique(si)
                igextra = np.ones(0,dtype=np.int64)
                poly = ld.get_poly(i)
                smin, smax = np.min(poly[:,0]), np.max(poly[:,0])
                pmin, pmax = np.min(poly[:,1]), np.max(poly[:,1])
                
                if len(su)>0:
                    for sii in su:
                        imax = np.max(ig[np.where(si==sii)[0]])
                        jmax = np.max(np.where(sg==sii)[0])
                        igextra = np.concatenate([igextra,np.arange(imax+res[1],jmax+1,res[1],dtype=np.int64)])
                        
                    ig = np.concatenate([ig,igextra])
                    si = np.concatenate([si,sg[igextra]])
                    pi = np.concatenate([pi,pg[igextra]])
                    
                    # It can be that a boundary cell contains some points but 
                    # is so shallow at the ends that some columns are not 
                    # extended beyond the boundary. This next block of code deals
                    # with this case
                    j=np.where(np.isin(pgu,pg[igextra]))
                    
                    igleft = np.where((smin<sgu)*(sgu<np.min(si)))[0]
                    igright = np.where((np.max(si)<sgu)*(sgu<smax))[0]
                    
                    if any(igleft):
                        i_s, i_p = np.meshgrid(igleft,j)
                        igextra = np.ravel(i_p*res[0]+i_s)
                        ig = np.concatenate([ig,igextra])
                        si = np.concatenate([si,sg[igextra]])
                        pi = np.concatenate([pi,pg[igextra]])
                    if any(igright):
                        i_s, i_p = np.meshgrid(igright,j)
                        igextra = np.ravel(i_p*res[0]+i_s)
                        ig = np.concatenate([ig,igextra])
                        si = np.concatenate([si,sg[igextra]])
                        pi = np.concatenate([pi,pg[igextra]])    
                
                    # Record Laguerre cell index as a function of latitude
                    # on the lower surface 
                    s_lower.append([np.unique(si),i,nbs[i]])
                    
                # if no grid point is in the cell, find latitude lines that intersect the cell
                # and use cell nbhd to define smooth field from lower boundary
                else:
                    poly = ld.get_poly(i)
                    smin, smax = np.min(poly[:,0]), np.max(poly[:,0])
                    pmin, pmax = np.min(poly[:,1]), np.max(poly[:,1])
                    ig = np.where((sg>smin)*(sg<smax)*pg>pmin)[0]
                    si = sg[ig]
                    pi = pg[ig]
                    
                    # Record Laguerre cell index as a function of latitude
                    # on the lower surface 
                    s_lower.append([np.unique(si),i,nbs[i]])
                
            # the softmax over the neighbour cells is computed below
            if len(si)>0:
                owner[ig] = i

        has = np.flatnonzero(owner >= 0)
        Phi_h, Z_h, th_h, r_h, Smax_h = self._smooth_points(sg[has], pg[has], owner[has], nbs)
        Phi_eps[has], Z_eps[has], th_eps[has], r_eps[has] = Phi_h, Z_h, th_h, r_h
        Smax = np.full(res[0]*res[1], np.nan)
        Smax[has] = Smax_h
        self._Smax_grid = Smax       # S_max over each point's neighbourhood, for _debias

        # reshape the smoothed fields and translate geopotential
        Phi_eps = np.reshape(Phi_eps,res) - ld.duals[-1]
        Z_eps = np.reshape(Z_eps,res)
        th_eps = np.reshape(th_eps,res)
        r_eps = np.reshape(r_eps,res)
            
        # reshape the grid point coordinate vectors
        sg = np.reshape(sg,res)
        pg = np.reshape(pg,res)
        lg = np.reshape(lg,res)
        hg = np.reshape(hg,res)
        
        # Remove the large-scale part of the smoothing bias
        inside = np.reshape((owner == np.asarray(cell_idx)) & (owner >= 0), res)
        Phi_eps, Z_eps, th_eps, r_eps = self._debias(Phi_eps, Z_eps, th_eps, r_eps, sg, pg, lg, hg,
                                                     np.reshape(owner, res), inside, nbs, verbose=verbose)

        # Force Z_eps to decrease with latitude and th_eps to decrease with p
        i_Z = np.where(np.isnan(Z_eps))
        Z_eps[i_Z] = -np.inf
        Z_eps = np.maximum.accumulate(Z_eps[:,::-1],axis=1)[:,::-1]
        Z_eps[i_Z] = np.nan
        i_th = np.where(np.isnan(th_eps))
        th_eps[i_th] = -np.inf
        th_eps = np.maximum.accumulate(th_eps[::-1],axis=0)[::-1]
        th_eps[i_th] = np.nan
        
        # assign variables to the class
        self.Phi_eps = Phi_eps
        self.Z_eps = Z_eps
        self.th_eps = th_eps
        self.r_eps = r_eps
        self.sg = sg
        self.pg = pg
        self.lg = lg
        self.hg = hg
        self.s_lower = s_lower
        
        return Phi_eps, Z_eps, th_eps, r_eps, sg, pg, lg, hg, s_lower
            
    
    def _zero_level_pressure(self, Phi_eps):
        '''Pressure of the zero level set of Phi_eps at each latitude of the grid, by isothermal
        interpolation between the grid points either side of zero, and the mask of grid points
        below it (NaN).'''
        pg = self.pg
        n_lats = pg.shape[1]
        p_lower_eps = np.nan*np.zeros(n_lats)
        surf_mask = np.ones(pg.shape)
        
        # For each latitude level, find where smooth geopotential is either side of
        # zero and interpolate using isothermal relation to get pressure at zero geopotential
        pu = np.unique(pg)

        for i in np.arange(n_lats):

            # Bracket the zero between the nearest finite values either side of it (isolated grid
            # points can be NaN, e.g. ones not assigned to a cell by the rasterizer)
            col = Phi_eps[:,i]
            finite = np.isfinite(col)
            below = np.where(finite & (col<0))[0]
            if len(below) == 0:
                continue
            i0 = below[0]
            above = np.where(finite[:i0])[0]
            if len(above) == 0:
                continue
            i1 = above[-1]

            p0 = pu[i0]
            p1 = pu[i1]
            
            phi0 = Phi_eps[i0,i]
            phi1 = Phi_eps[i1,i]
            
            Hi = (phi0-phi1)/self.g/np.log(p1/p0)
            p_surf_i = (p0 + p1)/(np.exp(-phi0/self.g/Hi) + np.exp(-phi1/self.g/Hi))
            p_lower_eps[i] = p_surf_i
            
            # define mask to mask out grid cells where smooth geopotential is negative
            surf_mask[i0:,i] = np.nan
            
        return p_lower_eps, surf_mask

    def _mean_lower_pressure(self, p_lower):
        '''Mean of a surface pressure on the grid latitudes over s in [smin, smax] (trapezium
        rule in s, extended to smin and smax with the end values).'''
        s = np.unique(self.sg)
        ok = np.isfinite(p_lower)
        if not ok.any():
            return np.nan
        p_lower = np.interp(s, s[ok], p_lower[ok]) # fill any latitude without a surface
        smin, smax = self.ld.sim.smin, self.ld.sim.smax
        se = np.concatenate([[smin], s, [smax]])
        pe = np.concatenate([[p_lower[0]], p_lower, [p_lower[-1]]])
        return np.sum(0.5*(pe[1:] + pe[:-1])*np.diff(se))/(smax - smin)

    def get_smooth_lower_surface_pressure(self):
        '''
        Get smooth pressure on the lower boundary. The smoothed geopotential has already been
        translated by the final Kantorovich dual (apply_smoothing), so that zero corresponds to
        ground level. The smooth lower pressure surface is the zero level set of the smooth
        geopotential. At each latitude, the zero of geopotential is found by monotone
        interpolation of pressure as a function of geopotential.

        A constant (self.Phi_eps_offset) is first added to
        Phi_eps so that the mean smooth surface pressure over [smin, smax] equals that of the
        Laguerre diagram, sum(areas)/(smax - smin) + pmin. The constant is kept in Phi_eps, so the
        smooth geopotential stays consistent with the surface. Z_eps, th_eps and r_eps come from
        derivatives of the geopotential and are unchanged by it.
        '''
        ld = self.ld
        smin, smax = ld.sim.smin, ld.sim.smax
        self.p_lower_target = np.sum(ld.areas)/(smax - smin) + ld.sim.pmin
        mismatch = lambda c: (self._mean_lower_pressure(self._zero_level_pressure(self.Phi_eps + c)[0])
                              - self.p_lower_target)
        # the bias is O(eps*g*H); bracket the root, widening if needed
        width = max(self.eps, 1e-4)*self.g*self.H
        lo, hi = -width, width
        for _ in range(20):
            f_lo, f_hi = mismatch(lo), mismatch(hi)
            if np.isfinite(f_lo) and np.isfinite(f_hi) and f_lo*f_hi <= 0:
                break
            lo, hi = 2*lo, 2*hi
        else:
            raise RuntimeError('Could not find a geopotential offset that conserves the mass '
                               'below the smooth surface')
        self.Phi_eps_offset = optimize.brentq(mismatch, lo, hi, xtol=1e-6)
        self.Phi_eps = self.Phi_eps + self.Phi_eps_offset

        p_lower_eps, surf_mask = self._zero_level_pressure(self.Phi_eps)
        self.p_lower_eps = p_lower_eps
        self.surf_mask = surf_mask
        
        return p_lower_eps, surf_mask

    def get_smooth_lower_surface_vars(self):
        '''
        Get smooth geopotential, zonal angular momentum and potential temperature
        on the lower boudary by evaluating smooth fields at surface pressure
        '''
        
        sg = self.sg
        s_lower = self.s_lower
        p_lower_eps = self.p_lower_eps
        ld = self.ld
    
        n_lats = sg.shape[1]
        Phi_lower_eps = np.nan*np.zeros(n_lats)
        th_lower_eps = np.nan*np.zeros(n_lats)
        Z_lower_eps = np.nan*np.zeros(n_lats)
        u_lower_eps = np.nan*np.zeros(n_lats)
        r_lower_eps = np.nan*np.zeros(n_lats)
        
        s_surf = [sl[0] for sl in s_lower if len(sl[0])>0]
        nbs_surf = [sl[2] for sl in s_lower if len(sl[0])>0]
        
        s_surf.reverse()
        nbs_surf.reverse()
        
        # Compute smooth surface Z and theta cell-wise using SoftMax over appropriate indices
        su = np.unique(sg)
        idx1 = np.array([])    
        
        for si, nbsi in zip(s_surf,nbs_surf):
            # Find indices of latitudes (the same index can appear in several boundary cells
            # because of how s_lower is defined - ignore duplicates. Lists of latitudes
            # and neighbours are reversed for consistency in how variables are overwritten)
            si = np.sort(si)
            idx0 = np.where(np.isin(su,si))[0]
            not_duplicate = ~np.isin(idx0,idx1)
            idx0 = idx0[not_duplicate]
            si = su[idx0]
            pi = p_lower_eps[idx0]
            Phi_eps_i, Z_eps_i, th_eps_i, r_eps_i = self.apply_smoothing_local(si,pi,isub=nbsi)
            
            # de-biasing corrections at the surface
            cPhi, cth, cZ2, cdth = self._debias_at(idx0, pi)
            Phi_eps_i = Phi_eps_i + cPhi
            th_eps_i = th_eps_i + cth
            Z_min = self.pp.Omega*self.pp.a**2*(1-.5*(1+self.sp.smax**2))
            Z_eps_i = np.sqrt(np.maximum(np.asarray(Z_eps_i)**2 + cZ2, Z_min**2))
            r_eps_i = -(1/self.g)/(-1/(self.g*np.asarray(r_eps_i)) + cdth)
            Phi_lower_eps[idx0] = Phi_eps_i - ld.duals[-1] + getattr(self, 'Phi_eps_offset', 0.)
            Z_lower_eps[idx0] = Z_eps_i
            th_lower_eps[idx0] = th_eps_i
            u_lower_eps[idx0] = self.get_u(Z_eps_i,si)
            r_lower_eps[idx0] = r_eps_i
            
            idx1 = idx0
            
        self.Phi_lower_eps = Phi_lower_eps
        self.Z_lower_eps = Z_lower_eps
        self.th_lower_eps = th_lower_eps
        self.u_lower_eps = u_lower_eps
        self.r_lower_eps = r_lower_eps
                        
        return Phi_lower_eps, Z_lower_eps, th_lower_eps, u_lower_eps, r_lower_eps
    
    def push_forward_to_insentropic_coords(self):

        # Get the unique (sine-of-)latitudes, pressure levels and theta levels
        su = self.sg[0,:]
        pu = self.pg[:,0]
        thlevs = self.thlevs
        
        # Define decreasing interpolation of smooth pressure onto theta levels
        # at each latitude individually. Note that theta is extended smoothly below
        # ground and these values are used in the interpolation
        p_interps = []

        for i in np.arange(self.res[1]):
            th_eps_i = self.th_eps[:,i]
            idx = np.where(~np.isnan(th_eps_i))[0]
            th_nodes = self.make_strictly_inc(np.flip(th_eps_i[idx]),split_param=1e-3) # force theta to be strictly increasing with pressure (not just non-decreasing)
            p_interp = PchipInterpolator(th_nodes,np.flip(self.pg[idx,i]),extrapolate=True)
            p_interps.append(p_interp)
        
        # Interpolate pressure onto theta levels at each latitude individually.
        # Derive interpolation coefficients such that interpolation of pressure
        # is linear in log(p) between successive sample points and use these to
        # interpolate Z and r. Then define u from Z
        p_isentropic = np.nan*np.ones([len(thlevs),len(su)])
        Z_isentropic = np.nan*np.ones([len(thlevs),len(su)])
        r_isentropic = np.nan*np.ones([len(thlevs),len(su)])
        u_isentropic = np.nan*np.ones([len(thlevs),len(su)])
        
        for k, p_interp in enumerate(p_interps):
            # interpolate pressure onto theta levels
            idx = thlevs>self.th_lower_eps[k]
            p_isentropic_k = p_interp(thlevs[idx])
            p_isentropic[idx,k] = p_isentropic_k
            
            # get interpolation coefficients for linear interpolation in log(p) 
            i_sort = np.searchsorted(pu,np.sort(p_isentropic_k))
            i_sort[i_sort==len(pu)] = len(pu)-1
            lmbda = (np.log(np.sort(p_isentropic_k))-np.log(pu[i_sort]))/(np.log(pu[i_sort-1])-np.log(pu[i_sort]))
            
            # linearly interpolate Z using interpolation coefficients
            Z_isentropic_k = lmbda*self.Z_eps[i_sort-1,k] + (1-lmbda)*self.Z_eps[i_sort,k]
            Z_isentropic[idx,k] = Z_isentropic_k
            
            # define zonal wind from Z and latitude
            u_isentropic[idx,k] = self.get_u(Z_isentropic_k,su[k])
            
            # linearly interpolate isentropic density using interpolation coefficients
            r_isentropic_k = lmbda*self.r_eps[i_sort-1,k] + (1-lmbda)*self.r_eps[i_sort,k]
            r_isentropic[idx,k] = r_isentropic_k
    
        self.p_isentropic = p_isentropic
        self.Z_isentropic = Z_isentropic
        self.u_isentropic = u_isentropic
        self.r_isentropic = r_isentropic
        
        return p_isentropic, Z_isentropic, u_isentropic, r_isentropic
    
    def get_q_isentropic(self):
        '''Function obtains PV on isentropic levels by linear interpolation of 
        PV as a function of circulation on each isentropic level. Known data 
        points come from the 3-d data. Points of evaluation represent zonal angular 
        momentum of the MLM, which is proportional to circulation by zonal symmetry.
        PV is (artificially) forced to be zero at equator.
        '''
        eartharea = 4*np.pi*self.pp.a**2
        zam_scale_factor = eartharea/2/np.pi
        
        # pvlevs is (PV levels,) or, for contours chosen per theta level, (PV levels, theta levels)
        pvlevs = np.flip(self.pvlevs,axis=0)
        zmom = zam_scale_factor*np.flip(self.bscirc,axis=0)
        q_isentropic = np.nan*np.ones([len(self.thlevs),self.res[1]])
        
        # interpolate PV as function of circulation on each theta level and
        # evaluate interpolant at 2*pi*Z_isentropic
        for k, thlev in enumerate(self.thlevs):
            zmom_k = zmom[:,k]
            i0 = np.where(zmom_k>0)
            zmom_k = np.hstack([0,zmom_k[i0]])
            pvlevs_k = np.hstack([self.pvmaxth[k],(pvlevs if pvlevs.ndim == 1 else pvlevs[:,k])[i0]])
            Zk = self.Z_isentropic[k].copy() # copy: the -1 placeholders below must not overwrite Z_isentropic

            idx_nan = np.isnan(Zk)
            if any(idx_nan):
                Zk[idx_nan] = -1
                
            imax = np.argmax(Zk)
            zmom_k_max = np.max(zmom_k)

            if Zk[imax]<zmom_k_max: # interpolate where q>0
                q_isentropic[k,imax:] = np.interp(Zk[imax:],zmom_k,pvlevs_k)
            else: # otherwise, find where Z is less than maximum value and interpolate from pole to there and extend
                idx_inrange = imax + np.where(Zk[imax:]<zmom_k_max)[0]
                if idx_inrange.size == 0:
                    # No point on this level lies inside the outermost contour of the data
                    # (Z >= max zonal angular momentum everywhere it is defined), e.g. a
                    # nearly-underground theta level crossing only a grid point or two near
                    # the pole: give those points the PV of the outermost contour.
                    q_isentropic[k,~idx_nan] = pvlevs_k[np.argmax(zmom_k)]
                    continue
                q_isentropic[k,idx_inrange] = np.interp(Zk[idx_inrange],zmom_k,pvlevs_k)
                imax = np.min(idx_inrange)
                
            if imax>0 and not any(idx_nan): # interpolate linearly past maximum Z to get to zero at equator
                Zeq = np.linspace(zmom_k_max,Zk[imax],imax)
                q_isentropic[k,:imax] = np.interp(Zeq,zmom_k,pvlevs_k)
            else: # force PV to be zero at equator
                q_isentropic[k,imax]=0
                
            if any(idx_nan):
                q_isentropic[k,idx_nan] = np.nan
                
        self.q_isentropic = q_isentropic
            
        return q_isentropic
    
