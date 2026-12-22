'''Threshold (score-deficit) smoothing neighbourhoods.

The softmax weight of seed j at x is w_j(x) = exp(S_j(x)/eh) / sum_k exp(S_k(x)/eh), with S_j(x) = psi_j - c(x, y_j)
and eh = eps g H. The score deficit d_j(x) = max_k S_k(x) - S_j(x) >= 0 gives w_j/w_max = exp(-d_j/eh).
The neighbourhood of Laguerre cell i is the set of seeds (real and ghost) with d_j < T eh at one or more of the test
points of cell i (its finite vertices and its centroid), i.e. whose weight there is more than exp(-T) of the
largest weight. The cell itself is always included.

Evaluation. With s = sin(lat) and Pi(p) = (p/p00)^kappa,
    c(x, y) = Z^2/(2 a^2 (1 - s^2)) - Omega Z + 0.5 Omega^2 a^2 (1 - s^2) + cp theta Pi(p),
and the third term depends on x only, so it cancels in every deficit and
    S_j(x) - const(x) = (psi_j + Omega Z_j) - Z_j^2 f(x) - theta_j g(x),  f = 1/(2a^2(1-s^2)),  g = cp Pi(p):
scores for many points and seeds are one (npts x 3) @ (3 x nseeds) product.

Pruning (exact). Cells are grouped in boxes in (s, log p) by centroid. Over a box B, (f, g) ranges over the
rectangle spanned by B's corners (both are monotone), and for any reference seed r, d_j(x) >= S_r(x) - S_j(x),
which is linear in (f, g) and so is smallest at a corner of B. Seed j is discarded for every cell in B if
    max_r min_corners (S_r - S_j) >= T eh.
The bound is applied to coarse boxes against all seeds, then to fine boxes against the coarse survivors; the
survivors are evaluated exactly. Only pairs with deficit < T are stored (CSR).
'''
import numpy as np


def seed_features(Y, psi, pp):
    '''(N, 3) features [psi + Omega Z, Z^2, theta] for seeds Y = (Z, theta).'''
    Z, th = Y[:, 0], Y[:, 1]
    return np.stack([psi + pp.Omega*Z, Z**2, th], axis=1)


def point_coefs(s, p, pp):
    '''(M, 3) coefficients [1, -f(x), -g(x)] for points x = (s, p).'''
    return np.stack([np.ones_like(s), -1./(2*pp.a**2*(1 - s**2)), -pp.cp*(p/pp.p00)**pp.kappa], axis=1)


def cell_test_points(ld, cells, centroids):
    '''Flat (s, p) test points (finite vertices + centroid) of the given cells and the start offset of each cell.'''
    pts, starts = [], np.empty(len(cells), dtype=np.int64)
    k = 0
    for m, i in enumerate(cells):
        v = np.asarray(ld.get_poly(i))
        v = v[np.isfinite(v).all(1)]
        starts[m] = k
        pts.append(v); pts.append(centroids[i][None, :])
        k += len(v) + 1
    return np.vstack(pts), starts


def _with_cell(idx, c):
    '''Sorted unique int64 idx with c added (as np.union1d(idx, [c]); idx is already sorted and unique).'''
    idx = np.asarray(idx, dtype=np.int64)
    k = np.searchsorted(idx, c)
    if k < len(idx) and idx[k] == c:
        return idx
    return np.insert(idx, k, c)


def build_threshold_nbs(ld, Yx, psix, pp, eh, centroids, cells=None, T=10., n_box=None, coarse=6, n_ref=8,
                        cells_per_box=5):
    '''Threshold neighbourhoods of `cells` (default: all real cells) among all seeds Yx (real + ghosts, real first).

    Returns a list (one per entry of `cells`) of int arrays of seed indices into Yx, each sorted and containing
    the cell itself, and the per-cell minimum deficits (in units of eh) of the stored seeds.
    n_box - (n_s, n_logp) fine boxes; None: about cells_per_box cells per box. Only the speed depends on the boxes
    (the pruning is exact): small boxes give tight bounds and few candidates but more per-box overhead;
    4-6 cells per box was fastest for ERA-Interim (11k cells) and LC1 (32k).'''
    n_real = len(np.asarray(ld.ys))
    cells = np.arange(n_real) if cells is None else np.asarray(cells)
    ncell = len(cells)
    if n_box is None:
        nb = max(1, int(round(np.sqrt(ncell/cells_per_box))))
        n_box = (nb, nb)
    F = seed_features(np.asarray(Yx, float), np.asarray(psix, float), pp)
    cs, cp_ = centroids[cells, 0], np.log(centroids[cells, 1])
    es = np.quantile(cs, np.linspace(0, 1, n_box[0] + 1)); ep = np.quantile(cp_, np.linspace(0, 1, n_box[1] + 1))
    bi = np.clip(np.searchsorted(es, cs, side='right') - 1, 0, n_box[0] - 1)
    bj = np.clip(np.searchsorted(ep, cp_, side='right') - 1, 0, n_box[1] - 1)
    box = bi*n_box[1] + bj
    cbox = (bi//coarse)*((n_box[1] + coarse - 1)//coarse) + bj//coarse
    order = np.lexsort((box, cbox))                                  # positions in `cells`, grouped by box
    pts, starts = cell_test_points(ld, cells[order], centroids)
    pend = np.r_[starts[1:], len(pts)]
    bsort, csort = box[order], cbox[order]
    bstart = np.flatnonzero(np.r_[True, bsort[1:] != bsort[:-1]]); bend = np.r_[bstart[1:], ncell]
    cstart = np.flatnonzero(np.r_[True, csort[1:] != csort[:-1]]); cend = np.r_[cstart[1:], ncell]
    thr = T*eh

    def bound(c0, c1, Fsub):
        ps_, pp_ = pts[starts[c0]:pend[c1 - 1], 0], pts[starts[c0]:pend[c1 - 1], 1]
        s0, s1, q0, q1 = ps_.min(), ps_.max(), pp_.min(), pp_.max()
        K = point_coefs(np.array([s0, s0, s1, s1, .5*(s0 + s1)]), np.array([q0, q1, q0, q1, np.sqrt(q0*q1)]), pp)
        mc = order[c0:c1]
        rc = cells[mc[np.linspace(0, len(mc) - 1, min(n_ref, len(mc))).astype(int)]]
        Fr = np.vstack([Fsub[(K @ Fsub.T).argmax(1)], F[rc]])
        Sr, Sj = K[:4] @ Fr.T, K[:4] @ Fsub.T                       # (4, R), (4, Nsub)
        if len(Fsub)*Sr.shape[1] < 2e6:
            return (Sr[:, :, None] - Sj[:, None, :]).min(0).max(0)
        lb = np.full(len(Fsub), -np.inf)
        for r in range(Sr.shape[1]):
            np.maximum(lb, (Sr[:, r:r + 1] - Sj).min(0), out=lb)
        return lb

    idx_of, d_of = [None]*ncell, [None]*ncell
    for k0, k1 in zip(cstart, cend):
        ccand = np.flatnonzero(bound(k0, k1, F) < thr)
        Fc = F[ccand]
        inb = (bstart >= k0) & (bstart < k1)
        for c0, c1 in zip(bstart[inb], bend[inb]):
            sel = np.flatnonzero(bound(c0, c1, Fc) < thr)
            cand = ccand[sel]
            p0_, p1_ = starts[c0], pend[c1 - 1]
            S = point_coefs(pts[p0_:p1_, 0], pts[p0_:p1_, 1], pp) @ Fc[sel].T
            S -= S.max(1, keepdims=True)
            negd = np.maximum.reduceat(S, starts[c0:c1] - p0_, axis=0)   # -(min deficit over each cell's points)
            for r in range(c1 - c0):
                keep = negd[r] > -thr
                idx_of[order[c0 + r]] = cand[keep]
                d_of[order[c0 + r]] = (-negd[r, keep]/eh).astype(np.float32)
    nbs = [_with_cell(idx_of[m], cells[m]) for m in range(ncell)]
    return nbs, d_of
