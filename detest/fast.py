"""Fast fits: compressed CMB + BAO + SN."""
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2 as X2, norm
from .background import Grid, horizons, C
from . import data as D

G = Grid(2001)
Z, V, KIND, COV = D.load_bao()
WC = D.whiten(D.CMB_COV)


def sigma(dchi2, k=2):
    return float(norm.isf(X2.sf(max(dchi2, 0), k) / 2))


def observables(p):
    """p = h, 10 obc, 100 ob[, w0, wa] -> (compressed CMB vector, BAO vector, D_M grid)."""
    h, obc, ob = p[0], p[1] / 10, p[2] / 100
    H, DM = G.solve(h, obc, *p[3:])
    rs, rd, zs = horizons(ob, obc)
    lz = np.log1p(Z)
    dm, hz = np.interp(lz, G.x, DM), np.interp(lz, G.x, H)
    th = rs / (DM[-1] + (zs - G.z[-1]) * C / H[-1])
    return np.array([th, ob, obc]), D.bao_theory(Z, KIND, dm, hz, rd), DM


def fit(model, sn=None, cmb=D.CMB_MU, bao=V, snd=None, drop=None, bao_scale=1.0, x0=None):
    """Return (chi2, best-fit p). model: 'lcdm' or 'cpl'."""
    k = np.ones(len(Z), bool) if drop is None else Z != drop
    WB = D.whiten(COV[np.ix_(k, k)] * bao_scale)

    def res(p):
        if p[0] ** 2 < p[1] / 10 + 0.01:
            return np.full(3 + k.sum() + (0 if sn is None else len(sn.W)), 1e3)
        c, b, DM = observables(p)
        r = [WC @ (c - cmb), WB @ (b - bao)[k]]
        if sn is not None:
            r.append(sn.residual(G.x, DM, snd))
        r = np.concatenate(r)
        return np.where(np.isfinite(r), r, 1e3)

    if model == "lcdm":
        starts, lo, hi = [[0.68, 1.42, 2.223]], [.4, 1, 1.8], [1.1, 2, 2.7]
    else:
        starts = [[0.67, 1.42, 2.223, -.8, -.7], [0.64, 1.42, 2.223, -.45, -1.6]]
        if sn is not None:
            starts = starts[:1]
        lo, hi = [.4, 1, 1.8, -3, -8], [1.1, 2, 2.7, 1, 3]
    if x0 is not None:
        starts = [x0]
    best = min((least_squares(res, s, bounds=(lo, hi), x_scale=[.01, .01, .01, .1, .3][:len(s)],
                              xtol=1e-8, ftol=1e-7) for s in starts), key=lambda r: r.cost)
    return 2 * best.cost, best.x
