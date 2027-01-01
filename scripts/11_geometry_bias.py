"""Forward model of the one step where DESI assumes a geometry: turning redshifts and angles
into distances with a fiducial LCDM model, then fitting a BAO template.

Galaxy pairs live in a 'true' geometry (timescape). Their clustering, including the BAO peak,
is known in true separations. We map every pair into DESI's fiducial coordinates across the
full redshift width of each tracer, fit a standard template there, and compare the recovered
D_M, D_H and F_AP with the values timescape predicts at the effective redshift.
Not modelled: reconstruction, survey window, non-LCDM growth of structure."""
import importlib.util, json
import numpy as np
import camb
from multiprocessing import Pool
from scipy.optimize import least_squares
from numpy.polynomial.legendre import leggauss
sp = importlib.util.spec_from_file_location("nde", "scripts/08_no_dark_energy.py")
M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
C0 = 2997.92458
OMF = (0.02237 + 0.12 + 0.000644) / 0.6736 ** 2      # DESI fiducial (Planck 2018), Mpc/h
T = {"LRG1": (.4, .6, .51), "LRG2": (.6, .8, .706), "LRG3+ELG1": (.8, 1.1, .934),
     "ELG2": (1.1, 1.6, 1.321), "QSO": (.8, 2.1, 1.484), "Lya": (1.8, 3.2, 2.33)}


def correlation(omch2=.12, ombh2=.02237, damp=1.0):
    """xi_l(r) pieces (l = 0, 2, 4 transforms of a damped linear P). r in Mpc/h."""
    h = .6736
    pr = camb.set_params(H0=100 * h, ombh2=ombh2, omch2=omch2, mnu=.06, As=2.1e-9, ns=.965)
    pr.set_matter_power(redshifts=[0.], kmax=20.)
    r = camb.get_results(pr)
    k, _, P = r.get_matter_power_spectrum(minkh=1e-4, maxkh=15, npoints=1500)
    k2 = np.geomspace(1e-4, 15, 24000); P = np.exp(np.interp(np.log(k2), np.log(k), np.log(P[0])))
    lk = np.log(k2)                                   # smooth (no-wiggle) part: broad filter of P/k-trend
    from scipy.ndimage import gaussian_filter1d
    base = np.log(P); s = gaussian_filter1d(base, .25 / (lk[1] - lk[0]), mode="nearest")
    w = (lk > np.log(.008)) & (lk < np.log(.6))
    win = np.clip((lk - np.log(.008)) / .7, 0, 1) * np.clip((np.log(.6) - lk) / .5, 0, 1)
    nw = np.exp(base + (s - base) * win)
    Pd = nw + (P - nw) * np.exp(-(k2 * 5.5 * damp) ** 2 / 2)
    R = np.linspace(20, 230, 841)
    x = np.outer(R, k2); sx, cx = np.sin(x), np.cos(x)
    j0 = sx / x; j2 = (3 / x ** 2 - 1) * sx / x - 3 * cx / x ** 2
    f = k2 ** 3 * Pd * np.exp(-(k2 * 1.) ** 2) / (2 * np.pi ** 2) * (lk[1] - lk[0])
    return R, j0 @ f, -(j2 @ f), r.get_derived_params()["rdrag"] * h


R0, X0, X2, RD = correlation()
BETA = .4


def xi(r, mu, tab=(X0, X2), beta=BETA):
    L2 = 1.5 * mu ** 2 - .5
    return (1 + 2 * beta / 3 + beta ** 2 / 5) * np.interp(r, R0, tab[0]) + (4 * beta / 3 + 4 * beta ** 2 / 7) * np.interp(r, R0, tab[1]) * L2


S = np.arange(60, 151, 3.)
mu, wm = leggauss(24); mu, wm = (mu + 1) / 2, wm / 2
L2 = 1.5 * mu ** 2 - .5


def zweights(lo, hi, ze):
    """Pair weights across the bin, tilted so that their mean is the effective redshift."""
    z = np.linspace(lo, hi, 41)[1:-1]
    from scipy.optimize import brentq
    g = lambda a: np.exp(a * (z - ze)) * np.sin(np.pi * (z - lo) / (hi - lo))
    a = brentq(lambda a: (g(a) * (z - ze)).sum(), -60, 60)
    w = g(a); return z, w / w.sum()


def recover(model, p, tracer, tab=(X0, X2), rd=RD, ze_only=False):
    lo, hi, ze = T[tracer]
    DMf, DHf = (d * C0 for d in M.dist("lcdm", OMF))
    DMt, DHt = (d * C0 for d in M.dist(model, p))
    l = np.log1p(M.z); radial = np.concatenate([[0], np.cumsum((DHt[1:] + DHt[:-1]) / 2 * np.diff(M.z))])
    at = lambda q, y: np.interp(np.log1p(q), l, y)
    n_perp, n_par = at(ze, DMt) / at(ze, DMf), at(ze, DHt) / at(ze, DHf)
    scale = (n_perp ** 2 * n_par) ** (-1 / 3)         # free ruler: nominal isotropic dilation is 1
    z, w = (np.array([ze]), np.array([1.])) if ze_only else zweights(lo, hi, ze)
    s, m = S[:, None, None], mu[None, :, None]
    chi = at(z, DMf)
    z1 = np.expm1(np.interp(chi - s * m / 2, DMf, l)); z2 = np.expm1(np.interp(chi + s * m / 2, DMf, l))
    rpar = scale * (np.interp(np.log1p(z2), l, radial) - np.interp(np.log1p(z1), l, radial))
    rper = scale * s * np.sqrt(1 - m ** 2) * at(z, DMt) / chi
    r = np.hypot(rpar, rper)
    X = (xi(r, rpar / r, tab) * w).sum(-1)
    d = np.concatenate([X @ wm, 5 * (X * L2) @ wm])
    wt = np.concatenate([S, S / 2.2])                 # ~ sample-variance weighting of s^2 xi
    poly = lambda: np.array([1 / S ** 2, 1 / S, np.ones_like(S)])
    Z0 = np.zeros((3, len(S))); N = np.vstack([np.hstack([poly(), Z0]), np.hstack([Z0, poly()])]).T

    def res(q):
        sp_, sl = s[..., 0] * np.sqrt(1 - mu ** 2) * q[0], s[..., 0] * mu * q[1]
        rr = np.hypot(sp_, sl)
        Y = xi(rr, sl / rr, beta=q[2])
        A = np.column_stack([np.concatenate([Y @ wm, 5 * (Y * L2) @ wm]), N]) * wt[:, None]
        c = np.linalg.lstsq(A, d * wt, rcond=None)[0]
        return A @ c - d * wt
    f = least_squares(res, [n_perp * scale, n_par * scale, BETA], x_scale=[.01, .01, .1], xtol=1e-12, ftol=1e-12)
    a = f.x[:2] * rd / RD                             # ruler of the true clustering vs the template
    b = np.array([a[0] / (n_perp * scale), a[1] / (n_par * scale)]) - 1
    return 100 * b[0], 100 * b[1], 100 * ((1 + b[0]) / (1 + b[1]) - 1)   # % errors: D_M, D_H, F_AP


if __name__ == "__main__":
    jobs = [("null: truth = fiducial", "lcdm", OMF, {}), ("LCDM Om=0.25", "lcdm", .25, {}),
            ("timescape 0.68", "timescape", .68, {}), ("timescape 0.76", "timescape", .76, {}), ("timescape 0.85", "timescape", .85, {})]
    for n, a in (("more damping", dict(damp=1.4)), ("less damping", dict(damp=.6)), ("matter +15%", dict(omch2=.1415)), ("matter -15%", dict(omch2=.0985))):
        R, a0, a2, rd = correlation(**a); jobs.append(("timescape 0.76, " + n, "timescape", .76, dict(tab=(a0, a2), rd=rd)))
    out = {}
    with Pool(4) as P:
        for n, m, p, k in jobs:
            r = P.starmap_async(recover, [(m, p, t) + ((k["tab"], k["rd"]) if k else ()) for t in T]).get()
            out[n] = dict(zip(T, r))
            print(f"{n:32s} F_AP error %: " + "  ".join(f"{t} {v[2]:+.2f}" for t, v in out[n].items()), flush=True)
    json.dump(out, open("results/geometry_bias.json", "w"), indent=1, default=float)
