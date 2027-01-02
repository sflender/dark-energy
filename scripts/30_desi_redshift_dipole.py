"""Our motion from the redshifts of DESI DR1 quasars. Part 1 tests the estimator of Wu & Xia (arXiv:2608.30914, after
da Silveira Ferreira & Marra 2024), which looks for the Doppler shift inside 390 narrow bins of observed redshift, by planting
known speeds in the data. Part 2 uses the whole redshift distribution at once, with its response calibrated the same way.
DIPOLE_DATA/desi holds the DR1 LSS v1.5 QSO files."""
import json, os
import numpy as np, healpy as hp
from astropy.io import fits
C = 299792.458; D = os.path.join(os.environ.get("DIPOLE_DATA", "/home/user/dipole_data"), "desi"); out = {}
R = hp.Rotator(coord=["C", "G"]); CD = np.ravel(hp.ang2vec(264.021, 48.253, lonlat=True)); CC = R.get_inverse()(CD.reshape(3, 1)).ravel()
lb = lambda v: "({:.0f},{:+.0f})".format(*[float(np.ravel(i)[0]) for i in hp.vec2ang(R(np.reshape(v, (3, 1))).ravel(), lonlat=True)])


def load(cols=("RA", "DEC", "Z", "WEIGHT")):
    T = [fits.getdata(f"{D}/QSO_{c}_clustering.dat.fits", 1) for c in ("NGC", "SGC")]; d = {k: np.concatenate([np.array(t[k], float) for t in T]) for k in cols}; ph = np.concatenate([np.array(t["PHOTSYS"]) for t in T]).astype(str)
    gal = np.concatenate([np.full(len(t), i) for i, t in enumerate(T)]); d["reg"] = np.where(gal == 1, 2, np.where(ph == "N", 0, 1)); d["n"] = hp.ang2vec(d["RA"], d["DEC"], lonlat=True); return d


def boost(z, n, v): return (1 + z) / (1 + n @ (np.asarray(v) / C)) - 1                                        # moving by v towards n lowers the redshift


def binned(z, n, w, nb=390, lo=.8, hi=2.1):
    """Their estimator: least squares of z = z_j - (1+z_j) n.beta inside narrow bins of observed redshift, weights w^2 / sum w^2."""
    k = (z > lo) & (z < hi); z, n, w = z[k], n[k], w[k] ** 2; j = ((z - lo) / (hi - lo) * nb).astype(int); S = np.maximum(np.bincount(j, w, nb), 1e-9); m = lambda x: (np.bincount(j, w * x, nb) / S)[j]
    zj = m(z); X = -np.column_stack([(n[:, i] - m(n[:, i])) * (1 + zj) for i in range(3)]); q = w / S[j]; return C * np.linalg.solve((X.T * q) @ X, X.T @ (q * (z - zj)))


def literal(z, n, w, reg, nb=390, lo=.8, hi=2.1, label=None, start=None):
    """Eqs. 5, 8 and 9 of the paper as printed, minimised numerically (L-BFGS-B, analytic in beta up to the bin means).
    label: redshifts used for the bin assignment, if not the observed ones. reg: separate bins per region, as in the 2024 paper."""
    from scipy.optimize import minimize
    q = z if label is None else label; k = (q > lo) & (q < hi); z, n, w, q = z[k], n[k], w[k], q[k]; u, r = np.unique(reg[k], return_inverse=True); j = ((q - lo) / (hi - lo) * nb).astype(int) + nb * r; m = nb * len(u); S, S2 = np.maximum(np.bincount(j, w, m), 1e-9), np.maximum(np.bincount(j, w * w, m), 1e-9)
    def f(b, sign):
        x = n @ b / 1e3; zj = np.bincount(j, w * (1 + z) * (1 + x) ** sign, m) / S - 1; e = z - zj[j] + (1 + zj[j]) * x; return np.sum(w * w * e * e / S2[j]) * 1e3
    return {t: C * minimize(f, np.zeros(3) if start is None else start / C * 1e3, args=(g,), method="L-BFGS-B", options=dict(ftol=1e-15, gtol=1e-10)).x / 1e3 for t, g in (("as printed", -1), ("monopole de-boosted", 1))}


class Whole:
    """Score estimator on u = ln(1+z): t(u) = -dln f/du is the best weight for a shift of the distribution f. The average of t
    is fitted over the sky by offsets + templates + dipole, and the response to a speed comes from planting one in the data."""
    def __init__(s, z, n, w, off, lo=.85, hi=3.3, T=None, pix=None):
        s.z, s.n, s.w, s.off, s.lo, s.hi, s.T = z, n, w, off, lo, hi, T; k = (z > lo) & (z < hi); u = np.log1p(z[k]); e = np.linspace(np.log1p(lo), np.log1p(hi), 161); h = np.histogram(u, e, weights=w[k])[0]; x = (e[1:] + e[:-1]) / 2
        g = h > 0; y = np.polynomial.Polynomial.fit(x[g], np.log(h[g]), 9, w=np.sqrt(h[g])); s.t = lambda q: -y.deriv()(q); s.P = hp.vec2pix(4, *n.T)
        s.Rm = np.array([(s.fit(boost(z, n, 1500 * a))[0] - s.fit(boost(z, n, -1500 * a))[0]) / 3000 for a in np.eye(3)]).T
    def fit(s, z, jack=False):
        k = (z > s.lo) & (z < s.hi); y = s.t(np.log1p(z[k])); X = np.column_stack([s.n[k]] + [1. * (s.off[k] == i) for i in np.unique(s.off)] + ([] if s.T is None else [s.T[k]])); w = s.w[k]
        P = s.P[k]; U, j = np.unique(P, return_inverse=True); A = np.zeros((len(U), X.shape[1], X.shape[1])); B = np.zeros((len(U), X.shape[1])); order = np.argsort(j, kind="stable"); ed = np.searchsorted(j[order], np.arange(len(U) + 1))
        for i in range(len(U)): o = order[ed[i]:ed[i + 1]]; Xo = X[o] * w[o, None]; A[i] = Xo.T @ X[o]; B[i] = Xo.T @ y[o]
        At, Bt = A.sum(0), B.sum(0); p = np.linalg.lstsq(At, Bt, rcond=1e-12)[0][:3]
        if not jack: return p, None
        E = np.array([np.linalg.lstsq(At - A[i], Bt - B[i], rcond=1e-12)[0][:3] for i in range(len(U))]); E -= E.mean(0); return p, E.T @ E * (len(U) - 1) / len(U)
    def speed(s, z=None):
        p, K = s.fit(s.z if z is None else z, True); I = np.linalg.inv(s.Rm); return I @ p, I @ K @ I.T


def maps(d):
    """Imaging properties at each quasar, standardised within each photometric region."""
    L = ["EBV", "STARDENS", "PSFDEPTH_G", "PSFDEPTH_R", "PSFDEPTH_Z", "PSFDEPTH_W1", "PSFDEPTH_W2", "PSFSIZE_G", "PSFSIZE_R", "PSFSIZE_Z"]; p = hp.ang2pix(256, d["RA"], d["DEC"], nest=True, lonlat=True); X = np.zeros((len(p), len(L))); H = {r: fits.getdata(f"{D}/QSO_mapprops_healpix_nested_nside256_{r}.fits", 1) for r in "NS"}
    for i, l in enumerate(L):
        for r in "NS": k = (d["reg"] == 0) == (r == "N"); v = np.array(H[r][l], float)[p[k]]; v[~np.isfinite(v)] = np.nanmedian(v); a, b = np.percentile(v, [.5, 99.5]); v = np.clip(v, a, b); X[k, i] = (v - v.mean()) / v.std()
    return X


if __name__ == "__main__":
    d = load(); z, n, w = d["Z"], d["n"], d["WEIGHT"]; print(f"{len(z)} quasars, {lb(CC)} is the CMB direction")
    print("\n== 1. narrow-bin estimator: planted speed towards the CMB dipole -> recovered change"); b0 = binned(z, n, w); print(f"as is: {np.linalg.norm(b0):.1f} km/s towards {lb(b0)}"); out["binned"] = dict(v=b0.tolist())
    for nb in (390, 100, 20, 5, 1):
        b0 = binned(z, n, w, nb); r = []
        for v in (370, 860, 3000, 10000): q = binned(boost(z, n, v * CC), n, w, nb) - b0; r.append(float(q @ CC)); 
        out[f"binned {nb}"] = r; print(f"  {nb:3d} bins: unplanted {np.linalg.norm(b0):6.1f} km/s; planted 370, 860, 3000, 10000 -> recovered " + ", ".join(f"{x:.1f}" for x in r), flush=True)
    one = np.zeros(len(z), int)
    for t, reg in (("one set of bins", one), ("bins per cap", d["reg"] // 2)):
        for v in (0, 860):
            zz = boost(z, n, v * CC); r = literal(zz, n, w, reg); out[f"literal {t} {v}"] = {a: b.tolist() for a, b in r.items()}; print(f"  printed formula, {t}, planted {v}: " + "; ".join(f"{a} {np.linalg.norm(b):.1f} km/s, along CMB {b@CC:+.1f}" for a, b in r.items()), flush=True)
    b0, b1 = (literal(boost(z, n, v * CC), n, w, one, label=z)["monopole de-boosted"] for v in (0, 860)); out["binned by true redshift"] = float((b1 - b0) @ CC); print(f"  if objects are put in bins BEFORE the speed is planted (possible only in simulations): planted 860 -> {(b1-b0)@CC:.0f}")
    print("\n== 2. whole distribution"); M = maps(d)
    for tag, off, T in (("one sky level", one, None), ("level per region", d["reg"], None), ("level per region + imaging maps", d["reg"], M)):
        for lo, hi in ((.85, 2.05), (.85, 3.3)):
            S = Whole(z, n, w, off, lo, hi, T); v, K = S.speed(); g = np.linalg.inv(K); s = (CC @ g @ CC) ** -.5; a = CC @ g @ v * s * s; chk = S.speed(boost(z, n, 860 * CC))[0] - v
            out[f"{tag} {lo}-{hi}"] = dict(v=v.tolist(), cov=K.tolist(), along=float(a), err=float(s), check=float(chk @ CC)); print(f"  {tag:34s} {lo}<z<{hi}: |v|={np.linalg.norm(v):6.0f}, errors {np.sqrt(np.diag(K)).round()} along CMB {a:+6.0f}+-{s:.0f} km/s | planted 860 -> {chk@CC:.0f}", flush=True)
    json.dump(out, open("results/desi_redshift_dipole.json", "w"), indent=1)
