"""Number-count dipole of CatWISE (Secrest et al. 2021/22, zenodo 4448512) and Quaia (Storey-Fisher et al.,
zenodo 8060755) quasars against the value our motion relative to the CMB predicts. DIPOLE_DATA holds both."""
import json, os
import numpy as np, healpy as hp
from astropy.io import fits
from scipy.stats import chi2 as X2, norm
R = os.environ.get("DIPOLE_DATA", "/home/user/dipole_data"); NS = 64; NP = hp.nside2npix(NS); BETA = 369.82 / 299792.458
V = np.array(hp.pix2vec(NS, np.arange(NP))).T; CDIR = hp.ang2vec(264.021, 48.253, lonlat=True)          # maps are in Galactic coordinates
ROT = hp.Rotator(coord=["G", "E"]); EV = ROT(V.T).T; ELAT = np.degrees(np.arcsin(EV[:, 2])); L, B = hp.vec2ang(V, lonlat=True)
sig = lambda c, k: float(norm.isf(X2.sf(max(c, 0), k) / 2)) if c < 1400 else 99.


def grow(bad):
    i = np.where(bad)[0]; n = hp.get_all_neighbours(NS, i).ravel(); bad = bad.copy(); bad[n[n >= 0]] = True; return bad


def exclusion():
    d = fits.getdata(f"{R}/catwise/MASKS_exclude_master_final.fits", 1); g = hp.Rotator(coord=["C", "G"]); bad = np.zeros(NP, bool)
    for r in d: bad[hp.query_disc(NS, g(np.ravel(hp.ang2vec(float(r["ra"]), float(r["dec"]), lonlat=True)).reshape(3, 1)).ravel(), np.radians(float(r["radius"])), inclusive=True)] = True
    return bad


def count(c): return np.bincount(hp.ang2pix(NS, c["l"], c["b"], lonlat=True), minlength=NP).astype(float)


def mean_map(c, v):
    p = hp.ang2pix(NS, c["l"], c["b"], lonlat=True); n = np.bincount(p, minlength=NP); return np.bincount(p, v, NP) / np.maximum(n, 1)


def expected(mag, alpha, lim, w=.1):
    """Ellis-Baldwin (2 + x(1+alpha)) beta, slope and index taken at the flux limit; the catalogue stores -alpha."""
    k = (mag > lim - w) & (mag <= lim); x = -2.5 * np.log10(1 - k.sum() / (mag <= lim).sum()) / w; a = -alpha[k].mean(); return (2 + x * (1 + a)) * BETA, x, a


def fit(n, ok, mult=None, temp=(), dirs=None, low=1):
    """Poisson fit of n = A s (1 + d.v + templates + multipoles up to low), iterated weighted least squares.
    Covariance scaled by the measured overdispersion. Returns d, cov, all coefficients, all covariance."""
    s = np.ones(NP) if mult is None else mult; X = [np.ones(NP)] + (list(V.T) if dirs is None else [V @ dirs])
    for t in temp: u = t - t[ok].mean(); X.append(u / u[ok].std())
    if low > 1: X += multipoles(low)
    X = np.array(X).T[ok]; y, s = n[ok], s[ok]; lam = s * y.sum() / s.sum()
    for _ in range(6): F = (X.T * (s * s / lam)) @ X; p = np.linalg.solve(F, X.T @ (y * s / lam)); lam = np.maximum(s * (X @ p), 1e-3)
    c = ((y - lam) ** 2 / lam).sum() / (len(y) - X.shape[1]); k = 3 if dirs is None else 1; q = p / p[0]; C = np.linalg.inv(F) * max(c, 1) / p[0] ** 2; return q[1:1 + k], C[1:1 + k, 1:1 + k], q, C, c


_M = {}
def multipoles(low):
    if low not in _M:
        out = []
        for l in range(2, low + 1):
            for m in range(l + 1):
                for z in ((1, 1j) if m else (1,)): a = np.zeros(hp.Alm.getsize(low), complex); a[hp.Alm.getidx(low, l, m)] = z; f = hp.alm2map(a, NS, lmax=low); out.append(f / f.std())
        _M[low] = out
    return _M[low]


def FAST(y, ok, t):
    """Linear version of fit() for the mocks."""
    X = np.column_stack([np.ones(ok.sum()), V[ok], t[ok] - t[ok].mean()]); p = np.linalg.solve(X.T @ X, X.T @ y[ok]); return p[1:4] / p[0]


def report(tag, n, ok, D0, out, extra=0., show=True, **kw):
    d, C, _, _, over = fit(n, ok, **kw); C = C + np.eye(3) * extra ** 2; e = d - D0 * CDIR; A = np.linalg.norm(d); l, b = hp.vec2ang(d / A, lonlat=True)
    a, Ca, *_ = fit(n, ok, dirs=CDIR, **kw); sa = (Ca[0, 0] + extra ** 2) ** .5; par = d @ CDIR; u = e - (e @ CDIR) * CDIR
    r = out[tag] = dict(N=float(n[ok].sum()), fsky=float(ok.mean()), D=float(A), l=float(l[0]), b=float(b[0]), sep=float(np.degrees(np.arccos(par / A))), expected=D0, err=float((np.trace(C) / 3) ** .5), excess_sigma=sig(e @ np.linalg.solve(C, e), 3),
                        fixed=float(a[0]), fixed_err=float(sa), fixed_sigma=float((a[0] - D0) / sa), parallel=float(par), perp=float(np.linalg.norm(u)), zero_sigma=sig(d @ np.linalg.solve(C, d), 3), over=float(over), vec=d.tolist())
    if show: print(f"{tag:46s} N={r['N']/1e3:6.0f}k D={1e3*A:5.1f}+-{1e3*r['err']:.1f} at ({r['l']:3.0f},{r['b']:+3.0f}) {r['sep']:3.0f} deg from CMB | expected {1e3*D0:.1f}, off by {r['excess_sigma']:.1f}s | along CMB direction {1e3*r['fixed']:5.1f}+-{1e3*sa:.1f} ({r['fixed_sigma']:+.1f}s) | overdisp {over:.2f}", flush=True)
    return r


def catwise():
    c = fits.getdata(f"{R}/catwise/catwise_agns_masked_final_w1lt16p5_alpha.fits", 1); return {k: np.array(c[k], float) for k in ("l", "b", "w1", "w2", "w12", "alpha_W1", "ebv", "w1cov", "elat", "w1e")}


def quaia(g):
    c = fits.getdata(f"{R}/quaia/quaia_G{g}.fits", 1); q = {k: np.array(c[k], float) for k in ("l", "b", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "redshift_quaia", "mag_w1_vg", "mag_w2_vg")}
    s = np.ravel(fits.getdata(f"{R}/quaia/selection_function_NSIDE64_G{g}.fits", 1)["T"]).astype(float)
    return q, hp.get_interp_val(s, *hp.Rotator(coord=["G", "C"])(*hp.pix2ang(NS, np.arange(NP))))           # the map is in celestial coordinates


if __name__ == "__main__":
    out = {}; X = exclusion(); c = catwise(); n0 = count(c); ok0 = ~grow(n0 == 0) & (abs(B) > 30) & ~X; print("sky used:", round(ok0.mean(), 3))
    sub = lambda k: {a: b[k] for a, b in c.items()}; T = dict(ecl=abs(ELAT), ecl2=ELAT ** 2, ebv=mean_map(c, c["ebv"]), cov=np.log(np.maximum(mean_map(c, c["w1cov"]), 1)), csc=1 / np.maximum(np.sin(np.radians(abs(B))), .4), gc=np.cos(np.radians(L)) * np.cos(np.radians(B)) ** 4, zodi=np.exp(-abs(ELAT) / 15))
    D, x, a = expected(c["w1"], c["alpha_W1"], 16.4); D16 = D; print(f"CatWISE W1<16.4: slope x={x:.2f}, alpha={a:.2f}, expected dipole {1e3*D:.2f}e-3  (Secrest et al. 2021: found 15.54e-3 at (238.2,28.8), expected 7e-3, 4.9s)")
    s = sub(c["w1"] <= 16.4); n = count(s)
    print("\n== 1. CatWISE"); report("no correction", n, ok0, D, out); report("ecliptic trend corrected (their analysis)", n, ok0, D, out, temp=[T["ecl"]])
    for t, k in {"+ dust": ("ecl", "ebv"), "+ survey depth": ("ecl", "cov"), "+ zodiacal shape": ("ecl", "ecl2", "zodi"), "+ star density proxies": ("ecl", "csc", "gc"), "all of these": ("ecl", "ecl2", "ebv", "cov", "zodi", "csc", "gc")}.items(): report(t, n, ok0, D, out, temp=[T[i] for i in k])
    for l in (2, 3, 4): report(f"ecliptic trend + free multipoles up to {l}", n, ok0, D, out, temp=[T["ecl"]], low=l)
    print("   cuts"); 
    for bc in (40, 50): report(f"|b|>{bc}", n, ok0 & (abs(B) > bc), D, out, temp=[T["ecl"]])
    for m in (15.5, 16.0, 16.2, 16.5): q = sub(c["w1"] <= m); report(f"W1<{m}", count(q), ok0, expected(c["w1"], c["alpha_W1"], m)[0] if m < 16.5 else expected(c["w1"], c["alpha_W1"], 16.499)[0], out, temp=[T["ecl"]])
    for t, k in (("redder half (W1-W2)", s["w12"] > np.median(s["w12"])), ("bluer half", s["w12"] <= np.median(s["w12"]))): q = {i: j[k] for i, j in s.items()}; report(t, count(q), ok0, expected(q["w1"], q["alpha_W1"], 16.4)[0], out, temp=[T["ecl"]])
    for t, k in (("north Galactic cap", B > 0), ("south Galactic cap", B < 0)): report(t, n, ok0 & k, D, out, temp=[T["ecl"]])
    print("\n== 2. Quaia, with its published selection function")
    for g, D in (("20.0", .0080), ("20.5", .0068)):
        q, sf = quaia(g); m = count(q)
        for cut in (0., .5): report(f"Quaia G<{g}, completeness>{cut}", m, ok0 & (sf > max(cut, .01)), D, out, mult=sf)
        ok = ok0 & (sf > .5); lsf = np.log(np.maximum(sf, .01))
        report("  completeness map as free template too", m, ok, D, out, mult=sf, temp=[lsf]); report("  + dust, ecliptic", m, ok, D, out, mult=sf, temp=[lsf, T["ebv"], T["ecl"]])
        report("  + all templates", m, ok, D, out, mult=sf, temp=[lsf] + [T[i] for i in ("ecl", "ecl2", "ebv", "zodi", "csc", "gc")])
        for bc in (40, 50): report(f"  |b|>{bc}", m, ok & (abs(B) > bc), D, out, mult=sf)
        report("  no completeness map", m, ok, D, out)
        for l in (2, 3): report(f"  free multipoles up to {l}", m, ok, D, out, mult=sf, low=l)
        z = q["redshift_quaia"]
        for lo, hi in ((0, 1.2), (1.2, 1.9), (1.9, 5)): k = (z > lo) & (z <= hi); report(f"  {lo}<z<{hi}", count({i: j[k] for i, j in q.items()}), ok, D, out, mult=sf)
    print("\n== 3. mock skies, same mask, trend and overdispersion"); r = np.random.default_rng(1); D = D16; o = out["ecliptic trend corrected (their analysis)"]
    _, _, p, _, over = fit(n, ok0, temp=[T["ecl"]]); t = T["ecl"]; t = t - t[ok0].mean(); t = t / t[ok0].std(); mu = n[ok0].mean()
    for cl in (0., .001, .002):
        M = []
        for _ in range(3000 if cl == 0 else 1500):
            lam = np.maximum(mu * (1 + V @ (D * CDIR + r.normal(0, cl, 3)) + p[4] * t), .1); y = r.negative_binomial(lam / (over - 1), 1 / over).astype(float); M.append(FAST(y, ok0, T["ecl"]))
        M = np.array(M); A = np.linalg.norm(M, axis=1); par = M @ CDIR; near = (par / A) > np.cos(np.radians(o["sep"])); S = np.cov(M.T); e = np.array(o["vec"]) - M.mean(0); g = e @ np.linalg.solve(S, e); pg = X2.sf(g, 3)
        out[f"mock_{cl}"] = dict(meanpar=float(par.mean()), sdpar=float(par.std()), meanA=float(A.mean()), maxA=float(A.max()), nbig=int((A >= o["D"]).sum()), nboth=int(((A >= o["D"]) & near).sum()), n=len(M), sigma=sig(g, 3))
        print(f"clustering dipole {1e3*cl:.0f}e-3 per axis: recovered {1e3*par.mean():.2f} (input {1e3*D:.2f}) +- {1e3*par.std():.2f}; typical D {1e3*A.mean():.1f}, largest of {len(M)} {1e3*A.max():.1f} vs observed {1e3*o['D']:.1f}; gaussian significance {out[f'mock_{cl}']['sigma']:.1f}s")
    print("\n== 4. how small a calibration error would do it"); x = expected(c["w1"], c["alpha_W1"], 16.4)[1]; ex = np.linalg.norm(np.array(o["vec"]) - D * CDIR); k = (c["w12"] > .8) & (c["w12"] <= .82) & (c["w1"] <= 16.4); cx = k.sum() / (c["w1"] <= 16.4).sum() / .02
    out["calib"] = dict(w1_mmag=float(1e3 * ex / (x * .4 * np.log(10))), colour_mmag=float(1e3 * ex / cx)); print(f"excess {1e3*ex:.1f}e-3 = a dipole of {out['calib']['w1_mmag']:.0f} mmag in W1, or {out['calib']['colour_mmag']:.0f} mmag in W1-W2")
    X1 = np.column_stack([np.ones(NP), V, t]); wm = n * ok0
    for nm in ("w1", "w12", "alpha_W1"):
        y = mean_map(s, s[nm]); sd = s[nm].std(); w = wm / sd ** 2; F = (X1.T * w) @ X1; b = np.linalg.solve(F, X1.T @ (w * y)); Cb = np.linalg.inv(F); res = (w * (y - X1 @ b) ** 2)[ok0].sum() / (ok0.sum() - 5); Cb *= max(res, 1); v = b[1:4]
        out["mean_" + nm] = dict(D=float(np.linalg.norm(v)), err=float((np.trace(Cb[1:4, 1:4]) / 3) ** .5), sigma=sig(v @ np.linalg.solve(Cb[1:4, 1:4], v), 3)); l, bb = hp.vec2ang(v, lonlat=True); print(f"dipole in the average {nm}: {1e3*np.linalg.norm(v):.1f}e-3 +- {1e3*out['mean_'+nm]['err']:.1f} towards ({l[0]:.0f},{bb[0]:+.0f}), {out['mean_'+nm]['sigma']:.1f}s")
    for cc in (.8, .85, .9, 1., 1.1): q = sub((c["w1"] <= 16.4) & (c["w12"] >= cc)); report(f"W1-W2>{cc}", count(q), ok0, expected(q["w1"], q["alpha_W1"], 16.4)[0], out, temp=[T["ecl"]])
    json.dump(out, open("results/quasar_dipole.json", "w"), indent=1)
