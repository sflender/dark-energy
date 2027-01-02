"""Is cosmic acceleration directional? Tests of Sah, Rameez, Sarkar & Tsagas (arXiv:2411.10838) and
Sah, Rameez & Sarkar (arXiv:2606.09650) on Pantheon+ and DES-Dovekie.

Their model: third-order Taylor expansion with q0 = q_m + q_d.n exp(-z/S), magnitudes as published
(their analysis C1), Gaussian intrinsic scatter fitted. Frames: heliocentric (hel), Local Group (LG),
CMB, and CMB with the published peculiar-velocity corrections (HD).
Set DES_SN to a clone of des-science/DES-SN5YR."""
import json, os
import numpy as np
from scipy.optimize import least_squares, minimize_scalar
from scipy.stats import chi2 as X2, norm
from scipy.linalg import eigh
from detest import data as D
C = 299792.458; K = 5 / np.log(10); rng = np.random.default_rng(3); out = {}
DES = os.environ.get("DES_SN", "/home/user/des-science/des-sn5yr") + "/4_DISTANCES_COVMAT/DES-Dovekie_Metadata.csv"
sig = lambda d, k: float(norm.isf(X2.sf(max(d, 0), k) / 2))


def unit(a, b): a, b = np.radians(a), np.radians(b); return np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1)


GAL = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]])
SUN = 369.82 * unit(264.021, 48.253); LG = 620 * unit(271.9, 29.6); CDIP = unit(264.021, 48.253)


def load(name):
    if name == "P+":
        d = np.genfromtxt(f"{D.SNE}/PantheonPlus/Pantheon+SH0ES.dat", names=True, dtype=None, encoding=None)
        c = np.loadtxt(f"{D.SNE}/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(len(d), -1)
        return dict(n=unit(d["RA"], d["DEC"]) @ GAL.T, hel=d["zHEL"], CMB=d["zCMB"], HD=d["zHD"], m=d["m_b_corr"], C=c, des=d["IDSURVEY"] == 10, cid=np.char.lower(d["CID"].astype(str)))
    p = load("P+"); pos = dict(zip(p["cid"], p["n"]))
    L = [l.split()[1:] for l in open(DES) if l.startswith(("VARNAMES", "SN:"))]; h = {k: i for i, k in enumerate(L[0])}; R = {r[0].lower(): r for r in L[1:]}
    f = os.path.dirname(DES) + "/DES-Dovekie_HD.csv"; H = [l.replace(",", " ").split() for l in open(f) if l[0] != "#"]; c = H[0]; H = [x for x in H[1:]]
    z, zh, mu, cov, low = D.load_sn("DES-Dovekie"); cid = [x[c.index("CID")].lower() for x in H]
    assert len(H) == len(z) and np.allclose([float(x[c.index("zHD")]) for x in H], z, atol=2e-5)      # same order
    n, ok, zc = np.zeros((len(z), 3)), np.zeros(len(z), bool), np.zeros(len(z)); cid = np.array(cid)
    for i, k in enumerate(cid):
        r = R.get(k)
        if r is None: continue
        ra, de = float(r[h["HOST_RA"]]), float(r[h["HOST_DEC"]]); zc[i] = float(r[h["zCMB"]])
        if ra > -900: n[i], ok[i] = unit(ra, de) @ GAL.T, True
        elif k in pos: n[i], ok[i] = pos[k], True
    print(f"DES-Dovekie: positions for {ok.sum()} of {len(z)} ({(ok & low).sum()} nearby)")
    return dict(n=n[ok], hel=zh[ok], CMB=zc[ok], HD=z[ok], m=mu[ok], C=cov[np.ix_(ok, ok)], des=~low[ok], cid=cid[ok])


class Set:
    def __init__(s, d, lo, hi, extra=None):
        k = (d["HD"] > lo) & (d["HD"] < hi); s.k = k; s.n, s.m, s.zh, s.des = d["n"][k], d["m"][k], d["hel"][k], d["des"][k]
        s.z = {f: d[f][k] for f in ("hel", "CMB", "HD")}; s.z["LG"] = (1 + s.zh) * (1 + s.n @ (SUN - LG) / C) - 1
        s.C = d["C"][np.ix_(k, k)] + (0 if extra is None else extra[np.ix_(k, k)]); s.w, s.V = eigh(s.C); s.N = k.sum()

    def white(s, sM):
        return (s.V / np.sqrt(s.w + sM ** 2)).T, np.log(s.w + sM ** 2).sum()

    def sM(s, r):                                             # best intrinsic scatter for residuals r
        a = s.V.T @ r; return minimize_scalar(lambda x: (a * a / (s.w + x * x)).sum() + np.log(s.w + x * x).sum(), bounds=(0, .4), method="bounded").x


def dL(z, q, j): return z * (1 + (1 - q) * z / 2 - (1 - q - 3 * q * q + j) * z * z / 6)


def fit(s, fr, dip=None, qm=None, direction=None, sM=None):
    """dip: None, 'q' (q_d exp(-z/S)) or 'v' (bulk velocity). Returns -2lnL, parameters."""
    z = s.z[fr]; f0 = K * np.log((1 + s.zh) / (1 + z)); g = bulk(z)
    nd = 0 if dip is None else (1 if direction is not None else 3)
    def model(p):
        i = 0 if qm is not None else 1; q = qm if qm is not None else p[0]; j = p[i]; v = p[i + 1:i + 1 + nd]
        amp = 0 if nd == 0 else ((s.n @ direction) * v[0] if nd == 1 else s.n @ v)
        if dip == "q": q = q + 10 * amp * np.exp(-z / (np.exp(p[-1])))
        return K * np.log(np.maximum(dL(z, q, j), 1e-6)) + f0 + (100 * amp * g if dip == "v" else 0)
    best = None
    for S0 in ((.01, .03, .1) if dip == "q" else (1,)):
        p = np.r_[[] if qm is not None else [-.5], .5, np.zeros(nd) + .05 * (nd > 0), [np.log(S0)] if dip == "q" else []]
        x = .1 if sM is None else sM
        for _ in range(3 if sM is None else 1):
            W, ld = s.white(x); o = W @ np.ones(s.N); o /= np.linalg.norm(o)
            def res(p): r = W @ (s.m - model(p)); return r - o * (o @ r)
            lb = np.full(len(p), -np.inf); ub = -lb
            if dip == "q": lb[-1], ub[-1] = np.log(.004), np.log(1.)
            r = least_squares(res, p, bounds=(lb, ub), x_scale=np.r_[np.ones(len(p))], method="trf"); p = r.x
            if sM is None: e = s.m - model(p); u = W @ np.ones(s.N); x = s.sM(e - (u @ (W @ e)) / (u @ u))
        W, ld = s.white(x); o = W @ np.ones(s.N); e = W @ (s.m - model(p)); L = e @ e - (o @ e) ** 2 / (o @ o) + ld
        if best is None or L < best[0]: best = (L, p, x)
    return best


def bulk(z):                                                  # d(mag)/d(velocity in km/s), v>0 receding
    return -K / C * ((1 + z) ** 2 / (dL(z, -.55, 1) * np.sqrt(.3 * (1 + z) ** 3 + .7)) - 1)


def lb(v): v = v / np.linalg.norm(v); return round(float(np.degrees(np.arctan2(v[1], v[0])) % 360)), round(float(np.degrees(np.arcsin(v[2]))))


def velocity_cov(d, zmax=.3):
    """Covariance of magnitudes from the correlated galaxy motions that linear theory predicts in LCDM."""
    import camb
    pr = camb.set_params(H0=67.4, ombh2=.0224, omch2=.12, mnu=.06, As=2.1e-9, ns=.965); pr.set_matter_power(redshifts=[0.], kmax=10.)
    k, _, Pk = camb.get_results(pr).get_matter_power_spectrum(minkh=5e-5, maxkh=8, npoints=1200); Pk = Pk[0]; dk = np.gradient(k)
    r = np.r_[0, np.geomspace(.5, 2500, 1500)]; x = np.outer(r, k); x[x < 1e-4] = 1e-4
    j0 = np.sin(x) / x; j1x = np.where(x < .02, 1 / 3 - x * x / 30, (np.sin(x) / x ** 2 - np.cos(x) / x) / x)
    A = (100 * .315 ** .55) ** 2 * Pk * dk / (2 * np.pi ** 2); perp, par = j1x @ A, (j0 - 2 * j1x) @ A
    print(f"predicted 1D velocity rms {perp[0]**.5:.0f} km/s")
    near = np.where(d["HD"] < zmax)[0]; z = d["HD"][near]; X = d["n"][near] * (C / 100 * (z - .2325 * z * z))[:, None]   # Mpc/h
    diff = X[:, None] - X[None]; R = np.sqrt((diff ** 2).sum(-1)); u = diff / np.maximum(R, 1e-9)[..., None]; n = d["n"][near]
    ci, cj = np.einsum("ik,ijk->ij", n, u), np.einsum("jk,ijk->ij", n, u)
    vv = np.interp(R, r, perp) * (n @ n.T - ci * cj) + np.interp(R, r, par) * ci * cj
    g = bulk(z); M = np.zeros((len(d["m"]),) * 2); M[np.ix_(near, near)] = g[:, None] * vv * g[None]; return M


def scan(s, fr, sM):
    """Fast linearised version of the free-direction q-dipole test. Returns f(mags) -> Delta(-2lnL)."""
    z = s.z[fr]; h = 1e-4; W, _ = s.white(sM); q, j = -.53, 1.
    base = K * np.log(dL(z, q, j)) + K * np.log((1 + s.zh) / (1 + z))
    dq = K * (np.log(dL(z, q + h, j)) - np.log(dL(z, q - h, j))) / 2 / h; dj = K * (np.log(dL(z, q, j + h)) - np.log(dL(z, q, j - h))) / 2 / h
    Q0 = np.linalg.qr(W @ np.c_[np.ones(s.N), dq, dj])[0]; B = []
    for S in np.geomspace(.004, 1, 24):
        A = W @ (s.n * (dq * np.exp(-z / S))[:, None]); B.append(np.linalg.qr(A - Q0 @ (Q0.T @ A))[0])
    return lambda m: np.max([((b.T @ (W @ (m - (base if m.ndim == 1 else base[:, None])))) ** 2).sum(0) for b in B], 0)


def exact_mu(z, zh, Om, OL):
    x = np.linspace(0, np.log1p(z.max()) * 1.0001, 400); a = np.exp(x); Ok = 1 - Om - OL; E2 = Om * a ** 3 + Ok * a * a + OL
    if E2.min() <= 0: return None
    f = a / np.sqrt(E2); I = np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(x))]; r = Ok ** .5 if Ok > 0 else (-Ok) ** .5
    DM = np.sinh(r * I) / r if Ok > 1e-6 else (np.sin(r * I) / r if Ok < -1e-6 else I)
    return K * np.log(np.interp(np.log1p(z), x, DM) * (1 + zh))


def accel(s, fr, sM, dip=True):
    """Taylor-free: any Omega_m, Omega_Lambda. Evidence against all non-accelerating ones (Om/2 >= OL)."""
    z = s.z[fr]; W, _ = s.white(sM); Q = np.linalg.qr(W @ (np.c_[np.ones(s.N), s.n * bulk(z)[:, None] * 100] if dip else np.ones((s.N, 1))))[0]
    best = {True: (1e9,), False: (1e9,)}
    for Om in np.linspace(0, 1, 41):
        for OL in np.unique(np.r_[np.linspace(-.5, 1.4, 58), Om / 2]):
            m = exact_mu(z, s.zh, Om, OL)
            if m is None: continue
            e = W @ (s.m - m); c = e @ e - ((Q.T @ e) ** 2).sum(); a = bool(OL > Om / 2 + 1e-9)
            if c < best[a][0]: best[a] = (float(c), float(Om), float(OL))
    return best


def mag_dipole(s, fr, sM):
    """Dipole in magnitude that does not fade with redshift, on top of a free LCDM-like expansion."""
    z = s.z[fr]; W, _ = s.white(sM); h = .01; b = exact_mu(z, s.zh, .33, .67)
    T = np.c_[s.n, np.ones(s.N), (exact_mu(z, s.zh, .33 + h, .67) - b) / h, (exact_mu(z, s.zh, .33, .67 + h) - b) / h]
    F = np.linalg.inv((W @ T).T @ (W @ T)); v = F @ ((W @ T).T @ (W @ (s.m - b))); c = F[:3, :3]
    return v[:3], sig(v[:3] @ np.linalg.solve(c, v[:3]), 3), float(CDIP @ v[:3]), float((CDIP @ c @ CDIP) ** .5)


if __name__ == "__main__":
    P = load("P+"); E = load("DES")
    print("\n== 1. Reproduce arXiv:2411.10838 table 5, analysis C1 (direction fixed to the CMB dipole, then free)")
    s = Set(P, .00937, .8); pub = {"hel": (-6.27, 5.2, -.369), "LG": (-39.6, 7, -.411), "CMB": (20.5, 5.0, -.39), "HD": (None, None, None)}
    for f in ("hel", "LG", "CMB", "HD"):
        a = fit(s, f); b = fit(s, f, "q", direction=CDIP); c = fit(s, f, "q"); z0 = fit(s, f, "q", qm=0); v = fit(s, f, "v"); n0 = fit(s, f, qm=0)
        out["P+ " + f] = dict(fixed=dict(qd=10 * b[1][2], S=float(np.exp(b[1][-1])), qm=b[1][0], sigma=sig(a[0] - b[0], 2)), free=dict(qd=10 * float(np.linalg.norm(c[1][2:5])), lb=lb(c[1][2:5]), S=float(np.exp(c[1][-1])), qm=c[1][0], sigma=sig(a[0] - c[0], 4)),
                              accel_with_dipole=sig(z0[0] - c[0], 1), accel_no_dipole=sig(n0[0] - a[0], 1), velocity=dict(v=100 * float(np.linalg.norm(v[1][2:5])), lb=lb(v[1][2:5]), sigma=sig(a[0] - v[0], 3)), m2lnL=dict(iso=a[0], q_dipole=c[0], velocity=v[0]))
        r = out["P+ " + f]
        print(f"{f:4s} N={s.N} fixed: qd {r['fixed']['qd']:+.1f} S {r['fixed']['S']:.4f} qm {r['fixed']['qm']:+.2f} {r['fixed']['sigma']:.1f}s (paper {pub[f]}) | free: {r['free']['qd']:.1f} {r['free']['lb']} qm {r['free']['qm']:+.2f} {r['free']['sigma']:.1f}s"
              f" | isotropic acceleration (q_m<0): {r['accel_no_dipole']:.1f}s without, {r['accel_with_dipole']:.1f}s with dipole | bulk velocity {r['velocity']['v']:.0f} km/s {r['velocity']['lb']} {r['velocity']['sigma']:.1f}s; -2lnL rel. to isotropic: q-dipole {c[0]-a[0]:.1f} (4 par), velocity {v[0]-a[0]:.1f} (3 par)")
    SM = fit(Set(P, .00937, .8), "CMB")[2]; print("\nintrinsic scatter used below:", round(SM, 3))
    print("\n== 2. How far out does it reach? (CMB frame, no velocity corrections)")
    for lo in (.00937, .02, .03, .05, .1):
        s = Set(P, lo, .8); a, c, v = fit(s, "CMB"), fit(s, "CMB", "q"), fit(s, "CMB", "v"); m = mag_dipole(s, "CMB", SM); ac = accel(s, "CMB", SM)
        r = out[f"P+ CMB z>{lo}"] = dict(N=int(s.N), q_dipole=sig(a[0] - c[0], 4), velocity=[100 * float(np.linalg.norm(v[1][2:5])), sig(a[0] - v[0], 3)], mag_dipole=[float(np.linalg.norm(m[0])), m[1]], along_cmb=[m[2], m[3]], accel=sig(ac[False][0] - ac[True][0], 1), best=ac)
        print(f"z>{lo:<7} N={s.N} q-dipole {r['q_dipole']:.1f}s | bulk velocity {r['velocity'][0]:.0f} km/s {r['velocity'][1]:.1f}s | constant mag dipole {r['mag_dipole'][1]:.1f}s, along CMB dipole {m[2]:+.3f}+-{m[3]:.3f} | acceleration (any Om, OL; velocity dipole free) {r['accel']:.1f}s")
    print("\n== 3. Do ordinary correlated galaxy motions in LCDM produce the signal?")
    V = velocity_cov(P); s = Set(P, .00937, .8); sv = Set(P, .00937, .8, V); mu = exact_mu(s.z["CMB"], s.zh, .315, .685)
    N = 4000; noise = lambda q: (q.V * np.sqrt(np.maximum(q.w, 0) + SM ** 2)) @ rng.standard_normal((q.N, N))
    for f in ("hel", "LG", "CMB"):
        t = scan(s, f, SM); d0 = float(t(s.m)); a, b = t(mu[:, None] + noise(s)), t(mu[:, None] + noise(sv))
        out["mocks " + f] = dict(data=d0, no_motions=[float(a.mean()), float((a >= d0).mean())], lcdm_motions=[float(b.mean()), float((b >= d0).mean())])
        print(f"{f:4s} data {d0:.0f} (linearised) | LCDM mocks without motions: mean {a.mean():.0f}, {100*(a>=d0).mean():.2f}% reach the data | with motions: mean {b.mean():.0f}, {100*(b>=d0).mean():.1f}%")
    ac = accel(sv, "CMB", SM, dip=False); out["accel with LCDM motions"] = sig(ac[False][0] - ac[True][0], 1); print("acceleration with those motions in the error budget, CMB frame:", round(out["accel with LCDM motions"], 1), "s")
    print("\n== 4. DES-Dovekie"); n = E["n"][E["des"]]; u = np.unique(n.round(1), axis=0); ang = np.degrees(np.arccos(n @ CDIP)); print(f"DES supernovae lie {ang.min():.0f}-{ang.max():.0f} deg from the CMB dipole direction")
    for tag, lo, ex in (("all", .01, None), ("z>0.05", .05, None)):
        s = Set(E, lo, 1.2); sm = fit(Set(E, lo, .8), "HD")[2]
        for f in ("CMB", "HD"):
            m = mag_dipole(s, f, sm); ac = accel(s, f, sm); r = out[f"DES {tag} {f}"] = dict(N=int(s.N), scatter=sm, mag_dipole=m[1], along_cmb=[m[2], m[3]], accel=sig(ac[False][0] - ac[True][0], 1), best=ac)
            print(f"{tag:7s} {f:4s} N={s.N} nearby {int((~s.des).sum())} | constant mag dipole {m[1]:.1f}s, along CMB dipole {m[2]:+.3f}+-{m[3]:.3f} | acceleration {r['accel']:.1f}s best {ac[True][1:]}")
    s = Set({k: (v[~E["des"]] if k != "C" else v[np.ix_(~E["des"], ~E["des"])]) for k, v in E.items()}, .01, .2)
    for f in ("hel", "LG", "CMB", "HD"):
        g = bulk(s.z[f]); W, _ = s.white(0.0); T = W @ np.c_[s.n * g[:, None], np.ones(s.N)]; F = np.linalg.inv(T.T @ T); v = F @ T.T @ (W @ (s.m - exact_mu(s.z[f], s.zh, .315, .685)))
        r = out["DES nearby " + f] = [float(np.linalg.norm(v[:3])), lb(v[:3]), sig(v[:3] @ np.linalg.solve(F[:3, :3], v[:3]), 3)]; print(f"DES nearby sample, {f}: velocity {r[0]:.0f} km/s {r[1]} {r[2]:.1f}s")
    json.dump(out, open("results/directional.json", "w"), indent=1, default=float)
