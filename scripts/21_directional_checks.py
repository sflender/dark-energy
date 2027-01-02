"""Checks on script 20: double counting of velocity errors, DES alone, and the light-curve corrections
that arXiv:2411.10838 removes in its analysis C2 (the one that gives q_m ~ 0)."""
import importlib.util, json, os
import numpy as np
from scipy.optimize import minimize
from detest import data as D
sp = importlib.util.spec_from_file_location("d", os.path.join(os.path.dirname(__file__), "20_directional.py")); T = importlib.util.module_from_spec(sp); sp.loader.exec_module(T)
out = {}; rng = np.random.default_rng(5); SM = .012
P, E = T.load("P+"), T.load("DES")
d = np.genfromtxt(f"{D.SNE}/PantheonPlus/Pantheon+SH0ES.dat", names=True, dtype=None, encoding=None)

print("== A. Velocity error budget. Does double counting matter?")
V = T.velocity_cov(P); g = T.bulk(np.maximum(d["zHD"], 1e-3)); 
same = P["cid"][:, None] == P["cid"][None]; vp = np.where(same, np.outer(g, g) * 250 ** 2, 0)     # repeat observations share it
lz = (d["zHD"] > .00937) & (d["zHD"] < .1); print("published velocity error / (250 km/s x slope), median at z<0.1:", round(float(np.median(d["m_b_corr_err_VPEC"][lz] / abs(g[lz] * 250))), 2))
# The published covariance is not positive once that term is subtracted, so the second budget is rebuilt:
# the remaining diagonal error (at least 0.1 mag), LCDM motions and 150 km/s random motions; no systematics.
own = np.diag(np.maximum(np.diag(P["C"]) - np.diag(vp), .01)) + V + np.where(same, np.outer(g, g) * 150 ** 2, 0) - P["C"]
for tag, ex in (("published + motions (counts some twice)", V), ("rebuilt, no double counting", own)):
    a, b = T.Set(P, .00937, .8), T.Set(P, .00937, .8, ex); mu = T.exact_mu(a.z["CMB"], a.zh, .315, .685); t = T.scan(a, "CMB", SM)
    x = t(mu[:, None] + (b.V * np.sqrt(np.maximum(b.w, 0) + SM ** 2)) @ rng.standard_normal((b.N, 4000))); o = float(t(a.m)); ac = T.accel(b, "CMB", SM, dip=False)
    out["mocks " + tag] = dict(min_eig=float(b.w.min()), data=o, mean=float(x.mean()), frac=float((x >= o).mean()), accel=T.sig(ac[False][0] - ac[True][0], 1))
    print(f"{tag:40s} smallest eigenvalue {b.w.min():+.4f} data {o:.0f} mocks {x.mean():.0f}, {100*(x>=o).mean():.1f}% reach the data; acceleration {out['mocks '+tag]['accel']:.1f}s")

print("\n== B. DES supernovae only, z>0.1: one telescope, one side of the sky, beyond the local flow")
k = E["des"]; s = T.Set({a: (b[k] if a != "C" else b[np.ix_(k, k)]) for a, b in E.items()}, .1, 1.2)
for f in ("hel", "CMB", "HD"):
    ac = T.accel(s, f, 0., dip=False); out["DES only " + f] = dict(N=int(s.N), accel=T.sig(ac[False][0] - ac[True][0], 1), best=ac); print(f, s.N, out["DES only " + f])

print("\n== C. Rebuild magnitudes from light curves (per-SN 3x3 likelihood, Gaussian populations; no systematic covariance, one entry per SN)")
k = (d["zHD"] > .00937) & (d["zHD"] < .8); idx = np.where(k)[0]; idx = idx[np.argsort(d["mBERR"][idx], kind="stable")]; idx = idx[np.unique(P["cid"][idx], return_index=True)[1]]
q = d[idx]; z, zh, n = q["zCMB"], q["zHEL"], P["n"][idx]; gg = T.bulk(z); f0 = T.K * np.log((1 + zh) / (1 + z)); N = len(q)
fx = -2.5 / np.log(10) / q["x0"]; Y = np.c_[q["mB"], q["x1"], q["c"]]; S = np.zeros((N, 3, 3))
S[:, 0, 0] = q["mBERR"] ** 2 + (.055 * z) ** 2 + (250 * gg) ** 2; S[:, 1, 1], S[:, 2, 2] = q["x1ERR"] ** 2, q["cERR"] ** 2
S[:, 0, 1] = S[:, 1, 0] = fx * q["COV_x1_x0"]; S[:, 0, 2] = S[:, 2, 0] = fx * q["COV_c_x0"]; S[:, 1, 2] = S[:, 2, 1] = q["COV_x1_c"]
sv = q["IDSURVEY"]; grp = np.select([sv == 1, sv == 4, sv == 15, sv == 10, np.isin(sv, [100, 101, 106])], [1, 2, 3, 4, 5], 0)
B0 = np.eye(6)[grp][:, np.unique(grp)]; B1 = B0 * (z[:, None] - (B0.T @ z / B0.sum(0)))        # mean and slope per survey group
one = np.ones((N, 1)); pops = np.c_[B0, B1]; mass = np.where(q["HOST_LOGMASS"] > 10, .5, -.5); bias = q["biasCor_m_b"]


S0 = S.copy(); S0[:, 0, 0] -= (250 * gg) ** 2


def run(Pm, bc, ms, dip, qm=None, S=S, fade=False):
    A = Pm.shape[1]
    def f(p, full=False):
        al, be, sM, sx, sc = p[0], p[1], np.exp(p[2]), np.exp(p[3]), np.exp(p[4]); j = p[5]; Q = p[6] if qm is None else qm
        if fade: Q = Q + 10 * p[-2] * (n @ T.CDIP) * np.exp(-z / np.clip(np.exp(p[-1]), .004, 1))
        M = np.array([[1, -al, be], [0, 1, 0], [0, 0, 1]]); Ci = S + M @ np.diag([sM, sx, sc]) ** 2 @ M.T; W = np.linalg.inv(Ci)
        r = Y.copy(); r[:, 0] -= T.K * np.log(np.maximum(T.dL(z, Q, j), 1e-6)) + f0 + (bias if bc else 0)
        X = np.zeros((N, 3, 1 + 2 * A + 3 * dip + ms)); X[:, 0, 0] = 1; X[:, 0, 1:1 + A] = -al * Pm; X[:, 1, 1:1 + A] = Pm; X[:, 0, 1 + A:1 + 2 * A] = be * Pm; X[:, 2, 1 + A:1 + 2 * A] = Pm
        if dip: X[:, 0, 1 + 2 * A:4 + 2 * A] = 100 * n * gg[:, None]
        if ms: X[:, 0, -1] = mass
        WX = W @ X; F = np.einsum("nia,nib->ab", X, WX); b = np.einsum("nia,ni->a", WX, r); c = np.linalg.solve(F, b)
        return np.einsum("ni,nij,nj", r, W, r) - b @ c + np.linalg.slogdet(Ci)[1].sum()
    p0 = np.r_[.15, 3.1, np.log([.1, 1., .08]), .5, [] if qm is not None else [-.4], [1.5, np.log(.012)] if fade else []]; x = p0
    for _ in range(2): R = minimize(f, x, method="BFGS", options=dict(gtol=1e-2)); x = R.x
    return R.fun, x


cases = {"C2-like: no corrections": (one, 0, 0), "+ host-mass step": (one, 0, 1), "+ populations by survey and redshift": (pops, 0, 1), "one population + published bias corrections": (one, 1, 1), "all": (pops, 1, 1)}


def job(t):
    tag, mode = t; a = cases[tag]; kw = dict(S=S0) if mode != "velocity dipole" else {}
    if mode.startswith("fading"): kw["fade"] = True
    dip = 0 if kw.get("fade") else 1; i, v, z0 = run(*a, 0, S=kw.get("S", S)), run(*a, dip, **kw), run(*a, dip, qm=0., **kw)
    return t, dict(m2lnL=v[0], qm=float(v[1][6]), j=float(v[1][5]), accel=T.sig(z0[0] - v[0], 1), dipole=T.sig(i[0] - v[0], 2 if kw.get("fade") else 3))


from multiprocessing import Pool
with Pool(min(4, os.cpu_count())) as pool:
    for (tag, mode), r in pool.imap(job, [(t, m) for m in ("velocity dipole", "fading q dipole, no velocity error (their choice)") for t in cases]):
        out[f"C {mode}: {tag}"] = r; print(f"{mode[:36]:36s} | {tag:44s} -2lnL {r['m2lnL']:.0f} q_m {r['qm']:+.2f} j {r['j']:+.2f} | q_m nonzero at {r['accel']:.1f}s | dipole {r['dipole']:.1f}s", flush=True)
json.dump(out, open("results/directional_checks.json", "w"), indent=1, default=float)
