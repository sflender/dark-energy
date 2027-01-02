"""Does the proposed supernova progenitor-age correction (Son et al., arXiv:2510.13121; used in 2606.09650)
remove cosmic acceleration? The correction makes supernovae brighter by A x 0.030 mag/Gyr x age drop(z).
A = 1 is the published proposal, A = 0 the standard analysis."""
import importlib.util, json, os
import numpy as np
from scipy.optimize import least_squares
from detest import data as D, fast
def load(n, f):
    sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), f)); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
T, N0 = load("d", "20_directional.py"), load("n", "08_no_dark_energy.py"); sig = T.sig
# Median progenitor age, fig. 2 (left, solid line), vector coordinates; dz = 0.1, 27.1546 units per Gyr
Y = np.array([245.636789, 278.360692, 304.508527, 325.577648, 342.579328, 356.29018, 367.313615, 376.169239, 383.225802, 388.874405, 393.355295, 396.914305,
              399.735813, 401.99302, 403.808841, 405.250325, 406.445973, 407.451659, 408.267382, 408.999298, 409.625059])
from scipy.interpolate import CubicSpline
ZT = np.linspace(0, 2, 21); _s = CubicSpline(ZT, (Y - Y[0]) / 27.1546)
dage = lambda z: _s(np.minimum(z, 2.)); dmag = lambda z: .030 * dage(z)
EDGE = np.array([0, .1, .3, .6, 1., 1.5, 1101.]); xs = np.linspace(0, np.log1p(2.6), 1301); WB = D.whiten(fast.COV)


def accel_curve(s, fr, sM, As, dip, pairs=False):
    """Signed preference for acceleration today, any (Om, OL), as a function of A."""
    z = s.z[fr]; W, _ = s.white(sM); c = np.c_[np.ones(s.N), s.n * T.bulk(z)[:, None] * 100] if dip else np.ones((s.N, 1)); Q = np.linalg.qr(W @ c)[0]
    G, M = [], []
    for Om in np.linspace(0, 1, 41):
        for OL in np.unique(np.r_[np.linspace(-1.2, 1.4, 79), Om / 2]):
            m = T.exact_mu(z, s.zh, Om, OL)
            if m is not None and np.isfinite(m).all(): G.append((Om, OL)); M.append(m)
    G = np.array(G); M = W @ np.array(M).T; M -= Q @ (Q.T @ M); d = W @ np.c_[s.m, dmag(z)]; d -= Q @ (Q.T @ d); a = G[:, 1] > G[:, 0] / 2 + 1e-9; r, both = [], []
    for A in As:
        e = d[:, 0] - A * d[:, 1]; c2 = ((e[:, None] - M) ** 2).sum(0); both.append((c2[a].min(), c2[~a].min())); r.append(float(np.sign(c2[~a].min() - c2[a].min()) * abs(c2[~a].min() - c2[a].min()) ** .5))
    return np.array(both) if pairs else np.array(r)


class Shift:
    """SN data with the correction applied at amplitude A."""
    def __init__(s, sn): s.sn = sn; s.t = np.zeros(len(sn.d)); s.t[:sn.K] = dmag(sn.znode)
    def d(s, A): return s.sn.d - A * s.t


def qfit(sh, A, bao, lo, curved=False, snd=None, baod=None, edges=EDGE, drop=None, pred=False):
    """Piecewise-constant q(z); q >= lo. Free SN magnitude, free BAO ruler, no CMB."""
    nb = len(edges) - 1; use = np.ones(len(fast.Z), bool) if drop is None else fast.Z != drop; WB = D.whiten(fast.COV[np.ix_(use, use)])
    b = np.clip(np.searchsorted(np.log1p(edges), xs, side="right") - 1, 0, nb - 1); dx = xs[1] - xs[0]; lz = np.log1p(fast.Z); k = fast.KIND; v = fast.V if baod is None else baod
    def res(p, model=False):
        q = p[:nb][b]; E = np.exp(np.r_[0, np.cumsum((2 + q[1:] + q[:-1]) / 2 * dx)]); f = np.exp(xs) / E; I = np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * dx)]; Ok = p[nb] if curved else 0
        S = I if abs(Ok) < 1e-6 else (np.sinh(Ok ** .5 * I) / Ok ** .5 if Ok > 0 else np.sin((-Ok) ** .5 * I) / (-Ok) ** .5); r = []
        if sh is not None: r.append(sh.sn.residual(xs, np.maximum(S, 1e-12), sh.d(A) if snd is None else snd))
        if bao:
            dm, dh = np.interp(lz, xs, S), np.interp(lz, xs, 1 / E); t = np.where(k == "DM", dm, np.where(k == "DH", dh, (fast.Z * dm ** 2 * dh) ** (1 / 3)))
            a, c = WB @ t[use], WB @ v[use]; r.append(c - a * (a @ c) / (a @ a))
        if model: return (None if sh is None else sh.sn.theory(xs, np.maximum(S, 1e-12))), (t * (a @ c) / (a @ a) if bao else None)
        r.append(.02 * (p[:nb] - .2)); return np.concatenate(r)                     # very weak prior keeps unused bins finite
    e = [.5] if curved else []; best = min((least_squares(res, np.r_[np.full(nb, g), np.zeros(len(e)) + .01], bounds=(np.r_[np.full(nb, lo), -np.array(e)], np.r_[np.full(nb, 3.), 1 * np.array(e)] if curved else 3.)) for g in (.05, .4)), key=lambda r: r.cost)
    return (2 * best.cost, best.x) + ((res(best.x, True),) if pred else ())


def calibrate(sh, A, bao, n, rng, **kw):
    """Chance that the best never-accelerating history gives a difference as large as the data."""
    f, g = qfit(sh, A, bao, -3, **kw), qfit(sh, A, bao, 0, pred=True, **kw); obs = g[0] - f[0]; ts, tb = g[2]; t = []
    LS = None if sh is None else np.linalg.cholesky(np.linalg.inv(sh.sn.F)); LB = np.linalg.cholesky(fast.COV)
    for _ in range(n):
        q = dict(kw, snd=None if sh is None else ts + LS @ rng.standard_normal(len(ts)), baod=None if tb is None else tb + LB @ rng.standard_normal(len(tb)))
        t.append(qfit(sh, 0, bao, 0, **q)[0] - qfit(sh, 0, bao, -3, **q)[0])
    t = np.array(t); return dict(dchi2=obs, mean=float(t.mean()), max=float(t.max()), exceed=int((t >= obs).sum()), n=n)


if __name__ == "__main__":
    out = {}; As = np.linspace(-.5, 2.5, 61); print("age drop to z = 0.5, 1:", dage(.5).round(2), dage(1.).round(2), "Gyr; brightening:", dmag(.5).round(3), dmag(1.).round(3), "mag")
    sns = {k: Shift(D.SN(k)) for k in ("PantheonPlus", "DESY5", "DES-Dovekie")}
    print("\n== 1. BAO+CMB+SN, w0wa. Published corrected q0: Pantheon+ 0.065+-0.060, DES5Y 0.178+-0.061")
    for k, sh in sns.items():
        r = out["cmb " + k] = {}
        for mod in ("lcdm", "cpl"):
            g = []
            for A in (-.5, 0, .5, 1, 1.5):
                c, p = fast.fit(mod, sh.sn, snd=sh.d(A)); g.append(c)
                if mod == "cpl": Om = (p[1] / 10 + .000645) / p[0] ** 2; r[f"A={A}"] = dict(w0=p[3], wa=p[4], Om=Om, q0=.5 * (1 + 3 * p[3] * (1 - Om)))
            q = np.polyfit((-.5, 0, .5, 1, 1.5), g, 2); r[mod] = dict(chi2=g, A=-q[1] / 2 / q[0], err=q[0] ** -.5)
        print(k, {a: f"w0 {r[a]['w0']:+.2f} wa {r[a]['wa']:+.2f} q0 {r[a]['q0']:+.3f}" for a in ("A=0", "A=1")}, "| amplitude preferred:", {m: f"{r[m]['A']:+.2f}+-{r[m]['err']:.2f}" for m in ("lcdm", "cpl")},
              "| chi2 A=0, 1: LCDM", [round(r["lcdm"]["chi2"][i], 1) for i in (1, 3)], "w0wa", [round(r["cpl"]["chi2"][i], 1) for i in (1, 3)], flush=True)
    print("\n== 2. Supernovae alone: preference for acceleration today, signed sigma, against A")
    P, E = T.load("P+"), T.load("DES"); k = E["des"]; only = {a: (b[k] if a != "C" else b[np.ix_(k, k)]) for a, b in E.items()}
    for tag, s, f, sm, dip in (("Pantheon+ CMB frame, velocity dipole free", T.Set(P, .00937, 2.5), "CMB", .012, True), ("Pantheon+ motions corrected", T.Set(P, .01, 2.5), "HD", 0., False),
                               ("DES-Dovekie full, motions corrected", T.Set(E, .01, 1.5), "HD", 0., False), ("DES supernovae only z>0.1", T.Set(only, .1, 1.5), "HD", 0., False)):
        c = accel_curve(s, f, sm, As, dip); z0 = float(np.interp(0, -c, As)); z2 = float(np.interp(-2, -c, As)); at = {a: float(np.interp(a, As, c)) for a in (0, .15, .36, 1)}
        out["accel " + tag] = dict(N=int(s.N), at=at, A_zero=z0, A_2sigma=z2); print(f"{tag:44s} A=0 {at[0]:+.1f} | A=0.36 {at[.36]:+.1f} | A=1 {at[1]:+.1f} | below 2 sigma at A={z2:.2f} ({z2*dmag(1.):.3f} mag by z=1), no preference at A={z0:.2f}", flush=True)
    s = T.Set(P, .00937, .8); m0 = s.m.copy()
    for f in ("CMB", "HD"):
        for A in (0, 1):
            s.m = m0 - A * dmag(s.z[f]); a, c, z0 = T.fit(s, f), T.fit(s, f, "q"), T.fit(s, f, "q", qm=0.); g = float(np.sign(-c[1][0]) * sig(z0[0] - c[0], 1)); out[f"Sarkar recipe {f} A={A}"] = dict(qm=c[1][0], accel=g, dipole=sig(a[0] - c[0], 4)); print(f"their recipe (Taylor, fading dipole), {f}, A={A}: q_m {c[1][0]:+.2f}, acceleration {g:+.1f}s, dipole {sig(a[0]-c[0],4):.1f}s")
    print("\n== 3. Was there ever acceleration? free q(z) in 6 bins against q >= 0 everywhere. No CMB, free ruler")
    for k, sh in [("BAO only", None)] + list(sns.items())[::2]:
        for bao in ((1,) if sh is None else (0, 1)):
            for A in ((0,) if sh is None else (0, 1)):
                for cu in (False, True):
                    f, n = qfit(sh, A, bao, -3, cu), qfit(sh, A, bao, 0, cu); t = f"{k}{' + BAO' if bao and sh else ''} A={A}{' curved' if cu else ''}"; out["q " + t] = dict(dchi2=n[0] - f[0], free=f[1], noacc=n[1], chi2=[f[0], n[0]])
                    print(f"{t:40s} dchi2 {n[0]-f[0]:6.1f} | free q: {f[1][:6].round(2)} {'Ok %.2f'%f[1][6] if cu else ''}", flush=True)
    print("  simulated significance, and other bins"); rng = np.random.default_rng(7); alt = np.array([0, .2, .5, .8, 1.2, 1101.]); two = np.array([0, .05, .2, .4, .7, 1.1, 1101.])
    for t, sh, A, n in (("BAO only", None, 0, 300), ("Pantheon+ A=1", sns["PantheonPlus"], 1, 200), ("Pantheon+ + BAO A=1", sns["PantheonPlus"], 1, 200), ("DES-Dovekie A=1", sns["DES-Dovekie"], 1, 200), ("DES-Dovekie + BAO A=1", sns["DES-Dovekie"], 1, 200)):
        bao = "BAO" in t; r = out["calibrated " + t] = calibrate(sh, A, bao, n, rng)
        r["other bins"] = [qfit(sh, A, bao, 0, edges=e)[0] - qfit(sh, A, bao, -3, edges=e)[0] for e in (alt, two)]
        if bao: r["without z=0.706 / 0.934"] = [qfit(sh, A, bao, 0, drop=z)[0] - qfit(sh, A, bao, -3, drop=z)[0] for z in (.706, .934)]
        print("  " + t, {k: (np.round(v, 1).tolist() if k != "n" else v) for k, v in r.items()}, flush=True)
    print("\n== 4. Specific models without dark energy, SN + BAO, corrected (A = 1)")
    for k in ("PantheonPlus", "DES-Dovekie"):
        sh = sns[k]; keep = sh.sn.d
        for A in (0, 1):
            sh.sn.d = keep - A * sh.t; r = {}
            for m, g in dict(lcdm=np.linspace(.15, .6, 46), open=np.linspace(0, 1, 41), rhct=[None], eds=[None], timescape=np.linspace(.3, .95, 27)).items():
                c = [(N0.chi2(m, p, sh.sn, True, False), p) for p in g]; r[m] = min(c, key=lambda t: t[0])
            out[f"models {k} A={A}"] = r; r["free q(z)"] = (qfit(sh, 0, True, -3)[0], None); print(k, "A =", A, {m: f"{v[0]:.1f}" + (f" ({v[1]:.2f})" if v[1] is not None else "") for m, v in r.items()}, flush=True)
        sh.sn.d = keep
    json.dump(out, open("results/age_correction.json", "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
