"""If the quasar and radio number-count dipoles are caused by our motion, distant matter moves relative to the CMB frame by
DV = V_counts - V_CMB. Supernovae sit in that matter: their distances at redshift corrected to the CMB frame would show a
dipole 5/ln10 [(1+z) dln(d)/dz - 1] n.DV/c. Part 1 compares the two count dipoles; part 2 looks for DV in supernovae."""
import importlib.util, json, os
import numpy as np, healpy as hp
H = os.path.dirname(os.path.abspath(__file__))
def mod(f): sp = importlib.util.spec_from_file_location("m" + f[:2], os.path.join(H, f)); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
T, L = mod("20_directional.py"), mod("28_local_sources.py"); M, Q = L.M, L.Q; G, S = T.C, Q.sig; VC = 369.82 * Q.CDIR; out = {}
lb = lambda v: "({:.0f},{:+.0f})".format(*[float(np.ravel(i)[0]) for i in hp.vec2ang(v / np.linalg.norm(v), lonlat=True)])


def counts():
    """Number-count dipole vectors (Galactic) with covariances and the value expected from our motion."""
    c = Q.catwise(); ok = ~Q.grow(Q.count(c) == 0) & (abs(Q.B) > 30) & ~Q.exclusion(); t = abs(Q.ELAT); n = Q.count({k: v[c["w1"] <= 16.4] for k, v in c.items()}); d, C, *_ = Q.fit(n, ok, temp=[t]); R = {"quasars": (d, C, Q.expected(c["w1"], c["alpha_W1"], 16.4)[0])}
    K = {}; A = {}; x = np.genfromtxt(f"{L.R}/xsc.csv", delimiter=",", skip_header=1); XV = L.vec(x[:, 0], x[:, 1]); cn = {}
    for s in ("nvss", "racs_low"): q = M.load(s); A[s] = M.sky(s, q); K = q[q[:, 2] > 20]; cn[s] = M.cells(K[~L.near(L.vec(K[:, 0], K[:, 1]), XV, np.maximum(10, x[:, 3] / 2))])
    n = np.where(M.DEC > 0, cn["nvss"], cn["racs_low"]); ok = np.where(M.DEC > 0, A["nvss"], A["racs_low"]); z = M.DEC[ok] > 0; lv = np.where(z, n[ok][z].mean(), n[ok][~z].mean()); X = np.column_stack([z * 1., ~z * 1.] + [M.VC[ok, i] * lv for i in range(3)]); f = lambda p: p[2:5]
    p = f(M.solve(n[ok], X)[0]); C = M.jack(n[ok], X, ok, f); r = np.array([M.G(e) for e in np.eye(3)]).T; R["radio, nearby removed"] = (r @ p, r @ C @ r.T, .004445); return R


def frame(s, extra=None, sM=0., fr="CMB", groups=None):
    """Residual velocity of the supernova sample relative to the CMB frame: GLS with free offset and expansion history
    (Omega_m, Omega_L linearised about 0.315, 0.685). extra: additional covariance;
    fr: frame of the input redshifts; groups: labels that each get their own magnitude offset."""
    z, zh = s.z[fr], s.zh; mu = lambda a, b, zz=z: T.exact_mu(zz, zh, a, b); b = mu(.315, .685); h = 1e-3
    g = (mu(.315, .685, z + h * (1 + z)) - mu(.315, .685, z - h * (1 + z))) / (2 * h) / G                                      # exact_mu holds zhel fixed
    X = np.column_stack([s.n * g[:, None], np.ones(s.N), (mu(.325, .685) - mu(.305, .685)) / .02, (mu(.315, .695) - mu(.315, .675)) / .02] + ([s.des * 1.] if s.des.any() and not s.des.all() else []))
    if groups is not None: u = [i for i in np.unique(groups) if 3 <= (groups == i).sum() < s.N]; X = np.column_stack([X[:, :6]] + [1. * (groups == i) for i in u[1:]])
    W = np.linalg.inv(s.C + (0 if extra is None else extra) + sM ** 2 * np.eye(s.N)); F = np.linalg.inv(X.T @ W @ X); return F @ X.T @ W @ (s.m - b), F, g


if __name__ == "__main__":
    R = counts(); print("== 1. do the two count dipoles agree?"); vel = {}
    for k, (d, C, D0) in R.items():
        v, Cv = d / D0 * 369.82, C * (369.82 / D0) ** 2; e = v - VC; vel[k] = (v, Cv); I = d - D0 * Q.CDIR; out[k] = dict(v=v.tolist(), cov=Cv.tolist(), excess=S(e @ np.linalg.solve(Cv, e), 3), I=I.tolist())
        print(f"{k:24s} if motion: {np.linalg.norm(v):5.0f}+-{(np.trace(Cv)/3)**.5:.0f} km/s towards {lb(v)}, extra DV={np.linalg.norm(e):.0f} towards {lb(e)}, {out[k]['excess']:.1f}s | as intrinsic excess {1e3*np.linalg.norm(I):.1f}e-3")
    (v1, C1), (v2, C2) = vel.values(); (d1, K1, a1), (d2, K2, a2) = R.values(); I1, I2 = d1 - a1 * Q.CDIR, d2 - a2 * Q.CDIR
    for t, x, A, y, B, ref in (("one velocity", v1, C1, v2, C2, VC), ("one intrinsic dipole", I1, K1, I2, K2, 0 * VC)):
        w1, w2 = np.linalg.inv(A), np.linalg.inv(B); Cj = np.linalg.inv(w1 + w2); j = Cj @ (w1 @ x + w2 @ y); q = (x - y) @ np.linalg.solve(A + B, x - y); e = j - ref; out[t] = dict(v=j.tolist(), cov=Cj.tolist(), agree=S(q, 3), excess=S(e @ np.linalg.solve(Cj, e), 3))
        print(f"{t:24s} disagree by {out[t]['agree']:.1f}s; combined {np.linalg.norm(j):.4g}+-{(np.trace(Cj)/3)**.5:.2g} towards {lb(j)}; differs from CMB-only by {out[t]['excess']:.1f}s")
    DV = {k: v[0] - VC for k, v in vel.items()}; DV["both"] = np.array(out["one velocity"]["v"]) - VC; CV = {k: v[1] for k, v in vel.items()}; CV["both"] = np.array(out["one velocity"]["cov"])
    print("\n== 2. is that extra velocity there in supernovae?")
    for nm in ("P+", "DES"):
        d = T.load(nm); V = T.velocity_cov(d)
        for lo, hi in ((.023, 2.3), (.05, 2.3), (.1, 2.3), (.05, .15), (.15, 2.3)):
            s = T.Set(d, lo, hi)
            for tag, ex in (("", None), (" + LCDM motions", V[np.ix_(s.k, s.k)])):
                if ex is None and lo != .05: continue
                p, F, g = frame(s, ex); u, Cu = p[:3], F[:3, :3]; rec = out[f"{nm} {lo}-{hi}{tag}"] = dict(N=int(s.N), v=u.tolist(), cov=Cu.tolist(), nonzero=S(u @ np.linalg.solve(Cu, u), 3)); txt = ""
                for k, w in DV.items():
                    h = w / np.linalg.norm(w); W = np.linalg.inv(Cu); sf = (w @ W @ w) ** -.5; f = (w @ W @ u) * sf ** 2; cc = Cu + CV[k]; rec[k] = dict(frac=float(f), err=float(sf), rejected=float((1 - f) / sf), vector=S((u - w) @ np.linalg.solve(cc, u - w), 3)); txt += f" | {k[:7]}: {f:+.2f}+-{sf:.2f} of it, full size off by {(1-f)/sf:.1f}s"
                print(f"{nm:4s} {lo}<z<{hi}{tag:15s} N={s.N:4d} velocity {np.linalg.norm(u):4.0f} ({rec['nonzero']:.1f}s){txt}", flush=True)
    print("\n== 3. would we see it? uncorrected redshifts must show our own 370 km/s towards (264,+48)"); P = T.load("P+"); V = T.velocity_cov(P)
    sv = np.genfromtxt(f"{T.D.SNE}/PantheonPlus/Pantheon+SH0ES.dat", names=True, dtype=None, encoding=None)["IDSURVEY"]
    def line(tag, s, ex, ref, **kw):
        p, F, _ = frame(s, ex, **kw); u, W = p[:3], np.linalg.inv(F[:3, :3]); sf = (ref @ W @ ref) ** -.5; f = float((ref @ W @ u) * sf ** 2); out[tag] = dict(N=int(s.N), v=u.tolist(), frac=f, err=float(sf)); print(f"  {tag:58s} {f:+.2f}+-{sf:.2f}   zero off by {f/sf:+.1f}s, full size by {(1-f)/sf:+.1f}s")
    w = DV["quasars"]
    for lo in (.023, .03, .05):
        s = T.Set(P, lo, 2.3); ex = V[np.ix_(s.k, s.k)]; line(f"z>{lo}: our known motion, heliocentric redshifts", s, ex, VC, fr="hel"); line(f"z>{lo}: extra motion (quasars), CMB redshifts", s, ex, w); line(f"z>{lo}: extra motion, free offset per survey", s, ex, w, groups=sv[s.k]); line(f"z>{lo}: extra motion, published flow corrections", s, None, w, fr="HD")
    json.dump(out, open("results/rest_frame.json", "w"), indent=1)
