"""Does the case against timescape rest on one DESI point (LRG3+ELG1, z=0.934), and is that point trustworthy?
Statistic of scripts/17: pairs (D_M, D_H) with a free ruler in every bin, so only F_AP = D_M/D_H counts. Independent bins: chi2 adds up.
Sources: 2503.14738 table IV; 2608.27830 tables IX, XII; 2404.03000 table 15; SDSS files from CobayaSampler/bao_data."""
import contextlib, importlib.util, io, itertools, json, os, sys
import numpy as np
from scipy.stats import chi2 as X2, norm
from detest import data as D
def mod(n, f):
    sp = importlib.util.spec_from_file_location(n, f); m = importlib.util.module_from_spec(sp)
    with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(m)
    return m
c = mod("c17", "scripts/17_paper_checks.py"); M, G = c.M, c.g; sig = c.sig; lx = M.x
psig = lambda p: float(norm.isf(p / 2)) if p > 0 else float("inf")
CUR = {m: [M.dist(m, p) for p in G[m]] for m in G}                        # (D_M, D_H) curves on the z grid
at = lambda q, y: float(np.interp(np.log1p(q), lx, y)); OMF = (0.02237 + 0.12 + 0.000644) / 0.6736 ** 2; FID = M.dist("lcdm", OMF); KEY = 2


def pair(z, a, ea, b, eb, r): return z, np.array([a, b]), np.array([[ea * ea, r * ea * eb], [r * ea * eb, eb * eb]])
def alpha(z, iso, ei, ap, ea, r, sys=(.00221, .00329)):
    """(alpha_iso, alpha_AP) -> (D_M, D_H) in units that cancel in F_AP; alpha_AP = alpha_par/alpha_perp. DESI systematics added."""
    m, h = at(z, FID[0]), at(z, FID[1]); v = np.array([m * iso * ap ** (-1 / 3), h * iso * ap ** (2 / 3)]); J = np.array([[v[0] / iso, -v[0] / 3 / ap], [v[1] / iso, 2 * v[1] / 3 / ap]])
    S = np.array([[ei * ei, r * ei * ea], [r * ei * ea, ea * ea]]) + np.diag(np.square(sys)); return z, v, J @ S @ J.T


def table(z, v, C, m):
    """chi2 of one bin for every grid parameter of model m, its own ruler fitted."""
    W = np.linalg.inv(C); t = np.array([[at(z, a), at(z, b)] for a, b in CUR[m]]); a = t @ W @ v; return v @ W @ v - a * a / np.einsum("ki,ij,kj->k", t, W, t)
def fit(B, T=None):
    o = {}
    for m in G: s = sum(table(*b, m) for b in B) if T is None else T[m].sum(0); i = s.argmin(); o[m] = dict(chi2=float(s[i]), par=float(G[m][i]), sigma=sig(s[i], len(B) - 1))
    return o
F = lambda b: (b[1][0] / b[1][1], b[1][0] / b[1][1] * np.sqrt((lambda g: g @ b[2] @ g)(np.array([1 / b[1][0], -1 / b[1][1]]))))
show = lambda t, r, n: print(f"  {t:52s} N={n}  LCDM {r['lcdm']['chi2']:5.1f} ({r['lcdm']['sigma']:.1f}s)  timescape {r['timescape']['chi2']:5.1f} ({r['timescape']['sigma']:.1f}s, f_v={r['timescape']['par']:.2f})", flush=True)

DR2 = [(float(z), c.v[i], c.C[np.ix_(p, p)]) for i, (z, p) in enumerate(zip(c.A.zs, c.P))]
LRG3, ELG1 = pair(.922, 21.648, .178, 17.577, .213, -.406), pair(.955, 21.707, .335, 17.803, .297, -.462)
PRE = [alpha(.950, .9950, .0071, 1.0172, .0255, -.045), alpha(1.329, .9866, .0079, 1.0324, .0313, .285), alpha(1.828, .9932, .0181, .9631, .0666, -.203)]
PREF = [alpha(.903, .9932, .0088, 1.0116, .0334, .266), alpha(1.095, .9929, .0110, .9900, .0377, -.260), alpha(1.299, .9773, .0151, .9785, .0561, .222), alpha(1.490, .9885, .0141, 1.1065, .0648, .416), PRE[2]]
D1PRE = [alpha(.51, .9760, .0171, .9258, .0590, .2674), alpha(.706, .9505, .0191, 1.0332, .0769, .4130), alpha(.93, 1.0027, .0114, 1.0344, .0436, .2569), alpha(1.317, .9882, .0176, .9913, .0640, .0484)]


def smooth(B, k, deg):
    """Predict F_AP of bin k from the others: F/F_LCDM(0.3) = 1 + a x + b x^2, x = ln(1+z) (tends to 1 at z=0). Returns data, error, prediction, its error."""
    ref = M.dist("lcdm", .3); x = np.log1p([b[0] for b in B]); r = np.array([F(b)[0] / (at(b[0], ref[0]) / at(b[0], ref[1])) for b in B]); e = np.array([F(b)[1] / F(b)[0] for b in B]) * r
    o = np.arange(len(B)) != k; X = np.column_stack([x ** d for d in range(1, deg + 1)]); A = X[o] / e[o, None]; K = np.linalg.inv(A.T @ A); p = K @ A.T @ ((r[o] - 1) / e[o]); return float(r[k]), float(e[k]), float(1 + X[k] @ p), float(np.sqrt(X[k] @ K @ X[k])), float((((r - 1 - X @ p) / e)[o] ** 2).sum())
def cpl(B, k):
    """The same with flat w0wa: conditional F_AP of bin k given the other bins (importance-weighted random draws)."""
    r = np.random.default_rng(5); N = 20000; Om, w0, wa = r.uniform(.15, .6, N), r.uniform(-2, .5, N), r.uniform(-4, 2, N); z = np.linspace(0, 2.4, 481); E = np.sqrt(Om[:, None] * (1 + z) ** 3 + (1 - Om[:, None]) * np.exp(3 * (1 + w0 + wa)[:, None] * np.log1p(z) - 3 * wa[:, None] * z / (1 + z)))
    I = np.concatenate([np.zeros((N, 1)), np.cumsum((1 / E[:, 1:] + 1 / E[:, :-1]) / 2 * (z[1] - z[0]), 1)], 1); R = I * E; Fz = np.array([[np.interp(b[0], z, q) for b in B] for q in R]); d, e = np.array([F(b) for b in B]).T; o = np.arange(len(B)) != k
    w = np.exp(-.5 * (((Fz - d) / e)[:, o] ** 2).sum(1)) * (w0 + wa < 0); w /= w.sum(); m = w @ Fz[:, k]; return float(d[k]), float(e[k]), float(m), float((w @ (Fz[:, k] - m) ** 2) ** .5), float(1 / (w ** 2).sum())


def mocks(truth, N, seed=3):
    """Full chi2, all leave-one-outs and the key-point removal for simulated DR2 data sets from the best fit of `truth`."""
    rng = np.random.default_rng(seed); p = fit(DR2)[truth]["par"]; i = np.abs(G[truth] - p).argmin(); T = {m: [] for m in G}
    for z, v, C in DR2:
        t = np.array([at(z, CUR[truth][i][0]), at(z, CUR[truth][i][1])]); W = np.linalg.inv(C); s = t @ W @ v / (t @ W @ t); d = s * t + rng.standard_normal((N, 2)) @ np.linalg.cholesky(C).T
        for m in G:
            q = np.array([[at(z, a), at(z, b)] for a, b in CUR[m]])[::3]; a = d @ W @ q.T; T[m].append((np.einsum("ni,ij,nj->n", d, W, d)[:, None] - a * a / np.einsum("ki,ij,kj->k", q, W, q)).astype(np.float32))
    o = {}
    for m in G: S = sum(T[m]); o[m] = (S.min(1), np.array([(S - T[m][k]).min(1) for k in range(len(DR2))]).T)
    return o


if __name__ == "__main__":
    out = {}; n6 = len(DR2); nm = [f"{b[0]:.3f}" for b in DR2]; TB = {m: np.array([table(*b, m) for b in DR2]) for m in G}
    sub = lambda k: fit([DR2[i] for i in k], {m: TB[m][list(k)] for m in G})
    print("== 1. baseline (repository: 6.1 / 45.6, 5.7s; without 0.934: 4.6 / 15.3, 2.9s)"); out["full"] = full = sub(range(n6)); show("DR2", full, n6)
    for q in range(1, 4):
        r = {k: sub([i for i in range(n6) if i not in k]) for k in itertools.combinations(range(n6), q)}; out[f"leave_{q}_out"] = {"+".join(nm[i] for i in k): v for k, v in r.items()}; L = sorted(r, key=lambda k: r[k]["timescape"]["sigma"])
        print(f" leave {q} out: {len(r)} choices, timescape {r[L[0]]['timescape']['sigma']:.1f}s to {r[L[-1]]['timescape']['sigma']:.1f}s, LCDM worst {max(v['lcdm']['sigma'] for v in r.values()):.1f}s")
        for k in (L if q == 1 else L[:4]): show("without " + ", ".join(nm[i] for i in k), r[k], n6 - q)
    print("\n== 2. one constant but free ruler, all DR2 distances including the D_V point")
    Z, V, K, C = c.Z, c.V, c.K, c.C
    def ruler(keep):
        o = {}
        W = np.linalg.inv(C[np.ix_(keep, keep)])
        for m in G:
            t = np.array([[at(Z[i], a) if K[i] == "DM" else at(Z[i], b) if K[i] == "DH" else (Z[i] * at(Z[i], a) ** 2 * at(Z[i], b)) ** (1 / 3) for i in keep] for a, b in CUR[m]]); v = V[keep]; a = t @ W @ v; s = v @ W @ v - a * a / np.einsum("ki,ij,kj->k", t, W, t); i = s.argmin(); o[m] = dict(chi2=float(s[i]), par=float(G[m][i]), sigma=sig(s[i], len(keep) - 2))
        return o
    out["ruler"] = {"all": ruler(np.arange(len(Z)))}; show("all", out["ruler"]["all"], len(Z))
    for q in sorted(set(Z)): out["ruler"][f"without {q}"] = r = ruler(np.where(Z != q)[0]); show(f"without z={q}", r, int((Z != q).sum()))
    print("\n== 3. is z=0.934 odd? prediction from the other five bins, F_AP relative to LCDM(0.3)"); out["smooth"] = {}
    for deg in (1, 2, 3):
        for k in range(n6):
            a, e, p, ep, ch = smooth(DR2, k, deg); out["smooth"][f"deg{deg} {nm[k]}"] = dict(data=a, err=e, pred=p, prederr=ep, pull=(a - p) / np.hypot(e, ep)); print(f"  degree {deg}, z={nm[k]}: data {a:.3f}+-{e:.3f}, others predict {p:.3f}+-{ep:.3f}, pull {(a-p)/np.hypot(e, ep):+.1f}")
    a, e, p, ep, ne = cpl(DR2, KEY); out["cpl_key"] = dict(data=a, err=e, pred=p, prederr=ep, pull=(a - p) / np.hypot(e, ep), ess=ne); print(f"  flat w0wa: data {a:.3f}+-{e:.3f}, others predict {p:.3f}+-{ep:.3f}, pull {(a-p)/np.hypot(e, ep):+.1f} ({ne:.0f} effective draws)")
    for m in G:
        s = TB[m].sum(0) - TB[m][KEY]; w = np.exp(-.5 * (s - s.min())); w /= w.sum(); f = np.array([at(DR2[KEY][0], x) / at(DR2[KEY][0], y) for x, y in CUR[m]]); p = w @ f; ep = (w @ (f - p) ** 2) ** .5; a, e = F(DR2[KEY]); out[f"{m}_key"] = dict(pred=float(p), prederr=float(ep), pull=float((a - p) / np.hypot(e, ep))); print(f"  {m}: data {a:.3f}+-{e:.3f}, others predict {p:.3f}+-{ep:.3f}, pull {(a-p)/np.hypot(e, ep):+.1f}")
    print("\n== 4. replacing the key point, or the whole analysis"); R = lambda b: DR2[:KEY] + [b] + DR2[KEY + 1:]; D1 = mod("s12", "scripts/12_ap_sdss.py")
    lya = DR2[-1]; S = {"key bin from LRG3 galaxies only": R(LRG3), "key bin from ELG1 galaxies only": R(ELG1), "key bin before reconstruction": R(alpha(.950, .9950, .0071, 1.0172, .0255, -.045)),
         "DR2 z>0.8 before recon. + Lya": PRE + [lya], "DR2 z>0.8 before recon., finer bins + Lya": PREF + [lya], "  same + DR1 LRG1, LRG2 before recon.": D1PRE[:2] + PREF + [lya], "nothing reconstructed: DR2 z>0.8, DR1 below, Lya": D1PRE[:2] + PRE + [lya], "  same, without z=0.95": D1PRE[:2] + PRE[1:] + [lya], "DR1 before reconstruction + DR1 Lya": D1PRE + [pair(2.33, 39.708, .94, 8.523, .17, -.48)], "the same bins after reconstruction (unified + LRG1,2)": DR2[:2] + [pair(.950, 21.817, .158, 17.468, .203, -.373), pair(1.329, 27.742, .271, 14.042, .220, -.404), pair(1.828, 34.222, 1.028, 10.769, .539, -.451), lya]}
    for t, B in S.items(): out[t.strip()] = r = fit(B); show(t, r, len(B)); print("      data/best timescape - 1 (%):", [f"z={b[0]:.2f}: {100*(F(b)[0]/(lambda y: at(b[0], y[0])/at(b[0], y[1]))(M.dist('timescape', r['timescape']['par']))-1):+.1f}+-{100*F(b)[1]/F(b)[0]:.1f}" for b in B])
    print("  consistency: key bin from its own alphas", np.round(F(alpha(.934, .9886, .0046, 1.0237, .0157, -.099, (0, 0))), 4), "published", np.round(F(DR2[KEY]), 4))
    print("\n== 5. other surveys at z<1.1 against timescape (f_v=0.708) and LCDM (0.30): F_AP"); B = f"{D.ROOT}/bao_data/"
    g = np.loadtxt(B + "sdss_DR16_ELG_FSBAO_DMDHfs8gridlikelihood.txt"); f = g[:, 0] / g[:, 1]; w = g[:, 3] / g[:, 3].sum(); e1 = w @ f; e2 = (w @ (f - e1) ** 2) ** .5
    P = D1.sets["SDSS"][:3] + [(.845, float(e1), float(e2))]
    for (z, a, e), t in zip(P, ("BOSS", "BOSS", "eBOSS LRG", "eBOSS ELG (full shape + BAO)")):
        q = {m: (lambda y: at(z, y[0]) / at(z, y[1]))(M.dist(m, x)) for m, x in (("timescape", .708), ("lcdm", .3))}; out[f"sdss {z}"] = dict(F=a, err=e, **q); print(f"  z={z} {t}: {a:.3f}+-{e:.3f} | timescape {q['timescape']:.3f} ({(a-q['timescape'])/e:+.1f}s, {100*(a/q['timescape']-1):+.1f}%) LCDM {q['lcdm']:.3f} ({(a-q['lcdm'])/e:+.1f}s)")
    print("  key bin, DR1 against the data added since (assumes the added data are independent of DR1):"); t = at(.934, M.dist("timescape", .708)[0]) / at(.934, M.dist("timescape", .708)[1]); ff = at(.934, FID[0]) / at(.934, FID[1]); a1, e1_, a2, e2_ = 1.0262, .0278, 1.0237, .0157; w = e2_ ** -2 - e1_ ** -2; an = (a2 / e2_ ** 2 - a1 / e1_ ** 2) / w
    for k, (a, e) in {"DR1": (a1, e1_), "added since": (an, w ** -.5)}.items(): out["key " + k] = [100 * (ff / a / t - 1), 100 * ff / a / t * e / a]; print(f"    {k}: {out['key '+k][0]:+.1f}+-{out['key '+k][1]:.1f}% from timescape")
    def joint(v, C, zs):
        """Correlated bins: one free ruler per bin, solved together."""
        W = np.linalg.inv(C); r = {}
        for m in G:
            s = []
            for A, H in CUR[m]: X = np.zeros((len(v), len(zs))); X[2 * np.arange(len(zs)), np.arange(len(zs))] = [at(q, A) for q in zs]; X[2 * np.arange(len(zs)) + 1, np.arange(len(zs))] = [at(q, H) for q in zs]; b = X.T @ W @ v; s.append(v @ W @ v - b @ np.linalg.solve(X.T @ W @ X, b))
            i = int(np.argmin(s)); r[m] = dict(chi2=float(s[i]), par=float(G[m][i]), sigma=sig(s[i], len(zs) - 1))
        return r
    from scipy.linalg import block_diag; rd = lambda f: np.array([float(l.split()[1]) for l in open(B + f) if l.strip()]); bo = (rd("sdss_DR12_LRG_BAO_DMDH.dat"), np.loadtxt(B + "sdss_DR12_LRG_BAO_DMDH_covtot.txt")); eb = (rd("sdss_DR16_LRG_BAO_DMDH.dat"), np.loadtxt(B + "sdss_DR16_LRG_BAO_DMDH_covtot.txt"))
    for t, hi in (("SDSS galaxies z<0.8 + DESI z>1.1, no key bin", DR2[3:]), ("  check: with the key bin added", DR2[2:])): out[t.strip()] = r = joint(np.concatenate([bo[0], eb[0]] + [x[1] for x in hi]), block_diag(bo[1], eb[1], *[x[2] for x in hi]), [.38, .51, .698] + [x[0] for x in hi]); show(t, r, 3 + len(hi))
    print("\n== 6. how far must the key point move?"); z, v, C0 = DR2[KEY]; f0, ef = F(DR2[KEY]); out["shift"] = {}
    rest = {m: TB[m].sum(0) - TB[m][KEY] for m in G}; grid = np.arange(-.04, .2001, .001); sc = []
    for s in grid: b = (z, v * np.array([(1 + s) ** .5, (1 + s) ** -.5]), C0); sc.append([(rest[m] + table(*b, m)).min() for m in G])
    sc = np.array(sc); mm = list(G); L, TT = sc[:, mm.index("lcdm")], sc[:, mm.index("timescape")]
    for lev in (4, 3, 2): k = np.where([sig(x, 5) < lev for x in TT])[0]; out["shift"][f"timescape below {lev} sigma"] = float(grid[k[0]]) if len(k) else None
    i = TT.argmin(); eq = np.where(TT < L)[0]; out["shift"].update(best=float(grid[i]), best_sigma=sig(TT[i], 5), equal=float(grid[eq[0]]) if len(eq) else None, frac_err=float(ef / f0), lcdm_at_best=sig(L[i], 5)); print("  ", {k: (round(x, 3) if x is not None else None) for k, x in out["shift"].items()}, "| DESI systematic on alpha_AP 0.0033")
    print("  common shift of every F_AP that gives chi2 p>0.05, with / without the key bin:", end=" ")
    for tag, k in (("with", range(n6)), ("without", [0, 1, 3, 4, 5])):
        ok = [s for s in np.arange(0, .1201, .0025) if X2.sf(np.sum([table(DR2[i][0], DR2[i][1] * np.array([(1 + s) ** .5, (1 + s) ** -.5]), DR2[i][2], "timescape") for i in k], 0).min(), len(k) - 1) > .05]; out["shift"]["common " + tag] = float(ok[0]) if ok else None; print(tag, ok[0] if ok else None, end="; ")
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 100000; print(f"\n\n== 7. {N} simulated data sets per truth"); sg = lambda x, k: np.vectorize(lambda q: sig(q, k))(x)
    o7 = full["timescape"]["chi2"], out["leave_1_out"][nm[KEY]]["timescape"]["chi2"]; dk = o7[1] - out["leave_1_out"][nm[KEY]]["lcdm"]["chi2"]; rel = o7[1] / o7[0]
    for truth in G:
        r = mocks(truth, N); a, l = r["timescape"]; b, lb_ = r["lcdm"]; best = l.min(1); d1 = l[:, KEY] - lb_[:, KEY]; worst = (l - lb_).min(1)
        o = out["mock_" + truth] = dict(N=N, full_as_bad=float((a >= o7[0]).mean()), full_mean=float(a.mean()), loo_best_ge_obs=float((best >= o7[1]).mean()), key_removed_ge_obs=float((l[:, KEY] >= o7[1]).mean()), key_removed_delta_ge_obs=float((d1 >= dk).mean()), worst_loo_delta_ge_obs=float((worst >= dk).mean()), key_is_largest_drop=float((l.argmin(1) == KEY).mean()), drop_as_large=float((best / a <= rel).mean()), loo_sigma_median=float(np.median(sg(best[:4000], 4))), loo_sigma_68=[float(x) for x in np.percentile(sg(best[:4000], 4), [16, 84])], full_sigma_median=float(np.median(sg(a[:4000], 5))), key_sigma_median=float(np.median(sg(l[:4000, KEY], 4)))); print(f"  truth {truth}:", {k: (np.round(x, 5).tolist() if isinstance(x, list) else round(x, 5)) for k, x in o.items()})
    print(f"  observed: full {o7[0]:.1f}, key removed {o7[1]:.1f}, key-removed difference from LCDM {dk:.1f}")
    json.dump(out, open("results/timescape_key_point.json", "w"), indent=1)
