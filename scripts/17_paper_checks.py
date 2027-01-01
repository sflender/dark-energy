"""Checks for the paper: (1) exact version of the ruler-free test, with a separate free ruler in every
redshift bin fitted to (D_M, D_H) directly, so no Gaussian approximation for the ratio; (2) the
spread of results under LCDM and under timescape from simulated data; (3) single-bin pulls."""
import importlib.util, json
import numpy as np
from scipy.stats import chi2, norm
from detest import fast
sp = importlib.util.spec_from_file_location("ap", "scripts/10_ap_only.py")
A = importlib.util.module_from_spec(sp); sp.loader.exec_module(A); M = A.M
Z, V, K, C = fast.Z, fast.V, fast.KIND, fast.COV
sig = lambda c, k: float(norm.isf(chi2.sf(c, k) / 2)); out = {}
P = [(np.where((Z == q) & (K == "DM"))[0][0], np.where((Z == q) & (K == "DH"))[0][0]) for q in A.zs]
ix = np.array(P); off = C.copy()
for i, j in P: off[np.ix_([i, j], [i, j])] = 0
print("largest correlation between different redshift bins:", abs(off / np.sqrt(np.outer(np.diag(C), np.diag(C))))[np.ix_(ix.ravel(), ix.ravel())].max())
W = np.array([np.linalg.inv(C[np.ix_(p, p)]) for p in P])
G = {m: np.array([[[np.interp(np.log1p(q), M.x, d) for d in D] for q in A.zs] for D in (M.dist(m, p) for p in g)])
     for m, g in (("lcdm", np.linspace(.15, .6, 226)), ("timescape", np.linspace(.3, .97, 336)))}
g = {"lcdm": np.linspace(.15, .6, 226), "timescape": np.linspace(.3, .97, 336)}
def exact(v, t):
    a = np.einsum("...bi,bij,...bj->...b", t, W, v); b = np.einsum("...bi,bij,...bj->...b", t, W, t); c = np.einsum("...bi,bij,...bj->...b", v, W, v)
    return c - a * a / b
v = V[ix]
for m in G:
    c = exact(v, G[m]); i = c.sum(-1).argmin(); out["exact_" + m] = [float(c[i].sum()), float(g[m][i]), sig(c[i].sum(), 5)]
    ok = g[m][c.sum(-1) < c[i].sum() + 1]
    print(m, "exact chi2", c[i].sum().round(1), "p", g[m][i].round(3), ok[[0, -1]].round(3), "sigma", round(sig(c[i].sum(), 5), 2), "per bin", c[i].round(1), "| ratio version", np.round(A.fit(m)[:2], 3))
if __name__ == "__main__":
    rng = np.random.default_rng(1); L = np.linalg.cholesky(np.linalg.inv(W)); N = 20000
    for m, p, s in (("lcdm", out["exact_lcdm"][1], None), ("timescape", out["exact_timescape"][1], None)):
        t = G[m][np.argmin(abs(g[m] - p))]; s = np.einsum("bi,bij,bj->b", t, W, v) / np.einsum("bi,bij,bj->b", t, W, t); t = t * s[:, None]
        d = t + np.einsum("bij,nbj->nbi", L, rng.standard_normal((N, 6, 2)))
        r = {q: np.min([exact(d, T).sum(-1) for T in G[q]], 0) for q in G}
        D = r["timescape"] - r["lcdm"]; out["mock_" + m] = {"delta_mean": float(D.mean()), "delta_sd": float(D.std()), "frac_ge_obs": float((D >= out["exact_timescape"][0] - out["exact_lcdm"][0]).mean()), "gof_mean": float(r[m].mean())}
        print("truth", m, out["mock_" + m], "max delta", D.max().round(1))
    # (4) variants, all with the exact statistic
    def run(tag, v, Cs, keep=None, zs=A.zs):
        """Cs: list of 2x2 covariances."""
        global W
        keep = np.arange(len(zs)) if keep is None else np.array(keep)
        old, W = W, np.array([np.linalg.inv(c) for c in Cs])[keep]; r = {}
        for m in G:
            T = np.array([[[np.interp(np.log1p(q), M.x, d) for d in D] for q in np.array(zs)[keep]] for D in (M.dist(m, p) for p in g[m])])
            c = exact(v[keep], T).sum(-1); i = c.argmin(); r[m] = [float(c[i]), float(g[m][i]), sig(c[i], len(keep) - 1)]
        W = old; out[tag] = r
        print(f"{tag:34s}", {m: f"chi2 {a:.1f} par {b:.3f} {s:.1f}s" for m, (a, b, s) in r.items()})
    C2 = [C[np.ix_(p, p)] for p in P]
    def sysc(f): return [c + (f / 2) ** 2 * np.outer([a, -b], [a, -b]) for c, (a, b) in zip(C2, v)]   # error f on D_M/D_H
    run("DR2", v, C2)
    for f in (.002, .01, .02, .03): run(f"DR2 + {100*f:g}% per bin", v, sysc(f))
    for i, q in enumerate(A.zs): run(f"DR2 without z={q}", v, C2, [k for k in range(6) if k != i])
    v2, c2 = v.copy(), list(C2); v2[-1] = 39.32, 8.600; o = .225 * .33 * .066; c2[-1] = np.array([[.33 ** 2, o], [o, .066 ** 2]])
    run("DR2 + Lya full shape", v2, c2); run("DR2 + Lya full shape, no z=0.934", v2, c2, [0, 1, 3, 4, 5])
    from detest import data as D
    r = [l.split() for l in open(f"{D.ROOT}/bao_data/desi_2024_gaussian_bao_ALL_GCcomb_mean.txt") if l[0] != "#"]; C1 = np.loadtxt(f"{D.ROOT}/bao_data/desi_2024_gaussian_bao_ALL_GCcomb_cov.txt")
    Q = {}
    for i, a in enumerate(r): Q.setdefault(float(a[0]), {})[a[2][:2]] = i
    Q = {q: (k["DM"], k["DH"]) for q, k in sorted(Q.items()) if "DM" in k and "DH" in k}
    run("DR1", np.array([[float(r[i][1]) for i in k] for k in Q.values()]), [C1[np.ix_(k, k)] for k in Q.values()], zs=np.array(list(Q)))
    json.dump(out, open("results/paper_checks.json", "w"), indent=1)
