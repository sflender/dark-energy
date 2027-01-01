"""Ruler-free F_AP test with SDSS (BOSS/eBOSS BAO-only results) and DESI DR1, plus
goodness of fit for DESI DR2 with a per-bin systematic error."""
import importlib.util, json
import numpy as np
from scipy.stats import chi2 as X2, norm
from detest import data as D
def load(n, f):
    sp = importlib.util.spec_from_file_location(n, f); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
A = load("ap", "scripts/10_ap_only.py")
B = f"{D.ROOT}/bao_data/"


def fap(mean, cov):
    r = [l.split() for l in open(B + mean) if l.strip() and l[0] != "#"]
    C = np.loadtxt(B + cov); out = []
    for q in sorted({float(x[0]) for x in r}):
        i = [a for a, x in enumerate(r) if float(x[0]) == q and x[2][:2] == "DM"]; j = [a for a, x in enumerate(r) if float(x[0]) == q and x[2][:2] == "DH"]
        if i and j:
            i, j = i[0], j[0]; m, h = float(r[i][1]), float(r[j][1]); g = np.array([1 / m, -1 / h])
            out.append((q, m / h, m / h * np.sqrt(g @ C[np.ix_([i, j], [i, j])] @ g)))
    return out


lya = 1.0
for f in ("sdss_DR16_LYAUTO_BAO_DMDHgrid.txt", "sdss_DR16_LYxQSO_BAO_DMDHgrid.txt"):
    g = np.loadtxt(B + f); lya = lya * g[:, 2] / g[:, 2].max()
f = g[:, 0] / g[:, 1]; m = (f * lya).sum() / lya.sum()
s = ((f - m) ** 2 * lya).sum() / lya.sum()
sets = {"SDSS": fap("sdss_DR12_LRG_BAO_DMDH.dat", "sdss_DR12_LRG_BAO_DMDH_covtot.txt") + fap("sdss_DR16_LRG_BAO_DMDH.dat", "sdss_DR16_LRG_BAO_DMDH_covtot.txt")
        + fap("sdss_DR16_QSO_BAO_DMDH.txt", "sdss_DR16_QSO_BAO_DMDH_covtot.txt") + [(2.334, m, s ** .5)],
        "DESI DR1": fap("desi_2024_gaussian_bao_ALL_GCcomb_mean.txt", "desi_2024_gaussian_bao_ALL_GCcomb_cov.txt"),
        "DESI DR2": list(zip(A.zs, A.F, A.E))}
out = {}
for n, v in sets.items():
    A.zs, A.F, A.E = map(np.array, zip(*v)); N = len(v)
    for sy in ((0, .002, .01) if n == "DESI DR2" else (0,)):
        r = {m: A.fit(m, sys=sy) for m in ("lcdm", "timescape", "open", "rhct", "eds")}
        p = {m: float(X2.sf(c[0], N - (c[1] is not None))) for m, c in r.items()}
        out[f"{n} sys={sy}"] = {m: dict(chi2=r[m][0], p=p[m], par=r[m][1]) for m in r}
        print(f"{n} N={N} sys={100*sy}% ", {m: f"{r[m][0]:.1f} (p={p[m]:.1e}, {norm.isf(p[m]/2):.1f}s)" for m in r}, "LCDM Om", round(r["lcdm"][1], 3), "f", round(r["timescape"][1], 3))
    t = A.th("timescape", r["timescape"][1]); print("   z, data/timescape-1 %, error %:", [(round(float(a), 2), round(100 * float(b), 1), round(100 * float(c), 1)) for a, b, c in zip(A.zs, A.F / t - 1, A.E / A.F)])
json.dump(out, open("results/ap_sdss.json", "w"), indent=1, default=float)
