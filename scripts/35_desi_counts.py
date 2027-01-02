"""Number-count dipole of the DESI DR1 quasars, step by step: raw counts, divided by the randoms (where DESI looked),
with completeness/imaging weights, and with free levels per photometric region and imaging maps. Errors: 15-degree sky patches."""
import importlib.util, json, os
import numpy as np, healpy as hp
from astropy.io import fits
H = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("d", os.path.join(H, "30_desi_redshift_dipole.py")); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
NS = 64; NP = hp.nside2npix(NS); out = {}; V = np.array(hp.pix2vec(NS, np.arange(NP))).T; PATCH = hp.vec2pix(4, *V.T)


def dipole(y, e, X, ok):
    """y = e (X c)(1 + n.d): linear in (level, dipole, templates), weight 1/e; patch jackknife."""
    A = np.column_stack([V[ok]] + X(ok)) * e[ok, None]; w = 1 / e[ok]; P = PATCH[ok]; U = np.unique(P); nl = X.levels
    F = np.array([(A[P == u].T * w[P == u]) @ A[P == u] for u in U]); B = np.array([(A[P == u].T * w[P == u]) @ y[ok][P == u] for u in U]); mean = y[ok].sum() / e[ok].sum()
    f = lambda a, b: np.linalg.lstsq(a, b, rcond=1e-12)[0][:3] / mean
    d = f(F.sum(0), B.sum(0)); J = np.array([f(F.sum(0) - a, B.sum(0) - b) for a, b in zip(F, B)]); J -= J.mean(0); return d, J.T @ J * (len(U) - 1) / len(U)


if __name__ == "__main__":
    d = M.load(("RA", "DEC", "Z", "WEIGHT", "WEIGHT_COMP", "WEIGHT_SYS", "WEIGHT_ZFAIL")); k = (d["Z"] > .8) & (d["Z"] < 2.1); p = hp.ang2pix(NS, d["RA"], d["DEC"], lonlat=True); raw = np.bincount(p[k], minlength=NP).astype(float)
    cnt = lambda w: np.bincount(p[k], w[k], NP); ran = np.zeros(NP); rw = np.zeros(NP); r1 = np.zeros(NP); reg = np.full(NP, -1)
    for i, c in enumerate(("NGC", "SGC")):
        t = fits.open(f"{M.D}/QSO_{c}_0_clustering.ran.fits", memmap=True)[1].data; z = np.array(t["Z"], float); q = hp.ang2pix(NS, np.array(t["RA"], float), np.array(t["DEC"], float), lonlat=True); s = (z > .8) & (z < 2.1); ph = np.array(t["PHOTSYS"]).astype(str) == "N"; f = d["WEIGHT"][(d["reg"] == 2) == (i == 1)].sum() / np.array(t["WEIGHT"], float).sum()
        ran += np.bincount(q, minlength=NP); rw += np.bincount(q[s], np.array(t["WEIGHT"], float)[s] * f, NP); r1 += np.bincount(q[s], np.array(t["WEIGHT"], float)[s], NP); n = np.bincount(q[ph], minlength=NP) * 2 > np.bincount(q, minlength=NP); has = np.bincount(q, minlength=NP) > 0; reg[has] = np.where(n[has], 0, 1 + i)
    full = np.median(ran[ran > 0]); seen = ran > 0; good = ran > .5 * np.percentile(ran[seen], 90); print(f"cells touched {seen.sum()}, well covered {good.sum()} ({100*good.mean():.0f}% of sky)")
    IM = {r: fits.getdata(f"{M.D}/QSO_mapprops_healpix_nested_nside256_{r}.fits", 1) for r in "NS"}; L = ["EBV", "STARDENS", "PSFDEPTH_G", "PSFDEPTH_R", "PSFDEPTH_Z", "PSFDEPTH_W1", "PSFDEPTH_W2"]; T = np.zeros((NP, len(L)))
    for j, l in enumerate(L):
        for r in "NS":
            v = np.array(IM[r][l], float); v[~np.isfinite(v)] = 0; u = hp.ud_grade(v, NS, order_in="NESTED", order_out="RING"); o = good & ((reg == 0) == (r == "N")); a, b = np.percentile(u[o], [1, 99]); x = np.clip(u, a, b); T[o, j] = (x[o] - x[o].mean()) / x[o].std()
    def design(levels, maps):
        def X(ok): return ([1. * (reg[ok] == i) for i in range(3)] if levels else [np.ones(ok.sum())]) + ([T[ok, j] for j in range(len(L))] if maps else [])
        X.levels = 3 if levels else 1; return X
    one = np.ones(NP); rn = ran / ran[good].mean(); wr = rw / rw[good].mean(); w1 = r1 / r1[good].mean(); full_w = cnt(d["WEIGHT"])
    for tag, y, e, lv, mp, ok in (("raw counts, every touched cell", raw, one, 0, 0, seen), ("weighted counts, every touched cell", full_w, one, 0, 0, seen), ("weighted counts, well-covered cells", full_w, one, 0, 0, good), ("  completeness-corrected / area", cnt(d["WEIGHT_COMP"] * d["WEIGHT_ZFAIL"]), rn, 0, 0, good), ("  + imaging weights", cnt(d["WEIGHT_COMP"] * d["WEIGHT_ZFAIL"] * d["WEIGHT_SYS"]), rn, 0, 0, good), ("  / DESI weighted randoms", full_w, w1, 0, 0, good), ("  same, caps forced equal", full_w, wr, 0, 0, good), ("  + level per region", full_w, wr, 1, 0, good), ("  + level per region + imaging maps", full_w, wr, 1, 1, good)):
        D, C = dipole(y, e, design(lv, mp), ok); W = np.linalg.inv(C); s = (M.CC @ W @ M.CC) ** -.5; a = M.CC @ W @ D * s * s; out[tag.strip()] = dict(d=D.tolist(), cov=C.tolist(), along=float(a), err=float(s)); print(f"{tag:38s}: dipole {1e3*np.linalg.norm(D):6.1f} at {M.lb(D)}, errors {(1e3*np.sqrt(np.diag(C))).round(1)} | along CMB {1e3*a:+6.1f}+-{1e3*s:.1f} (x1e-3)", flush=True)
    json.dump(out, open("results/desi_counts.json", "w"), indent=1)
