"""Simulated universes: how often does each hypothesis produce what we see?

Truths, each set to its own best fit to BAO + compressed CMB + DES-Dovekie:
  lcdm       cosmological constant, no calibration error
  lcdm_step  cosmological constant + low-z supernova magnitude step
  cpl        evolving dark energy, no calibration error
Usage: 02_mocks.py N
"""
import json, sys
import numpy as np
from multiprocessing import Pool
from detest import fast, data as D

NAME = "DES-Dovekie"
NJ = 300            # mocks that also get the (expensive) drop-one-BAO-bin test
A, B = D.SN(NAME), D.SN(NAME, offset=True)
LC, LB = np.linalg.cholesky(D.CMB_COV), np.linalg.cholesky(fast.COV)
ZB = sorted(set(fast.Z))


def stats(c, b, d, jack=True):
    """Delta chi2 (positive favours CPL) in several configurations."""
    def g(sn, **k):
        return fast.fit("lcdm", sn, c, b, d, **k)[0] - fast.fit("cpl", sn, c, b, d, **k)[0]
    nosn = g(None)
    return [g(A), g(B), nosn, nosn - min(g(None, drop=z) for z in ZB) if jack else np.nan]


def truth(t):
    if t == "cpl":
        p, s = fast.fit("cpl", A)[1], 0.0
    elif t == "lcdm":
        p, s = fast.fit("lcdm", A)[1], 0.0
    else:
        p = fast.fit("lcdm", B)[1]
        s = A.best_offset(fast.G.x, fast.observables(p)[2])[0]
    c, b, DM = fast.observables(p)
    return c, b, A.theory(fast.G.x, DM) + s * A.stepvec


def one(a):
    (c, b, d), seed = a
    r = np.random.default_rng(seed)
    return stats(c + LC @ r.standard_normal(3), b + LB @ r.standard_normal(13), d + A.L @ r.standard_normal(len(d)), jack=seed[2] < NJ)


if __name__ == "__main__":
    N = int(sys.argv[1])
    obs = stats(D.CMB_MU, fast.V, A.d)
    print("observed  full %.1f | free step %.1f | no SN %.1f | biggest single-BAO-bin drop %.1f" % tuple(obs))
    out = {"N": N, "observed": obs}
    with Pool(4) as P:
        for i, t in enumerate(("lcdm", "lcdm_step", "cpl")):
            T = truth(t)
            X = np.array(P.map(one, [(T, [7, i, k]) for k in range(N)], chunksize=10))
            np.save(f"results/mocks_{t}.npy", X)
            r = dict(p_full=(X[:, 0] >= obs[0]).mean(), p_nosn=(X[:, 2] >= obs[2]).mean(),
                     p_step_le=(X[:, 1] <= obs[1]).mean(),
                     p_pattern=((X[:, 0] >= obs[0]) & (X[:, 1] <= obs[1])).mean(),
                     # near the observed point in both statistics: relative support for hypotheses
                     p_near=((abs(X[:, 0] - obs[0]) < 3) & (abs(X[:, 1] - obs[1]) < 1.5)).mean(),
                     median_full=np.median(X[:, 0]), median_step=np.median(X[:, 1]),
                     p_bin_drop=(X[:NJ, 3] >= obs[3]).mean())
            out[t] = {k: float(v) for k, v in r.items()}
            print(t, {k: round(float(v), 4) for k, v in r.items()}, flush=True)
    json.dump(out, open("results/mocks.json", "w"), indent=1)
