"""Registered scoring of DESI's next BAO release. Do not edit after registration;
append amendments to PREDICTIONS.md instead.

    python predictions/score.py MEAN.txt COV.txt      (DESI/Cobaya file format)

The new release contains the DR2 galaxies, so each hypothesis predicts
  d3 ~ N( m + K (d2 - m),  C3 - K C2 K^T ),   K = C3 C2^-1,
averaged over its parameter posterior, which already uses DR2. Bins are matched to DR2
by quantity and |dz| < 0.05 (d2 is moved to the new z with the model ratio). A redshift
bin with no match, or whose errors did not shrink, is scored with K = 0 and flagged."""
import json, os, sys
import numpy as np
from scipy.stats import chi2 as X2
from detest import fast, data as D
from detest.background import horizons, C

HERE = os.path.dirname(os.path.abspath(__file__))
HYP = json.load(open(os.path.join(HERE, "hypotheses.json")))
NS = 1500


def bao(p, z, kind):
    H, DM = fast.G.solve(p[0], p[1] / 10, *p[3:])
    lz = np.log1p(z)
    return D.bao_theory(z, kind, np.interp(lz, fast.G.x, DM), np.interp(lz, fast.G.x, H), horizons(p[2] / 100, p[1] / 10)[1])


def draws(h, n=NS, seed=1):
    return np.random.default_rng(seed).multivariate_normal(HYP[h]["mean"], HYP[h]["cov"], n)


class Predictor:
    """Predictive distribution of the new data vector under each hypothesis."""

    def __init__(self, z, kind, cov, names=tuple(HYP)):
        z2, v2, k2, c2 = fast.Z, fast.V, fast.KIND, fast.COV
        n = len(z)
        K, src, self.flags = np.zeros((n, n)), -np.ones(n, int), []
        for zz in sorted(set(z)):
            i = np.where(z == zz)[0]
            j = [next((a for a in np.argsort(abs(z2 - zz)) if k2[a] == kind[b] and abs(z2[a] - zz) < .05), -1) for b in i]
            if -1 in j:
                self.flags.append(f"z={zz}: no DR2 match"); continue
            c3, c22 = cov[np.ix_(i, i)], c2[np.ix_(j, j)]
            k = c3 @ np.linalg.inv(c22)
            if np.linalg.eigvals(np.eye(len(i)) - k).real.min() < .05:
                self.flags.append(f"z={zz}: errors not meaningfully smaller than DR2"); continue
            K[np.ix_(i, i)] = k; src[i] = j
        C2 = np.zeros((n, n)); m = src >= 0
        C2[np.ix_(m, m)] = c2[np.ix_(src[m], src[m])]
        self.noise = cov - K @ C2 @ K.T
        self.noise = (self.noise + self.noise.T) / 2
        self.K, self.n, self.out = K, n, {}
        for h in names:
            X = []
            for p in draws(h):
                t = bao(p, z, kind)
                d2 = np.zeros(n)
                if m.any():
                    d2[m] = v2[src[m]] * t[m] / bao(p, z2, k2)[src[m]]
                X.append(t + K @ (np.where(m, d2, t) - t))
            X = np.array(X)
            self.out[h] = (X.mean(0), np.cov(X.T) + self.noise)

    def score(self, d):
        r = {}
        for h, (mu, Cv) in self.out.items():
            q = (d - mu) @ np.linalg.solve(Cv, d - mu)
            r[h] = dict(chi2=float(q), p=float(X2.sf(q, self.n)),
                        lnL=float(-.5 * (q + np.linalg.slogdet(2 * np.pi * Cv)[1])))
        return r


def verdict(s):
    """Registered rules."""
    lnB = s["evolving"]["lnL"] - max(s["offset"]["lnL"], s["high_tau"]["lnL"])
    call = ("evolving dark energy strongly favoured" if lnB > 5 else "evolving dark energy favoured" if lnB > 3 else
            "cosmological constant strongly favoured" if lnB < -5 else "cosmological constant favoured" if lnB < -3 else "inconclusive")
    status = {h: "REJECTED" if v["p"] < .0027 else "strained" if v["p"] < .05 else "ok" for h, v in s.items()}
    return lnB, call, status


if __name__ == "__main__":
    rows = [l.split() for l in open(sys.argv[1]) if l.strip() and l[0] != "#"]
    z, v = (np.array([float(r[i]) for r in rows]) for i in (0, 1))
    P = Predictor(z, np.array([r[2][:2] for r in rows]), np.loadtxt(sys.argv[2]))
    s = P.score(v)
    lnB, call, status = verdict(s)
    for f in P.flags: print("FLAG", f)
    for h in s: print(f"{h:10s} chi2={s[h]['chi2']:.1f}/{P.n}  p={s[h]['p']:.4f}  {status[h]}")
    print(f"ln B(evolving / best cosmological constant) = {lnB:+.2f}: {call}")
    print(f"ln B(high_tau / offset) = {s['high_tau']['lnL'] - s['offset']['lnL']:+.2f}")
