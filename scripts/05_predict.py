"""Derive the registered predictions for DESI's next BAO release.

Each hypothesis is fitted to today's data with the full CMB likelihood; its parameter
posterior (Gaussian) is pushed through the distance calculation to give BAO predictions.
Writes predictions/hypotheses.json, which predictions/score.py reads."""
import importlib, json
import numpy as np
from multiprocessing import Pool
import detest.cmb as cmb
from detest import fast
full = importlib.import_module("03_fullcmb")
SNAME = "DES-Dovekie"
#            model  free step  tau prior
H = {"evolving": ("cpl", False, (0.0544, 0.0073)),
     "offset": ("lcdm", True, (0.0544, 0.0073)),
     "high_tau": ("lcdm", False, (0.0544, 10.0))}


def go(k):
    m, step, tau = H[k]
    cmb.TAU = tau
    r = full.solve((SNAME, step, m))
    x, C = np.array(r["x"]), np.array(r["cov"])
    i = [0, 1, 2] + ([7, 8] if m == "cpl" else [])
    # to (h, 10 obc, 100 ob[, w0, wa]) used by detest.fast
    A = np.zeros((len(i), len(x)))
    A[0, 0] = 1; A[1, 1] = A[1, 2] = 10; A[2, 1] = 100
    for a, b in enumerate(i[3:]): A[3 + a, b] = 1
    mu = A @ x
    return k, dict(model=m, mean=mu.tolist(), cov=(A @ C @ A.T).tolist(), tau=x[3], tau_err=float(C[3, 3] ** .5),
                   Om=float((mu[1] / 10 + 0.06 / 93.14) / mu[0] ** 2), chi2=r["chi2"])


if __name__ == "__main__":
    with Pool(3) as P:
        out = dict(P.map(go, H))
    for k, v in out.items(): print(k, {a: np.round(b, 4).tolist() for a, b in v.items() if a not in ("cov", "model")}, "err", np.diag(v["cov"]).__pow__(.5).round(4))
    json.dump(out, open("predictions/hypotheses.json", "w"), indent=1)
