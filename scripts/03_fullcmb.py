"""Full-CMB fits by Gauss-Newton with CAMB. One job per (data, model, offset)."""
import json, os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from multiprocessing import Pool
from detest import fast, data as D
from detest.cmb import CMB, X0, STEP

WB = D.whiten(fast.COV)
GX = np.linspace(0, np.log1p(3.), 400)


class Like:
    def __init__(self, sn, offset):
        self.c = CMB()
        self.sn = D.SN(sn, offset=offset) if sn else None

    def res(self, p):
        r, cam = self.c.run(p)
        z = fast.Z
        DM = cam.comoving_radial_distance(z)
        rd = cam.get_derived_params()["rdrag"]
        b = D.bao_theory(z, fast.KIND, DM, cam.hubble_parameter(z), rd)
        out = [r, WB @ (b - fast.V)]
        if self.sn is not None:
            out.append(self.sn.residual(GX, np.r_[0, cam.comoving_radial_distance(np.expm1(GX[1:]))]))
        return np.concatenate(out)


def solve(job):
    name, offset, model = job
    L = Like(name, offset)
    n = 9 if model == "cpl" else 7
    x, st = X0[:n].copy(), STEP[:n]
    if name is None and model == "cpl":
        x[[0, 7, 8]] = .645, -.5, -1.5
    r = L.res(x); f = r @ r; t = time.time()
    for it in range(8):
        J = np.array([(L.res(x + st * e * .5) - r) / .5 for e in np.eye(n)]).T
        du = -np.linalg.lstsq(J, r, rcond=None)[0]
        s = 1.0
        while s > .1:                                  # backtracking
            rn = L.res(x + s * du * st); fn = rn @ rn
            if fn < f: break
            s /= 2
        gain = f - fn
        if gain > 0: x, r, f = x + s * du * st, rn, fn
        if gain < .03: break
    cov = np.linalg.inv(J.T @ J) * np.outer(st, st)
    return dict(sn=name, offset=offset, model=model, chi2=f, x=x.tolist(), err=np.diag(cov).clip(0).__pow__(.5).tolist(),
                cov=cov.tolist(), iters=it + 1, last_gain=gain, sec=time.time() - t)


if __name__ == "__main__":
    SNS = [None, "PantheonPlus", "Union3", "DESY5", "DES-Dovekie"]
    jobs = [(s, o, m) for s in SNS for o in (False, True) for m in ("lcdm", "cpl") if s or not o]
    R = []
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as P:
        for r in P.imap_unordered(solve, jobs, chunksize=1):
            R.append(r); print({k: (np.round(v, 4).tolist() if isinstance(v, (list, float)) else v) for k, v in r.items()}, flush=True)
            json.dump(R, open("results/fullcmb.json", "w"), indent=1)
