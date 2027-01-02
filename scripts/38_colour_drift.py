"""Can a drift of the W1-W2 zero point across the sky explain why colour slices of CatWISE have different dipoles?
A colour shift e.n moves objects across slice edges: dN/N = e.n [p(lo) - p(hi)] / N_slice, known from the colour histogram.
Model: each slice = own expected motion + one common extra dipole D + that response times e. D is what calibration cannot explain."""
import importlib.util, json, os
import numpy as np, healpy as hp
H = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("q", os.path.join(H, "25_quasar_dipole.py")); Q = importlib.util.module_from_spec(sp); sp.loader.exec_module(Q); out = {}


def joint(d, I, r, e, c, drift=True):
    """d, I: slice dipoles and inverse covariances; r: response to a colour shift; e: expected motion dipole."""
    Y = d - e[:, None] * c; A = [np.hstack([np.eye(3), x * np.eye(3)]) if drift else np.eye(3) for x in r]; F = sum(a.T @ i @ a for a, i in zip(A, I)); K = np.linalg.inv(F); v = K @ sum(a.T @ i @ y for a, i, y in zip(A, I, Y)); ch = sum((y - a @ v) @ i @ (y - a @ v) for a, i, y in zip(A, I, Y)); return v, K, float(ch), 3 * len(d) - len(v)


if __name__ == "__main__":
    c = Q.catwise(); ok = ~Q.grow(Q.count(c) == 0) & (abs(Q.B) > 30) & ~Q.exclusion(); w1, col, al = c["w1"], c["w12"], c["alpha_W1"]; p = hp.ang2pix(Q.NS, c["l"], c["b"], lonlat=True); b = w1 <= 16.4; use = ok[p] & b; lb = lambda v: "({:.0f},{:+.0f})".format(*[float(np.ravel(x)[0]) for x in hp.vec2ang(v, lonlat=True)])
    dens = lambda x, lo=False: (use & (col > (x if lo else x - .01)) & (col < x + .01)).sum() / (.01 if lo else .02)
    for nm, e in (("5 slices", [.8, .9, 1., 1.1, 1.2, 9]), ("8 slices", [.8, .85, .9, .95, 1., 1.1, 1.2, 1.3, 9]), ("4 slices", [.8, .95, 1.1, 1.25, 9])):
        d, I, r, ex = [], [], [], []
        for x, y in zip(e[:-1], e[1:]):
            k = (col >= x) & (col < y); D, C, *_ = Q.fit(np.bincount(p[k & b], minlength=Q.NP).astype(float), ok, temp=[abs(Q.ELAT)]); d.append(D); I.append(np.linalg.inv(C)); r.append((dens(x, x == .8) - (dens(y) if y < 5 else 0)) / (use & k).sum()); ex.append(Q.expected(w1[k], al[k], 16.4)[0])
        d, r, ex = np.array(d), np.array(r), np.array(ex); print(f"{nm}: response to a 1 mmag colour shift, x1e-3: {r.round(1)}")
        for drift in (False, True):
            v, K, ch, n = joint(d, I, r, ex, Q.CDIR, drift); D, KD = v[:3], K[:3, :3]; W = np.linalg.inv(KD); s = (Q.CDIR @ W @ Q.CDIR) ** -.5; a = Q.CDIR @ W @ D * s * s; o = dict(chi2=ch, dof=n, misfit=Q.sig(ch, n), D=D.tolist(), cov=KD.tolist(), extra_sigma=Q.sig(D @ W @ D, 3), along=float(a), err=float(s)); txt = ""
            if drift: o["drift_mmag"] = (1e3 * v[3:]).tolist(); o["drift_sigma"] = Q.sig(v[3:] @ np.linalg.solve(K[3:, 3:], v[3:]), 3); txt = f"; drift {1e3*np.linalg.norm(v[3:]):.1f} mmag at {lb(v[3:])}, {o['drift_sigma']:.1f}s"
            out[f"{nm} drift={drift}"] = o; print(f"   {'with' if drift else 'no  '} drift: chi2 {ch:.0f}/{n} (misfit {o['misfit']:.1f}s); extra dipole beyond 370 km/s {1e3*np.linalg.norm(D):.1f} at {lb(D)}, {o['extra_sigma']:.1f}s, along CMB {1e3*a:+.1f}+-{1e3*s:.1f}{txt}")
    json.dump(out, open("results/colour_drift.json", "w"), indent=1)
