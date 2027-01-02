"""Does the excess look the same in independent slices of CatWISE (colour, brightness) and of the radio surveys (flux)?
Motion leaves the colour of a power-law spectrum unchanged, so every colour slice should show the same extra speed."""
import importlib.util, json, os
import numpy as np, healpy as hp
H = os.path.dirname(os.path.abspath(__file__)); out = {}
def mod(f): sp = importlib.util.spec_from_file_location("m" + f[:2], os.path.join(H, f)); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
M = mod("27_radio_dipole.py"); Q = M.Q


def compare(tag, R):
    """R: (name, dipole, covariance, expected, direction of the CMB in the same coordinates)."""
    c = R[0][4]; res = {}
    for nm, h in (("one speed", lambda e: e), ("370 km/s + one common extra", lambda e: 1.)):
        y = [d if nm == "one speed" else d - e * c for _, d, _, e, _ in R]; I = [np.linalg.inv(C) for _, _, C, _, _ in R]; F = sum(h(r[3]) ** 2 * i for r, i in zip(R, I)); v = np.linalg.solve(F, sum(h(r[3]) * i @ a for r, i, a in zip(R, I, y))); ch = float(sum((a - h(r[3]) * v) @ i @ (a - h(r[3]) * v) for r, i, a in zip(R, I, y))); k = 3 * len(R) - 3; res[nm] = (ch, k, Q.sig(ch, k))
    print(f"{tag}: one speed for all: chi2 {res['one speed'][0]:.0f}/{k} ({res['one speed'][2]:.1f}s); one common extra dipole: {res['370 km/s + one common extra'][0]:.0f}/{k} ({res['370 km/s + one common extra'][2]:.1f}s)"); out[tag] = dict(tests=res, slices=[dict(name=r[0], d=r[1].tolist(), cov=r[2].tolist(), expected=r[3]) for r in R])


def line(nm, d, C, e, c, gal=lambda v: v):
    W = np.linalg.inv(C); s = (c @ W @ c) ** -.5; a = c @ W @ d * s * s; l, b = hp.vec2ang(gal(d), lonlat=True); print(f"   {nm:18s} dipole {1e3*np.linalg.norm(d):5.1f} at ({l[0]:3.0f},{b[0]:+3.0f}) expected {1e3*e:.1f}, along CMB {1e3*a:5.1f}+-{1e3*s:.1f}")


if __name__ == "__main__":
    c = Q.catwise(); ok = ~Q.grow(Q.count(c) == 0) & (abs(Q.B) > 30) & ~Q.exclusion(); w1, col, al = c["w1"], c["w12"], c["alpha_W1"]; p = hp.ang2pix(Q.NS, c["l"], c["b"], lonlat=True); use = ok[p]; T = [abs(Q.ELAT), Q.mean_map(c, c["ebv"]), np.log(np.maximum(Q.mean_map(c, c["w1cov"]), 1))]
    def sl(nm, k, D): d, C, *_ = Q.fit(np.bincount(p[k], minlength=Q.NP).astype(float), ok, temp=T); line(nm, d, C, D, Q.CDIR); return nm, d, C, D, Q.CDIR
    b = w1 <= 16.4; e = [.8, .9, 1., 1.1, 1.2, 3.]; R = [sl(f"W1-W2 {x}-{y}", b & (col >= x) & (col < y), Q.expected(w1[(col >= x) & (col < y)], al[(col >= x) & (col < y)], 16.4)[0]) for x, y in zip(e[:-1], e[1:])]; compare("CatWISE by colour", R); compare("CatWISE by colour, W1-W2<1.1 only", R[:3])
    e = [9, 15.2, 15.7, 16.05, 16.4]; D = Q.expected(w1, al, 16.4)[0]
    def both(x, y):                                                                 # slope at both edges: a magnitude slice gains at the faint end and loses at the bright end
        n = lambda m: (use & (w1 > m - .03) & (w1 < m + .03)).sum() / .06; k = use & (w1 > x) & (w1 <= y); g = (n(y) - (n(x) if x > 9 else 0)) / k.sum() * 2.5 / np.log(10); return Q.BETA * (2 + g * (1 - al[k].mean()))
    R = [sl(f"W1 {x}-{y}", (w1 > x) & (w1 <= y), both(x, y)) for x, y in zip(e[:-1], e[1:])]; compare("CatWISE by brightness", R)
    for s in ("nvss", "racs_low"):
        d, k = M.load(s), M.sky(s, M.load(s)); R = []; G = lambda v: M.G(np.reshape(v, (3, 1))).ravel(); S = d[:, 2]; u = k[hp.ang2pix(M.NS, d[:, 0], d[:, 1], lonlat=True)]
        for x, y in ((20, 35), (35, 80), (80, 1e9)):
            n = M.cells(d[(S > x) & (S <= y)]); f = lambda q: (u & (S > q / 1.05) & (S < q * 1.05)).sum() / (2 * np.log(1.05)); g = (f(x) - (f(y) if y < 1e8 else 0)) / (u & (S > x) & (S <= y)).sum(); e = Q.BETA * (2 + g * 1.75); X = np.column_stack([np.ones(k.sum()), M.VC[k]]); h = lambda q: q[1:4] / q[0]; v = h(M.solve(n[k], X)[0]); C = M.jack(n[k], X, k, h); line(f"{s} {x}-{y:.0f} mJy", v, C, e, M.CC, G); R.append(("", v, C, e, M.CC))
        compare(f"{s} by flux", R)
    json.dump(out, open("results/slices.json", "w"), indent=1)
