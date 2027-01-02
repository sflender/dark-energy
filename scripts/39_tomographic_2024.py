"""Can the tomographic redshift dipole of da Silveira Ferreira & Marra (arXiv:2403.14580) measure our speed? Their estimator removes a trial
speed from every redshift, THEN sorts into narrow bins, and picks the speed with the least scatter inside bins. We plant speeds in their own
kind of mocks (eBOSS DR16 QSO EZmocks) in two orders: redshift cut first and boost second, or, as in the real sky, boost first and cut second.
DIPOLE_DATA/eboss: DR16 clustering catalogues, mocks/ the realistic QSO EZmocks; TRD: clone of github.com/pdsferreira/tomographic-redshift-dipole (check only)."""
import ctypes, importlib.util, json, os, subprocess, sys, tempfile
import numpy as np, healpy as hp
from astropy.io import fits
C = 299792.458; H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.environ.get("DIPOLE_DATA", "/home/user/dipole_data"); R = hp.Rotator(coord=["C", "G"]); CD = np.ravel(hp.ang2vec(264.021, 48.253, lonlat=True)); MODE = {"equal-number bins": 0, "equal-width bins": 1, "fixed edges": 2}
lb = lambda v: "({:.0f},{:+.0f})".format(*[float(np.ravel(i)[0]) for i in hp.vec2ang(np.asarray(v), lonlat=True)])


def lib():
    so = os.path.join(tempfile.gettempdir(), f"tomographic_{os.getuid()}.so"); src = os.path.join(H, "tomographic.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.run(["cc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", "-o", so + f".{os.getpid()}", src, "-lm"], check=True); os.replace(so + f".{os.getpid()}", so)
    return ctypes.CDLL(so)


L = None
def chi2(S, v, nb, mode="equal-number bins", lo=0., hi=0.):
    """Sum over independent sources (caps) S = [(1+z, directions, weights)] for trial velocities v [km/s], shape (m, 3)."""
    global L; L = L or lib(); b = np.ascontiguousarray(np.atleast_2d(v) / C); t = np.zeros(len(b)); P = lambda a: np.ascontiguousarray(a, float).ctypes.data_as(ctypes.c_void_p); f = ctypes.c_double
    for z, h, w in S: z, h, w = (np.ascontiguousarray(a, float) for a in (z, h, w)); o = np.zeros(len(b)); L.chi2(P(z), P(h), P(w), len(z), P(b), len(b), nb, MODE[mode], f(1 + lo), f(1 + hi), P(o)); t += o
    return t


def best(S, nb, mode="equal-number bins", lo=0., hi=0., span=2400, steps=(400, 130, 40)):
    """Coarse-to-fine grid, as in their code."""
    c = np.zeros(3)
    for i, s in enumerate(steps): r = span if i == 0 else 1.5 * steps[i - 1]; x = np.arange(-np.floor(r / s), np.floor(r / s) + 1) * s; g = np.stack(np.meshgrid(x, x, x, indexing="ij"), -1).reshape(-1, 3) + c; c = g[chi2(S, g, nb, mode, lo, hi).argmin()]
    return c


def boost(S, v): return [(z / (1 + h @ (np.asarray(v) / C)) * (1 - np.sum(np.square(v)) / C ** 2) ** .5, h, w) for z, h, w in S]
def cut(S, lo, hi): return [tuple(a[(z > 1 + lo) & (z < 1 + hi)] for a in (z, h, w)) for z, h, w in S]
def eboss(f):
    o = []
    for c in ("NGC", "SGC"): t = fits.getdata(f"{ROOT}/eboss/{f.format(c)}", 1); o.append((1 + np.array(t["Z"], float), R(hp.ang2vec(np.array(t["RA"], float), np.array(t["DEC"], float), lonlat=True).T).T, np.array(t["WEIGHT_SYSTOT"], float) * t["WEIGHT_NOZ"] * t["WEIGHT_CP"]))
    return o
DATA, MOCK = "eBOSS_QSO_clustering_data-{}-vDR16.fits", "mocks/EZmock_realistic_eBOSS_QSO_{{}}_v7_{:04d}.dat.fits.gz"


def theirs(S, v, nb):
    """chi2 from the authors' own code, unchanged, except that np.inner returns a plain number (needed by numpy >= 2.5)."""
    sp = importlib.util.spec_from_file_location("z", os.path.join(os.environ.get("TRD", "/home/user/pdsferreira/tomographic-redshift-dipole"), "python_module", "z_dipoles.py")); Z = importlib.util.module_from_spec(sp); sp.loader.exec_module(Z)
    class N: __getattr__ = lambda s, k: getattr(np, k); inner = staticmethod(lambda a, b: float(np.sum(a * b)))
    Z.np = N(); Z.brute = lambda f, r, **k: (np.zeros(3), 0); a = [np.empty(len(S), object) for _ in range(3)]
    for i, s in enumerate(S):
        for j in range(3): a[j][i] = s[j]
    Z.z_dipole_estimator(*a, nb); return np.array([Z.chi2_binned(x / C) for x in v])


if __name__ == "__main__":
    import time; out = {}; S = eboss(DATA); v = np.random.default_rng(1).normal(0, 800, (12, 3)); a, b = chi2(S, v, 467), theirs(S, v, 467); print(f"our fast chi2 against the authors' code, 12 random speeds: largest relative difference {abs(a/b-1).max():.1e} (chi2 varies by {a.max()/a.min()-1:.1e})", flush=True)
    t = time.time(); N = int(sys.argv[1]) if len(sys.argv) > 1 else 20; lo, hi = .9, 2.1; V = 1000 * CD; r = {}
    for i in range(1, N + 1):
        M = eboss(MOCK.format(i))
        for mode, nb in (("equal-number bins", 400), ("equal-width bins", 400), ("fixed edges", 400)):
            for nm, X in (("nothing planted", cut(M, lo, hi)), ("cut, then boost", boost(cut(M, lo, hi), V)), ("boost, then cut", cut(boost(M, V), lo, hi))): r.setdefault((mode, nm), []).append(best(X, nb, mode, lo, hi))
        if i == 1: print(f"  {time.time()-t:.0f} s per mock", flush=True)
    print(f"\n{N} eBOSS quasar mocks, {lo}<z<{hi}, 1000 km/s planted towards the CMB dipole. Average over mocks:")
    for (mode, nm), x in r.items():
        x = np.array(x); z = np.array(r[(mode, "nothing planted")]); g = (x - z) @ CD; s = f"{nm:16s}: recovered speed along that direction {(x@CD).mean():+6.0f}+-{(x@CD).std(ddof=1)/N**.5:.0f}"; out[f"{mode}: {nm}"] = dict(v=x.tolist(), change=float(g.mean()), err=float(g.std(ddof=1) / N ** .5)); print(f"  {mode:18s} {s}" + ("" if nm[0] == "n" else f"; change {g.mean():+.0f}+-{g.std(ddof=1)/N**.5:.0f} of 1000"), flush=True)
    json.dump(out, open("results/tomographic_mocks.json", "w"), indent=1)
