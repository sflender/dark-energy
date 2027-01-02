"""Number-count dipole of radio sources in NVSS (1.4 GHz), RACS-low (0.89 GHz) and RACS-mid (1.37 GHz), with a test that
ignores every declination-dependent effect and a direct comparison of the flux scales. DIPOLE_DATA/radio holds the csv files."""
import importlib.util, json, os
import numpy as np, healpy as hp
from scipy.spatial import cKDTree
sp = importlib.util.spec_from_file_location("q", os.path.join(os.path.dirname(os.path.abspath(__file__)), "25_quasar_dipole.py")); Q = importlib.util.module_from_spec(sp); sp.loader.exec_module(Q)
R = os.path.join(Q.R, "radio"); NS = 32; NP = hp.nside2npix(NS); VC = np.array(hp.pix2vec(NS, np.arange(NP))).T; RA, DEC = hp.vec2ang(VC, lonlat=True)     # celestial maps here
G = hp.Rotator(coord=["C", "G"]); BG = np.degrees(np.arcsin(G(VC.T)[2])); LG = np.degrees(np.arctan2(G(VC.T)[1], G(VC.T)[0])); CC = hp.Rotator(coord=["G", "C"])(Q.CDIR.reshape(3, 1)).ravel()
_z = hp.ang2vec(47.37, 6.32, lonlat=True); SGB = np.degrees(np.arcsin(G(VC.T).T @ _z)); DEX = dict(nvss=.00435, racs_low=.00454, racs_mid=.00443)         # expected at 20 mJy, Boehme et al. 2025 table II
LIM = dict(nvss=(-39, 90), racs_low=(-78, 28), racs_mid=(-78, 28))


def load(n):
    f = f"{R}/{n}.npy"
    if not os.path.exists(f):
        d = np.genfromtxt(f"{R}/{n}.csv", delimiter=",", skip_header=0 if n == "nvss" else 1, usecols=(0, 1, 4)); d = d[np.isfinite(d).all(1)]; np.save(f, d)
    return np.load(f)


def cells(d): return np.bincount(hp.ang2pix(NS, d[:, 0], d[:, 1], lonlat=True), minlength=NP).astype(float)


def sky(n, d, bcut=10, spikes=True):
    """Survey area: declination limits with margin, off the plane, without cells that are nearly empty at 10 mJy, and
    without cells with a >6 sigma surplus at 20 mJy (Orion nebula, M87, Fornax A and other resolved sources)."""
    lo, hi = LIM[n]; c = cells(d[d[:, 2] > 10]); a = (DEC > lo + 1) & (DEC < hi - 1) & (abs(BG) > bcut); a &= c > .5 * np.median(c[a])
    c = cells(d[d[:, 2] > 20]); m = np.median(c[a]); return a & (c < m + 6 * np.sqrt(1.3 * m)) if spikes else a


def solve(y, X, it=6):
    lam = np.full(len(y), y.mean())
    for _ in range(it): F = (X.T / lam) @ X; F[np.diag_indices_from(F)] += 1e-9 * F.max(); p = np.linalg.solve(F, X.T @ (y / lam)); lam = np.maximum(X @ p, .05 * y.mean())
    return p, np.linalg.inv(F) * max(((y - lam) ** 2 / lam).sum() / (len(y) - X.shape[1]), 1), ((y - lam) ** 2 / lam).sum() / (len(y) - X.shape[1])


def jack(y, X, ok, f):
    """Delete-one-patch covariance (about 15 degree patches): keeps noise that is correlated between nearby cells."""
    P = hp.vec2pix(4, *VC[ok].T); u = [i for i in np.unique(P) if (P == i).sum() > 8]; E = np.array([f(solve(y[P != i], X[P != i], 3)[0]) for i in u]); E = E - E.mean(0); return E.T @ E * (len(u) - 1) / len(u)


def full(n, ok, D0, temps=()):
    X = np.column_stack([np.ones(ok.sum()), VC[ok]] + [(t[ok] - t[ok].mean()) / t[ok].std() for t in temps]); y = n[ok]; f = lambda p: p[1:4] / p[0]; p, _, o = solve(y, X); d = f(p); C = jack(y, X, ok, f); return pack(d, C, D0, y, o)


def pack(d, C, D0, y, o):
    e = d - D0 * CC; A = np.linalg.norm(d); W = np.linalg.inv(C); s = (CC @ W @ CC) ** -.5; fx = CC @ W @ d * s * s; l, b = hp.vec2ang(G(d.reshape(3, 1)).ravel(), lonlat=True)
    return dict(N=float(y.sum()), D=float(A), err=float((np.trace(C) / 3) ** .5), l=float(l[0]), b=float(b[0]), sep=float(np.degrees(np.arccos(d @ CC / A))), sigma=Q.sig(e @ W @ e, 3), fixed=float(fx), fixed_err=float(s), fixed_sigma=float((fx - D0) / s), over=float(o), vec=d.tolist(), expected=D0)


def equatorial(n, ok, D0, w=3., extra=None):
    """Free count level in every declination strip: blind to anything that depends on declination only. Measures the two
    dipole components in the equatorial plane, where almost all of the expected signal lies."""
    s = np.floor((DEC[ok] + 90) / w).astype(int); u = np.unique(s); S = (s[:, None] == u).astype(float); m = n[ok].mean()
    X = np.column_stack([VC[ok, 0] * m, VC[ok, 1] * m, S] + ([] if extra is None else [(extra[ok] - extra[ok].mean()) / extra[ok].std() * m])); f = lambda p: p[:2]; p, _, o = solve(n[ok], X); d = p[:2]
    C = jack(n[ok], X, ok, f); c = CC[:2] * D0; e = d - c; W = np.linalg.inv(C); h = CC[:2] / np.linalg.norm(CC[:2]); sd = (h @ W @ h) ** -.5; fx = h @ W @ d * sd * sd
    return dict(D=float(np.linalg.norm(d)), err=float((np.trace(C) / 2) ** .5), ra=float(np.degrees(np.arctan2(d[1], d[0])) % 360), expected=float(np.linalg.norm(c)), sigma=Q.sig(e @ W @ e, 2), fixed=float(fx), fixed_err=float(sd), fixed_sigma=float((fx - np.linalg.norm(c)) / sd), zero=Q.sig(d @ W @ d, 2), vec=d.tolist())


def show(t, r):
    w = f"({r['l']:4.0f},{r['b']:+3.0f}) {r['sep']:3.0f} deg from CMB" if "l" in r else f"RA {r['ra']:3.0f} (CMB 168)      "
    print(f"  {t:44s} D={1e3*r['D']:5.1f}+-{1e3*r['err']:.1f} {w} | expected {1e3*r['expected']:.1f}, off by {r['sigma']:.1f}s | along CMB {1e3*r['fixed']:5.1f}+-{1e3*r['fixed_err']:.1f} ({r['fixed_sigma']:+.1f}s)" + (f" N={r['N']/1e3:.0f}k" if "N" in r else ""), flush=True)


def merge(d, arcsec):
    """Join sources closer than arcsec into one (flux summed, flux-weighted position)."""
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    v = hp.ang2vec(d[:, 0], d[:, 1], lonlat=True); p = cKDTree(v).query_pairs(2 * np.sin(np.radians(arcsec / 3600) / 2), output_type="ndarray"); k, lab = connected_components(coo_matrix((np.ones(len(p)), (p[:, 0], p[:, 1])), shape=(len(d),) * 2), directed=False)
    S = np.bincount(lab, d[:, 2]); m = np.column_stack([np.bincount(lab, d[:, 2] * v[:, i]) for i in range(3)]); a, b = hp.vec2ang(m, lonlat=True); return np.column_stack([a, b, S])


if __name__ == "__main__":
    out = {}; K = {n: load(n) for n in DEX}; A = {n: sky(n, K[n]) for n in DEX}; cnt = lambda n, s, d=None: cells((K[n] if d is None else d)[(K[n] if d is None else d)[:, 2] > s])
    def rec(t, r): out[t] = r; show(t.split(": ")[1], r)
    for n in DEX:
        d, ok, D0 = K[n], A[n], DEX[n]; print(f"\n== {n}: {100*ok.mean():.0f}% of the sky"); rec(f"{n}: >20 mJy", full(cnt(n, 20), ok, D0)); rec(f"{n}: with Orion, M87 etc. kept in", full(cnt(n, 20), sky(n, d, spikes=False), D0))
        for s in (15, 30, 50): rec(f"{n}: >{s} mJy", full(cnt(n, s), ok, D0))
        for b in (20, 30): rec(f"{n}: |b|>{b}", full(cnt(n, 20), sky(n, d, b), D0))
        rec(f"{n}: without supergalactic plane (15 deg)", full(cnt(n, 20), ok & (abs(SGB) > 15), D0)); rec(f"{n}: linear+quadratic declination trend free", full(cnt(n, 20), ok, D0, [DEC ** 2])); m = merge(d, 120); rec(f"{n}: components within 2 arcmin merged", full(cnt(n, 20, m), ok, D0))
        print("  blind to declination:"); rec(f"{n}: strips, >20 mJy", equatorial(cnt(n, 20), ok, D0))
        for s in (15, 30, 50): rec(f"{n}: strips, >{s} mJy", equatorial(cnt(n, s), ok, D0))
        for b in (20, 30): rec(f"{n}: strips, |b|>{b}", equatorial(cnt(n, 20), sky(n, d, b), D0))
        rec(f"{n}: strips, merged", equatorial(cnt(n, 20, m), ok, D0)); rec(f"{n}: strips, no supergalactic plane", equatorial(cnt(n, 20), ok & (abs(SGB) > 15), D0))
    print("\n== flux scales compared in the overlap")
    T = {n: cKDTree(hp.ang2vec(K[n][:, 0], K[n][:, 1], lonlat=True)) for n in DEX}
    for a, b in (("nvss", "racs_mid"), ("nvss", "racs_low"), ("racs_low", "racs_mid")):
        ok = A[a] & A[b]; x = K[a]; va = T[a].data; near = lambda t, r, v: np.array(t.query_ball_point(v, 2 * np.sin(np.radians(r / 3600) / 2), return_length=True)); r, j = T[b].query(va, distance_upper_bound=np.radians(10 / 3600)); g = np.isfinite(r); i = np.where(g)[0]; j = j[g]
        iso = (near(T[a], 120, va[i]) == 1) & (near(T[b], 120, T[b].data[j]) == 1); i, j = i[iso], j[iso]; f1, f2 = x[i, 2], K[b][j, 2]; q = np.log(f2 / f1); q0 = np.median(q); gm = np.sqrt(f1 * f2 * np.exp(-q0)); u = (gm > 30) & (abs(q - q0) < .5); p = hp.ang2pix(NS, x[i, 0], x[i, 1], lonlat=True)[u]; q = q[u]
        N = np.bincount(p, minlength=NP).astype(float); y = np.bincount(p, q, NP) / np.maximum(N, 1); k = ok & (N > 0); s = np.floor((DEC[k] + 90) / 3).astype(int); S = (s[:, None] == np.unique(s)).astype(float)
        for t, X, c in (("full", np.column_stack([VC[k], np.ones(k.sum())]), 3), ("strips", np.column_stack([VC[k, :2], S]), 2)):
            w = N[k]; fit = lambda m: np.linalg.solve((X[m].T * w[m]) @ X[m] + 1e-9 * np.eye(X.shape[1]), X[m].T @ (w[m] * y[k][m]))[:c]; v = fit(np.ones(k.sum(), bool)); P = hp.vec2pix(4, *VC[k].T); E = np.array([fit(P != z) for z in np.unique(P)]); E -= E.mean(0); C = E.T @ E * (len(E) - 1) / len(E); h = CC[:c] / np.linalg.norm(CC[:c]); xs = .88
            out[f"ratio {b}/{a} {t}"] = dict(D=float(np.linalg.norm(v)), sigma=Q.sig(v @ np.linalg.solve(C, v), c), along=float(v @ h), along_err=float((h @ C @ h) ** .5), n=len(q), vec=v.tolist())
            print(f"  {b}/{a} [{t}] {len(q)/1e3:.0f}k pairs: flux-ratio dipole {100*np.linalg.norm(v):.2f}% ({out[f'ratio {b}/{a} {t}']['sigma']:.1f}s), along CMB {100*v@h:+.2f}+-{100*(h@C@h)**.5:.2f}% = count difference of {1e3*xs*(v@h):+.1f}e-3; scatter of cell means {100*np.std(y[k][N[k]>10]):.1f}%")
    print("\n== both hemispheres, no sky used twice (separate levels)")
    for s, n2 in ((20, "racs_low"), (20, "racs_mid"), (30, "racs_low")):
        for split in (-20, 0, 15):
            if s == 20 and n2 == "racs_low" and split == 0: J = (np.where(DEC > 0, cnt("nvss", s), cnt(n2, s)), np.where(DEC > 0, A["nvss"], A[n2]))
            n = np.where(DEC > split, cnt("nvss", s), cnt(n2, s)); ok = np.where(DEC > split, A["nvss"], A[n2]); D0 = (DEX["nvss"] + DEX[n2]) / 2; z = DEC[ok] > split
            m1, m2 = n[ok][z].mean(), n[ok][~z].mean(); lv = np.where(z, m1, m2); X = np.column_stack([z * 1., ~z * 1.] + [VC[ok, i] * lv for i in range(3)]); f = lambda p: p[2:5]; p, _, o = solve(n[ok], X); rec(f"joint: NVSS + {n2} split at {split}, >{s}", pack(f(p), jack(n[ok], X, ok, f), D0, n[ok], o))
        rec(f"joint: strips, NVSS + {n2}, >{s}", equatorial(np.where(DEC > 0, cnt("nvss", s), cnt(n2, s)), np.where(DEC > 0, A["nvss"], A[n2]), D0))
    print("\n== mock skies for NVSS + racs_low split at 0: only our motion, same mask and overdispersion"); r = np.random.default_rng(1); n, ok = J; o = out["joint: NVSS + racs_low split at 0, >20"]; z = DEC[ok] > 0; lv = np.where(z, n[ok][z].mean(), n[ok][~z].mean()); X = np.column_stack([z * 1., ~z * 1.] + [VC[ok, i] * lv for i in range(3)])
    lam = lv * (1 + VC[ok] @ CC * o["expected"]); H = np.linalg.solve((X.T / lv) @ X, X.T / lv)[2:5]
    for cl in (0., .002, .004):
        M = []
        for _ in range(4000): l = lam + lv * (VC[ok] @ r.normal(0, cl / 3 ** .5, 3)); M.append(H @ r.negative_binomial(l / (o["over"] - 1), 1 / o["over"]))
        M = np.array(M); e = np.array(o["vec"]) - M.mean(0); g = float(e @ np.linalg.solve(np.cov(M.T), e)); big = int((np.linalg.norm(M, axis=1) >= o["D"]).sum()); par = M @ CC; out[f"mock {cl}"] = dict(sigma=Q.sig(g, 3), n_as_large=big, along_sigma=float((np.array(o["vec"]) @ CC - par.mean()) / par.std()), n=len(M))
        print(f"  with clustering dipole {1e3*cl:.0f}e-3: recovered along CMB {1e3*par.mean():.1f}+-{1e3*par.std():.1f} (input {1e3*o['expected']:.1f}); {big} of {len(M)} as large as observed; {out[f'mock {cl}']['sigma']:.1f}s, along CMB {out[f'mock {cl}']['along_sigma']:.1f}s")
    json.dump(out, open("results/radio_dipole.json", "w"), indent=1)
