"""Do bright stars (glare hides faint WISE sources) cause the CatWISE excess? Star counts from Gaia DR3 (12,288 cells of 3.4 sq. deg)
are added to the fit as a template. Radio sources are the control: starlight cannot hide them.
DIPOLE_DATA/stars/gX.csv: counts of phot_g_mean_mag < X per gaia_healpix_index(5, source_id)."""
import importlib.util, json, os
import numpy as np, healpy as hp
H = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("s", os.path.join(H, "34_dust_split.py")); S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S); M, Q = S.M, S.Q; out = {}
ROOT = os.environ.get("DIPOLE_DATA", "/home/user/dipole_data")


def stars(g):
    a = np.loadtxt(f"{ROOT}/stars/g{g}.csv", delimiter=",", skiprows=1).astype(int); m = np.zeros(hp.nside2npix(32)); m[a[:, 0]] = a[:, 1]; m = hp.reorder(m, n2r=True); t, f = hp.vec2ang(M.G.get_inverse()(Q.V.T).T); return hp.get_interp_val(m, t, f)


if __name__ == "__main__":
    ok = S.ok0; ecl, dust, b = S.ecl, S.dust, S.b; blue = b & (S.col < 1.1); P = hp.vec2pix(4, *Q.V.T); MAPS = [g for g in ("9", "11", "12.5", "14") if os.path.exists(f"{ROOT}/stars/g{g}.csv") and os.path.getsize(f"{ROOT}/stars/g{g}.csv") > 50000]
    Y = {"CatWISE, all": (S.n_(b), ok, (ecl,)), "CatWISE, W1-W2<1.1": (S.n_(blue), ok, (ecl,))}
    for s in ("nvss", "racs_low"):
        d = M.load(s); k = M.sky(s, d); d = d[d[:, 2] > 20]; v = hp.ang2vec(d[:, 0], d[:, 1], lonlat=True); Y[s + " (control)"] = (np.bincount(hp.vec2pix(Q.NS, *M.G(v.T)), minlength=Q.NP).astype(float), k[hp.vec2pix(M.NS, *M.G.get_inverse()(Q.V.T))] & ok, ())
    for nm, (y, o, T) in Y.items():
        for tag, X in [("no stars", T), ("dust", T + (dust,))] + [(f"stars G<{g}", T + (stars(g),)) for g in MAPS] + [("dust + stars G<" + MAPS[-1], T + (dust, stars(MAPS[-1])))]:
            X = list(X); d, C, q, cov, ov = Q.fit(y, o, temp=X); a, Ca, *_ = Q.fit(y, o, temp=X, dirs=Q.CDIR); r = dict(D=float(np.linalg.norm(d)), along=float(a[0]), err=float(Ca[0, 0] ** .5)); txt = ""
            if "stars G" in tag:
                x = (X[-1] - X[-1][o].mean()) / X[-1][o].std(); A = np.column_stack([np.ones(o.sum()), Q.V[o], x[o]] + [(t[o] - t[o].mean()) / t[o].std() for t in X[:-1]]); u = np.unique(P[o]); f = lambda g: (lambda p: p[4] / p[0])(np.linalg.lstsq(A[g], y[o][g], rcond=None)[0]); J = np.array([f(P[o] != i) for i in u]); e = (((J - J.mean()) ** 2).sum() * (len(u) - 1) / len(u)) ** .5; r["star"] = [float(f(P[o] > -1)), float(e)]; txt = f" | counts change {100*r['star'][0]:+.2f}+-{100*e:.2f}% per 1 rms of stars"
            out[f"{nm}: {tag}"] = r; print(f"{nm:22s} {tag:22s} |D| {1e3*r['D']:5.1f}, along CMB {1e3*r['along']:5.1f}+-{1e3*r['err']:.1f}{txt}", flush=True)
    json.dump(out, open("results/bright_stars.json", "w"), indent=1)
