"""Does the count excess follow Galactic dust? Each sample is fitted separately in the clean and dusty halves of its own sky.
Radio sources are the control: dust does not affect them. Mock skies give the chance of a difference this large."""
import importlib.util, json, os
import numpy as np, healpy as hp
H = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("r", os.path.join(H, "27_radio_dipole.py")); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M); Q = M.Q; out = {}; rng = np.random.default_rng(4)
c = Q.catwise(); ok0 = ~Q.grow(Q.count(c) == 0) & (abs(Q.B) > 30) & ~Q.exclusion(); w1, col = c["w1"], c["w12"]; p = hp.ang2pix(Q.NS, c["l"], c["b"], lonlat=True); dust = Q.mean_map(c, c["ebv"]); ecl = abs(Q.ELAT); cut = np.median(dust[ok0]); b = w1 <= 16.4; n_ = lambda k: np.bincount(p[k], minlength=Q.NP).astype(float)
n = lambda s: np.where(s < cut, 0, 1)


def split(tag, y, ok, D, temp=(ecl,), mult=None, mocks=1000):
    """Same dipole in both halves? Vector and CMB-direction comparison, each half with its own level and templates."""
    S = {"all": ok, "clean": ok & (dust < cut), "dusty": ok & (dust >= cut)}; r = {}; txt = f"{tag:34s}"
    for k, o in S.items():
        d, C, q, _, ov = Q.fit(y, o, temp=list(temp), mult=mult); a, Ca, *_ = Q.fit(y, o, temp=list(temp), mult=mult, dirs=Q.CDIR); r[k] = (d, C, float(a[0]), float(Ca[0, 0] ** .5), ov); txt += f" | {k}: along CMB {1e3*a[0]:5.1f}+-{1e3*Ca[0,0]**.5:.1f} ({(a[0]-D)/Ca[0,0]**.5:+.1f}s)"
    dv = r["dusty"][0] - r["clean"][0]; v = Q.sig(dv @ np.linalg.solve(r["dusty"][1] + r["clean"][1], dv), 3); s = (r["dusty"][2] - r["clean"][2]) / np.hypot(r["dusty"][3], r["clean"][3]); print(txt + f" | expected {1e3*D:.1f} | halves differ: {s:+.1f}s along CMB, {v:.1f}s as vectors", flush=True); out[tag] = dict(expected=D, along={k: r[k][2:4] for k in r}, diff_along=float(s), diff_vec=v); return r


if __name__ == "__main__":
    print(f"dust split at E(B-V) = {cut:.3f}"); E = lambda k: Q.expected(w1[k], c["alpha_W1"][k], 16.4)[0]
    kc = b & (col < 1.1); split("CatWISE, all", n_(b), ok0, E(b)); split("CatWISE, W1-W2<1.1", n_(kc), ok0, E(kc)); split("CatWISE, W1-W2>1.1", n_(b & (col > 1.1)), ok0, E(b & (col > 1.1))); split("CatWISE, all, dust as template", n_(b), ok0, E(b), temp=(ecl, dust))
    for g, D in (("20.0", .0080), ("20.5", .0068)): q, sf = Q.quaia(g); split(f"Quaia G<{g}", Q.count(q), ok0 & (sf > .5), D, temp=(), mult=sf)
    for x in (.02, .025, .03, .04, .06): o = ok0 & (dust < x); a, Ca, *_ = Q.fit(n_(b), o, temp=[ecl], dirs=Q.CDIR); a2, C2, *_ = Q.fit(n_(kc), o, temp=[ecl], dirs=Q.CDIR); out[f"dust<{x}"] = [float(a[0]), float(Ca[0, 0] ** .5), float(a2[0]), float(C2[0, 0] ** .5), float(o.sum() / ok0.sum())]; print(f"  E(B-V)<{x}: {100*o.sum()/ok0.sum():3.0f}% of the area, along CMB {1e3*a[0]:5.1f}+-{1e3*Ca[0,0]**.5:.1f} (all), {1e3*a2[0]:5.1f}+-{1e3*C2[0,0]**.5:.1f} (W1-W2<1.1)")
    print("control, same sky: radio sources >20 mJy in the quasar footprint"); G = lambda v: M.G(np.asarray(v).T).T
    for s in ("nvss", "racs_low"):
        d = M.load(s); k = M.sky(s, d); d = d[d[:, 2] > 20]; v = hp.ang2vec(d[:, 0], d[:, 1], lonlat=True); y = np.bincount(hp.vec2pix(Q.NS, *M.G(v.T)), minlength=Q.NP).astype(float); inv = M.G.get_inverse()(Q.V.T); ok = k[hp.vec2pix(M.NS, *inv)]
        split(f"{s}, quasar footprint", y, ok & ok0, M.DEX[s], temp=()); cu = cut
    print("mock skies: one dipole as in the full fit, CatWISE noise"); o = ok0; y = n_(b); d, C, q, _, ov = Q.fit(y, o, temp=[ecl]); t = (ecl - ecl[o].mean()) / ecl[o].std(); lam = np.maximum(y[o].mean() * (1 + Q.V @ d + q[4] * t), .1); cl, du = o & (dust < cut), o & (dust >= cut); cnt = 0; ref = abs(out["CatWISE, all"]["along"]["dusty"][0] - out["CatWISE, all"]["along"]["clean"][0]); N = 1500
    def fast(z, k): X = np.column_stack([np.ones(k.sum()), Q.V[k] @ Q.CDIR, t[k]]); return np.linalg.solve(X.T @ X, X.T), k
    (Hc, _), (Hd, _) = fast(None, cl), fast(None, du); f = lambda z: (lambda a, e: e[1] / e[0] - a[1] / a[0])(Hc @ z[cl], Hd @ z[du])
    X = np.array([f(rng.negative_binomial(lam / (ov - 1), 1 / ov).astype(float)) for _ in range(N)]); obs = f(y); out["mock"] = dict(obs=float(obs), mean=float(X.mean()), sd=float(X.std()), frac=float((abs(X - X.mean()) >= abs(obs - X.mean())).mean())); print(f"  dusty minus clean: data {1e3*obs:.1f}, mocks {1e3*X.mean():.1f}+-{1e3*X.std():.1f}; {100*out['mock']['frac']:.1f}% of mocks differ as much")
    print("drop along the CMB direction when dustier sky is cut, worst case over the five cuts and allowing for having looked at all of them")
    CUTS = (.02, .025, .03, .04, .06)
    def scan(tag, y, ok, D, tm, N=1500):
        d, C, q, _, ov = Q.fit(y, ok, temp=list(tm)); ov = max(ov, 1.02); lam = y[ok].mean() * (1 + Q.V @ d); T = [(t - t[ok].mean()) / t[ok].std() for t in tm]
        for i, t in enumerate(T): lam = lam + y[ok].mean() * q[4 + i] * t
        lam = np.maximum(lam, .1); H = []
        for k in [ok] + [ok & (dust < x) for x in CUTS]: X = np.column_stack([np.ones(k.sum()), Q.V[k] @ Q.CDIR] + [t[k] for t in T]); H.append((np.linalg.solve(X.T @ X, X.T)[:2], k))
        f = lambda z: np.array([(lambda a: a[1] / a[0])(h @ z[k]) for h, k in H]); o = f(y); Z = np.array([f(rng.negative_binomial(lam / (ov - 1), 1 / ov).astype(float)) for _ in range(N)]); dr, dz = o[0] - o[1:], Z[:, :1] - Z[:, 1:]; m, sd = dz.mean(0), dz.std(0); z = (dr - m) / sd; best = np.max((dz - m) / sd, 1); pr = float((best >= z.max()).mean()); i = int(z.argmax())
        out["scan " + tag] = dict(values=o.tolist(), z=z.tolist(), p=pr, n=N); print(f"  {tag:22s}: full sky {1e3*o[0]:5.1f} -> " + ", ".join(f"{1e3*a:.1f}" for a in o[1:]) + f" | largest drop {z[i]:.1f}s at E(B-V)<{CUTS[i]}; {100*pr:.1f}% of mocks with a real dipole drop as much", flush=True)
    scan("CatWISE, all", n_(b), ok0, E(b), (ecl,)); scan("CatWISE, W1-W2<1.1", n_(kc), ok0, E(kc), (ecl,)); scan("CatWISE, W1-W2>1.1", n_(b & (col > 1.1)), ok0, 0, (ecl,))
    for s in ("nvss", "racs_low"):
        d = M.load(s); k = M.sky(s, d); d = d[d[:, 2] > 20]; v = hp.ang2vec(d[:, 0], d[:, 1], lonlat=True); y = np.bincount(hp.vec2pix(Q.NS, *M.G(v.T)), minlength=Q.NP).astype(float); scan(s + " (control)", y, k[hp.vec2pix(M.NS, *M.G.get_inverse()(Q.V.T))] & ok0, 0, ())
    json.dump(out, open("results/dust_split.json", "w"), indent=1)
