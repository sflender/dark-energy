"""How much of the radio dipole comes from nearby galaxies? Radio sources matching 2MRS (redshifts, K<11.75) or the 2MASS
extended source catalogue (K<13.8, about z<0.1-0.2) are removed and the fit of script 27 is repeated. The same removal at
shifted positions shows what chance matches do. Each cell is corrected for the area the removal takes out, measured with
random points; without that, cutting discs around galaxies alone produces a false dipole. DIPOLE_DATA/local holds the two lists."""
import gzip, importlib.util, json, multiprocessing as mp, os
import numpy as np, healpy as hp
from scipy.spatial import cKDTree
sp = importlib.util.spec_from_file_location("m", os.path.join(os.path.dirname(os.path.abspath(__file__)), "27_radio_dipole.py")); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
Q, VC, DEC, CC = M.Q, M.VC, M.DEC, M.CC; R = os.path.join(Q.R, "local"); vec = lambda a, d: hp.ang2vec(a, d, lonlat=True); chord = lambda s: 2 * np.sin(np.radians(np.asarray(s) / 3600) / 2)


def rsc():
    F = []; rows = []; on = False
    for l in gzip.open(f"{R}/heasarc_twomassrsc.tdat.gz", "rt", errors="replace"):
        if l.startswith("field["): F.append(l[6:l.index("]")])
        elif l.startswith("<DATA>"): on = True
        elif l.startswith("<END>"): break
        elif on: r = l.split("|"); rows.append([r[i] or "nan" for i in (F.index("ra"), F.index("dec"), F.index("radial_velocity"))])
    d = np.array(rows, float); return d[np.isfinite(d).all(1)]


def shift(v, rng, lo=600, hi=1200):
    """Move each position by 10-20 arcmin in a random direction."""
    t = np.cross(v, rng.normal(size=v.shape)); t /= np.linalg.norm(t, axis=1)[:, None]; w = v + t * chord(rng.uniform(lo, hi, len(v)))[:, None]; return w / np.linalg.norm(w, axis=1)[:, None]


def near(src, gal, rad):
    """True for sources within rad [arcsec, scalar or per galaxy] of any galaxy."""
    hit = np.zeros(len(src), bool); j = cKDTree(src).query_ball_point(gal, chord(np.broadcast_to(rad, len(gal)))); j = [k for k in j if k]
    if j: hit[np.concatenate(j)] = True
    return hit


def task(i): return RUN(i, *JOBS[i])


def area(rules, rng, n=4000000):
    """Fraction of each cell that survives the removal, from random points."""
    v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; p = hp.vec2pix(M.NS, *v.T); bad = np.any([near(v, a, r) for a, r in rules], 0); return 1 - np.bincount(p[bad], minlength=M.NP) / np.maximum(np.bincount(p, minlength=M.NP), 1)


def joint(c1, c2, ok1, ok2, split=0):
    n = np.where(DEC > split, c1, c2); ok = np.where(DEC > split, ok1, ok2); z = DEC[ok] > split; lv = np.where(z, n[ok][z].mean(), n[ok][~z].mean()); X = np.column_stack([z * 1., ~z * 1.] + [VC[ok, i] * lv for i in range(3)]); f = lambda p: p[2:5]
    p, _, o = M.solve(n[ok], X); return M.pack(f(p), M.jack(n[ok], X, ok, f), (M.DEX["nvss"] + M.DEX["racs_low"]) / 2, n[ok], o)


def main():
    global RUN, JOBS
    out = {}; rng = np.random.default_rng(3); K = {}; A = {}
    for n in ("nvss", "racs_low"): d = M.load(n); A[n] = M.sky(n, d); K[n] = d[d[:, 2] > 20]
    S = {n: vec(K[n][:, 0], K[n][:, 1]) for n in K}; g = rsc(); z = g[:, 2] / 299792.458; u = (z > 5e-4) & (z < .2); g, z = g[u], z[u]; G = vec(g[:, 0], g[:, 1]); x = np.genfromtxt(f"{R}/xsc.csv", delimiter=",", skip_header=1); xk = x[:, 2]; XV = vec(x[:, 0], x[:, 1]); big = np.maximum(10, x[:, 3] / 2)
    kpc = lambda s: np.clip(s / (z * 4283e3) * 206265, 10, 600); print(f"2MRS: {len(g)} galaxies with redshift, median {np.median(z):.3f}; 2MASS extended: {len(x)}")
    JOBS = []; run = lambda tag, rules: JOBS.append((tag, rules))
    def RUN(i, tag, rules):
        """rules: list of (positions, radii). Prints the fits after removal, and after the shifted-position removal."""
        rng = np.random.default_rng(100 + i); out = {}; text = []; keep = {}; ctl = {}; moved = [(shift(p, rng), r) for p, r in rules]
        for n in K:
            keep[n] = ~np.any([near(S[n], p, r) for p, r in rules], 0) if rules else np.ones(len(S[n]), bool); ctl[n] = ~np.any([near(S[n], p, r) for p, r in moved], 0) if rules else keep[n]
        for t, k, ru in (("", keep, rules), ("   (shifted positions)", ctl, moved)):
            if t and not rules: continue
            f = area(ru, rng) if rules else np.ones(M.NP); c = {n: np.where(f > .5, M.cells(K[n][k[n]]) / np.maximum(f, .5), 0) for n in K}; B = {n: A[n] & (f > .5) for n in K}; rs = dict(nvss=M.full(c["nvss"], B["nvss"], M.DEX["nvss"]), racs_low=M.full(c["racs_low"], B["racs_low"], M.DEX["racs_low"]), joint=joint(c["nvss"], c["racs_low"], B["nvss"], B["racs_low"])); eq = M.equatorial(np.where(DEC > 0, c["nvss"], c["racs_low"]), np.where(DEC > 0, B["nvss"], B["racs_low"]), .004445)
            out[tag + t.strip()] = dict(removed={n: float(1 - k[n].mean()) for n in K}, strips=eq, **rs); text.append(f"{tag+t:52s} cut {100*(1-k['nvss'].mean()):4.1f}%/{100*(1-k['racs_low'].mean()):4.1f}% | " + " | ".join(f"{m} {1e3*r['D']:4.1f}+-{1e3*r['err']:.1f} {r['sep']:2.0f}deg {r['sigma']:.1f}s, CMB {1e3*r['fixed']:4.1f} ({r['fixed_sigma']:+.1f}s)" for m, r in rs.items()) + f" | strips {1e3*eq['D']:.1f} ({eq['sigma']:.1f}s)")
        return out, text
    run("nothing removed", [])
    for zz in (.01, .02, .03, .05): u = z < zz; run(f"2MRS z<{zz}, within 10 arcsec", [(G[u], 10)])
    for zz in (.03, .1): u = z < zz; run(f"2MRS z<{zz}, within 200 kpc", [(G[u], kpc(200)[u])])
    for kk in (12.5, 13.2, 13.8): u = xk < kk; run(f"2MASS K<{kk}, 10 arcsec or galaxy radius", [(XV[u], big[u])])
    for r in (30, 60): run(f"2MASS K<13.8 within {r} arcsec", [(XV, np.maximum(big, r))])
    run("both: 2MASS K<13.8 30 arcsec, 2MRS 200 kpc", [(XV, np.maximum(big, 30)), (G, kpc(200))])
    with mp.get_context("fork").Pool(min(4, os.cpu_count())) as P:
        for o, text in P.imap(task, range(len(JOBS)), chunksize=1): out.update(o); print("\n".join(text), flush=True)
    k = {n: ~near(S[n], XV, big) for n in K}
    print("\n== dipole of the removed sources alone (2MASS K<13.8, 10 arcsec)")
    for n in K: r = M.full(M.cells(K[n][~k[n]]), A[n], M.DEX[n]); out["removed only " + n] = r; print(f"{n}: {r['N']:.0f} sources, D={100*r['D']:.1f}+-{100*r['err']:.1f}% at {r['sep']:.0f} deg from CMB")
    json.dump(out, open("results/local_sources.json", "w"), indent=1)


if __name__ == "__main__":
    main()
