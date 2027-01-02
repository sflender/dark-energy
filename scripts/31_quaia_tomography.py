"""Number-count dipole of Quaia in redshift slices. Our motion gives each slice a dipole that can be computed:
beta [2 + x(1+a) + f(u_hi) - f(u_lo)], with x the slope of the counts at the magnitude limit in that slice and the last two terms from
redshifts crossing the slice edges (f is the normalised density in u = ln(1+z)). A survey problem need not follow it."""
import importlib.util, json, os
import numpy as np, healpy as hp
sp = importlib.util.spec_from_file_location("q", os.path.join(os.path.dirname(os.path.abspath(__file__)), "25_quasar_dipole.py")); Q = importlib.util.module_from_spec(sp); sp.loader.exec_module(Q); out = {}
X = Q.exclusion(); c = Q.catwise(); ok0 = ~Q.grow(Q.count(c) == 0) & (abs(Q.B) > 30) & ~X; EBV = Q.mean_map(c, c["ebv"]); COV = np.log(np.maximum(Q.mean_map(c, c["w1cov"]), 1)); ECL = abs(Q.ELAT)
E = [0, .9, 1.3, 1.7, 2.1, 5]
for g, D0, lim in (("20.0", .0080, 20.), ("20.5", .0068, 20.5)):
    q, sf = Q.quaia(g); G = q["phot_g_mean_mag"]; z = q["redshift_quaia"]; u = np.log1p(z); ok = ok0 & (sf > .5); p = hp.ang2pix(Q.NS, q["l"], q["b"], lonlat=True); use = ok[p]
    slope = lambda k: -2.5 * np.log10(1 - ((G > lim - .2) & k & use).sum() / (k & use).sum()) / .2
    a1 = (D0 / Q.BETA - 2) / slope(z > 0)                                                      # effective 1 + alpha that reproduces the published total
    for tag, T in (("published completeness map", []), ("+ dust, depth, ecliptic, completeness free", [EBV, COV, ECL, np.log(np.maximum(sf, .01))])):
        print(f"\n== Quaia G<{g}, {tag} (all quasars: expected {1e3*D0:.1f})"); R = []
        for lo, hi in list(zip(E[:-1], E[1:])) + [(0, 5)]:
            k = (z > lo) & (z <= hi); f = lambda y: ((u > y - .02) & (u < y + .02) & use).sum() / .04 / (k & use).sum(); x = slope(k); ex = Q.BETA * (2 + x * a1 + (f(np.log1p(hi)) if hi < 5 else 0) - (f(np.log1p(lo)) if lo > 0 else 0))
            n = np.bincount(p[k], minlength=Q.NP).astype(float); d, C, _, _, o = Q.fit(n, ok, mult=sf, temp=T); W = np.linalg.inv(C); s = (Q.CDIR @ W @ Q.CDIR) ** -.5; a = Q.CDIR @ W @ d * s * s; e = d - ex * Q.CDIR; l, b = hp.vec2ang(d, lonlat=True)
            r = out[f"{g} {tag} {lo}-{hi}"] = dict(N=float(n[ok].sum()), x=float(x), expected=float(ex), vec=d.tolist(), cov=C.tolist(), along=float(a), err=float(s), excess=Q.sig(e @ W @ e, 3)); R.append((d, C, ex, a, s))
            print(f"  {lo}<z<{hi}: N={r['N']/1e3:4.0f}k slope {x:.2f} expected {1e3*ex:5.1f} | dipole {1e3*np.linalg.norm(d):5.1f} at ({l[0]:3.0f},{b[0]:+3.0f}), off by {r['excess']:.1f}s | along CMB {1e3*a:5.1f}+-{1e3*s:.1f} ({(a-ex)/s:+.1f}s)")
        R = R[:-1]; I = [np.linalg.inv(C) for _, C, *_ in R]; ch = 0
        for nm, res in (("one speed for all slices", lambda d, ex: (d, ex)), ("motion at 370 + one common extra dipole", lambda d, ex: (d - ex * Q.CDIR, 1.))):
            Y = [res(d, ex) for d, _, ex, *_ in R]; F = sum(h * h * i for (_, h), i in zip(Y, I)); v = np.linalg.solve(F, sum(h * i @ y for (y, h), i in zip(Y, I))); ch = sum((y - h * v) @ i @ (y - h * v) for (y, h), i in zip(Y, I)); k = 3 * len(R) - 3; out[f"{g} {tag}: {nm}"] = dict(chi2=float(ch), dof=k, sigma=Q.sig(ch, k), v=v.tolist())
            print(f"  {nm}: chi2 {ch:.0f} for {k}, disfavoured at {Q.sig(ch, k):.1f}s" + (f" (best speed {370*np.linalg.norm(v):.0f} km/s)" if "speed" in nm else ""))
json.dump(out, open("results/quaia_tomography.json", "w"), indent=1)
