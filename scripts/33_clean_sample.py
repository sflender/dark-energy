"""The CatWISE quasars without the contaminated red end (W1-W2 < 1.1): size of the excess, its stability, agreement with the
radio dipole, and whether supernovae share the motion it would imply."""
import importlib.util, json, os
import numpy as np, healpy as hp
H = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("r", os.path.join(H, "29_rest_frame.py")); F = importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
Q, T, L = F.Q, F.T, F.L; out = {}; c = Q.catwise(); ok0 = ~Q.grow(Q.count(c) == 0) & (abs(Q.B) > 30) & ~Q.exclusion(); w1, col = c["w1"], c["w12"]; p = hp.ang2pix(Q.NS, c["l"], c["b"], lonlat=True); ecl = abs(Q.ELAT); ebv = Q.mean_map(c, c["ebv"]); cov = np.log(np.maximum(Q.mean_map(c, c["w1cov"]), 1)); csc = 1 / np.maximum(np.sin(np.radians(abs(Q.B))), .4)
def go(t, k, ok=ok0, temps=(ecl,), low=1):
    D = Q.expected(w1[k], c["alpha_W1"][k], 16.4)[0]; r = Q.report(t, np.bincount(p[k], minlength=Q.NP).astype(float), ok, D, out, temp=list(temps), low=low); d, C, *_ = Q.fit(np.bincount(p[k], minlength=Q.NP).astype(float), ok, temp=list(temps), low=low); return d, C, D
b = (w1 <= 16.4) & (col >= .8); cl = b & (col < 1.1); base = go("clean: 0.8<W1-W2<1.1", cl); go("  + dust, depth", cl, temps=(ecl, ebv, cov)); go("  + dust, depth, star density", cl, temps=(ecl, ebv, cov, csc))
for x in (40, 50): go(f"  |b|>{x}", cl, ok0 & (abs(Q.B) > x))
go("  lower half of dust", cl, ok0 & (ebv < np.median(ebv[ok0]))); go("  free multipoles to 3", cl, low=3)
for x in (.85, .9): go(f"  colour cut from {x}", cl & (col > x))
for x in (1.0, 1.05, 1.15, 1.2): go(f"  colour cut to {x}", b & (col < x))
d, C, D = base; v, Cv = d / D * 369.82, C * (369.82 / D) ** 2; R = F.counts(); dr, Cr, Dr = R["radio, nearby removed"]; vr, Cvr = dr / Dr * 369.82, Cr * (369.82 / Dr) ** 2; e = v - vr; W1, W2 = np.linalg.inv(Cv), np.linalg.inv(Cvr); Cj = np.linalg.inv(W1 + W2); j = Cj @ (W1 @ v + W2 @ vr)
out["joint"] = dict(v=j.tolist(), cov=Cj.tolist(), disagree=Q.sig(e @ np.linalg.solve(Cv + Cvr, e), 3), excess=Q.sig((j - F.VC) @ np.linalg.solve(Cj, j - F.VC), 3)); print(f"\nclean quasars {np.linalg.norm(v):.0f}+-{(np.trace(Cv)/3)**.5:.0f} km/s {F.lb(v)}; radio {np.linalg.norm(vr):.0f} {F.lb(vr)}; they differ by {out['joint']['disagree']:.1f}s; together {np.linalg.norm(j):.0f}+-{(np.trace(Cj)/3)**.5:.0f} {F.lb(j)}, {out['joint']['excess']:.1f}s above the CMB speed")
P = T.load("P+"); V = T.velocity_cov(P); w = v - F.VC; print(f"extra motion needed {np.linalg.norm(w):.0f} km/s towards {F.lb(w)}")
for lo, hi in ((.023, 2.3), (.05, 2.3), (.1, 2.3)):
    s = T.Set(P, lo, hi); q, K, _ = F.frame(s, V[np.ix_(s.k, s.k)]); u, K = q[:3], K[:3, :3]; W = np.linalg.inv(K); sf = (w @ W @ w) ** -.5; f = w @ W @ u * sf * sf; x = u - w; out[f"sn {lo}"] = dict(frac=float(f), err=float(sf), vector=Q.sig(x @ np.linalg.solve(K + Cv, x), 3)); print(f"supernovae z>{lo}: {f:+.2f}+-{sf:.2f} of it, full size off by {(1-f)/sf:.1f}s; including the quasar errors {(1-f)/(sf**2 + (w @ Cv @ w) / (w @ w) ** 2)**.5:.1f}s")
json.dump(out, open("results/clean_sample.json", "w"), indent=1)
