"""Is the CatWISE number-count dipole partly a colour calibration dipole? The sample is cut at W1-W2 > 0.8, and a
Doppler boost leaves a power law's colour unchanged, so a dipole in the mean colour points to calibration or selection.
The colour offset is measured from the sample itself, taken out of each source, and the counts are refitted."""
import importlib.util, json, os
import numpy as np, healpy as hp
sp = importlib.util.spec_from_file_location("q", os.path.join(os.path.dirname(os.path.abspath(__file__)), "25_quasar_dipole.py")); Q = importlib.util.module_from_spec(sp); sp.loader.exec_module(Q)
V, NP, CDIR = Q.V, Q.NP, Q.CDIR
ang = lambda v: "({:3.0f},{:+3.0f})".format(*[float(np.ravel(i)[0]) for i in hp.vec2ang(v / np.linalg.norm(v), lonlat=True)])


def mean_dipole(p, val, ok, temps):
    """Dipole (absolute units) of the mean of val, with templates free and covariance from the scatter."""
    n = np.bincount(p, minlength=NP).astype(float); y = np.bincount(p, val, NP) / np.maximum(n, 1); w = n * ok
    X = np.column_stack([np.ones(NP), V] + [(t - t[ok].mean()) / t[ok].std() for t in temps]); F = (X.T * w) @ X; b = np.linalg.solve(F, X.T @ (w * y)); s2 = (w * (y - X @ b) ** 2)[ok].sum() / (ok.sum() - X.shape[1]); return b[1:4], np.linalg.inv(F)[1:4, 1:4] * s2


if __name__ == "__main__":
    out = {}; c = Q.catwise(); ok = ~Q.grow(Q.count(c) == 0) & (abs(Q.B) > 30) & ~Q.exclusion(); P = hp.ang2pix(Q.NS, c["l"], c["b"], lonlat=True); U = V[P]; ecl = abs(Q.ELAT); ebv = Q.mean_map(c, c["ebv"]); cov = np.log(np.maximum(Q.mean_map(c, c["w1cov"]), 1)); EX = {}
    def col(tag, k, temps=(ecl,), o=ok):
        v, C = mean_dipole(P[k], c["w12"][k], o, temps); s = Q.sig(v @ np.linalg.solve(C, v), 3); out["colour " + tag] = dict(mmag=float(1e3 * np.linalg.norm(v)), err=float(1e3 * (np.trace(C) / 3) ** .5), sigma=s, vec=v.tolist())
        print(f"mean W1-W2, {tag:34s} {1e3*np.linalg.norm(v):5.2f}+-{1e3*(np.trace(C)/3)**.5:.2f} mmag towards {ang(v)}  {s:.1f}s   component along CMB {1e3*v@CDIR:+.2f}", flush=True); return v, C
    w1, w12 = c["w1"], c["w12"]; base = (w1 <= 16.4) & (w12 >= .8); print("== the colour dipole")
    col("main sample", base); col("+ dust and depth", base, (ecl, ebv, cov)); col("|b|>45", base, o=ok & (abs(Q.B) > 45)); col("dust below median", base, o=ok & (ebv < np.median(ebv[ok])))
    for a, b in ((0, 15.0), (15.0, 15.6), (15.6, 16.0), (16.0, 16.4)): col(f"{a}<W1<{b}", base & (w1 > a) & (w1 <= b))
    for a, b in ((.8, .95), (.95, 1.1), (1.1, 1.3)): col(f"colour {a}-{b}", base & (w12 > a) & (w12 <= b))
    print("\n== counts before and after taking the colour offset out (cut raised to leave room)")
    def refit(tag, cut, band, off):
        """off: colour offset vector [mag]. band says which magnitude carries it."""
        d = U @ off; m1 = w1 - (d if band == "W1" else 0); k = (w12 - d >= cut) & (m1 <= 16.4); return k, Q.fit(np.bincount(P[k], minlength=NP).astype(float), ok, temp=[ecl])
    for cut in (.85, .9, 1.):
        k, (d0, C0, *_) = refit("", cut, "W2", np.zeros(3)); D = Q.expected(w1[k], c["alpha_W1"][k], 16.4)[0]
        for band in ("none", "W2", "W1"):
            off = np.zeros(3); J = np.eye(3)
            if band != "none":
                h = .003; r = []                                                       # response of mean colour and of counts to an offset
                f = (((w12 > cut) & (w12 < cut + .02) & (w1 <= 16.4)).sum() / .02) / k.sum(); g = 1 - f * (w12[k].mean() - cut)
                for _ in range(8): kk, _f = refit("", cut, band, off); v, Cv = mean_dipole(P[kk], (w12 - U @ off)[kk], ok, (ecl,)); off = off + v / g
                dn = np.array([(refit("", cut, band, off + h * e)[1][0] - refit("", cut, band, off - h * e)[1][0]) / (2 * h) for e in np.eye(3)]).T; Coff = Cv / g ** 2
            kk, (d, C, *_) = refit("", cut, band, off)
            if band != "none": C = C + dn @ Coff @ dn.T
            e = d - D * CDIR; W = np.linalg.inv(C); fx = (CDIR @ W @ d) / (CDIR @ W @ CDIR); sf = (CDIR @ W @ CDIR) ** -.5; s = Q.sig(e @ W @ e, 3)
            out[f"cut {cut} {band}"] = dict(offset_mmag=float(1e3 * np.linalg.norm(off)), D=float(np.linalg.norm(d)), err=float((np.trace(C) / 3) ** .5), expected=D, sigma=s, fixed=float(fx), fixed_err=float(sf), fixed_sigma=float((fx - D) / sf), vec=d.tolist())
            print(f"W1-W2>{cut:4} error in {band:4s}: offset {1e3*np.linalg.norm(off):4.1f} mmag {ang(off) if off.any() else '':10s} -> D={1e3*np.linalg.norm(d):5.1f}+-{1e3*(np.trace(C)/3)**.5:.1f} at {ang(d)}, {np.degrees(np.arccos(d@CDIR/np.linalg.norm(d))):3.0f} deg from CMB; expected {1e3*D:.1f}, off by {s:.1f}s | fixed to CMB direction {1e3*fx:.1f}+-{1e3*sf:.1f} ({(fx-D)/sf:+.1f}s)", flush=True)
    json.dump(out, open("results/dipole_colour.json", "w"), indent=1)
