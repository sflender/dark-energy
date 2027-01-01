"""Two checks suggested by the literature search.
1. The timescape group's own BOSS fit (Heinesen et al. 2019, arXiv:1811.11963, table 2) gives the
   anisotropy eps with each geometry as fiducial: 1+eps = (alpha_par/alpha_perp)^(1/3), so the data's
   F_AP is F_fid/(1+eps)^3. Does that agree with our prediction and with DESI?
2. Replace DESI's Lyman-alpha BAO F_AP by the tighter full-shape one (arXiv:2607.27410)."""
import importlib.util, json
import numpy as np
sp = importlib.util.spec_from_file_location("ap", "scripts/10_ap_only.py")
A = importlib.util.module_from_spec(sp); sp.loader.exec_module(A)
M = A.M; out = {}
def fap(m, p, z):
    DM, DH = M.dist(m, p); l = np.log1p(z); return np.interp(l, M.x, DM) / np.interp(l, M.x, DH)
z = .55; FV = .5 * (-1 + np.sqrt(9 - 8 * .3))           # both fiducials have Omega_M0 = 0.30
fl, ft = fap("lcdm", .3, z), fap("timescape", FV, z)
print(f"fiducial f_v0={FV:.3f}; predicted F_AP timescape/LCDM = {ft/fl:.4f}, i.e. eps shift {(ft/fl)**(1/3)-1:+.4f}; BOSS fits differ by +0.042 (each +-0.017, same galaxies)")
for n, f, e in (("LCDM", fl, -.021), ("timescape", ft, .021)):
    v = f / (1 + e) ** 3; s = 3 * .017 / (1 + e) * v; out["boss_" + n] = [v, s]
    print(f"BOSS CMASS, {n} fiducial: F_AP = {v:.4f} +- {s:.4f}; LCDM(0.30) {fl:.4f}, timescape {ft:.4f}; off timescape by {(v-ft)/s:+.1f} sigma, LCDM {(v-fl)/s:+.1f}")
print("DESI error at z=0.51, 0.71, 0.93 as a fraction:", (A.E / A.F)[:3].round(4), " BOSS CMASS:", round(3 * .017, 3))
def both(tag):
    r = {m: A.fit(m)[:2] for m in ("lcdm", "timescape")}; out[tag] = r
    print(tag, {m: (round(c, 1), round(float(p), 3)) for m, (c, p) in r.items()})
both("DR2 BAO")
i = int(np.argmin(abs(A.zs - 2.33))); print("Lya BAO F_AP", A.F[i], A.E[i])
A.F[i], A.E[i] = 39.32 / 8.600, .01 * 39.32 / 8.600; both("DR2 BAO + Lya full-shape AP")
json.dump(out, open("results/boss_crosscheck.json", "w"), indent=1, default=float)
from scipy.stats import chi2, norm
sig = lambda c, k: float(norm.isf(chi2.sf(c, k) / 2))
k = np.arange(len(A.zs)) != int(np.argmin(abs(A.zs - .934)))
T, L = A.fit("timescape", k=k)[0], A.fit("lcdm", k=k)[0]
print(f"with new Lya: timescape {sig(out['DR2 BAO + Lya full-shape AP']['timescape'][0], 5):.1f} sigma; without z=0.93: timescape chi2 {T:.1f} ({sig(T, 4):.1f} sigma), LCDM {L:.1f}")
