"""Gaia-only quasar counts with the dust correction calibrated by the quasars' own colours, never by their numbers.
A: one dust coefficient everywhere (usual). B: coefficient varies as a dipole on the sky. C: dipole + quadrupole. D: no dust map, reddening from the mean quasar
colour in 7-degree patches. F: as A, with dust x direction terms free in the count fit. Errors: jackknife over 15-degree patches through every step."""
import importlib.util, json, os
from multiprocessing import Pool
import numpy as np, healpy as hp
H = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("m", os.path.join(H, "45_gaia_quasars.py")); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M); Q = M.Q; NS, NP = Q.NS, Q.NP; AL = .7


def ang(n, quad):
    x, y, z = n.T; return np.column_stack([np.ones(len(n)), x, y, z] + ([x * y, x * z, y * z, x * x - y * y, 3 * z * z - 1] if quad else []))


def setup():
    a, ls, tr = M.load(); d = np.load(f"{M.ROOT}/agn.npy"); c = Q.catwise(); ebv = Q.mean_map(c, c["ebv"]); base = ~Q.grow(Q.count(c) == 0) & (abs(Q.B) > 30) & ~Q.exclusion() & (ebv < .15); p = hp.ang2pix(NS, a["l"], a["b"], lonlat=True)
    k = base[p] & (d[:, 9] < 3) & (abs(d[:, 10]) < 3) & (a["G"] < 21); S = dict(G=a["G"][k], br=a["br"][k], z=a["z"][k], p=p[k], E=ebv[p[k]], ebv=ebv, base=base, T=np.log(tr), ecl=abs(Q.ELAT), c=c)
    S["cal"] = np.isfinite(S["br"]) & (S["z"] > .5) & (S["z"] < 2.5) & (S["G"] - 2.4 * S["E"] < 19.5) & (abs(S["br"] - 1.35 * S["E"] - .55) < .6); return S


def correct(S, how, RG, keep):
    """G magnitude corrected for dust. keep: cells used in the calibration (jackknife)."""
    if how in "AF": return S["G"] - RG * S["E"]
    k = S["cal"] & keep[S["p"]]; Z = np.column_stack([S["z"][k] ** i for i in range(6)]); y = S["br"][k]; n = Q.V[S["p"][k]]; E = S["E"][k]
    if how in "BC": X = ang(n, how == "C") * E[:, None]
    else: w = hp.vec2pix(8, *n.T); u, j = np.unique(w, return_inverse=True); X = None
    if how in "BC":
        q = np.linalg.solve(np.column_stack([Z, X]).T @ np.column_stack([Z, X]), np.column_stack([Z, X]).T @ y)[6:]; f = ang(Q.V, how == "C") @ q; m = f[S["base"]].mean(); S["coef"] = q / m; return S["G"] - (RG * f / m)[S["p"]] * S["E"]
    for _ in range(4): r = y if _ == 0 else y - ex[j]; s = np.linalg.solve(Z.T @ Z, Z.T @ r); ex = np.bincount(j, y - Z @ s) / np.bincount(j)                 # colour excess per patch
    m = np.zeros(hp.nside2npix(8)); m[:] = np.nan; m[u] = ex; cell = hp.vec2pix(8, *Q.V.T); Em = np.bincount(cell[S["base"]], S["ebv"][S["base"]], len(m)) / np.maximum(np.bincount(cell[S["base"]], minlength=len(m)), 1); v = m[cell] / 1.35 + (S["ebv"] - Em[cell]); v = np.where(np.isfinite(v), v, S["ebv"]); return S["G"] - RG * v[S["p"]]


def dipole(S, how="B", RG=2.4, lim=20., keep=None, ok=None, inject=None):
    keep = np.ones(NP, bool) if keep is None else keep; ok = (S["base"] if ok is None else ok) & keep; G0 = correct(S, how, RG, keep); n = np.bincount(S["p"][G0 < lim], minlength=NP).astype(float)
    if inject is not None: n = n * (1 + Q.V @ inject)
    T = [S["T"], S["ecl"], S["ebv"]] + ([S["ebv"] * Q.V[:, i] for i in range(3)] if how == "F" else []); d, C, *_ = Q.fit(n, ok, temp=T); g = G0[ok[S["p"]]]; return d, C, (2 + M.slope(g, lim) * (1 + AL)) * Q.BETA


def jk(a):
    how, RG, lim, reg = a; ok = region(S0, reg); d, C, D = dipole(S0, how, RG, lim, ok=ok); P = hp.vec2pix(4, *Q.V.T); J = np.array([dipole(S0, how, RG, lim, keep=P != i, ok=ok)[0] for i in np.unique(P[ok])]); J -= J.mean(0); K = J.T @ J * (len(J) - 1) / len(J)
    inj = 9e-3 * Q.CDIR; r = (dipole(S0, how, RG, lim, ok=ok, inject=inj)[0] - d) @ Q.CDIR / 9e-3; return a, d, C, K, D, r


def region(S, r): cut = np.median(S["ebv"][S["base"]]); return S["base"] & {"all": True, "clean": S["ebv"] < cut, "dusty": S["ebv"] >= cut, "b40": abs(Q.B) > 40}[r]


S0 = None
if __name__ == "__main__":
    S0 = setup(); out = {}; print(f"{S0['cal'].sum()} quasars calibrate the dust"); correct(S0, "B", 2.4, np.ones(NP, bool)); q = S0["coef"]; l, b = hp.vec2ang(q[1:4], lonlat=True); print(f"reddening per unit of dust map varies by +-{100*np.linalg.norm(q[1:4]):.0f}%, strongest towards ({l[0]:.0f},{b[0]:+.0f})"); out["coef"] = q.tolist()
    # CatWISE on exactly the same sky
    c = S0["c"]; k = c["w1"] <= 16.4; w = np.bincount(hp.ang2pix(NS, c["l"][k], c["b"][k], lonlat=True), minlength=NP).astype(float); Dw = Q.expected(c["w1"], c["alpha_W1"], 16.4)[0]; DT = [S0["ebv"] * Q.V[:, i] for i in range(3)]; W = {}
    for reg in ("all", "clean", "dusty", "b40"): W[reg] = Q.report(f"CatWISE, same sky, {reg}", w, region(S0, reg), Dw, out, temp=[S0["ecl"], S0["ebv"]])
    Q.report("CatWISE, same sky, dust x direction free", w, S0["base"], Dw, out, temp=[S0["ecl"], S0["ebv"]] + DT)
    f = ang(Q.V, False) @ q - 1; t = f * S0["ebv"]; b_ = S0["base"]; t = np.where(b_, t, 0); _, _, qq, CC, _ = Q.fit(w, b_, temp=[S0["ecl"], S0["ebv"], t]); sd = t[b_].std(); amp, ae = qq[6] / sd, CC[6, 6] ** .5 / sd; x1 = Q.expected(c["w1"], c["alpha_W1"], 16.4)[1]
    d1 = Q.fit(w * (1 + x1 * .921 * .18 * t), b_, temp=[S0["ecl"], S0["ebv"]])[0]; d0 = Q.fit(w, b_, temp=[S0["ecl"], S0["ebv"]])[0]; out["catwise dust error"] = dict(predicted=-x1 * .921 * .18, measured=float(amp), err=float(ae), dipole_before=d0.tolist(), dipole_after=d1.tolist())
    print(f"same dust error in CatWISE: counts should change by {-x1*.921*.18:.2f} per mag of misjudged E(B-V); measured {amp:+.2f}+-{ae:.2f}. Correcting for it: along CMB {1e3*d0@Q.CDIR:.1f} -> {1e3*d1@Q.CDIR:.1f}, size {1e3*np.linalg.norm(d0):.1f} -> {1e3*np.linalg.norm(d1):.1f}")
    J = [(h, 2.4, 20., "all") for h in "ABCDF"] + [(h, 2.4, 20., r) for h in "BD" for r in ("clean", "dusty", "b40")] + [(h, 2.4, x, "all") for h in "BD" for x in (19.5, 20.3)] + [("B", x, 20., "all") for x in (2.0, 2.8)]
    print("\nGaia only. 'WISE size' = the speed CatWISE would need on this sky, applied to Gaia's expected dipole")
    with Pool(4) as P:
        for (h, RG, lim, reg), d, C, K, D, r in P.imap(jk, J):
            E = K + 0 * C; I = np.linalg.inv(E); s = (Q.CDIR @ I @ Q.CDIR) ** -.5; a = Q.CDIR @ I @ d * s * s; wv = np.array(out["CatWISE, same sky, all"]["vec"]) * D / Dw; x = d - wv; e = d - D * Q.CDIR; l, b = hp.vec2ang(d, lonlat=True); Cw = np.eye(3) * (out["CatWISE, same sky, all"]["err"] * D / Dw) ** 2
            o = out[f"{h} RG={RG} G0<{lim} {reg}"] = dict(d=d.tolist(), cov=E.tolist(), expected=D, along=float(a), err=float(s), off=Q.sig(e @ I @ e, 3), wise=Q.sig(x @ np.linalg.solve(E + Cw, x), 3), injected=float(r)); print(f"  {h} R={RG} G0<{lim} {reg:5s}: D={1e3*np.linalg.norm(d):5.1f} at ({l[0]:3.0f},{b[0]:+3.0f}), expected {1e3*D:.1f}, off {o['off']:.1f}s | along CMB {1e3*a:5.1f}+-{1e3*s:.1f} ({(a-D)/s:+.1f}s) | WISE size off {o['wise']:.1f}s | planted excess kept {100*r:.0f}%", flush=True)
    json.dump(out, open("results/gaia_dust.json", "w"), indent=1)
