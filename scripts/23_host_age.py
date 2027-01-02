"""Do DES supernovae in older host galaxies come out brighter, at fixed host mass and redshift?
Son et al. (arXiv:2510.13121) need a slope of -0.030+-0.004 mag per Gyr of host age.
Ages here are model ages from star-formation rate and colour, not spectroscopic ages."""
import importlib.util, json, os
import numpy as np
sp = importlib.util.spec_from_file_location("d", os.path.join(os.path.dirname(os.path.abspath(__file__)), "20_directional.py")); T = importlib.util.module_from_spec(sp); sp.loader.exec_module(T)
A0, B0 = .1686, 3.144                                       # published alpha, beta (recovered from the table)


def cosmic_time(z, h=.7, Om=.3): return 2 / 3 / (1 - Om) ** .5 * np.arcsinh(((1 - Om) / Om) ** .5 * (1 + np.asarray(z)) ** -1.5) * 9.778 / h


def model_age(ls, z, zf=3.):
    """Mass-weighted age [Gyr] of a delayed-tau history SFR ~ t exp(-t/tau) begun at zf, from log sSFR [1/yr]; 60% of mass survives."""
    Tt = cosmic_time(z) - cosmic_time(zf); u = np.geomspace(1e-3, 60, 4000)                     # u = T/tau
    M = -np.expm1(-u) - u * np.exp(-u); M = np.where(u < .01, u * u / 2, M); sT = u * u * np.exp(-u) / M / .6
    m1 = 2 - np.exp(-u) * (u * u + 2 * u + 2); m1 = np.where(u < .05, u ** 3 / 3 - u ** 4 / 4, m1); age = 1 - m1 / M / u
    s = 10 ** (ls + 9) * Tt; return Tt * np.where(s > sT[0], age[0] * sT[0] / np.maximum(s, 1e-9), np.interp(np.log(np.maximum(s, 1e-12)), np.log(sT[::-1]), age[::-1]))


def table():
    L = [l.split()[1:] for l in open(T.DES) if l.startswith(("VARNAMES", "SN:"))]; c = np.array(L[1:], dtype=object); k = {n: i for i, n in enumerate(L[0])}
    use = ("zHD", "mB", "x1", "c", "MU", "biasCor_mu", "MUERR", "MURES", "HOST_LOGMASS", "HOST_LOGsSFR", "HOST_LOGsSFR_ERR", "HOST_COLOR", "PROBCC_BEAMS", "MUERR_RAW", "HOST_DDLR")
    d = {n: c[:, k[n]].astype(float) for n in use}; d["des"] = c[:, k["IDSURVEY"]] == "10"; return d


def gls(y, X, e):
    """Linear fit with fitted extra scatter; returns values, covariance, scatter."""
    s = 0.
    for _ in range(60):
        w = 1 / (e * e + s * s); F = np.linalg.inv((X.T * w) @ X); p = F @ (X.T @ (w * y)); r = y - X @ p; c = (w * r * r).sum() / (len(y) - X.shape[1]); s = (max(s * s + (c - 1) * np.average(e * e + s * s, weights=w) * .7, 0)) ** .5
    return p, F * max(c, 1), s


def zbins(z, n=8):
    q = np.quantile(z, np.linspace(0, 1, n + 1)); return np.eye(n)[np.clip(np.searchsorted(q, z, side="right") - 1, 0, n - 1)]


def setup(d, zmax=.9, cc=.1, pull=4.):
    k = d["des"] & (d["zHD"] < zmax) & (d["PROBCC_BEAMS"] < cc) & (abs(d["MURES"] / d["MUERR"]) < pull) & (d["HOST_LOGMASS"] > 7.5)
    return {n: v[k] for n, v in d.items()}


def ages(s, zf=3.):
    """(age from sSFR, mask of usable sSFR, age expected from rest colour and z)"""
    a = model_age(s["HOST_LOGsSFR"], s["zHD"], zf); g = s["HOST_LOGsSFR_ERR"] < 1; u, z = s["HOST_COLOR"], s["zHD"] - .5
    X = np.c_[np.ones_like(u), u, u ** 2, u ** 3, z, z * u]; return a, g, X @ np.linalg.lstsq(X[g], a[g], rcond=None)[0]


def variants(s):
    """name -> (residual before standardisation fit, free alpha/beta?, mass terms?)"""
    mm = s["MU"] - s["MURES"]; raw = s["mB"] - mm; step = np.where(s["HOST_LOGMASS"] > 10, .0165, -.0165)
    return {"no host or bias correction": (raw + A0 * s["x1"] - B0 * s["c"], False, False), "same, alpha and beta refitted": (raw, True, False),
            "same, plus host mass": (raw, True, True), "bias corrected, mass step removed": (s["MURES"] - step, False, False),
            "published distances": (s["MURES"], False, False), "published, plus free host mass": (s["MURES"], False, True), "published, alpha, beta, mass free": (s["MURES"], True, True)}


def slope(s, y, ab, mass, a, k=None):
    k = np.ones(len(y), bool) if k is None else k; X = [zbins(s["zHD"][k]), (a[k] - a[k].mean())[:, None]]
    if ab: X += [s["x1"][k, None], s["c"][k, None]]
    if mass: m = s["HOST_LOGMASS"][k]; X += [(m > 10)[:, None] * 1., (m - 10)[:, None]]
    p, F, sc = gls(y[k], np.hstack(X), s["MUERR_RAW"][k] * 0 + s["MUERR"][k]); return float(p[8]), float(F[8, 8] ** .5)


if __name__ == "__main__":
    d = table(); s = setup(d); a, g, ac = ages(s); out = {}; z = s["zHD"]; print("DES SNe:", d["des"].sum(), "used:", len(z), "with usable sSFR:", g.sum())
    print("colour vs z (median):", [round(float(np.median(s['HOST_COLOR'][(z > l) & (z < l + .2)])), 2) for l in (.1, .3, .5, .7)], "corr age-colour, age-mass:", np.corrcoef(a[g], s["HOST_COLOR"][g])[0, 1].round(2), np.corrcoef(ac, s["HOST_LOGMASS"])[0, 1].round(2))
    for l in (.1, .3, .5, .7): k = (z > l) & (z < l + .2); print(f"  z {l}-{l+.2:.1f}: N {k.sum()} colour-age 10/50/90%: {np.percentile(ac[k], [10, 50, 90]).round(1)}")
    print("\n== slope in mag/Gyr (proposal -0.030)")
    for n, (y, ab, m) in variants(s).items():
        r = out[n] = dict(colour=slope(s, y, ab, m, ac), ssfr=slope(s, y, ab, m, a, g)); print(f"{n:38s} colour age {r['colour'][0]:+.4f}+-{r['colour'][1]:.4f} ({(r['colour'][0]+.03)/r['colour'][1]:.1f}s from -0.030) | sSFR age {r['ssfr'][0]:+.4f}+-{r['ssfr'][1]:.4f}")
    print("\n== robustness, published distances + free mass / alpha, beta, mass free")
    for t, kw, zf in (("z<0.6", dict(zmax=.6), 3), ("stricter contamination cut", dict(cc=.01, pull=3), 3), ("no contamination cut", dict(cc=2, pull=99), 3), ("formation z=2", {}, 2), ("formation z=6", {}, 6)):
        q = setup(d, **kw); b = ages(q, zf); v = variants(q); r = out[t] = {n: slope(q, *v[n], b[2]) for n in ("same, plus host mass", "published, plus free host mass", "published, alpha, beta, mass free")}; print(f"{t:28s} N={len(q['MU'])}", {n: f"{x[0]:+.4f}+-{x[1]:.4f}" for n, x in r.items()})
    k = np.maximum(s["HOST_LOGMASS"], 0) > 10
    for t, kk in (("high-mass hosts only", k), ("low-mass hosts only", ~k)):
        v = variants(s)["published distances"]; r = out[t] = slope(s, v[0], True, False, ac, kk); print(f"{t:28s} N={kk.sum()} {r[0]:+.4f}+-{r[1]:.4f}")
    print("\n== injection: add -0.030 x sSFR age to the distances, recover with colour age; then with a quarter of ages shuffled")
    rng = np.random.default_rng(2); y = variants(s)["published, plus free host mass"][0]; R = []
    for f in (0, .25, .5):
        v = []
        for _ in range(40):
            t = np.where(g, a, ac); j = rng.random(len(t)) < f; t[j] = rng.permutation(t[j]); v.append(slope(s, y - .03 * (t - t.mean()), False, True, ac)[0] - out["published, plus free host mass"]["colour"][0])
        out[f"injection shuffled {f}"] = float(np.mean(v)); print(f"shuffled {f:.0%}: recovered change {np.mean(v):+.4f}")
    print("\n== old-young gap against redshift (redder minus bluer half at fixed mass, published distances), and the gap -0.030 mag/Gyr predicts")
    y = s["MURES"]; gaps = []
    for l, h in ((.1, .35), (.35, .5), (.5, .65), (.65, .9)):
        k = (z >= l) & (z < h); red = (s["HOST_COLOR"][k] > np.median(s["HOST_COLOR"][k])) * 1.; m = s["HOST_LOGMASS"][k]; X = np.c_[np.ones(k.sum()), (z[k] - z[k].mean()), m > 10, m - 10, red]
        p, F, _ = gls(y[k], X, s["MUERR"][k]); q = np.linalg.lstsq(X, -.03 * ac[k], rcond=None)[0][-1]; gaps.append((float(z[k].mean()), float(p[-1]), float(F[-1, -1] ** .5), float(q))); print(f"  z {l}-{h} N={k.sum()} gap {p[-1]:+.3f}+-{F[-1,-1]**.5:.3f}, predicted {q:+.3f}")
    out["gaps"] = gaps; G = np.array(gaps); w = 1 / G[:, 2] ** 2; amp = (w * G[:, 1] * G[:, 3]).sum() / (w * G[:, 3] ** 2).sum(); ea = (w * G[:, 3] ** 2).sum() ** -.5; x0 = np.sum(w * (G[:, 1] - amp * G[:, 3]) ** 2)
    out["gap amplitude"] = [float(amp), float(ea), float(x0)]; print(f"  amplitude relative to the proposal: {amp:.2f}+-{ea:.2f} (chi2 {x0:.1f} for 3); proposal chi2 {np.sum(w*(G[:,1]-G[:,3])**2):.1f} for 4, no effect {np.sum(w*G[:,1]**2):.1f}")
    print("  slope by redshift:"); v = variants(s)["published distances"]
    for l, h in ((.1, .35), (.35, .5), (.5, .65), (.65, .9)):
        k = (z >= l) & (z < h); r = out[f"slope z {l}-{h}"] = slope(s, v[0], False, True, ac, k); print(f"    z {l}-{h} {r[0]:+.4f}+-{r[1]:.4f}")
    print("  the median is the most favourable split; amplitude relative to the proposal for other colour splits:")
    bs = ((.1, .35), (.35, .5), (.5, .65), (.65, .9)); w = z >= .1; lm = s["HOST_LOGMASS"]
    N = np.hstack([((z >= l) & (z < h))[:, None] * np.c_[np.ones(len(z)), z - (l + h) / 2, lm > 10, lm - 10] for l, h in bs])
    for qn in (.2, .3, .4, .5, .6, .7, .8):
        red = np.zeros(len(z))
        for l, h in bs: k = (z >= l) & (z < h); red[k] = s["HOST_COLOR"][k] > np.quantile(s["HOST_COLOR"][k], qn)
        X = np.c_[N, red][w]; p, F, _ = gls(y[w], X, s["MUERR"][w]); q = np.linalg.lstsq(X, -.03 * ac[w], rcond=None)[0][-1]
        out[f"split {qn}"] = r = [float(p[-1] / q), float(F[-1, -1] ** .5 / abs(q))]; print(f"    split at {qn:.0%}: {r[0]:+.2f}+-{r[1]:.2f}")
    print("\n== acceleration today if the correction has the measured size, its error included")
    sp = importlib.util.spec_from_file_location("g", os.path.join(os.path.dirname(os.path.abspath(__file__)), "22_age_correction.py")); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
    P, E = T.load("P+"), T.load("DES"); As = np.linspace(-.6, 2, 105); c = {"Pantheon+": M.accel_curve(T.Set(P, .01, 2.5), "HD", 0., As, False, True), "DES-Dovekie": M.accel_curve(T.Set(E, .01, 1.5), "HD", 0., As, False, True)}
    for t, v in (("published + free mass", out["published, plus free host mass"]["colour"]), ("alpha, beta, mass free", out["published, alpha, beta, mass free"]["colour"]), ("ages stretched: slope x2", [2 * q for q in out["published, plus free host mass"]["colour"]]), ("high-mass hosts only", out["high-mass hosts only"])):
        A, e = -v[0] / .03, v[1] / .03; r = {n: float(np.sqrt(max((q[:, 1] + ((As - A) / e) ** 2).min() - (q[:, 0] + ((As - A) / e) ** 2).min(), 0))) for n, q in c.items()}; out["accel " + t] = dict(A=A, err=e, **r); print(f"  {t:28s} A={A:.2f}+-{e:.2f}:", {n: f"{x:.1f}s" for n, x in r.items()})
    json.dump(out, open("results/host_age.json", "w"), indent=1)
