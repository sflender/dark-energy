"""Host age against Hubble residual with the published ages behind the age correction, before and after the
standard Pantheon+ corrections. Ages are not redistributed here:
  MC_AGE    clone of github.com/benjaminrose/mc-age (Rose et al. 2019, and Gupta et al. 2011 table 2)
  KANG_TEX  LaTeX source of arXiv:1912.04903 (Kang et al. 2020, ages from absorption lines)"""
import json, os, re
import numpy as np
from scipy.optimize import minimize
from detest import data as D
MC = os.environ.get("MC_AGE", "/home/user/benjaminrose/mc-age"); KT = os.environ.get("KANG_TEX", "/tmp/claude-0/s/544673140939/scratchpad/lit/src/1912.04903/Kang_2020_proof.tex")


def load():
    """sample -> dict(id, age, e_age, hr, e_hr, mass, z)"""
    out = {}; r = [l.strip().split(",") for l in open(f"{MC}/resources/results-summary.csv")][1:]
    L = [l.rstrip("\n").split("\t") for l in open(f"{MC}/data/campbell_local.tsv")]; c = {x[0]: x for x in L[1:]}; i, e, z = L[0].index("hr"), L[0].index("err_mu"), L[0].index("redshift"); r = [x for x in r if x[0] in c]
    for n, a in (("R19 global", 3), ("R19 local", 1)):
        out[n] = dict(id=[x[0] for x in r], age=[float(x[a]) for x in r], e_age=[float(x[a + 1]) for x in r], hr=[float(c[x[0]][i]) for x in r], e_hr=[float(c[x[0]][e]) for x in r], mass=[float(x[5]) for x in r], z=[float(c[x[0]][z]) for x in r])
    g = [[q.strip() for q in l.split("\t")] for l in open(f"{MC}/data/Gupta11_table2.tsv")][4:]; g = [x for x in g if x[0].isdigit()]; f = lambda k: [float(x[k]) for x in g]
    out["G11"] = dict(id=[x[0] for x in g], age=f(10), e_age=[(float(x[11]) - float(x[9])) / 2 for x in g], hr=f(16), e_hr=f(17), mass=f(7), z=f(4))
    t = open(KT).read(); rows = lambda k: [l.split("&") for l in t.split("label{" + k + "}")[1].split("startdata")[1].split("enddata")[0].split("\n") if l.startswith("SN")]
    name = lambda s: re.sub(r"[^0-9a-z]", "", re.sub(r"\\tablenotemark\{.*?\}", "", s).replace("SN", "").lower()); num = lambda s: [float(q) for q in re.findall(r"\d+\.\d+", s.split("&")[0].replace("0.6", "", s.count("scalebox")))]
    body = t.split("label{table1}")[1].split("startdata")[1].split("enddata")[0]; gz = {name(x[0]): float(re.findall(r"0\.\d+", "".join(x[5:7]))[0]) for x in (("SN" + b).split("&") for b in re.split(r"(?m)^SN", body)[1:])}
    h = {name(x[0]): x for x in rows("table2")}; A = {name(x[0]): x for x in rows("table5")}; drop = {n for n, x in A.items() if num(x[2])[0] < 2.5} | {"2002g", "2007cp", "2007r"}
    for m, k in (("YEPS", 2), ("TMJ11", 4), ("S07", 6)):
        ids = [n for n in A if n not in drop and "nodata" not in h[n][8]]; v = [num(A[n][k]) for n in ids]
        out["Kang " + m] = dict(id=ids, age=[x[0] for x in v], e_age=[(x[1] + x[2]) / 2 for x in v], hr=[float(h[n][8]) for n in ids], lc=[[float(h[n][j]) for j in (2, 4, 6)] for n in ids], e_hr=[float(re.sub(r"[^0-9.]", "", h[n][9])) for n in ids], mass=[np.nan] * len(ids), z=[gz[n] for n in ids])
    return {k: {a: np.array(b) for a, b in v.items()} for k, v in out.items()}


def slope(y, ey, t, et, X):
    """Errors-in-variables maximum likelihood (Gaussian latent ages, free scatter), and plain weighted fit."""
    def f(p, full=False):
        b, ta, s = p[0], np.exp(p[1]), np.exp(p[2]); Vt, Vy, c = ta ** 2 + et ** 2, b * b * ta ** 2 + ey ** 2 + s * s, b * ta ** 2; d = Vt * Vy - c * c
        it, iy, ic = Vy / d, Vt / d, -c / d; k = X.shape[1]; F = np.zeros((2 * k, 2 * k)); F[:k, :k] = (X.T * it) @ X; F[k:, k:] = (X.T * iy) @ X; F[:k, k:] = (X.T * ic) @ X; F[k:, :k] = F[:k, k:].T
        g = np.r_[X.T @ (it * t + ic * y), X.T @ (iy * y + ic * t)]; q = it * t * t + iy * y * y + 2 * ic * t * y; return q.sum() - g @ np.linalg.solve(F, g) + np.log(d).sum() + np.linalg.slogdet(F)[1]
    r = min((minimize(f, [b0, np.log(max(t.std() * .7, .3)), np.log(.1)], method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-5, fatol=1e-5)) for b0 in (-.03, .01)), key=lambda r: r.fun)
    prof = lambda b: min(minimize(lambda q: f([b, *q]), r.x[1:], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-4)).fun, 1e9) - r.fun
    h = .01; u = prof(r.x[0] + h), prof(r.x[0] - h); err = h / max(np.mean(u), 1e-9) ** .5
    s = 0.; A = np.c_[X, t]
    for _ in range(50): w = 1 / (ey ** 2 + s * s); F = np.linalg.inv((A.T * w) @ A); p = F @ (A.T @ (w * y)); c = (w * (y - A @ p) ** 2).sum() / (len(y) - A.shape[1]); s = max(s * s + (c - 1) * .6 * np.median(ey ** 2 + s * s), 0) ** .5
    return dict(eiv=[float(r.x[0]), float(err)], plain=[float(p[-1]), float((F[-1, -1] * max(c, 1)) ** .5)])


def pantheon():
    d = np.genfromtxt(f"{D.SNE}/PantheonPlus/Pantheon+SH0ES.dat", names=True, dtype=None, encoding=None); o = {}
    zz = np.linspace(0, 1, 4001); I = np.r_[0, np.cumsum(.5 * (1 / np.sqrt(.33 * (1 + zz[1:]) ** 3 + .67) + 1 / np.sqrt(.33 * (1 + zz[:-1]) ** 3 + .67)) * zz[1])]
    for r in d:
        if not .01 < r["zHD"] < 1: continue
        m = 5 * np.log10(np.interp(r["zHD"], zz, I) * (1 + r["zHEL"])); k = r["CID"].lower(); v = (r["mB"] - m, r["m_b_corr"] - m, r["x1"], r["c"], r["m_b_corr_err_DIAG"], r["HOST_LOGMASS"], r["zHD"], 5 * np.log10(np.interp(r["zHD"], zz, I) / np.interp(r["zCMB"], zz, I)), r["mB"], m, r["zHEL"])
        o.setdefault(k, []).append(v)
    return {k: np.mean(v, 0) for k, v in o.items()}                       # several surveys of one supernova averaged


def matched(s, P):
    k = np.array([i in P for i in s["id"]]); q = {n: v[k] for n, v in s.items()}; v = np.array([P[i] for i in q["id"]]); q.update(raw=v[:, 0] + .148 * v[:, 2] - 3.09 * v[:, 3], pub=v[:, 1], x1=v[:, 2], c=v[:, 3], e=v[:, 4], pmass=v[:, 5], pz=v[:, 6], nomot=v[:, 7], mB=v[:, 8], m0=v[:, 9], zhel=v[:, 10]); return q


def design(q, mass=False, std=False, z=True):
    n = len(q["e"]); c = lambda v: v - v.mean(); X = [np.ones(n)] + ([c(q["pz"])] if z else []) + ([q["pmass"] > 10, c(q["pmass"])] if mass else []) + ([c(q["x1"]), c(q["c"])] if std else []); return np.array(X, float).T


if __name__ == "__main__":
    S, P, out = load(), pantheon(), {}; sh = lambda v: f"{v[0]:+.3f}+-{v[1]:.3f}"
    print("== 1. Published residuals. Published slopes: Kang YEPS -0.051+-0.022, TMJ11 -0.021+-0.007, S07 -0.027+-0.010; Chung et al. 2025: R19 -0.062/-0.047, G11 -0.047 (new ages)")
    for n, s in S.items(): r = out["published " + n] = slope(s["hr"], s["e_hr"], s["age"], s["e_age"], np.ones((len(s["hr"]), 1))); print(f"{n:12s} N={len(s['hr'])} with age errors {sh(r['eiv'])} | plain {sh(r['plain'])}")
    print("\n== 2. Same hosts in Pantheon+, redshift trend removed: no host or bias correction | standard corrections | + host mass fitted | + stretch, colour fitted   (age errors included; plain fit below)")
    M = {n: matched(s, P) for n, s in S.items()}; tests = (("raw", "raw", {}), ("raw refit", "raw", dict(std=True)), ("standard", "pub", {}), ("standard + mass", "pub", dict(mass=True)), ("standard + mass + x1, c", "pub", dict(mass=True, std=True)))
    def comb(names):
        q = {}; seen = set(); parts = []
        for n in names:
            m = M[n]; k = np.array([i not in seen for i in m["id"]]); seen |= set(m["id"]); parts.append({a: b[k] for a, b in m.items()})
        q = {a: np.concatenate([p[a] for p in parts]) for a in parts[0] if a != "lc"}; q["s"] = np.repeat(np.arange(len(parts)), [len(p["id"]) for p in parts]); return q
    M["All three (YEPS)"] = comb(["Kang YEPS", "R19 global", "G11"]); M["All three (TMJ11)"] = comb(["Kang TMJ11", "R19 global", "G11"]); M["SDSS only"] = comb(["R19 global", "G11"]); k = M["SDSS only"]["pz"] < .2; M["SDSS only z<0.2"] = {a: b[k] for a, b in M["SDSS only"].items()}
    for n, q in M.items():
        r = out["P+ " + n] = dict(N=len(q["id"]), dz=float(np.nanmax(abs(q["z"] - q["pz"]))) if np.isfinite(q["z"]).any() else None, corr_age_mass=float(np.corrcoef(q["age"], q["pmass"])[0, 1]))
        for t, y, kw in tests:
            X = design(q, **kw)
            if "s" in q: X = np.c_[X, np.eye(q["s"].max() + 1)[q["s"]][:, 1:], (np.eye(q["s"].max() + 1)[q["s"]] * (q["pz"] - .15)[:, None])[:, 1:]]
            r[t] = slope(q[y], q["e"], q["age"], q["e_age"], X)
        print(f"{n:18s} N={r['N']:3d} age-mass corr {r['corr_age_mass']:.2f} dz {r['dz'] or 0:.3f}", " | ".join(f"{t} {sh(r[t]['eiv'])}" for t, *_ in tests)); print(" " * 45, " | ".join(f"{t} {sh(r[t]['plain'])}" for t, *_ in tests))
    print("\n== 3. Why the absorption-line sample loses its trend (same 28 supernovae, ages with errors)")
    for n in ("Kang YEPS", "Kang TMJ11", "R19 global", "G11"):
        q = M[n]; o = np.ones((len(q["e"]), 1)); f = lambda y, e: slope(y, e, q["age"], q["e_age"], o)["eiv"]
        r = out["why " + n] = dict(published=f(q["hr"], q["e_hr"]), raw_cmb=f(q["raw"] + q["nomot"], q["e"]), raw_motion=f(q["raw"], q["e"]), standard_cmb=f(q["pub"] + q["nomot"], q["e"]), published_motion=f(q["hr"] - q["nomot"], q["e_hr"]),
                                 rms=[float(v.std()) for v in (q["hr"], q["hr"] - q["nomot"], q["raw"] + q["nomot"], q["raw"])], corr_motion_age=float(np.corrcoef(q["nomot"], q["age"])[0, 1]))
        print(f"{n:11s} published residuals {sh(r['published'])} | with galaxy motions corrected {sh(r['published_motion'])} | Pantheon+ uncorrected light curves: CMB redshift {sh(r['raw_cmb'])}, motions corrected {sh(r['raw_motion'])} | scatter {np.round(r['rms'],3)}")
    print("  Kang sample: galaxy redshift (their table 1) against the Pantheon+ redshift, which averages over the host's group or cluster")
    mu = lambda z: 5 * np.log10(z * (1 + .775 * z))                          # enough at z < 0.08
    for n in ("Kang YEPS", "Kang TMJ11"):
        q = M[n]; o = np.ones((len(q["e"]), 1)); dv = (q["z"] - q["zhel"]) * 299792; big = abs(dv) > 500; fix = q["hr"] + mu(q["z"]) - mu(q["zhel"]); L = q["lc"]
        fz = lambda y, k: slope(y[k], q["e_hr"][k], q["age"][k], q["e_age"][k], o[k])["eiv"]; al = np.ones(len(big), bool)
        std = L[:, 0] - q["m0"] + .15 * L[:, 1] - 3.69 * L[:, 2]
        r = out["groups " + n] = dict(shifted=[[str(i), float(v), float(t)] for i, v, t in zip(q["id"][big], dv[big], q["age"][big])], published=fz(q["hr"], al), published_group_z=fz(fix, al), published_group_z_and_motions=fz(fix - q["nomot"], al), published_without_shifted=fz(q["hr"], ~big),
                                      their_lightcurves_group_z_motions=fz(std, al), pantheon_lightcurves_theirs_alpha_beta=fz(q["mB"] - q["m0"] + .15 * q["x1"] - 3.69 * q["c"], al), rms=[float(q["hr"].std()), float(q["hr"][~big].std()), float(fix.std()), float(std.std())])
        print("  ", n, "moved by >500 km/s:", [(i, round(v), t) for i, v, t in r["shifted"]], "\n     ", {a: sh(v) for a, v in r.items() if a not in ("shifted", "rms")}, np.round(r["rms"], 3))
        j = [fz(q["hr"], np.arange(len(o)) != i)[0] for i in range(len(o))]; print("      leave one out, published:", round(min(j), 3), round(max(j), 3))
    json.dump(out, open("results/measured_ages.json", "w"), indent=1)
