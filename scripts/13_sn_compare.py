"""DES-Dovekie and Pantheon+ compared supernova by supernova.

Question: with a cosmological constant, DES-Dovekie wants its low-z supernovae 0.036 mag
fainter relative to its high-z ones and Pantheon+ wants -0.009. Where does that come from?"""
import json, os
import numpy as np
from detest import data as D, fast
from detest.background import C as CL
DES = os.environ.get("DES_SN", "/home/user/des-science/des-sn5yr") + "/4_DISTANCES_COVMAT/"
OM = 0.303                                         # LCDM reference; only differences low - high matter
H, DM = fast.G.solve(0.682, OM * 0.682 ** 2 - 0.000645)


def mu_ref(z, zh):
    return 5 * np.log10(np.interp(np.log1p(z), fast.G.x, DM) * (1 + zh))


def load():
    L = [l.split() for l in open(DES + "DES-Dovekie_Metadata.csv") if l[:3] in ("VAR", "SN:")]
    n = L[0][1:]; rows = [dict(zip(n, r[1:])) for r in L[1:]]
    num = ("zHD", "zHEL", "VPEC", "x1", "c", "mB", "x0", "MU", "biasCor_mu", "HOST_LOGMASS", "MUERR", "FITPROB", "IDSURVEY")
    d = {k: np.array([float(r[k]) for r in rows]) for k in num}; d["CID"] = np.array([r["CID"].lower() for r in rows])
    z, zh, m, cov, low = D.load_sn("DES-Dovekie")
    # metadata -> covariance order: unique on (z, MU)
    key = {(round(a, 5), round(b, 4)): i for i, (a, b) in enumerate(zip(z, m))}
    idx = np.array([key.get((round(a, 5), round(b, 4)), -1) for a, b in zip(d["zHD"], d["MU"])])
    if (idx < 0).any():
        idx = np.array([int(np.argmin(abs(z - a) * 1e3 + abs(m - b))) for a, b in zip(d["zHD"], d["MU"])])
    assert len(set(idx)) == len(z) and abs(m[idx] - d["MU"]).max() < 2e-3
    d["cov"] = cov[np.ix_(idx, idx)]
    p = np.genfromtxt(D.SNE + "/PantheonPlus/Pantheon+SH0ES.dat", names=True, dtype=None, encoding=None)
    pc = np.loadtxt(D.SNE + "/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(len(p), -1)
    k = p["zHD"] > .01
    q = {c: p[c][k] for c in p.dtype.names}; q["cov"] = pc[np.ix_(k, k)]; q["CID"] = np.array([str(c).lower() for c in q["CID"]])
    return d, q


def step(res, cov, low):
    """GLS low-minus-high offset with a free overall zero point."""
    I = np.linalg.inv(cov); T = np.c_[np.ones(len(res)), low.astype(float)]
    F = np.linalg.inv(T.T @ I @ T); return (F @ T.T @ I @ res)[1], F[1, 1] ** .5


if __name__ == "__main__":
    d, q = load(); out = {}
    rd, rq = d["MU"] - mu_ref(d["zHD"], d["zHEL"]), q["m_b_corr"] - mu_ref(q["zHD"], q["zHEL"])
    lowd, lowq = d["IDSURVEY"] != 10, ~np.isin(q["IDSURVEY"], [1, 4, 10, 15, 100, 101, 106])
    # match; for Pantheon+ duplicates prefer the same survey
    pair = []
    for i, c in enumerate(d["CID"]):
        j = np.where(q["CID"] == c)[0]
        if len(j):
            s = j[q["IDSURVEY"][j] == d["IDSURVEY"][i]]; pair.append((i, (s if len(s) else j)[0]))
    i, j = np.array(pair).T
    same = d["IDSURVEY"][i] == q["IDSURVEY"][j]
    print("matched low", lowd[i].sum(), "high", (~lowd[i]).sum(), "| same source survey", same.sum(), "| max |dz_hel|", abs(d["zHEL"][i] - q["zHEL"][j]).max().round(4))

    print("\n-- chain from the DES answer to the Pantheon+ answer (low - high step, mag)")
    def show(n, r, c, l, k):
        s = step(r[k], c[np.ix_(k, k)], l[k]); out[n] = [float(v) for v in s] + [int(l[k].sum()), int((~l[k]).sum())]
        print(f"{n:62s} {s[0]:+.4f} +- {s[1]:.4f}  ({l[k].sum()} low, {(~l[k]).sum()} high)")
    a = np.arange
    show("1 DES-Dovekie, everything", rd, d["cov"], lowd, a(len(rd)))
    show("2 DES-Dovekie, all low, only shared high", rd, d["cov"], lowd, np.r_[np.where(lowd)[0], i[~lowd[i]]])
    show("3 DES-Dovekie, shared supernovae only", rd, d["cov"], lowd, i)
    show("4 Pantheon+ distances, the same supernovae", rq, q["cov"], lowq, j)
    hq = np.where(~lowq)[0]
    show("5 Pantheon+, shared low, all high", rq, q["cov"], lowq, np.unique(np.r_[j[lowq[j]], hq]))
    show("6 Pantheon+, all low z>0.025, all high", rq, q["cov"], lowq, np.r_[np.where(lowq & (q["zHD"] > .025))[0], hq])
    show("7 Pantheon+, everything", rq, q["cov"], lowq, a(len(rq)))

    # --- what differs for the same supernova
    lo = lowd[i]
    A, B, G, M0 = .169, 3.14, .033, None
    hm = np.where(d["HOST_LOGMASS"] > 10, .5, -.5)
    terms_d = dict(brightness=-2.5 * np.log10(d["x0"]), stretch=A * d["x1"], colour=-B * d["c"], host=G * hm, bias=-d["biasCor_mu"])
    chk = d["MU"] - sum(terms_d.values()); print("\nDES recipe check: scatter of MU - sum(terms) =", np.std(chk).round(4))
    terms_d["leftover"] = chk
    y = q["m_b_corr"] + q["biasCor_m_b"] + 2.5 * np.log10(q["x0"]); X = np.c_[q["x1"], -q["c"], np.ones(len(y))]
    k = np.ones(len(y), bool)
    for _ in range(5):
        co = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; rr = y - X @ co; k = abs(rr) < 4 * np.std(rr[k]) + 1e-9
    rr = y - X[:, :2] @ co[:2]
    print("Pantheon+ recovered alpha, beta =", co[:2].round(4), "scatter", np.std(rr).round(4))
    terms_q = dict(brightness=-2.5 * np.log10(q["x0"]), stretch=co[0] * q["x1"], colour=-co[1] * q["c"], host=0 * rr, bias=-q["biasCor_m_b"], leftover=rr)
    dif = {n: terms_d[n][i] - terms_q[n][j] for n in terms_d}
    dif["redshift"] = -(mu_ref(d["zHD"][i], d["zHEL"][i]) - mu_ref(q["zHD"][j], q["zHEL"][j]))
    tot = rd[i] - rq[j]
    assert abs(sum(dif.values()) - tot).max() < 1e-6
    rng = np.random.default_rng(0); nl, nh = np.where(lo)[0], np.where(~lo)[0]
    def dd(v, w=None):
        f = lambda a, b: v[a].mean() - v[b].mean()
        bs = [f(rng.choice(nl, len(nl)), rng.choice(nh, len(nh))) for _ in range(2000)]
        return f(nl, nh), np.std(bs)
    print("\n-- same supernovae, DES minus Pantheon+, (low mean) - (high mean), unweighted")
    for n, v in {"TOTAL": tot, **dif}.items():
        s = dd(v); out["diff " + n] = [float(x) for x in s]
        print(f"{n:12s} {s[0]:+.4f} +- {s[1]:.4f}   low {v[nl].mean():+.4f}  high {v[nh].mean():+.4f}  scatter low {v[nl].std():.3f} high {v[nh].std():.3f}")
    med = np.median(tot[nl]) - np.median(tot[nh]); print("TOTAL with medians", med.round(4)); out["diff TOTAL median"] = float(med)
    print("\n-- by source survey (DES minus Pantheon+, relative to the mean over shared DES supernovae)")
    nm = {5: "CSP", 63: "CfA3S", 64: "CfA3K", 65: "CfA4p2", 66: "CfA4p3", 150: "Foundation"}
    for s in sorted(nm):
        k = d["IDSURVEY"][i] == s
        v = tot[k] - tot[nh].mean(); w = {n: float((dif[n][k] - dif[n][nh].mean()).mean()) for n in dif}
        out["survey " + nm[s]] = dict(n=int(k.sum()), total=float(v.mean()), err=float(v.std() / k.sum() ** .5), **w)
        print(f"{nm[s]:10s} n={k.sum():3d} {v.mean():+.4f} +- {v.std() / k.sum() ** .5:.4f}", {a: round(b, 3) for a, b in w.items()})
    big = np.argsort(-abs(tot - np.where(lo, tot[nl].mean(), tot[nh].mean())))[:10]
    print("\nlargest outliers:", [(d["CID"][i[b]], int(d["IDSURVEY"][i[b]]), int(q["IDSURVEY"][j[b]]), round(float(tot[b] - tot[nh].mean()), 2)) for b in big])
    json.dump(out, open("results/sn_compare.json", "w"), indent=1)
