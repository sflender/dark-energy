"""Which measurements create the preference for evolving dark energy? Remove one at a time, and compare the
matter density each probe wants if dark energy is constant. Parts: loo | tension | shifts | swap | mocks | mocks_nosn | full | cmbtension (default: all, about 4 minutes).
'full' uses the full CMB likelihood of script 03, everything else the compressed CMB. All deltas are chi2(LCDM) - chi2(w0wa)."""
import importlib, json, os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
from scipy.optimize import brentq, least_squares
from detest import fast, data as D

SNS = ["PantheonPlus", "Union3", "DES-Dovekie"]
TRACER = {.295: "BGS", .51: "LRG1", .706: "LRG2", .934: "LRG3+ELG1", 1.321: "ELG2", 1.484: "QSO", 2.33: "Lya"}
ZB = sorted(set(fast.Z)); RANGE = {"z<0.1": (0, .1), "0.1<z<0.3": (.1, .3), "0.3<z<0.6": (.3, .6), "z>0.6": (.6, 9)}


class Sub(D.SN):
    """Compressed Hubble diagram of the supernovae in `keep`; the magnitude zero point is free, no low-z step."""
    def __init__(s, name, keep=None, nodes=30):
        z, zh, m, cov, low = D.load_sn(name); k = np.ones(len(z), bool) if keep is None else keep(z, low); z, zh, m, low, cov = z[k], zh[k], m[k], low[k], cov[np.ix_(k, k)]
        s.n, s.nlow = len(z), int(low.sum()); g = D.Grid(4001); DM = g.solve(.68, .142)[1]; s.ref = lambda q: np.interp(np.log1p(q), g.x, DM); y = m - 5 * np.log10(s.ref(z) * (1 + zh))
        if name == "Union3": s.znode, B = z, np.eye(len(z))
        else:
            f = lambda x: np.array([np.interp(np.log(z), np.log(x), e) for e in np.eye(len(x))]).T; s.znode = np.geomspace(z.min(), z.max() * 1.0001, nodes); B = f(s.znode); g_ = B.sum(0) > .5
            g_[[0, -1]] = True; s.znode = s.znode[g_]; B = f(s.znode)                         # drop nodes with no supernova near them
        I = np.linalg.inv(cov); F = B.T @ I @ B; s.F = (F + F.T) / 2; s.d = np.linalg.solve(s.F, B.T @ I @ y); s.K = len(s.znode); s.L = np.linalg.cholesky(np.linalg.inv(s.F)); s.stepvec = np.zeros(s.K); s.set_offset(False, np.ones(s.K))


def delta(sn=None, **k): a, b = fast.fit("lcdm", sn, **k), fast.fit("cpl", sn, **k); return dict(dchi2=a[0] - b[0], sigma=fast.sigma(a[0] - b[0]), w0=b[1][3], wa=b[1][4], Om=a[1][1] / 10 / a[1][0] ** 2 + .00064 / a[1][0] ** 2)


def loo(name):
    """Everything removable, one at a time, with the compressed CMB."""
    sn = Sub(name) if name else None; r = {"all": delta(sn)}
    if name: assert abs(r["all"]["dchi2"] - delta(D.SN(name))["dchi2"]) < .05
    for z in ZB: r["no BAO " + TRACER[round(z, 3)]] = delta(sn, drop=z)
    if name:
        for t, (a, b) in RANGE.items(): r["no SN " + t] = delta(Sub(name, lambda z, low: ~((z >= a) & (z < b))))
        if name != "Union3": r["no SN low-z surveys"] = delta(Sub(name, lambda z, low: ~low))
    return name or "none", r


LOW = lambda name: (lambda z, low: ~low)                                         # without the nearby external surveys


def full(job):
    """Full CMB likelihood: (SN sample, drop LRG2?, drop low-z SNe?, model) or ("CMB only", tau prior width)."""
    import detest.cmb as cmb; F = importlib.import_module("03_fullcmb"); cmb.TAU = (.0544, .0073)
    if job[0] == "CMB only":
        cmb.TAU = (.0544, job[1]); L = F.Like; res = L.res
        def only(self, p): return self.c.run(p)[0]
        L.res = only; r = F.solve((None, False, "lcdm")); L.res = res; x, C = np.array(r["x"]), np.array(r["cov"]); h, ob, oc = x[:3]; rd = fast.horizons(ob, ob + oc)[1]
        f = lambda q: np.array([(q[1] + q[2] + .00064) / q[0] ** 2, q[0] * fast.horizons(q[1], q[1] + q[2])[1]]); J = np.array([(f(x + e) - f(x - e)) / 2e-5 for e in np.eye(len(x)) * 1e-5]).T; return job, dict(chi2=r["chi2"], v=f(x).tolist(), cov=(J @ C @ J.T).tolist(), tau=x[3])
    name, lrg2, low, model = job; k = np.ones(13, bool) if not lrg2 else fast.Z != .706; W = D.whiten(fast.COV[np.ix_(k, k)]); G = F.GX
    class Like(F.Like):
        def __init__(s, *a): s.c = F.CMB(); s.sn = Sub(name, LOW(name) if low else None) if name else None
        def res(s, p):
            r, cam = s.c.run(p); DM = cam.comoving_radial_distance(fast.Z); b = D.bao_theory(fast.Z, fast.KIND, DM, cam.hubble_parameter(fast.Z), cam.get_derived_params()["rdrag"]); o = [r, W @ (b - fast.V)[k]]
            if s.sn: o.append(s.sn.residual(G, np.r_[0, cam.comoving_radial_distance(np.expm1(G[1:]))]))
            return np.concatenate(o)
    keep = F.Like; F.Like = Like; r = F.solve((name, False, model)); F.Like = keep; return job, dict(chi2=r["chi2"], x=r["x"], gain=r["last_gain"])


def lcdm(sn=None, bao=True, cmb=True):
    """Constant dark energy fitted to any subset; returns chi2, Omega_m, h r_d."""
    W = D.whiten(fast.COV)
    def res(p):
        c, b, DM = fast.observables([p[0], p[1], p[2]]); return np.concatenate([fast.WC @ (c - D.CMB_MU) if cmb else [(p[2] - 2.223) / .05] + ([] if bao else [(p[0] - .7) / .05])] + ([W @ (b - fast.V)] if bao else []) + ([sn.residual(fast.G.x, DM)] if sn is not None else []))
    r = least_squares(res, [.68, 1.42, 2.223], x_scale=[.01, .01, .01], bounds=([.4, .5, 1.8], [1.1, 3, 2.7]), xtol=1e-10, ftol=1e-10); f = lambda q: np.array([(q[1] / 10 + .00064) / q[0] ** 2, q[0] * fast.horizons(q[2] / 100, q[1] / 10)[1]]); C = np.linalg.inv(r.jac.T @ r.jac); J = np.array([(f(r.x + e) - f(r.x - e)) / 2e-5 for e in np.eye(3) * 1e-5]).T; return 2 * r.cost, f(r.x), J @ C @ J.T


def tension():
    o = {}; S = {n: Sub(n) for n in SNS}; S["DES-Dovekie, no low-z"] = Sub("DES-Dovekie", LOW(0)); S["PantheonPlus, no low-z"] = Sub("PantheonPlus", LOW(0))
    b, c = lcdm(cmb=False), lcdm(bao=False); o["BAO"], o["CMB compressed"] = [dict(Om=x[1][0], err=x[2][0, 0] ** .5, hrd=x[1][1], hrd_err=x[2][1, 1] ** .5) for x in (b, c)]; q = lcdm()[0] - b[0] - c[0]; o["BAO vs CMB compressed"] = dict(chi2=q, dof=2, sigma=fast.sigma(q, 2))
    for z in ZB:
        keep = fast.Z, fast.V, fast.KIND, fast.COV; k = fast.Z != z; fast.Z, fast.V, fast.KIND, fast.COV = fast.Z[k], fast.V[k], fast.KIND[k], fast.COV[np.ix_(k, k)]; x = lcdm(cmb=False); q = lcdm()[0] - x[0] - c[0]; o["BAO without " + TRACER[z]] = dict(Om=x[1][0], err=x[2][0, 0] ** .5, vs_cmb=fast.sigma(q, 2)); fast.Z, fast.V, fast.KIND, fast.COV = keep
    for n, s in S.items():
        x = lcdm(s, False, False); o["SN " + n] = dict(Om=x[1][0], err=x[2][0, 0] ** .5)
        for t, a, k in (("BAO", b, dict(cmb=False)), ("CMB compressed", c, dict(bao=False)), ("BAO+CMB", lcdm(), {})): q = lcdm(s, **k)[0] - a[0] - x[0]; o[f"SN {n} vs {t}"] = dict(chi2=q, dof=1, sigma=fast.sigma(q, 1))
    return o


def shifts():
    """How far must the nearby supernovae, or one BAO number, move before the preference is below 1 sigma?"""
    o = {}; g = np.arange(-.02, .0601, .005)
    for n in SNS:
        sn = D.SN(n); f = lambda s: (lambda a, b: a[0] - b[0])(fast.fit("lcdm", sn, snd=sn.d - s * sn.stepvec), fast.fit("cpl", sn, snd=sn.d - s * sn.stepvec)); y = np.array([f(s) for s in g]); hit = {}
        for t, lim in (("1 sigma", 2.296), ("2 sigma", 6.18)):
            i = np.flatnonzero((y[:-1] > lim) & (y[1:] <= lim)); hit[t] = brentq(lambda s: f(s) - lim, g[i[0]], g[i[0] + 1], xtol=1e-3) if len(i) else None
        o["low-z step " + n] = dict(shift=g.tolist(), dchi2=y.tolist(), **hit)
    e = np.sqrt(np.diag(fast.COV)); g = np.arange(-3, 3.01, .5)
    for n in (None, "DES-Dovekie"):
        sn = D.SN(n) if n else None; p = fast.fit("lcdm", sn)[1]; T = fast.observables(p)[1]
        for i in range(13):
            y = []
            for k in g: v = fast.V.copy(); v[i] += k * e[i]; y.append(delta(sn, bao=v)["sigma"])
            y = np.array(y); j = int(y.argmin()); o[f"BAO {n or 'no SN'} {TRACER[fast.Z[i]]} {fast.KIND[i]}"] = dict(pull_lcdm=float((fast.V[i] - T[i]) / e[i]), frac_err=float(e[i] / fast.V[i]), best_shift=float(g[j]), sigma_there=float(y[j]), sigma_1=[float(y[4]), float(y[8])], shift=g.tolist(), sigma=y.tolist())
    return o


def swap():
    """Replace DESI's LRG points by the older SDSS measurements at similar redshift (same kind of galaxy, partly the same sky)."""
    o = {}; keep = fast.Z, fast.V, fast.KIND, fast.COV; R = os.path.join(D.ROOT, "bao_data")
    a = [l.split() for l in open(f"{R}/sdss_DR16_LRG_BAO_DMDH.dat") if l.strip() and l[0] != "#"]; A = np.loadtxt(f"{R}/sdss_DR16_LRG_BAO_DMDH_covtot.txt"); za, va, ka = np.array([float(x[0]) for x in a]), np.array([float(x[1]) for x in a]), np.array([x[2][:2] for x in a])
    for tag, drop, use in (("LRG2 -> SDSS 0.698", [.706], za > .6), ("LRG1+LRG2 -> SDSS 0.38, 0.51, 0.698", [.51, .706], za > 0)):
        k = ~np.isin(keep[0], drop); n = use.sum(); C = np.zeros((k.sum() + n,) * 2); C[:k.sum(), :k.sum()] = keep[3][np.ix_(k, k)]; C[k.sum():, k.sum():] = A[np.ix_(use, use)]; fast.Z, fast.V, fast.KIND, fast.COV = np.r_[keep[0][k], za[use]], np.r_[keep[1][k], va[use]], np.r_[keep[2][k], ka[use]], C
        for s in [None] + SNS: o[f"{tag} | {s or 'no SN'}"] = delta(Sub(s) if s else None, bao=fast.V)
    f = f"{R}/desi_2024_gaussian_bao_LRG_GCcomb_z0.6-0.8_"; v = np.array([float(l.split()[1]) for l in open(f + "mean.txt") if l[0] != "#"]); C1 = np.loadtxt(f + "cov.txt"); k = keep[0] == .706; C = keep[3].copy(); C[np.ix_(k, k)] = C1; fast.Z, fast.V, fast.KIND, fast.COV = keep[0], keep[1].copy(), keep[2], C; fast.V[k] = v
    for s in [None] + SNS: o[f"LRG2 -> its own first-year (DR1) value | {s or 'no SN'}"] = delta(Sub(s) if s else None, bao=fast.V)
    fast.Z, fast.V, fast.KIND, fast.COV = keep; return o


def setup():
    """Supernova subsets as linear maps of one simulated Hubble diagram, so that removals in a mock share its noise."""
    global MK; z, zh, m, cov, low = D.load_sn("DES-Dovekie"); K = {"all": np.ones(len(z), bool), "no SN low-z surveys": ~low, **{"no SN " + t: ~((z >= a) & (z < b)) for t, (a, b) in RANGE.items() if t != "z<0.1"}}; MK = dict(z=z, zh=zh, L=np.linalg.cholesky(cov), sub={})
    for t, k in K.items():
        s = Sub("DES-Dovekie", lambda *_: k); I = np.linalg.inv(cov[np.ix_(k, k)]); B = np.array([np.interp(np.log(z[k]), np.log(s.znode), e) for e in np.eye(s.K)]); MK["sub"][t] = (s, k, np.linalg.solve(s.F, B @ I), 5 * np.log10(s.ref(z[k]) * (1 + zh[k])))


def loomock(c, b, y):
    """Largest fall of delta chi2 over the removals tried on the data: (all, falls by item)."""
    f = lambda t, **k: (lambda q: fast.fit("lcdm", q[0], c, b, q[2] @ (y[q[1]] - q[3]), **k)[0] - fast.fit("cpl", q[0], c, b, q[2] @ (y[q[1]] - q[3]), **k)[0])(MK["sub"][t]); a = f("all"); return [a] + [a - f("all", drop=z) for z in ZB] + [a - f(t) for t in MK["sub"] if t != "all"]


def mock(job):
    """LCDM: noise rescaled along the two w0-wa directions so that the preference is about as strong as observed. CPL: plain noise."""
    truth, seed, target = job; r = np.random.default_rng([41, seed, truth == "cpl"]); p = MK["p"][truth]; c, b, DM = fast.observables(p); mu = 5 * np.log10(np.interp(np.log1p(MK["z"]), fast.G.x, DM) * (1 + MK["zh"])); n = [r.standard_normal(3), r.standard_normal(13), r.standard_normal(len(mu))]
    if truth == "lcdm": q = np.concatenate(n); P = MK["P"]; a = P.T @ q; q = q + P @ (a * (np.sqrt(target) / np.linalg.norm(a) - 1)); n = [q[:3], q[3:16], q[16:]]
    return loomock(c + np.linalg.cholesky(D.CMB_COV) @ n[0], b + np.linalg.cholesky(fast.COV) @ n[1], mu + MK["L"] @ n[2])


def plane():
    """Orthonormal basis of the whitened-data directions that only w0, wa can fit (linear, at the LCDM best fit)."""
    p = np.r_[MK["p"]["lcdm"], -1, 0]
    def v(p): c, b, DM = fast.observables(p); return np.concatenate([np.linalg.solve(np.linalg.cholesky(D.CMB_COV), c), np.linalg.solve(np.linalg.cholesky(fast.COV), b), np.linalg.solve(MK["L"], 5 * np.log10(np.interp(np.log1p(MK["z"]), fast.G.x, DM)))])
    st = np.diag([1e-3, 1e-3, 1e-3, .01, .01]); J = np.array([(v(p + e) - v(p - e)) / 2 for e in st]).T; J = np.c_[J[:, :3], np.r_[np.zeros(16), np.linalg.solve(MK["L"], np.ones(len(MK["z"])))], J[:, 3:]]; J /= np.linalg.norm(J, axis=0); return np.linalg.qr(J)[0][:, 4:]


def mocks(N=300):
    setup(); s = Sub("DES-Dovekie"); MK["p"] = {m: fast.fit(m, s)[1] for m in ("lcdm", "cpl")}; MK["P"] = plane(); obs = loomock(D.CMB_MU, fast.V, D.load_sn("DES-Dovekie")[2]); L = ["all"] + [TRACER[z] for z in ZB] + [t for t in MK["sub"] if t != "all"]; o = dict(items=L, observed=obs, N=N)
    with Pool(2) as P:
        for t in ("lcdm", "cpl"):
            X = np.array(P.map(mock, [(t, i, obs[0]) for i in range(N)], chunksize=5)); k = abs(X[:, 0] - obs[0]) < 4; Y = X[k]; f, of = Y[:, 1:] / Y[:, :1], np.array(obs[1:]) / obs[0]; i = f.argmax(1); bao, obao = f[:, :7].max(1), of[:7].max(); two = np.sort(f, 1)[:, -2]
            o[t] = dict(used=int(k.sum()), median=float(np.median(X[:, 0])), worst=float((f.max(1) >= of.max()).mean()), worst_bao=float((bao >= obao).mean()), median_worst=float(np.median(f.max(1))), which={L[1 + j]: float((i == j).mean()) for j in range(f.shape[1])}, same_item=float((f[:, of.argmax()] >= of.max()).mean()), same_bao=float((f[:, of[:7].argmax()] >= obao).mean())); print(t, o[t], flush=True)
    return o


def mock0(job):
    """As mock(), for BAO + CMB without supernovae."""
    truth, seed, target = job; r = np.random.default_rng([42, seed, truth == "cpl"]); p = MK["p0"][truth]; c, b, _ = fast.observables(p); q = r.standard_normal(16)
    if truth == "lcdm": a = MK["P0"].T @ q; q = q + MK["P0"] @ (a * (np.sqrt(target) / np.linalg.norm(a) - 1))
    return loo0(c + np.linalg.cholesky(D.CMB_COV) @ q[:3], b + np.linalg.cholesky(fast.COV) @ q[3:])


def loo0(c, b): f = lambda **k: fast.fit("lcdm", None, c, b, **k)[0] - fast.fit("cpl", None, c, b, **k)[0]; a = f(); return [a] + [a - f(drop=z) for z in ZB]


def mocks_nosn(N=400):
    global MK; MK = dict(p0={m: fast.fit(m)[1] for m in ("lcdm", "cpl")}); p = np.r_[MK["p0"]["lcdm"], -1, 0]; w = lambda p: (lambda c, b, _: np.r_[np.linalg.solve(np.linalg.cholesky(D.CMB_COV), c), np.linalg.solve(np.linalg.cholesky(fast.COV), b)])(*fast.observables(p))
    J = np.array([(w(p + e) - w(p - e)) / 2 for e in np.diag([1e-3, 1e-3, 1e-3, .01, .01])]).T; MK["P0"] = np.linalg.qr(J / np.linalg.norm(J, axis=0))[0][:, 3:]; obs = loo0(D.CMB_MU, fast.V); of = max(obs[1:]) / obs[0]; o = dict(observed=obs, N=N)
    with Pool(2) as P:
        for t in ("lcdm", "cpl"): X = np.array(P.map(mock0, [(t, i, obs[0]) for i in range(N)], chunksize=10)); Y = X[abs(X[:, 0] - obs[0]) < 2.5]; f = Y[:, 1:].max(1) / Y[:, 0]; o[t] = dict(used=len(Y), worst=float((f >= of).mean()), median_worst=float(np.median(f)), lrg2=float((Y[:, 3] / Y[:, 0] >= of).mean())); print(t, o[t], flush=True)
    return o


def cmbtension():
    """BAO against the full CMB likelihood in the plane (Omega_m, h r_d), constant dark energy."""
    F = json.load(open("results/evolving_drivers_full.json")); o = {}; keep = fast.Z, fast.V, fast.KIND, fast.COV
    for z in [None] + ZB:
        if z: k = keep[0] != z; fast.Z, fast.V, fast.KIND, fast.COV = keep[0][k], keep[1][k], keep[2][k], keep[3][np.ix_(k, k)]
        x = lcdm(cmb=False)
        for t, n in (("tau prior", "CMB only, tau prior 0.0073"), ("no tau prior", "CMB only, tau prior 10.0")): d = x[1] - F[n]["v"]; q = float(d @ np.linalg.solve(x[2] + np.array(F[n]["cov"]), d)); o[f"BAO{' without ' + TRACER[z] if z else ''} vs CMB, {t}"] = dict(chi2=q, sigma=fast.sigma(q, 2))
    fast.Z, fast.V, fast.KIND, fast.COV = keep; return o


def main(parts):
    for part in parts:
        t = time.time(); f = f"results/evolving_drivers_{part}.json"
        if part == "loo":
            with Pool(2) as P: o = dict(P.imap(loo, [None] + SNS))
            for n, r in o.items(): print(n, {k: round(v["sigma"], 2) for k, v in r.items()})
        elif part == "full":
            J = [("CMB only", .0073), ("CMB only", 10.)] + [(n, a, b, m) for n in [None] + SNS for a in (0, 1) for b in ((0, 1) if n else (0,)) for m in ("lcdm", "cpl")]; o = {}
            with Pool(2) as P:
                R = dict(P.imap_unordered(full, J))
            for j, r in R.items():
                if j[0] == "CMB only": o[f"CMB only, tau prior {j[1]}"] = r; print(j, np.round(r["v"], 4), np.sqrt(np.diag(r["cov"])).round(4))
                elif j[3] == "lcdm": q = R[(*j[:3], "cpl")]; d = r["chi2"] - q["chi2"]; k = f"{j[0] or 'no SN'}" + " -LRG2" * j[1] + " -lowz" * j[2]; o[k] = dict(dchi2=d, sigma=fast.sigma(d), w0=q["x"][7], wa=q["x"][8], chi2_lcdm=r["chi2"]); print(k, round(d, 2), round(o[k]["sigma"], 2), np.round(q["x"][7:], 2))
        else:
            o = dict(tension=tension, shifts=shifts, swap=swap, mocks=mocks, mocks_nosn=mocks_nosn, cmbtension=cmbtension)[part]()
            for k, v in o.items():
                if "mocks" not in part: print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items() if not isinstance(b, list)})
        json.dump(o, open(f, "w"), indent=1); print(f"[{part}: {time.time()-t:.0f} s]", flush=True)


if __name__ == "__main__": main(sys.argv[1:] or ["loo", "tension", "shifts", "swap", "mocks", "mocks_nosn", "full", "cmbtension"])
