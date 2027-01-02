"""Repeat the ruler-free timescape test with (1) the unified-tracer DESI DR2 BAO (arXiv:2608.27830,
table IX), in the default and the finer binning, and (2) BOSS void shapes at z=0.57."""
import importlib.util, json
import numpy as np
sp = importlib.util.spec_from_file_location("c", "scripts/17_paper_checks.py")
c = importlib.util.module_from_spec(sp); sp.loader.exec_module(c)
M, A = c.M, c.A
# zeff: D_M/r_d, err, D_H/r_d, err, correlation
U = {"default": {.950: (21.817, .158, 17.468, .203, -.373), 1.329: (27.742, .271, 14.042, .220, -.404), 1.828: (34.222, 1.028, 10.769, .539, -.451)},
     "finer bins": {.903: (21.090, .178, 17.965, .247, -.404), 1.095: (24.106, .321, 16.051, .358, -.443), 1.299: (27.549, .478, 14.121, .397, -.414),
                    1.490: (29.587, .515, 13.029, .383, -.501), 1.828: (34.222, 1.028, 10.769, .539, -.451)}}
def fit(zs, v, C):
    W0, c.W = c.W, np.array([np.linalg.inv(x) for x in C]); r = {}
    for m in c.G:
        T = np.array([[[np.interp(np.log1p(q), M.x, d) for d in D] for q in zs] for D in (M.dist(m, p) for p in c.g[m])])
        x = c.exact(v, T); i = x.sum(-1).argmin()
        r[m] = dict(chi2=float(x[i].sum()), par=float(c.g[m][i]), sigma=c.sig(x[i].sum(), len(zs) - 1), per_bin=x[i].round(1).tolist())
    c.W = W0; return r
k = [0, 1, 5]; C2 = [c.C[np.ix_(p, p)] for p in c.P]; out = {}
for n, u in U.items():
    zs = [*A.zs[:2], *u, A.zs[5]]
    v = np.array([c.v[0], c.v[1], *[(a[0], a[2]) for a in u.values()], c.v[5]])
    C = [C2[0], C2[1], *[np.array([[a[1] ** 2, a[4] * a[1] * a[3]], [a[4] * a[1] * a[3], a[3] ** 2]]) for a in u.values()], C2[5]]
    for tag, drop in ((n, None), (n + ", without the strongest bin", 1)):
        if drop:
            j = int(np.argmax(out[n]["timescape"]["per_bin"])); print("   strongest:", zs[j]); idx = [i for i in range(len(zs)) if i != j]
        else: idx = range(len(zs))
        out[tag] = r = fit([zs[i] for i in idx], v[list(idx)], [C[i] for i in idx])
        print(f"{tag:42s} N={len(idx)}", {m: (round(a['chi2'], 1), round(a['par'], 3), round(a['sigma'], 1), a['per_bin']) for m, a in r.items()})
f = lambda m, p, z: float(np.interp(np.log1p(z), M.x, M.dist(m, p)[0]) / np.interp(np.log1p(z), M.x, M.dist(m, p)[1]))
V = {"Nadathur 2020, z=0.57": (.57, .6859, .0071), "Hamaus 2020, z=0.51": (.51, .588, .004), "Fraser 2024 emulator (assumes LCDM), z=0.52": (.52, .6103, .0042)}
for n, (z, a, e) in V.items():
    t = {p: f("timescape", p, z) for p in (.60, .68, .708, .76, .85)}; l = f("lcdm", .30, z)
    out[n] = {"data": a, "err": e, "timescape": t, "lcdm": l}
    print(n, a, e, "LCDM(0.30)", round(l, 4), f"{(a-l)/e:+.1f} sigma |", {p: (round(x, 4), f"{(a-x)/e:+.1f} sigma, {100*(a/x-1):+.1f}%") for p, x in t.items()})
json.dump(out, open("results/updated_data.json", "w"), indent=1)
