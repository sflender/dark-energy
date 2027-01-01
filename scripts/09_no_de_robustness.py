"""Does the BAO verdict depend on one kind of measurement, and how large an artifact would
be needed to fake acceleration?"""
import importlib.util, json
import numpy as np
from detest import data as D, fast
sp = importlib.util.spec_from_file_location("nde", "scripts/08_no_dark_energy.py")
M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
Z, V, K, C = fast.Z, fast.V, fast.KIND, fast.COV
out = {}
cuts = {"all": Z > 0, "transverse (+D_V) only": K != "DH", "radial only": K == "DH", "drop Ly-alpha": Z < 2}
cuts.update({f"drop z={q}": Z != q for q in sorted(set(Z)) if q < 2})
for n, k in cuts.items():
    fast.Z, fast.V, fast.KIND, fast.COV = Z[k], V[k], K[k], C[np.ix_(k, k)]
    r = {m: M.best(m, None, True, 0) for m in ("lcdm", "eds", "open", "rhct", "timescape")}
    out[n] = {m: v[0] - r["lcdm"][0] for m, v in r.items() if m != "lcdm"}
    print(f"{n:24s} LCDM chi2={r['lcdm'][0]:.1f}/{k.sum()}", {a: round(float(b), 1) for a, b in out[n].items()})
fast.Z, fast.V, fast.KIND, fast.COV = Z, V, K, C
L, E = M.dist("lcdm", .30)[0], M.dist("eds")[0]
d = lambda z: 5 * np.log10(np.interp(np.log1p(z), M.x, L) / np.interp(np.log1p(z), M.x, E))
out["eds_extra_dimming_mag"] = {str(z): float(d(z) - d(.03)) for z in (.3, .5, 1., 1.5)}
print("extra SN dimming needed without dark energy, relative to z=0.03:", {k: round(v, 2) for k, v in out["eds_extra_dimming_mag"].items()})
sn = D.SN("DES-Dovekie")
out["timescape_f"] = {n: M.best("timescape", *a)[1] for n, a in {"SN": (sn, False, 0), "BAO": (None, True, 0)}.items()}
for n, a in {"SN": (sn, False, 0), "BAO": (None, True, 0)}.items():
    g = np.linspace(.5, .95, 226); c = np.array([M.chi2("timescape", q, *a) for q in g]); k = g[c < c.min() + 1]
    print("timescape void fraction from", n, round(g[c.argmin()], 3), "68%:", round(k[0], 3), round(k[-1], 3), " 99.7%:", g[c < c.min() + 9][[0, -1]].round(3))
json.dump(out, open("results/no_dark_energy_robustness.json", "w"), indent=1, default=float)

# Loophole: supernovae + transverse BAO only
k = K != "DH"
fast.Z, fast.V, fast.KIND, fast.COV = Z[k], V[k], K[k], C[np.ix_(k, k)]
for n in ("PantheonPlus", "Union3", "DES-Dovekie"):
    s = D.SN(n)
    for lab, star in (("", 0), (" + CMB angle (3%)", .03)):
        r = {m: M.best(m, s, True, star) for m in ("lcdm", "eds", "open", "rhct", "timescape")}
        out[n + " + transverse BAO" + lab] = {m: v[0] - r["lcdm"][0] for m, v in r.items() if m != "lcdm"}
        print(n + " + transverse BAO" + lab, {m: round(float(v[0] - r["lcdm"][0]), 1) for m, v in r.items() if m != "lcdm"}, "f =", round(r["timescape"][1], 3))
json.dump(out, open("results/no_dark_energy_robustness.json", "w"), indent=1, default=float)
