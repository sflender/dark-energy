"""Is the shared-supernova comparison fair? The distant DES supernovae that Pantheon+ shares were
picked for spectroscopy, which favours bright ones. DES corrects its full sample, not that subset."""
import importlib.util, json
import numpy as np
sp = importlib.util.spec_from_file_location("cmp", "scripts/13_sn_compare.py")
M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
d, q = M.load(); out = {}
r = d["MU"] - M.mu_ref(d["zHD"], d["zHEL"]); hi = d["IDSURVEY"] == 10
sh = np.isin(d["CID"], q["CID"]) & hi
w = 1 / d["MUERR"] ** 2
m = lambda k: (np.sum(w[k] * r[k]) / w[k].sum(), w[k].sum() ** -.5)
ix = {c: j for j, c in enumerate(q["CID"])}
print("z range | shared minus unshared DES residual | DES minus P+ bias correction, shared")
for a, b in ((.05, .3), (.3, .45), (.45, .9), (.05, .9)):
    k = hi & (d["zHD"] > a) & (d["zHD"] <= b); s, u = m(k & sh), m(k & ~sh)
    bd = np.array([-d["biasCor_mu"][i] + q["biasCor_m_b"][ix[d["CID"][i]]] for i in np.where(k & sh)[0]])
    out[f"{a}-{b}"] = [s[0] - u[0], (s[1] ** 2 + u[1] ** 2) ** .5, float(bd.mean())]
    print(f"{a}-{b}: {s[0]-u[0]:+.4f} +- {(s[1]**2+u[1]**2)**.5:.4f} (n={int((k&sh).sum())}/{int((k&~sh).sum())}) | {bd.mean():+.4f}")
# matched in redshift: reweight unshared to the shared z distribution by fine bins
e = np.quantile(d["zHD"][sh], np.linspace(0, 1, 9)); e[-1] += 1e-6; D, V, N = 0, 0, 0
for a, b in zip(e[:-1], e[1:]):
    k = hi & (d["zHD"] >= a) & (d["zHD"] < b); s, u = m(k & sh), m(k & ~sh); n = (k & sh).sum()
    D += n * (s[0] - u[0]); V += n * n * (s[1] ** 2 + u[1] ** 2); N += n
out["z-matched"] = [D / N, V ** .5 / N]; print(f"redshift-matched: {D/N:+.4f} +- {V**.5/N:.4f}")
json.dump(out, open("results/sn_selection.json", "w"), indent=1, default=float)
