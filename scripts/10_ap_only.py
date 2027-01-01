"""Ruler-free test. At each redshift keep only F_AP = D_M/D_H, in which the BAO ruler cancels,
even if its length changed with time. Then ask what common error in F_AP timescape needs."""
import importlib.util, json
import numpy as np
from detest import fast
sp = importlib.util.spec_from_file_location("nde", "scripts/08_no_dark_energy.py")
M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
Z, V, K, C = fast.Z, fast.V, fast.KIND, fast.COV
zs = sorted(set(Z[K == "DM"]))
F, E = [], []
for q in zs:
    i, j = np.where((Z == q) & (K == "DM"))[0][0], np.where((Z == q) & (K == "DH"))[0][0]
    f = V[i] / V[j]; g = np.array([1 / V[i], -1 / V[j]])
    F.append(f); E.append(f * np.sqrt(g @ C[np.ix_([i, j], [i, j])] @ g))
zs, F, E = map(np.array, (zs, F, E))


def th(m, p):
    DM, DH = M.dist(m, p); l = np.log1p(zs)
    return np.interp(l, M.x, DM) / np.interp(l, M.x, DH)


def fit(m, shift=0.0, sys=0.0, k=slice(None), grid=None):
    g = {"lcdm": np.linspace(.02, .9, 300), "open": np.linspace(.001, .99, 300), "timescape": np.linspace(.3, .97, 300), "eds": [None], "rhct": [None]}[m] if grid is None else grid
    c = [(((F - th(m, p) * (1 + shift)) ** 2 / (E ** 2 + (sys * F) ** 2))[k]).sum() for p in g]
    i = int(np.argmin(c)); return float(c[i]), g[i], np.array(c), g


if __name__ == "__main__":
    out = {"z": zs.tolist(), "F": F.tolist(), "err": E.tolist()}
    print("F_AP fractional errors", (E / F).round(4))
    for m in ("lcdm", "eds", "open", "rhct", "timescape"):
        c, p, cc, g = fit(m); out[m] = [c, p]
        rng = "" if p is None else f"1 sigma {np.array(g)[cc < c + 1][[0, -1]].round(3)}"
        print(m, f"chi2={c:.1f}/6 p={p}", rng)
    for p in (.68, .75, .80, .85):
        t = th("timescape", p); print("timescape f", p, "data/model-1 in %:", (100 * (F / t - 1)).round(2), f"chi2={(((F - t) / E) ** 2).sum():.1f}")
    print("timescape with common F_AP error:", {s: round(fit("timescape", s / 100)[0], 1) for s in (-8, -6, -4, -3, -2, -1, 0, 1, 2)})
    print("independent F_AP error per bin:", {s: (round(fit("timescape", 0, s / 100)[0], 1), round(fit("lcdm", 0, s / 100)[0], 1)) for s in (0, .1, 1, 2, 3, 5)})
    for q in range(6):
        k = np.arange(6) != q; print("drop", zs[q], "timescape-lcdm", round(fit("timescape", k=k)[0] - fit("lcdm", k=k)[0], 1))
    json.dump(out, open("results/ap_only.json", "w"), indent=1, default=float)
