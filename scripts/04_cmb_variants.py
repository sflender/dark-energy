"""Which CMB ingredient drives the preference? Vary the tau prior and lensing."""
import json, importlib
from multiprocessing import Pool
import detest.cmb as cmb
full = importlib.import_module("03_fullcmb")
V = {"baseline": {}, "no lensing": {"lens": False}, "tau free": {"tau": (0.0544, 10.)},
     "tau=0.0506+-0.0086 (lower)": {"tau": (0.0506, .0086)}, "tau=0.09+-0.005 (hypothetical)": {"tau": (.09, .005)}}


def go(a):
    v, sn, off = a
    o = V[v]
    cmb.TAU = o.get("tau", (0.0544, 0.0073))
    C = cmb.CMB
    full.CMB = (lambda: C(lensing=o.get("lens", True)))
    L, W = full.solve((sn, off, "lcdm")), full.solve((sn, off, "cpl"))
    d = L["chi2"] - W["chi2"]
    return dict(variant=v, sn=sn, free_step=off, dchi2=-d, sigma=full.fast.sigma(d), tau_lcdm=L["x"][3], tau_cpl=W["x"][3], w0=W["x"][7], wa=W["x"][8])


if __name__ == "__main__":
    with Pool(4, maxtasksperchild=1) as P:
        R = P.map(go, [(v, s, False) for v in V for s in (None, "DES-Dovekie")]
                  + [("tau free", s, True) for s in ("PantheonPlus", "Union3", "DESY5", "DES-Dovekie")]
                  + [("tau free", s, False) for s in ("PantheonPlus", "Union3", "DESY5")], chunksize=1)
    for r in R: print({k: round(v, 3) if isinstance(v, float) else v for k, v in r.items()})
    json.dump(R, open("results/cmb_variants.json", "w"), indent=1)
