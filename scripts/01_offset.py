"""Does the preference survive a free low-z supernova calibration step?"""
import json
from detest import fast, data
out = {}
for n in ("PantheonPlus", "Union3", "DESY5", "DES-Dovekie"):
    sn = data.SN(n)
    base = fast.fit("lcdm", sn)[0]
    r = {"n": sn.n, "n_low": sn.nlow, "prior": {}}
    for s in (False, .005, .01, .02, .05, True):
        sn.set_offset(s)
        L, C = fast.fit("lcdm", sn), fast.fit("cpl", sn)
        r["prior"][str(s)] = dict(dchi2=C[0] - L[0], sigma=fast.sigma(L[0] - C[0]), w0=C[1][3], wa=C[1][4],
                                  lcdm_vs_base=L[0] - base, cpl_vs_base=C[0] - base)
    r["step_lcdm"] = sn.best_offset(fast.G.x, fast.observables(L[1])[2])
    r["step_cpl"] = sn.best_offset(fast.G.x, fast.observables(C[1])[2])
    out[n] = r
    print(n, f"step(LCDM)={r['step_lcdm'][0]:+.3f}+-{r['step_lcdm'][1]:.3f} step(CPL)={r['step_cpl'][0]:+.3f}")
    for k, v in r["prior"].items():
        print("   prior", k, {a: round(b, 2) for a, b in v.items()})
json.dump(out, open("results/offset.json", "w"), indent=1)
