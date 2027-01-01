"""Apparent low-z step that a *perfectly calibrated* supernova sample would show when
interpreted with a cosmological constant, if dark energy really evolves as fitted."""
import importlib.util, json
import numpy as np
from detest import fast, data as D
sp = importlib.util.spec_from_file_location("score", "predictions/score.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
out = {}
for n in ("DES-Dovekie", "PantheonPlus"):
    sn = D.SN(n, offset=True)
    for h in ("evolving", "offset"):
        X = []
        for p in S.draws(h, 300):
            c, b, DM = fast.observables(p)
            d = sn.theory(fast.G.x, DM)
            L = fast.fit("lcdm", sn, c, b, d)[1]
            X.append(sn.best_offset(fast.G.x, fast.observables(L)[2], d)[0])
        out[f"{n}|{h}"] = [float(np.mean(X)), float(np.std(X))]
    L = fast.fit("lcdm", sn)[1]
    out[f"{n}|measured"] = [float(v) for v in sn.best_offset(fast.G.x, fast.observables(L)[2])]
for k, v in out.items(): print(k, np.round(v, 4))
json.dump(out, open("predictions/sn_step.json", "w"), indent=1)
