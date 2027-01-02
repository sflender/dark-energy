"""The estimator of script 39 on real quasars: eBOSS DR16 (published: 611 km/s) and DESI DR1 (Wu & Xia: 358 km/s, code not public).
For each: the speed as observed, and the change when 1000 km/s is planted before or after the redshift cut."""
import importlib.util, json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__))
def mod(f): sp = importlib.util.spec_from_file_location("m" + f[:2], os.path.join(H, f)); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
T, D = mod("39_tomographic_2024.py"), mod("30_desi_redshift_dipole.py")


if __name__ == "__main__":
    d = D.load(); n = T.R(d["n"].T).T; cap = d["reg"] // 2; desi = [(1 + d["Z"][cap == i], n[cap == i], d["WEIGHT"][cap == i]) for i in (0, 1)]; one = [(1 + d["Z"], n, d["WEIGHT"])]; out = {}; V = 1000 * T.CD
    for nm, S, full, trim, nb in (("eBOSS", T.eboss(T.DATA), (.79, 2.21), (.9, 2.1), 467), ("DESI, caps separate", desi, (.8, 2.1), (.9, 2.1), 390), ("DESI, one sky", one, (.8, 2.1), (.9, 2.1), 390)):
        for mode in ("equal-number bins", "equal-width bins"):
            a = T.best(T.cut(S, *full), nb, mode, span=1600); b0 = T.best(T.cut(S, *trim), nb, mode); b1 = T.best(T.boost(T.cut(S, *trim), V), nb, mode); b2 = T.best(T.cut(T.boost(S, V), *trim), nb, mode)
            out[f"{nm}: {mode}"] = dict(full=a.tolist(), trim=b0.tolist(), cut_boost=b1.tolist(), boost_cut=b2.tolist()); print(f"{nm:20s} {mode:18s}: published range {np.linalg.norm(a):5.0f} km/s at {T.lb(a)}; {trim[0]}<z<{trim[1]} {np.linalg.norm(b0):5.0f} at {T.lb(b0)}; planted 1000: cut then boost {(b1-b0)@T.CD:+.0f}, boost then cut {(b2-b0)@T.CD:+.0f}", flush=True)
    json.dump(out, open("results/tomographic_data.json", "w"), indent=1)
