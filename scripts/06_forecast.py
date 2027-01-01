"""What the registered rules can and cannot decide, and the numerical predictions."""
import importlib.util, json, sys
import numpy as np
from multiprocessing import Pool
from detest import fast
sp = importlib.util.spec_from_file_location("score", "predictions/score.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
Z, K = fast.Z, fast.KIND


def sig(d):                                 # SN-free significance, compressed CMB as measured
    L, C = fast.fit("lcdm", None, bao=d, bao_scale=SC)[0], fast.fit("cpl", None, bao=d, bao_scale=SC)[0]
    return fast.sigma(L - C)


out = {}
for SC in (0.6, 0.3):
    P = S.Predictor(Z, K, SC * fast.COV)
    rng = np.random.default_rng(5)
    o = out[str(SC)] = {}
    print(f"=== new covariance = {SC} x DR2")
    for h in S.HYP:
        mu, _ = P.out[h]
        X = []
        for p in S.draws(h, 2000, seed=99):   # independent seed
            t = S.bao(p, Z, K)
            X.append(t + P.K @ (fast.V - t))
        X = np.array(X) + rng.multivariate_normal(np.zeros(len(Z)), P.noise, 2000)
        R = [S.verdict(P.score(d)) for d in X]
        B = np.array([r[0] for r in R])
        with Pool(4) as pool:
            sg = np.array(pool.map(sig, X[:400], chunksize=20))
        sc = [P.score(d) for d in X]
        T = np.array([s["high_tau"]["lnL"] - s["offset"]["lnL"] for s in sc])
        o[h] = dict(lnB_16_50_84=np.percentile(B, [16, 50, 84]).tolist(), P_lnB_gt3=float((B > 3).mean()), P_lnB_gt5=float((B > 5).mean()),
                    P_lnB_lt_m3=float((B < -3).mean()), P_lnB_lt_m5=float((B < -5).mean()),
                    P_reject={k: float(np.mean([r[2][k] == "REJECTED" for r in R])) for k in S.HYP},
                    P_tau_vs_offset_gt3=float((abs(T) > 3).mean()),
                    snfree_sigma_16_50_84=np.percentile(sg, [16, 50, 84]).tolist(),
                    mean=mu.tolist(), err=np.sqrt(np.diag(P.out[h][1])).tolist())
        print(h, {k: np.round(v, 3).tolist() if not isinstance(v, dict) else v for k, v in o[h].items() if k not in ("mean", "err")})
    if SC == .6:
        print("z kind | DR2 | " + " | ".join(S.HYP))
        for i in range(len(Z)):
            print(f"{Z[i]:.3f} {K[i]} | {fast.V[i]:.3f} | " + " | ".join(f"{o[h]['mean'][i]:.3f} +- {o[h]['err'][i]:.3f}" for h in S.HYP))
json.dump(out, open("predictions/forecast.json", "w"), indent=1)
