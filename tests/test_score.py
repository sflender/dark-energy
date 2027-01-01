import importlib.util
import numpy as np
from detest import fast
sp = importlib.util.spec_from_file_location("score", "predictions/score.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)


def test_pvalues_calibrated_and_order_independent():
    P = S.Predictor(fast.Z, fast.KIND, .5 * fast.COV)
    assert not P.flags
    mu, C = P.out["evolving"]
    X = np.random.default_rng(3).multivariate_normal(mu, C, 1500)
    p = np.array([P.score(x)["evolving"]["p"] for x in X])
    assert abs((p < .05).mean() - .05) < .02
    o = np.r_[5:13, 0:5]
    Q = S.Predictor(fast.Z[o], fast.KIND[o], .5 * fast.COV[np.ix_(o, o)])
    assert abs(Q.score(X[0][o])["offset"]["lnL"] - P.score(X[0])["offset"]["lnL"]) < 1e-6


def test_flags():
    assert len(S.Predictor(fast.Z, fast.KIND, fast.COV).flags) == 7
    assert len(S.Predictor(fast.Z + .2, fast.KIND, .5 * fast.COV).flags) >= 5
