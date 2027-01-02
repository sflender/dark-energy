"""The order of cut and boost decides whether the 2024 estimator sees a planted speed (toy sky, no clustering)."""
import importlib.util, os, shutil
import numpy as np, pytest
pytest.importorskip("healpy"); pytestmark = pytest.mark.skipif(shutil.which("cc") is None, reason="needs a C compiler")
sp = importlib.util.spec_from_file_location("t", os.path.join(os.path.dirname(__file__), "..", "scripts", "39_tomographic_2024.py")); T = importlib.util.module_from_spec(sp); sp.loader.exec_module(T)


def test_order_matters():
    V = 2000 * T.CD; a, b = [], []
    for seed in range(6):
        r = np.random.default_rng(seed); N = 60000; n = r.normal(size=(N, 3)); n /= np.linalg.norm(n, axis=1)[:, None]; S = [(1 + r.uniform(.7, 2.3, N), n, np.ones(N))]; f = lambda X: T.best(X, 200, steps=(600, 200)) @ T.CD
        a.append(f(T.boost(T.cut(S, .9, 2.1), V))); b.append(f(T.cut(T.boost(S, V), .9, 2.1)))
    print(a, b); assert abs(np.mean(a) - 2000) < 500 and abs(np.mean(b)) < 700
