"""Planted speeds: the narrow-bin estimator misses them, the whole-distribution one finds them. Planted colour drift is separated from a dipole."""
import importlib.util, os
import numpy as np, pytest
pytest.importorskip("healpy"); S = os.path.join(os.path.dirname(__file__), "..", "scripts")
def mod(f): sp = importlib.util.spec_from_file_location("m" + f[:2], os.path.join(S, f)); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


def test_planted_speed():
    M = mod("30_desi_redshift_dipole.py"); r = np.random.default_rng(3); N = 200000; n = r.normal(size=(N, 3)); n /= np.linalg.norm(n, axis=1)[:, None]; z = r.normal(1.6, .45, N); k = (z > .3) & (z < 4); z, n = z[k], n[k]; w = np.ones(len(z)); v = 9000 * np.array([.6, 0, .8]); b = M.boost(z, n, v)
    assert np.linalg.norm(M.binned(b, n, w) - M.binned(z, n, w)) < .01 * 9000
    W = M.Whole(z, n, w, np.zeros(len(z), int)); assert np.linalg.norm(W.speed(b)[0] - W.speed()[0] - v) < .1 * 9000


def test_colour_drift():
    J = mod("38_colour_drift.py").joint; c = np.array([0, 0, 1.]); D = np.array([.01, 0, .005]); e = np.array([0, .006, -.002]); resp = np.array([3.1, 1.9, 1.2, 1.6, 5.1]); ex = np.full(5, .007); d = np.array([.007 * c + D + x * e for x in resp]); I = [np.eye(3) * 1e5] * 5
    v, _, ch, n = J(d, I, resp, ex, c); assert np.allclose(v, np.r_[D, e]) and ch < 1e-12 and n == 9 and J(d, I, resp, ex, c, False)[2] > 1
