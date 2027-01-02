"""Dipole fit recovers an injected signal on the real cut sky shape; a planted colour offset is measured and undone."""
import importlib.util, os
import numpy as np, pytest
pytest.importorskip("healpy")
def load(n):
    sp = importlib.util.spec_from_file_location(n[:2], os.path.join(os.path.dirname(__file__), "..", "scripts", n)); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
Q = load("25_quasar_dipole.py"); C = load("26_dipole_colour.py")


def test_recovery_with_ecliptic_trend():
    r = np.random.default_rng(2); ok = abs(Q.B) > 30; t = abs(Q.ELAT); d = .02 * Q.CDIR
    y = np.array([Q.fit(r.poisson(60 * (1 + Q.V @ d) * (1 - .0008 * t)).astype(float), ok, temp=[t])[0] for _ in range(20)])
    c = Q.fit(r.poisson(60 * (1 + Q.V @ d) * (1 - .0008 * t)).astype(float), ok, temp=[t])[1]
    assert np.all(abs(y.mean(0) - d) < 4 * np.sqrt(np.diag(c) / 20))


def test_expected_matches_power_law():
    r = np.random.default_rng(3); m = 16.4 + np.log10(r.random(400000)) / (.4 * 1.7); D, x, a = Q.expected(m, np.full(len(m), -1.13), 16.4)
    assert abs(x - 1.7) < .04 and abs(D - .00693) < .0001


def test_mean_colour_dipole():
    r = np.random.default_rng(4); ok = abs(Q.B) > 30; p = r.integers(0, Q.NP, 800000); off = np.array([-.01, .003, 0.]); col = 1.1 + r.exponential(.2, len(p)) + C.V[p] @ off
    v, K = C.mean_dipole(p, col, ok, (abs(Q.ELAT),)); assert np.all(abs(v - off) < 4 * np.sqrt(np.diag(K)))
