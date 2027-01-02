"""Injected dipoles must come back with the right size, direction and sign."""
import importlib.util, os
import numpy as np
sp = importlib.util.spec_from_file_location("d", os.path.join(os.path.dirname(__file__), "..", "scripts", "20_directional.py"))
T = importlib.util.module_from_spec(sp); sp.loader.exec_module(T)


def fake(seed=1, N=600):
    r = np.random.default_rng(seed); n = r.standard_normal((N, 3)); n /= np.linalg.norm(n, axis=1)[:, None]
    z = np.r_[r.uniform(.01, .1, N // 2), r.uniform(.1, .8, N - N // 2)]
    return dict(n=n, hel=z, CMB=z, HD=z, m=None, C=np.eye(N) * .02 ** 2, des=z > .1), z, n, r


def test_velocity_dipole_and_sign():
    d, z, n, r = fake(); v = 300 * T.unit(276, 30)
    true = (1 + z) / (1 + n @ v / T.C) - 1                     # a receding galaxy is closer than its redshift says
    d["m"] = T.exact_mu(true, true, .3, .7) + T.K * np.log((1 + z) / (1 + true)) + r.normal(0, .02, len(z))
    f = T.fit(T.Set(d, 0, 1), "CMB", "v"); got = 100 * f[1][2:5]
    assert np.linalg.norm(got - v) < 45


def test_fading_q_dipole():
    d, z, n, r = fake(2); q = -.5 + 15 * (n @ T.CDIP) * np.exp(-z / .02)
    d["m"] = T.K * np.log(T.dL(z, q, 1.)) + r.normal(0, .02, len(z)); s = T.Set(d, 0, 1)
    f = T.fit(s, "CMB", "q"); u = f[1][2:5]
    assert abs(10 * np.linalg.norm(u) - 15) < 5 and u @ T.CDIP / np.linalg.norm(u) > .97
    assert T.fit(s, "CMB")[0] - f[0] > 50
