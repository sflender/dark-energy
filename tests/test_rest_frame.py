"""The supernova frame test recovers a planted motion with the right sign, size and error, whatever the redshift frame."""
import importlib.util, os
import numpy as np, pytest
pytest.importorskip("healpy"); pytest.importorskip("detest")
sp = importlib.util.spec_from_file_location("m", os.path.join(os.path.dirname(__file__), "..", "scripts", "29_rest_frame.py")); F = importlib.util.module_from_spec(sp); sp.loader.exec_module(F)


def test_planted_motion():
    r = np.random.default_rng(8); N = 500; n = r.normal(size=(N, 3)); n /= np.linalg.norm(n, axis=1)[:, None]; zt = r.uniform(.03, .3, N); DV = np.array([-300., -700., 400.]); c = F.G
    hel = (1 + zt) / (1 + n @ (F.VC + DV) / c) - 1; cmb = (1 + hel) * (1 + n @ F.VC / c) - 1; mu = F.T.exact_mu(zt, hel, .315, .685); P = []
    for _ in range(40):
        d = dict(n=n, hel=hel, CMB=cmb, HD=cmb, m=mu + r.normal(0, .1, N), C=np.eye(N) * .01, des=np.zeros(N, bool)); s = F.T.Set(d, 0, 1); a, K, _ = F.frame(s); b = F.frame(s, fr="hel")[0]; P.append(np.r_[a[:3], b[:3]])
    P = np.array(P); e = np.sqrt(np.diag(K)[:3]); assert np.all(abs(P[:, :3].mean(0) - DV) < 4 * e / 40 ** .5 + 25) and np.all(abs(P[:, 3:].mean(0) - DV - F.VC) < 4 * e / 40 ** .5 + 40) and np.all(abs(P[:, :3].std(0) / e - 1) < .4)
