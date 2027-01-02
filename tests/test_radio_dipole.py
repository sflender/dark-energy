"""The declination-blind fit ignores a declination drift and still recovers an injected dipole, with honest errors."""
import importlib.util, os
import numpy as np, pytest
pytest.importorskip("healpy")
sp = importlib.util.spec_from_file_location("m", os.path.join(os.path.dirname(__file__), "..", "scripts", "27_radio_dipole.py")); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)


def test_strips():
    r = np.random.default_rng(5); ok = (M.DEC > -38) & (abs(M.BG) > 10); d = .016 * M.CC; lam = 30 * (1 + M.VC @ d) * (1 + .05 * np.sin(np.radians(3 * M.DEC)) + .03 * (M.DEC < -10))
    E = [M.equatorial(r.negative_binomial(lam / .3, 1 / 1.3).astype(float), ok, .0044) for _ in range(12)]; v = np.array([e["vec"] for e in E]); s = np.mean([e["err"] for e in E])
    assert np.all(abs(v.mean(0) - d[:2]) < 4 * s / 12 ** .5) and .6 < v.std(0).mean() / s < 1.5
    naive = np.mean([M.full(r.poisson(lam).astype(float), ok, .0044)["vec"] for _ in range(4)], 0); assert np.linalg.norm(naive - d) > .01                       # the drift does fool the ordinary fit
