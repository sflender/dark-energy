"""Cutting discs around clumped positions leaves a false dipole unless the lost area is corrected for."""
import importlib.util, os
import numpy as np, pytest
pytest.importorskip("healpy")
sp = importlib.util.spec_from_file_location("m", os.path.join(os.path.dirname(__file__), "..", "scripts", "28_local_sources.py")); L = importlib.util.module_from_spec(sp); sp.loader.exec_module(L); M = L.M


def test_area_correction():
    r = np.random.default_rng(6); u = lambda n: (lambda v: v / np.linalg.norm(v, axis=1)[:, None])(r.normal(size=(n, 3)))
    src = u(900000); g = u(60000); g = g[r.random(len(g)) < .5 * (1 + g @ M.CC)]; rules = [(g, 600.)]; k = ~L.near(src, g, 600.); n = np.bincount(M.hp.vec2pix(M.NS, *src[k].T), minlength=M.NP).astype(float); ok = abs(M.BG) > 10
    f = L.area(rules, r, 2000000); raw = np.array(M.full(n, ok, 0.)["vec"]) @ M.CC; cor = np.array(M.full(n / f, ok, 0.)["vec"]) @ M.CC; assert raw < -.03 and abs(cor) < .009
