import importlib.util
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
sp = importlib.util.spec_from_file_location("nde", "scripts/08_no_dark_energy.py")
M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)


def test_timescape():
    for f in (.68, .76, .85):
        DM, DH = M.dist("timescape", f)
        # published dressed deceleration parameter (Wiltshire 2009)
        q = -(1 - f) * (8 * f**3 + 39 * f**2 - 12 * f - 8) / (4 + f + 4 * f * f) ** 2
        i = 30
        assert abs((np.log(DH[0] / DH[i]) / np.log1p(M.z[i]) - 1) - q) < .004
        # distance from direct integration of the null geodesic, d_A = t^(2/3) int 2dt/((2+fv)t^(2/3))
        H = 2 * (2 + f) / (4 * f * f + f + 4)
        b = 2 * (1 - f) * (2 + f) / (9 * f * H)
        t0 = (2 + f) / (3 * H)
        zt = lambda t: 2 ** (4 / 3) * t ** (1 / 3) * (t + b) / (f ** (1 / 3) * H * t * (2 * t + 3 * b) ** (4 / 3)) - 1
        fv = lambda t: 3 * f * H * t / (3 * f * H * t + (1 - f) * (2 + f))
        assert abs(zt(t0)) < 1e-10
        for z in (.3, 1., 2.33):
            t = brentq(lambda u: zt(u) - z, 1e-5, t0)
            dA = t ** (2 / 3) * quad(lambda u: 2 / ((2 + fv(u)) * u ** (2 / 3)), t, t0)[0]
            assert abs(np.interp(np.log1p(z), M.x, DM) / ((1 + z) * dA) - 1) < 2e-3


def test_geometry_simulation_null():
    """If the true geometry is DESI's fiducial one, the simulated analysis must be unbiased."""
    sp = importlib.util.spec_from_file_location("gb", "scripts/11_geometry_bias.py")
    g = importlib.util.module_from_spec(sp); sp.loader.exec_module(g)
    assert max(abs(v) for v in g.recover("lcdm", g.OMF, "LRG3+ELG1")) < .01
    # and it must be able to see an error: a wrong ruler must come back as one
    assert abs(g.recover("lcdm", g.OMF, "LRG3+ELG1", rd=g.RD * 1.02)[0] - 2) < .05


def test_timescape_expansion_rate_matches_published():
    """D_H against the dressed expansion rate, eq. 2.19 of arXiv:1811.11963."""
    f = .785; H = 2 * (2 + f) / (4 * f * f + f + 4); b = 2 * (1 - f) * (2 + f) / (9 * f * H)
    zt = lambda t: 2 ** (4 / 3) * t ** (1 / 3) * (t + b) / (f ** (1 / 3) * H * t * (2 * t + 3 * b) ** (4 / 3)) - 1
    hub = lambda t: 3 * (2 * t * t + 3 * b * t + 2 * b * b) / (t * (2 * t + 3 * b) ** 2)
    _, DH = M.dist("timescape", f)
    for z in (.3, .55, .93, 2.33):
        t = brentq(lambda s: zt(s) - z, 1e-4, 3)
        assert abs(np.interp(np.log1p(z), M.x, DH) * hub(t) - 1) < 1e-3


def test_exact_ruler_free_statistic():
    """Any rescaling of D_M and D_H together, bin by bin, must leave the paper's statistic unchanged."""
    import contextlib, io
    sq = importlib.util.spec_from_file_location("pc", "scripts/17_paper_checks.py"); c = importlib.util.module_from_spec(sq)
    with contextlib.redirect_stdout(io.StringIO()): sq.loader.exec_module(c)
    t = c.G["timescape"][200]; s = np.array([.5, 2, 3, .1, 1, 7])[:, None]
    assert np.allclose(c.exact(c.v, t), c.exact(c.v, t * s))
    assert np.allclose(c.exact(t * s, t), 0, atol=1e-6)
    assert abs(c.out["exact_timescape"][0] - 45.6) < .1
