"""Validate against published numbers and against the uncompressed SN likelihood."""
import numpy as np
from detest import fast, data
from detest.background import horizons, Grid


def test_desi_compressed_cmb():           # DESI DR2 II table 6: -8.0, 2.4 sigma
    d = fast.fit("lcdm")[0] - fast.fit("cpl")[0]
    assert abs(d - 8.0) < 0.15


def test_sn_compression():
    for n in ("DES-Dovekie", "PantheonPlus"):
        z, zh, m, cov, low = data.load_sn(n)
        I = np.linalg.inv(cov)
        sn = data.SN(n)

        def exact(p):
            DM = fast.observables(p)[2]
            r = m - 5 * np.log10(np.interp(np.log1p(z), fast.G.x, DM) * (1 + zh))
            return r @ I @ r - (I.sum(0) @ r) ** 2 / I.sum()

        def comp(p):
            return (sn.residual(fast.G.x, fast.observables(p)[2]) ** 2).sum()
        a, b = [.68, 1.42, 2.223], [.66, 1.42, 2.223, -.7, -1.0]
        assert abs((exact(a) - exact(b)) - (comp(a) - comp(b))) < 0.1


def test_background():
    import camb
    r = camb.get_background(camb.set_params(H0=67.5, ombh2=.0223, omch2=.1198, mnu=.06, tau=.055))
    g = Grid(2001)
    H, DM = g.solve(.675, .1421)
    assert abs(np.interp(np.log(2), g.x, DM) / r.comoving_radial_distance(1.) - 1) < 1e-5
    assert abs(horizons(.0223, .1421)[1] / r.get_derived_params()["rdrag"] - 1) < 1e-4


def test_lowz_flag():
    """Regression: DES supernovae inside Pantheon+ (survey 10) were once flagged as low-z."""
    for n in ("PantheonPlus", "DES-Dovekie", "DESY5"):
        z, _, _, _, low = data.load_sn(n)
        assert z[low].max() < .16, n
        assert np.median(z[~low]) > .2, n
