"""Age-correction curve, its sign, and the never-accelerating fit."""
import importlib.util, os
import numpy as np
from detest import data as D, fast
sp = importlib.util.spec_from_file_location("a", os.path.join(os.path.dirname(__file__), "..", "scripts", "22_age_correction.py"))
M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)


def test_curve_matches_paper():
    assert abs(M.dage(1.) - 5.3) < .2 and abs(M.dmag(1.) - .16) < .01 and M.dage(0.) == 0


def test_correction_raises_q0_as_published():
    sh = M.Shift(D.SN("PantheonPlus")); c, p = fast.fit("cpl", sh.sn, snd=sh.d(1)); Om = (p[1] / 10 + .000645) / p[0] ** 2
    assert abs(.5 * (1 + 3 * p[3] * (1 - Om)) - .065) < .03


def test_no_false_acceleration():
    z = fast.Z; xs = M.xs; f = np.exp(xs) / np.exp(1.2 * xs); I = np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(xs))]       # q = 0.2
    dm, dh = np.interp(np.log1p(z), xs, I), np.exp(-1.2 * np.log1p(z)); k = fast.KIND
    b = 30 * np.where(k == "DM", dm, np.where(k == "DH", dh, (z * dm ** 2 * dh) ** (1 / 3)))
    assert M.qfit(None, 0, True, 0, baod=b)[0] < .1
