"""Errors-in-variables slope is unbiased, and the published Kang et al. slopes are reproduced."""
import importlib.util, os
import numpy as np
import pytest
sp = importlib.util.spec_from_file_location("m", os.path.join(os.path.dirname(__file__), "..", "scripts", "24_measured_ages.py"))
M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)


def test_errors_in_variables():
    r = np.random.default_rng(1); v = []
    for _ in range(20):
        t = r.normal(6, 2, 400); e = np.full(400, 2.); y = -.03 * t + r.normal(0, .12, 400); v.append([M.slope(y, np.full(400, .1), t + r.normal(0, e), e, np.ones((400, 1)))[k][0] for k in ("eiv", "plain")])
    v = np.mean(v, 0); assert abs(v[0] + .03) < .002 and abs(v[1] + .015) < .002          # the plain fit is diluted by half


@pytest.mark.skipif(not (os.path.exists(M.KT) and os.path.exists(M.MC)), reason="published age tables not present")
def test_published_kang():
    S = M.load()
    for n, b in (("YEPS", -.051), ("TMJ11", -.021), ("S07", -.027)): s = S["Kang " + n]; assert len(s["age"]) == 34 and abs(M.slope(s["hr"], s["e_hr"], s["age"], s["e_age"], np.ones((34, 1)))["eiv"][0] - b) < .004
