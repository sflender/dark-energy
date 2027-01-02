"""Uneven dust fakes a count dipole with one coefficient; the colour calibration (which never sees the counts) removes it and keeps a real one."""
import importlib.util, os
import numpy as np, pytest
pytest.importorskip("healpy"); sp = importlib.util.spec_from_file_location("g", os.path.join(os.path.dirname(__file__), "..", "scripts", "46_gaia_dust.py")); D = importlib.util.module_from_spec(sp); sp.loader.exec_module(D); Q = D.Q


def test_dust_calibration():
    r = np.random.default_rng(5); base = abs(Q.B) > 30; ebv = .02 + .06 * np.exp(-(abs(Q.B) - 30) / 25) * (1 + .3 * np.sin(np.radians(3 * Q.L))); u = np.array([.6, -.8, 0]); real = np.array([0, .02, .03]); f = 1 + .25 * Q.V @ u
    p = r.choice(np.where(base)[0], 900000, p=(lambda w: w / w.sum())((1 + Q.V @ real)[base])); G0 = 21 + np.log10(r.uniform(0, 1, len(p))) / .55; z = r.uniform(.5, 2.5, len(p)); E = f[p] * ebv[p]
    S = dict(G=G0 + 2.4 * E, br=.55 + .1 * np.sin(3 * z) + 1.35 * E + r.normal(0, .15, len(p)), z=z, p=p, E=ebv[p], ebv=ebv, base=base, T=r.normal(size=Q.NP), ecl=abs(Q.ELAT)); S["cal"] = S["G"] - 2.4 * S["E"] < 20
    a, b, c = (D.dipole(S, h)[0] for h in "ABD"); assert np.linalg.norm(a - real) > .02 and np.linalg.norm(b - real) < .011 and np.linalg.norm(c - real) < .013
