"""Removing nothing reproduces the repository's numbers; a planted low-z step is found as the driver; the (w0, wa) plane sets the signal strength."""
import importlib.util, json, os
import numpy as np
sp = importlib.util.spec_from_file_location("m", os.path.join(os.path.dirname(__file__), "..", "scripts", "41_evolving_drivers.py")); M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
D, fast = M.D, M.fast


def test_baseline():
    ref = json.load(open("results/offset.json"))
    for n in M.SNS: assert abs(M.delta(M.Sub(n))["dchi2"] + ref[n]["prior"]["False"]["dchi2"]) < .05


def test_planted_step():
    s = D.SN("DES-Dovekie"); p = fast.fit("lcdm", s)[1]; c, b, DM = fast.observables(p); d = s.theory(fast.G.x, DM); f = lambda q: fast.fit("lcdm", s, c, b, q)[0] - fast.fit("cpl", s, c, b, q)[0]
    assert f(d) < .01 and f(d + .05 * s.stepvec) > 5 and abs(s.best_offset(fast.G.x, DM, d + .05 * s.stepvec)[0] - .05) < 1e-6
    m = M.LOW(0); a = M.Sub("DES-Dovekie", m); t = a.theory(fast.G.x, DM); assert fast.fit("lcdm", a, c, b, t)[0] - fast.fit("cpl", a, c, b, t)[0] < .01


def test_conditioned_mocks():
    M.setup(); s = M.Sub("DES-Dovekie"); M.MK["p"] = {"lcdm": fast.fit("lcdm", s)[1]}; M.MK["P"] = M.plane(); x = [M.mock(("lcdm", i, 10.))[0] for i in range(6)]; assert abs(np.mean(x) - 10) < 2.5
