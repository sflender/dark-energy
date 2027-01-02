"""Model ages behave, and an injected age trend is recovered with the right sign and size."""
import importlib.util, os
import numpy as np
sp = importlib.util.spec_from_file_location("h", os.path.join(os.path.dirname(__file__), "..", "scripts", "23_host_age.py"))
H = importlib.util.module_from_spec(sp); sp.loader.exec_module(H)


def test_ages():
    a = H.model_age(np.array([-8.5, -9.5, -10.5, -12., -20.]), np.full(5, .5)); T = H.cosmic_time(.5) - H.cosmic_time(3.)
    assert (np.diff(a) > 0).all() and 0 < a[0] and a[-1] <= T * 1.001 and abs(H.cosmic_time(0.) - 13.47) < .05
    t = np.linspace(0, T, 200001); tau = 1.5; f = t * np.exp(-t / tau); M = f.sum() * t[1]                        # brute force
    ls = np.log10(f[-1] / (.6 * M)) - 9; assert abs(H.model_age(np.array([ls]), np.array([.5]))[0] - (f * (T - t)).sum() / f.sum()) < .02


def test_injection():
    s = H.setup(H.table()); a, g, ac = H.ages(s); y = s["MURES"]
    d = H.slope(s, y - .03 * ac, False, True, ac)[0] - H.slope(s, y, False, True, ac)[0]; assert abs(d + .03) < .002
