"""The key-point test reproduces the repository's numbers, reads alphas correctly, and does not reject the true model."""
import contextlib, importlib.util, io
import numpy as np
sp = importlib.util.spec_from_file_location("k", "scripts/43_timescape_key_point.py"); K = importlib.util.module_from_spec(sp)
with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(K)


def test_baseline():
    a, b = K.fit(K.DR2), K.fit([x for i, x in enumerate(K.DR2) if i != K.KEY])
    assert abs(a["lcdm"]["chi2"] - 6.1) < .1 and abs(a["timescape"]["chi2"] - 45.6) < .1 and abs(b["timescape"]["chi2"] - 15.3) < .1 and K.DR2[K.KEY][0] == .934


def test_alpha_conversion():
    for b, x in ((K.DR2[2], (.934, .9886, .0046, 1.0237, .0157, -.099)), (K.DR2[1], (.706, .9749, .0067, .9842, .0227, 0)), (K.ELG1, (.955, .9888, .0091, 1.0574, .0291, 0))):
        f, e = K.F(K.alpha(*x, sys=(0, 0))); g, h = K.F(b); assert abs(f / g - 1) < .002 and abs(e / h - 1) < .05


def test_truth_is_accepted():
    for m in K.G:
        r = K.mocks(m, 3000); assert abs(r[m][0].mean() - 5) < .5 and abs(r[m][1][:, K.KEY].mean() - 4) < .5
