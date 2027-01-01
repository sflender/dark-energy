"""Can any model without dark energy fit the distances?

Late-time geometry only: the supernova magnitude and the BAO ruler r_d*H0 are both free, so
nothing depends on H0 or early-universe calibration. Optionally add the CMB acoustic angle as
a BAO-like point, D_M(z*)/r_d = (r*/r_d)/theta*.

  lcdm       flat, Omega_m free                         (1 parameter)
  eds        flat, matter only                          (0)
  open       matter only + free negative curvature      (1)
  rhct       flat, constant expansion rate R_h = ct     (0)
  timescape  Wiltshire tracker solution, f_v0 free      (1)
"""
import json
import numpy as np
from scipy.optimize import minimize_scalar
from detest import data as D, fast

ZS, TH = 1090.0, 0.0104098
RR = np.exp(4.97385009 - 4.99242048)            # r*/r_d at the fiducial densities
TARGET = RR / TH
OR = 4.18e-5 / 0.68 ** 2                        # radiation, for models that can include it
x = np.linspace(0, np.log1p(1100), 6001)
z = np.expm1(x)


def integ(f):
    return np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(x))])


def dist(model, p=None):
    """(D_M, D_H) on the grid in units of c/H0."""
    a1 = 1 + z
    if model == "rhct":
        return np.log(a1), 1 / a1
    if model == "timescape":
        f = p; H = 2 * (2 + f) / (4 * f * f + f + 4)          # bare H, dressed H0 = 1
        b = 2 * (1 - f) * (2 + f) / (9 * f * H)
        t = np.geomspace(1e-7, 1.5, 200001)
        zz = 2 ** (4 / 3) * t ** (1 / 3) * (t + b) / (f ** (1 / 3) * H * t * (2 * t + 3 * b) ** (4 / 3)) - 1
        t = np.exp(np.interp(x, np.log1p(np.maximum(zz[::-1], -.5)), np.log(t[::-1])))
        B, c = b ** (1 / 3), t ** (1 / 3)
        F = 2 * c + B / 6 * np.log((c + B) ** 2 / (c * c - B * c + B * B)) + B / 3 ** .5 * np.arctan((2 * c - B) / (3 ** .5 * B))
        fv = 3 * f * H * t / (3 * f * H * t + (1 - f) * (2 + f))
        return a1 * c ** 2 * (F[0] - F), 6 * t / (4 * fv ** 2 + fv + 4)
    Om, Ok = {"lcdm": (p, 0), "eds": (1 - OR, 0), "open": (p, 1 - (p or 0) - OR)}[model]
    E = np.sqrt(Om * a1 ** 3 + OR * a1 ** 4 + Ok * a1 ** 2 + (1 - Om - OR - Ok))
    I = integ(a1 / E)
    return (np.sinh(Ok ** .5 * I) / Ok ** .5 if Ok > 1e-9 else I), 1 / E


def chi2(model, p, sn, bao, star):
    DM, DH = dist(model, p)
    out = 0.0
    if sn is not None:
        out += (sn.residual(x, np.maximum(DM, 1e-12)) ** 2).sum()
    if bao or star:
        lz, k = np.log1p(fast.Z), fast.KIND
        dm, dh = np.interp(lz, x, DM), np.interp(lz, x, DH)
        t = np.where(k == "DM", dm, np.where(k == "DH", dh, (fast.Z * dm ** 2 * dh) ** (1 / 3)))
        v, C = fast.V, fast.COV
        if star:                                # fractional tolerance on the CMB point
            t, v = np.r_[t, np.interp(np.log1p(ZS), x, DM)], np.r_[v, TARGET]
            C = np.block([[C, np.zeros((len(C), 1))], [np.zeros((1, len(C))), np.array([[(star * TARGET) ** 2]])]])
        I = np.linalg.inv(C)
        s = (t @ I @ v) / (t @ I @ t)           # free ruler
        out += (v - s * t) @ I @ (v - s * t)
    return out


def best(model, *a):
    if model in ("eds", "rhct"):
        return chi2(model, None, *a), None
    lo, hi = {"lcdm": (.02, .98), "open": (.0005, .999), "timescape": (.05, .98)}[model]
    g = np.linspace(lo, hi, 50)
    c = [chi2(model, q, *a) for q in g]
    i = int(np.argmin(c))
    r = minimize_scalar(lambda q: chi2(model, q, *a), bounds=(g[max(i - 1, 0)], g[min(i + 1, 49)]), method="bounded")
    return float(r.fun), float(r.x)


if __name__ == "__main__":
    # checks: low-z slope, and LCDM against the main distance code
    for m, p in (("timescape", .76), ("open", .3), ("lcdm", .3)):
        DM, DH = dist(m, p); i = np.searchsorted(z, .002)
        assert abs(DM[i] / z[i] - 1) < .005 and abs(DH[0] - 1) < 1e-3, (m, DM[i] / z[i], DH[0])
    names = ("PantheonPlus", "Union3", "DES-Dovekie")
    SN = {n: D.SN(n) for n in names}
    SN["DES-Dovekie free step"] = D.SN("DES-Dovekie", offset=True)
    sets = {"BAO": (None, True, 0), "BAO + CMB angle (0.1%)": (None, True, .001), "BAO + CMB angle (3%)": (None, True, .03)}
    sets.update({n: (s, False, 0) for n, s in SN.items()})
    sets.update({n + " + BAO": (s, True, 0) for n, s in SN.items()})
    out = {}
    for n, a in sets.items():
        r = {m: best(m, *a) for m in ("lcdm", "eds", "open", "rhct", "timescape")}
        out[n] = {m: dict(chi2=float(v[0]), dchi2=float(v[0] - r["lcdm"][0]), p=v[1]) for m, v in r.items()}
        print(f"{n:30s} LCDM {r['lcdm'][0]:.1f} (Om={r['lcdm'][1]:.3f}) | " + " | ".join(
            f"{m} {v[0] - r['lcdm'][0]:+.1f}" + (f" ({v[1]:.3f})" if v[1] else "") for m, v in r.items() if m != "lcdm"))
    json.dump(out, open("results/no_dark_energy.json", "w"), indent=1)
