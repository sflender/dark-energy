"""DESI DR2 BAO, supernova samples and the compressed CMB prior.

Supernovae are compressed (GLS) onto a smooth basis in log z, after which the
absolute magnitude -- and optionally a separate offset for the low-z external
sample -- is marginalised analytically with a flat prior.
"""
import os
import numpy as np
from .background import C, Grid

ROOT = os.environ.get("DE_DATA", "/home/user/cobayasampler")
BAO = f"{ROOT}/bao_data/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_"
SNE = f"{ROOT}/sn_data"

CMB_MU = np.array([0.01041, 0.02223, 0.14208])   # theta*, ob, obc: DESI DR2 II (2503.14738)
CMB_COV = 1e-9 * np.array([[0.006621, 0.12444, -1.1929],
                           [0.12444, 21.344, -94.001],
                           [-1.1929, -94.001, 1488.4]])


def whiten(cov):
    return np.linalg.cholesky(np.linalg.inv(cov)).T     # W.T W = cov^-1


def load_bao():
    rows = [l.split() for l in open(BAO + "mean.txt") if l.strip() and l[0] != "#"]
    z, v = (np.array([float(r[i]) for r in rows]) for i in (0, 1))
    return z, v, np.array([r[2][:2] for r in rows]), np.loadtxt(BAO + "cov.txt")


def bao_theory(z, kind, DM, H, rd):
    DH = C / H
    return np.where(kind == "DM", DM, np.where(kind == "DH", DH, (z * DM ** 2 * DH) ** (1 / 3))) / rd


def load_sn(name):
    """z_HD, z_hel, magnitude, covariance, mask of low-z external SNe."""
    if name == "PantheonPlus":
        d = np.genfromtxt(f"{SNE}/PantheonPlus/Pantheon+SH0ES.dat", names=True, dtype=None, encoding=None)
        cov = np.loadtxt(f"{SNE}/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(len(d), -1)
        k = d["zHD"] > 0.01
        high = np.isin(d["IDSURVEY"], [1, 4, 10, 15, 100, 101, 106])   # SDSS SNLS DES PS1 HST
        return d["zHD"][k], d["zHEL"][k], d["m_b_corr"][k], cov[np.ix_(k, k)], ~high[k]
    if name == "Union3":                                           # binned: no survey IDs
        z, zh, m = np.loadtxt(f"{SNE}/Union3/lcparam_full.txt", usecols=(1, 2, 4)).T
        c = np.loadtxt(f"{SNE}/Union3/mag_covmat.txt").ravel()
        c = c[-len(z) ** 2:].reshape(len(z), -1)
        return z, zh, m, c, z <= 0.1
    if name == "DESY5":
        d = np.genfromtxt(f"{SNE}/DESY5/DES-SN5YR_HD.csv", names=True, delimiter=",")
        cov = np.loadtxt(f"{SNE}/DESY5/covsys_000.txt", skiprows=1).reshape(len(d), -1)
        cov = cov + np.diag(d["MUERR_FINAL"] ** 2)
    elif name == "DES-Dovekie":
        d = np.genfromtxt(f"{SNE}/DES-Dovekie/DES-Dovekie_HD.csv", names=True, delimiter=",")
        f = np.load(f"{SNE}/DES-Dovekie/covtot_inv_000.npz")
        n = int(np.ravel(f["nsn"])[0])
        I = np.zeros((n, n))
        I[np.triu_indices(n)] = f["cov"]
        cov = np.linalg.inv(I + I.T - np.diag(np.diag(I)))
    else:
        raise ValueError(name)
    return d["zHD"], d["zHEL"], d["MU"], cov, d["IDSURVEY"] != 10


class SN:
    """Compressed Hubble diagram. residual(mu_fn) is a whitened vector."""

    def __init__(self, name, zmin=0.0, offset=False, nodes=30):
        z, zh, m, cov, low = load_sn(name)
        k = z > zmin
        z, zh, m, low, cov = z[k], zh[k], m[k], low[k], cov[np.ix_(k, k)]
        self.n, self.nlow = len(z), int(low.sum())
        g = Grid(4001)
        H, DM = g.solve(0.68, 0.142)
        self.ref = lambda zz: np.interp(np.log1p(zz), g.x, DM)
        y = m - 5 * np.log10(self.ref(z) * (1 + zh))
        if name == "Union3":
            self.znode, B = z, np.eye(len(z))
        else:
            self.znode = np.geomspace(z.min(), z.max() * 1.0001, nodes)
            lz, ln = np.log(z), np.log(self.znode)
            B = np.array([np.interp(lz, ln, e) for e in np.eye(nodes)]).T
            B = B[:, B.sum(0) > 1e-9]
            if B.shape[1] != nodes:
                raise ValueError("empty SN node")
        # Full design: smooth basis + separate low-z step. M is in the basis span.
        self.step = low.astype(float)
        I = np.linalg.inv(cov)
        A = B if name == "Union3" else np.c_[B, self.step]
        F = A.T @ I @ A
        self.F = (F + F.T) / 2
        self.d = np.linalg.solve(self.F, A.T @ I @ y)
        self.K = len(self.znode)
        one = np.zeros(len(self.d)); one[:self.K] = 1
        st = self.step if name == "Union3" else np.eye(len(self.d))[-1]
        self.stepvec = st
        self.L = np.linalg.cholesky(np.linalg.inv(self.F))
        self.set_offset(offset, one)

    def set_offset(self, offset, one=None):
        """offset: False (none), True (flat prior) or a Gaussian prior width in mag."""
        if one is None:
            one = self.one
        self.one = one
        F, T = self.F, one[:, None]
        if offset is True:
            T = np.c_[one, self.stepvec]
        elif offset:
            s = F @ self.stepvec
            F = F - np.outer(s, s) / (1 / offset ** 2 + self.stepvec @ s)
        P = F - F @ T @ np.linalg.solve(T.T @ F @ T, T.T @ F)
        w, v = np.linalg.eigh((P + P.T) / 2)
        k = w > w.max() * 1e-12
        self.W = (v[:, k] * np.sqrt(w[k])).T
        self.T = T

    def theory(self, x, DM):
        t = np.zeros(len(self.d))
        t[:self.K] = 5 * np.log10(np.interp(np.log1p(self.znode), x, DM) / self.ref(self.znode))
        return t

    def residual(self, x, DM, d=None):
        return self.W @ ((self.d if d is None else d) - self.theory(x, DM))

    def best_offset(self, x, DM, d=None):
        """Low-z magnitude step and conditional error for a fixed cosmology."""
        T = np.c_[self.one, self.stepvec]
        C_ = np.linalg.inv(T.T @ self.F @ T)
        return (C_ @ T.T @ self.F @ ((self.d if d is None else d) - self.theory(x, DM)))[1], C_[1, 1] ** 0.5
