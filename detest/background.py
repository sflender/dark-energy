"""Flat FLRW distances with w0-wa dark energy, one 0.06 eV neutrino."""
import numpy as np
from scipy.integrate import cumulative_simpson

C = 299792.458
OG = 2.4728e-5                                   # photons, omega h^2
NEFF = 3.044
_T = 2.7255 * (4 / 11) ** (1 / 3) * (NEFF / 3) ** 0.25 * 8.617333e-5
ONU1 = 7 / 8 * (4 / 11) ** (4 / 3) * (NEFF / 3) * OG
MNU = 0.06

# CAMB-calibrated power laws: ln(x) = S . [1, ln(ob/.02223), ln(obc/.14208)]
# rows: r_star, r_drag, z_star. Max fractional residual 4e-5 on the calibration grid
# (see tests/test_background.py).
S = np.array([[4.97385009, -0.07772344, -0.25391126],
              [4.99242048, -0.12856162, -0.25516413],
              [6.99400455, -0.02770229, 0.01142099]])


def omnu(z):
    y = MNU / (_T * (1 + z))
    return ONU1 * (1 + z) ** 4 * (2 + (1 + (0.3173 * y) ** 1.83) ** (1 / 1.83))


class Grid:
    def __init__(self, n=2001, zmax=1100.0):
        self.x = np.linspace(0, np.log1p(zmax), n)
        self.z = np.expm1(self.x)
        self.nu = omnu(self.z)
        self.nu0 = omnu(0.0)

    def solve(self, h, obc, w0=-1.0, wa=0.0):
        """Return H(z), comoving distance on the grid [km/s/Mpc, Mpc]."""
        z1 = 1 + self.z
        a = 1 / z1
        de = (h * h - obc - OG - self.nu0) * z1 ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a))
        H = 100 * np.sqrt(obc * z1 ** 3 + OG * z1 ** 4 + self.nu + de)
        return H, np.concatenate([[0], cumulative_simpson(C / H * z1, x=self.x)])


def horizons(ob, obc):
    return np.exp(S @ np.array([1, np.log(ob / 0.02223), np.log(obc / 0.14208)]))
