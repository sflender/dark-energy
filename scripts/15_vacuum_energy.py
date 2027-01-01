"""How big is the cosmological constant problem, really? Energy densities in GeV^4."""
import json
import numpy as np
h, OL = .6835, .698
MPL = 1.220890e19; MR = MPL / np.sqrt(8 * np.pi)          # Planck, reduced Planck mass [GeV]
rho = OL * 3 * (h * 2.1331e-42) ** 2 * MR ** 2            # observed
out = {"observed": rho}
print(f"observed dark energy {rho:.2e} GeV^4 = ({rho**.25*1e12:.2f} meV)^4")
def show(n, v):
    out[n] = [v, float(np.log10(abs(v) / rho))]; print(f"{n:58s} {v:+.2e}   10^{np.log10(abs(v)/rho):.0f} x observed")
print("-- crude: add up all zero-point energies to a cutoff, rho = k^4/(16 pi^2)")
show("cutoff at Planck mass, dimensional guess M^4", MPL ** 4)
show("cutoff at Planck mass", MPL ** 4 / 16 / np.pi ** 2)
show("cutoff at reduced Planck mass", MR ** 4 / 16 / np.pi ** 2)
show("cutoff at 10 TeV (LHC reach)", 1e4 ** 4 / 16 / np.pi ** 2)
print("-- Lorentz-invariant: finite part, n m^4/(64 pi^2) [ln(m^2/mu^2) - c], MS-bar")
# name: (m, signed degrees of freedom, constant)
P = {"top": (162.5, -12, 1.5), "Higgs": (125.2, 1, 1.5), "Z": (91.19, 3, 5 / 6), "W": (80.37, 6, 5 / 6), "bottom": (4.18, -12, 1.5),
     "tau": (1.777, -4, 1.5), "muon": (.10566, -4, 1.5), "electron": (.000511, -4, 1.5)}
def v(k, mu): m, n, c = P[k]; return n * m ** 4 / (64 * np.pi ** 2) * (np.log(m * m / mu / mu) - c)
for k in ("top", "Higgs", "electron"): show(f"{k} alone, mu = 100 GeV", v(k, 100.))
for mu in (100., 200., 1000.): show(f"whole Standard Model, mu = {mu:.0f} GeV", sum(v(k, mu) for k in P))
print("-- shifts during known phase transitions")
show("electroweak: m_H^2 v^2 / 8", -125.2 ** 2 * 246.22 ** 2 / 8)
show("QCD condensates: about (0.25 GeV)^4", -.25 ** 4)
print("-- lightest particles")
m = (rho * 64 * np.pi ** 2) ** .25
print(f"a particle whose m^4/(64 pi^2) equals the observed value has m = {m*1e12:.1f} meV (neutrinos: at least 50 meV for the heaviest)")
show("one 50 meV neutrino, m^4/(64 pi^2) x 4", 4 * .05e-9 ** 4 / 64 / np.pi ** 2)
# Weinberg's structure bound: an overdensity d_i collapses only if rho_L < (500/729) d_i^3 rho_i
s8gal = 2.2                                               # linear rms today on ~10^12 Msun scales (approx.)
D = .78                                                   # LCDM growth suppression today, so matter-era amplitude = s/D
for n in (1, 2, 3):
    r = 500 / 729 * (n * s8gal / D) ** 3 * (1 - OL) / OL; out[f"weinberg_{n}sigma"] = float(r)
    print(f"Weinberg bound, {n}-sigma galaxy-mass peak: rho_L < {r:.0f} x observed")
H0 = h * 2.1331e-42; out["scalar_mass_eV"] = H0 * 1e9
print(f"evolving field needs m < H0 = {H0*1e9:.1e} eV; a loop of mass-M particles with gravitational-strength coupling shifts m by ~M^2/(4 pi M_Pl): electron -> {(.000511**2/(4*np.pi*MR))*1e9:.0e} eV")
json.dump(out, open("results/vacuum_energy.json", "w"), indent=1, default=float)
