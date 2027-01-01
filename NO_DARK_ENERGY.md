# Could there be no dark energy at all?

Test: fit models without dark energy to the same distances. The supernova brightness and the
BAO ruler length are both free, so nothing depends on H0 or early-universe calibration.
Numbers are chi2 relative to flat LCDM (positive = worse). LCDM itself fits well (BAO 10.3
for 13 points).

| Model | Free parameters | BAO | Pantheon+ | Union3 | DES-Dovekie | DES-Dovekie + BAO |
|---|---|---|---|---|---|---|
| LCDM | 1 | 0 | 0 | 0 | 0 | 0 |
| Matter only, flat | 0 | +1410 | +698 | +272 | +927 | +2334 |
| Matter only, curved | 1 | +214 | +48 | +12 | +33 | +307 |
| R_h = ct | 0 | +177 | +105 | +25 | +128 | +301 |
| Timescape (backreaction) | 1 | +49 | +5 | -1 | +2 | +78 |

## Reading it
- **A single artifact is not enough.** Flat matter-only fails on BAO with no supernovae, and on
  supernovae with no BAO. To fake it, distant supernovae would need 0.56 mag of extra dimming
  by z = 1, about 15 times the 0.036 mag step studied elsewhere in this repository, *and* BAO
  would need an unrelated error.
- **Timescape is the serious contender.** It matches supernovae about as well as LCDM. But
  supernovae want a void fraction of 0.85 (68%: 0.82-0.90) and BAO want 0.68 (0.67-0.69).
- **Its loophole.** On transverse BAO alone timescape fits as well as LCDM (-1.9), and on radial
  BAO alone it is only mildly worse (+8). The strong rejection comes from requiring both to use
  one ruler. Adding supernovae to transverse BAO gives +16 (Pantheon+), -2 (Union3) and +15
  (DES-Dovekie). Dropping the z = 0.934 bin cuts the BAO rejection from +49 to +15.

## Caveats
- BAO distances are extracted by assuming a near-LCDM fiducial geometry and then rescaling.
  For timescape that should be redone from the galaxy maps (method: arXiv:1811.11963).
- The supernova magnitudes include bias and peculiar-velocity corrections that assume standard
  cosmology. arXiv:2412.15143 refits light curves differently and reports that Pantheon+
  *favours* timescape; we do not reproduce that treatment.
- The timescape solution here omits radiation, so the CMB angle is used only with 3% tolerance.
- Not tested: giant-void models, modified gravity, structure growth, the full CMB spectrum.
- Supernova ageing has been proposed as a large bias (arXiv:2510.13121) and disputed
  (arXiv:2601.13785). The BAO-only column does not depend on it.

Code: `scripts/08_no_dark_energy.py`, `scripts/09_no_de_robustness.py`. The timescape distances
are checked against direct integration and the published deceleration parameter.
