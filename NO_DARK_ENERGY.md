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
- **Its apparent loophole.** On transverse BAO alone timescape fits as well as LCDM (-1.9), and on
  radial BAO alone it is only mildly worse (+8). The strong rejection comes from comparing the
  two. That could fail if the ruler changes with time, or if DESI's assumed geometry distorts
  the comparison. Both are tested next.

## Closing the loophole
**1. Remove the ruler.** F_AP = D_M/D_H at a single redshift does not depend on the ruler, even one
whose length evolves. Goodness of fit with F_AP alone:

(Correction, 2027-01-01: the table treats the ratio as Gaussian. Fitting D_M and D_H directly with a free ruler
in every bin is more accurate and gives timescape chi2 = 45.6, **5.7 sigma**, for DR2 and 3.5 sigma for DR1. Use
those numbers. `scripts/17_paper_checks.py`.)

| Data | LCDM chi2 | Timescape chi2 | Timescape p-value |
|---|---|---|---|
| DESI DR2 (6 redshifts) | 5.9 | 50.5 | 1e-9 (6.1 sigma) |
| DESI DR1 (5; a subset of DR2) | 6.9 | 22.7 | 1e-4 (3.8 sigma) |
| SDSS BOSS/eBOSS (5) | 7.5 | 15.1 | 5e-3 (2.8 sigma) |

**2. How wrong would DESI have to be?** The data sit 5.6%, 8.4% and 6.2% below the best-fit
timescape at z = 0.71, 0.93 and 1.32. No choice of void fraction helps. A common F_AP error of at
least about -5% is needed for an acceptable fit (p > 0.05); -8% fits best.

**3. How wrong could the assumed geometry make it?** We simulated the step: pairs of galaxies in a
timescape universe, mapped into DESI's fiducial coordinates over each tracer's full redshift range,
then fitted with a standard template. The F_AP error is at most 0.2%, including changes to peak
damping and a 15% change in matter density. With truth = fiducial, the error is zero, as it should be.
DESI's own simulation tests assign 0.1% (arXiv:2406.06085); an earlier general study found up to
about 1% for models far from the fiducial (arXiv:1908.11508).

**4. Be generous.** With an independent 1% error on every F_AP, timescape still has chi2 = 38 for 6
points (5.1 sigma; 4.8 sigma with the exact statistic).

**Verdict:** assumed geometry falls short by a factor of more than 20. Timescape, in its standard
tracker form, is rejected by DESI's BAO unless something else distorts F_AP by 5-8%.

## Caveats
- The simulation does not include reconstruction (the step that sharpens the BAO peak using LCDM
  growth), the survey window, or how structure grows and galaxies move in timescape, for which no
  full theory exists. We know of no reason for a 5-8% effect, but have not excluded one. The
  definitive test is a timescape reanalysis of the galaxy maps (method: arXiv:1811.11963, which
  found BOSS consistent with timescape at that precision).
- The z = 0.93 bin carries most weight: without it the F_AP preference for LCDM falls from 45 to 12
  (exact statistic: 39 to 11, and timescape is then rejected at only 2.9 sigma).
  SDSS has no equivalent bin. SDSS and DESI also share some sky, so they are not fully independent.
- This applies to timescape, not to all backreaction models. arXiv:2612.05125 finds that verdicts on
  a different family depend on how light propagation is modelled.
- A fuller literature search found no published test of timescape against DESI BAO, but the DES team had
  already disfavoured it using SDSS BAO. See [`TIMESCAPE_LITERATURE.md`](TIMESCAPE_LITERATURE.md).
- The supernova magnitudes include bias and peculiar-velocity corrections that assume standard
  cosmology. arXiv:2412.15143 refits light curves differently and reports that Pantheon+
  *favours* timescape; we do not reproduce that treatment.
- The timescape solution here omits radiation, so the CMB angle is used only with 3% tolerance.
- Not tested: giant-void models, modified gravity, structure growth, the full CMB spectrum.
- Supernova ageing has been proposed as a large bias (arXiv:2510.13121) and disputed
  (arXiv:2601.13785). The BAO-only column does not depend on it.

Code: `scripts/08_no_dark_energy.py`, `09_no_de_robustness.py`, `10_ap_only.py`, `11_geometry_bias.py`,
`12_ap_sdss.py`, `16_boss_crosscheck.py`. The timescape distances
are checked against direct integration and the published deceleration parameter.
