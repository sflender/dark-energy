# Tracing the quasar excess with DESI

**Short answer: the excess in quasar numbers is still there, and we did not find one flaw that explains all of it. We did find signs of a survey
flaw that explains part of it. DESI's first data release cannot settle the question, and one published DESI result that seemed to settle it does not
pass our test.** Nothing here is evidence for or against dark energy.

Data: DESI DR1 quasars (LSS catalogues v1.5, 1.22 million), CatWISE (1.6 million to W1 < 16.5), Quaia, NVSS, RACS-low, Gaia DR3 star counts.
Dipoles are in units of 10⁻³. "Along CMB" is the part pointing towards the CMB dipole; about 7 is expected from our 370 km/s.

## 1. Speed from DESI redshifts (`scripts/30`)
Moving towards quasars lowers their redshifts. [Wu & Xia 2026](https://arxiv.org/abs/2608.30914) report 358 (+55/−48) km/s from this, using 390 narrow redshift bins.

- We planted known speeds in the real catalogue and ran the estimator as printed in the paper. **Planted 370, 860, 3,000 and 10,000 km/s all come back as less than 1 km/s.**
  Unplanted data give about 1 km/s, not 358. Separate bins per Galactic cap, other planting directions and shuffled redshifts give the same.
- The reason: objects are sorted by *observed* redshift, so a shifted quasar moves to the next bin and the average inside each bin stays put.
- **Added later on 2027-01-02:** the public code of the parent method ([da Silveira Ferreira & Marra 2024](https://arxiv.org/abs/2403.14580)) sorts again for every trial speed, which the printed formula does not say. We tested that too.
  It recovers a planted speed only if the redshift cut is made before the boost, unlike the real sky. See [`REDSHIFT_DIPOLE_METHOD.md`](REDSHIFT_DIPOLE_METHOD.md).
- We have not seen Wu & Xia's code, so we cannot say how 358 arose. We no longer count it as support for the CMB speed.
- An estimator using the whole redshift distribution does respond (planted 860 returns 880 to 1,000), but is weak: +107 ± 406 km/s along the CMB direction
  with a free level per region, +651 ± 558 with imaging maps as well. That cannot tell 370 from 860.

## 2. Number counts in DESI (`scripts/35`)
| step | dipole | along CMB |
|---|---|---|
| raw counts | 563 | +147 ± 37 |
| weighted, well-covered sky | 333 | +104 ± 18 |
| completeness-corrected, divided by area observed | 61 | +9 ± 4 |
| + imaging weights | 27 | +15 ± 4 |
| divided by DESI's weighted randoms | 7 | −3 ± 3 |
| + free level per region | 14 | −1 ± 4 |
| + imaging maps | 9 | +9 ± 9 |

The very large dipole (0.12 to 0.19) in Wu & Xia is of the kind produced by where DESI had looked so far. The small final values do **not** show that the excess is absent:
DESI's weights are built to flatten the map and can remove a real dipole, the sky covered is 20%, and the last, safest row has an error larger than the signal.

## 3. What could fake the excess in CatWISE?
| suspect | test | verdict |
|---|---|---|
| stars or galaxies posing as quasars | DESI spectra (`36`) | **Unlikely.** 98.5% of those observed are accepted quasars, 0.1% stars, 1.4% galaxies. But DESI targeted only 42% of them |
| bright-star glare | Gaia star counts as template (`37`) | **No.** Dipole 16.1 becomes 15.0 |
| dust, as a smooth template | (`37`) | **No.** 16.1 becomes 15.9 |
| dustier parts of the sky | repeat in low-dust sky (`34`) | **Hint.** 12.4 along the CMB falls to 6 to 10. 2.0% of mock skies with a real dipole fall as much (1.5% for the bluer quasars) |
| drift in colour calibration | slices in colour (`32`, `38`) | **Part of it.** See below |

- The dust hint is weak. Quaia G < 20.5 does not show it, and we looked at several catalogues. Radio sources, which dust cannot affect, keep their excess in clean sky, so dust cannot explain the radio dipole.
- **Colour drift.** Motion gives every colour group nearly the same dipole. The three bluer groups agree (0.1σ), but the two reddest (W1−W2 > 1.1) point elsewhere, and all five disagree at 5.2σ.
  Letting the colour zero point drift across the sky improves the fit a lot (chi-squared 57 to 26). It asks for 5 to 8 thousandths of a magnitude towards about (175, −5), 4 to 5σ,
  close to where the average colour itself peaks, (171, +7). These are the same quasars, so this is a consistency check and not independent proof. Galactic contamination varying with colour could look similar.
- **The excess survives this.** Beyond 370 km/s, 13 to 19 is left at about (320, +17), 2.8 to 3.9σ, and 6 to 8 ± 3 along the CMB direction. It points further from the CMB direction than before, and the fit is still poor (3 to 4.5σ), so the model is incomplete.
- Using only the bluer quasars gives 17.3 ± 2.4 (expected 6.9, 3.6σ off; 1.4σ for |b| > 40°) (`33`).

## 4. Redshift slices in Quaia (`scripts/31`)
For G < 20.5, one speed does not fit all five slices (5.5 to 6.2σ), and neither does one common extra dipole (4.2 to 6.5σ). The excess sits at z = 0.9 to 1.3 and z > 2.1, and is absent at 1.3 to 1.7.
For G < 20 the preference is weaker (1.2 to 2.5σ). This argues against motion and points to catalogue problems in the fainter sample. Our expected sizes per slice are approximate, and clustering is not in the errors.

## Related work
[Elghamry](https://www.alphaxiv.org/abs/2612.gaia-dr4-catwise-desi-cosmic-dipole-extinction-law.pdf) (independent preprint, not peer reviewed as far as we can tell) reported before us that the CatWISE excess falls to the expected size in low-dust sky,
and blames dust and bright-star halos. We see the first as a hint; our star test does not support the second. That work does not test radio sources.

## What would settle it
DESI DR2/DR3 with more sky, or SPHEREx and Euclid quasars with an independent calibration. Radio remains the part no suspect here explains.
