# Counting quasars without WISE

**Short answer: in quasars chosen by the Gaia satellite alone, we find no excess along the CMB direction once dust is calibrated. An excess like the one in WISE quasars is disfavoured at 2 to 4.7σ,
depending on the cuts (3.8 to 3.9σ in the main case). That points to a problem in the WISE sample and against motion, but a 2 to 3σ sideways residual shows our dust correction is not perfect.**
Not peer reviewed. It says nothing about dark energy, and does not touch the radio excess.

Data: the 1.97 million variable AGN of Gaia DR4 (`gaiadr4.vari_agn`, [Carnerero et al. 2026](https://arxiv.org/abs/2612.02681)), "selected by means of Gaia DR4 data only". They are found by flickering.
Same sky as our CatWISE analysis, 581,000 quasars brighter than G = 20 after dust correction. Dipoles in units of 10⁻³.

## 1. First look: a huge false dipole
With the usual dust correction the dipole is about 40 (5.3 expected), towards (315, +11), 56° from the CMB direction. It sits in the dustier half of the sky (57 against 3).
- **Not Gaia's uneven visits.** Of the Quaia quasars, 96 to 98% are recovered at every visit level.
- **Not stars in the sample.** Cuts on motion, parallax and quasar probability leave it unchanged.
- **It is dust.** For the same value on the standard (SFD) dust map, quasars are reddened by 1.06 to 1.68 depending on direction. The best fit varies by ±19%, strongest towards (118, −3).

## 2. Calibrating dust with quasar colours
The correction uses only the colours of 230,000 quasars, never their numbers, so it cannot tune the count dipole directly (`scripts/46`). Errors are jackknifed through every step.

| G < 20 | dipole | along CMB (5.3 expected) | off from expected | WISE-size excess off by |
|---|---|---|---|---|
| one dust coefficient (usual) | 35.6 | 7.1 ± 3.2 | 5.9σ | 6.0σ |
| coefficient varies as a dipole | 9.2 | −1.2 ± 2.9 | 2.4σ | 3.9σ |
| dipole + quadrupole | 8.0 | −0.5 ± 2.7 | 2.1σ | 3.8σ |
| reddening from quasar colours in 7° patches | 11.3 | 0.7 ± 2.8 | 2.4σ | 3.8σ |
| dust × direction left free in the counts | 11.0 | −8.6 ± 6.5 | 1.3σ | 2.1σ |

"WISE-size" means the extra speed CatWISE would need on this same sky, applied to Gaia. Other cuts (G < 19.5 or 20.3, |b| > 40°, clean or dusty half, dust coefficient 2.0 or 2.8) give 2.0 to 4.7σ.

## 3. Is the same dust error behind the WISE excess?
Only a little. Infrared light is barely affected by dust. Correcting CatWISE for the same error lowers its dipole from 15.8 to 14.4. If dust × direction is left completely free, the CatWISE excess falls to 11.0 ± 4.2 (1.0σ), but the errors double, so that is not evidence either way.

## What this means
- **Motion as the cause is less likely still:** it would act on Gaia's quasars too.
- **A flaw in the WISE sample is more likely**, in line with the colour drift in [`DESI_QUASARS.md`](DESI_QUASARS.md). We have not identified the whole flaw.
- **Quaia** uses WISE colours and shows part of the excess, which fits this picture.
- **The radio excess remains** (about 3σ) and is not explained by any of this.

## Limits
- After correction Gaia is 2 to 3σ away from the expected dipole, mostly sideways and low along the CMB direction. Some dust error is left, and it could hide part of a real excess.
- We found the uneven dust after seeing the false dipole, so this was not a blind analysis.
- Gaia and WISE do not see the same quasars: WISE also finds dust-hidden ones. An excess only in those would not show here.
- Gaia's classifier was trained on known quasars, some of which were first found with WISE.
- The expected size assumes a spectral index of 0.7. Mild changes matter little. The change in variability completeness with brightness is not included (we estimate about 10% of the expected value).

## Found first by others
[Elghamry](https://www.alphaxiv.org/abs/2612.gaia-dr4-catwise-desi-cosmic-dipole-extinction-law.pdf) (one-author preprint, not peer reviewed as far as we can tell) reported both the uneven dust law in Gaia DR4 quasars (11.5 to 16.8%, towards l ≈ 105°) and the disappearance of the excess.
We wrote our own code and used different corrections, and we agree on both. We used the same Gaia quasars, so this is a check and not independent data.

Download note: the Gaia archive cut our requests at 50,000 rows without an error. We compared every part with the server's own count; 1,966,284 of 1,966,371 objects are used, and the other 87 have no entry in the main source table.
