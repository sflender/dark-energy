# Is the timescape result new? Literature check, 2027-01-01

**Short answer:** we found no published test of timescape against DESI's BAO data. But the conclusion is
not new in kind, and neither is the method. What looks new is the combination and its strength.

## What was already published
| Work | What it did | What it leaves for us |
|---|---|---|
| Heinesen et al., arXiv:1811.11963 | Timescape's own group fitted BOSS galaxies assuming timescape. Named the radial/transverse distortion the most powerful discriminator from LCDM. Found both models consistent | The idea is theirs. Precision was 5% on F_AP; DESI reaches 1.6-2.8% in comparable bins |
| DES (Camilleri et al.), arXiv:2406.05048 | DES supernovae + transverse SDSS BAO: strong tension inside timescape, LCDM preferred (AIC 6.3) | First BAO evidence against it. We find the same supernova/BAO tension with DESI |
| Seifert et al., arXiv:2412.15143 | Pantheon+ refitted: timescape favoured, ln B > 5 | Conflicts with our supernova result (LCDM slightly better). We have not reproduced their treatment |
| arXiv:2610.40785 | Used DESI DR2 F_AP, without a ruler, to test for acceleration | Same kind of test, but not applied to timescape |
| arXiv:2612.05125 | Other averaging models against DESI DR2 | Different models; result depends on how light travels |

## The objection to expect
Timescape's authors reply to DES (arXiv:2412.15143; also arXiv:2504.01669, section 4.6.3) that:
1. **The ruler is calibrated with LCDM.** This does not affect our main test: F_AP does not use the ruler.
2. **BAO must be extracted from raw galaxy maps assuming timescape.** This still applies. Our simulation puts the
   assumed-geometry error at 0.2% or less against the 5-8% needed, but it leaves out reconstruction. This is
   the real gap, and only a reanalysis of the maps closes it.

## Two checks this prompted
**Their BOSS fit agrees with us.** Assuming timescape, they found a distortion of +0.021 +- 0.017. That puts the data
6% below timescape's F_AP at z = 0.55 (1.3 sigma): the same direction and size as DESI's 5.6% at z = 0.71. It is weak
evidence alone, and with LCDM as the assumed geometry the same galaxies give only -0.4 sigma. The two fits
differ by 0.042 where pure rescaling predicts 0.029, within one error bar. Our expansion rate also matches
their published equation.

**Newer DESI data agree.** DESI's Lyman-alpha full-shape measurement (arXiv:2607.27410, 1% at z = 2.33) was
missing from our test. Including it:

| F_AP only (exact statistic) | LCDM chi2 | Timescape chi2 |
|---|---|---|
| DR2 BAO | 6.1 | 45.6 (5.7 sigma) |
| With Lyman-alpha full shape | 7.0 | 48.9 (6.0 sigma) |
| The same, without z = 0.93 | 4.4 | 17.2 (3.1 sigma) |

The full-shape number relies more on LCDM-based modelling than BAO does, so the first row stays our headline.
The z = 0.93 bin still carries much of the weight. arXiv:2612.40706 independently notes an unusually low
distortion near z = 1 (2.0-2.8 sigma, local), so an error there would inflate our number. In simulations where
LCDM is true, though, a rejection this strong is typical (`scripts/17_paper_checks.py`). The first version of this page quoted
6.1, 6.4 and 3.3 sigma, from treating the ratio as Gaussian.

## Addendum, 2027-01-02: work by S. Nadathur and S. Sarkar
**DESI's refined distances (arXiv:2608.27830, Nadathur a co-author) confirm our result.** They recombine the overlapping
galaxy samples, including the bin our result leans on. They find no sign of errors specific to one galaxy type. Same test, their numbers:

| F_AP only, exact statistic | LCDM chi2 | Timescape chi2 | Without the strongest bin |
|---|---|---|---|
| DR2 BAO (paper) | 6.1 | 45.6 (5.7 sigma) | 2.9 sigma |
| Refined, same bins | 5.8 | 44.4 (5.6 sigma) | 2.8 sigma |
| Refined, finer bins (8 redshifts) | 6.0 | 38.9 (4.7 sigma) | 2.8 sigma |

This uses mostly the same galaxies, so it is a robustness check, not new evidence. The finer bins give a lower significance.

**The shapes of cosmic voids may be an independent test.** BOSS voids give D_M/D_H = 0.686 +- 0.007 at z = 0.57
(arXiv:2001.11044; measurement in arXiv:1904.01030), and 0.588 +- 0.004 at z = 0.51 from another group (arXiv:2007.07895).
These are 6% and 8% below timescape for any plausible void fraction: the same direction and size as DESI, at a different
redshift. We do **not** quote a combined significance:
- Later work co-authored by Nadathur found such void errors were underestimated (arXiv:2407.02699, 2407.03221), and the two values above
  come from overlapping data.
- The measurements model galaxy motions around voids with standard gravity. Timescape says space inside voids
  is curved and expands differently, so a void need not look round in the averaged geometry.

**Sarkar's claim is different from timescape.** Sah, Rameez and Sarkar (arXiv:2606.09650, 2411.10838) argue from Pantheon+
that the acceleration is mostly directional, caused by our own motion, and that correcting for supernova ageing leaves the
Universe decelerating. The ageing correction is disputed (arXiv:2601.13785), and arXiv:2607.20570 finds no such directional
effect (after fixing a coordinate error that Sarkar's group pointed out, arXiv:2608.02484). These papers do not test against
DESI BAO. We have not tested a directional model, so our results do not rule it out.

## What can fairly be claimed
"To our knowledge, the first test of timescape against DESI, and the first ruler-free rejection of its standard
tracker solution." Not: "the first evidence against timescape", or "timescape is ruled out".

## How we searched
- Every INSPIRE-listed paper since late 2023 citing any of: 2412.15143, 1811.11963, 0909.0749, 2406.05048,
  1908.11508, 2311.01438 (titles screened; likely overlaps read).
- INSPIRE full-text search for "timescape" with "DESI" or "Alcock", recent papers by D. Wiltshire and
  A. Heinesen, arXiv abstract searches, and web searches.
- Limits: very recent papers may not be indexed, and talks, theses and unpublished work are mostly invisible. A
  conference abstract by Wiltshire (CosmoVerse 2026) was seen only as a search snippet.

Code: `scripts/16_boss_crosscheck.py`.
