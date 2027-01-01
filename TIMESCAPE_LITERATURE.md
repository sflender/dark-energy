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
