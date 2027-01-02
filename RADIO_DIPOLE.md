# The lopsided radio sky

The same test as [`QUASAR_DIPOLE.md`](QUASAR_DIPOLE.md), with radio sources from telescopes that share nothing with the WISE quasar surveys: NVSS (VLA, 1.4 GHz) and
RACS (ASKAP, Australia, 0.89 and 1.37 GHz). Script 27. [Böhme et al. 2025](https://arxiv.org/abs/2509.16732) report 3.67 ± 0.49 times the expected dipole, 5.4σ.

**Conclusion: the radio sky is also more lopsided than our motion predicts, by 3-4 times and towards roughly the CMB direction. We get about 3σ (2.9-3.5σ), less than the
published 5.4σ. A declination drift or the difference in flux scale between surveys does not explain it. RACS-mid, over nearly the same sky as RACS-low, gives only about 2σ along the CMB direction.**

## Dipole above 20 mJy, in units of 0.001
| Sample | Dipole | Degrees from CMB | Expected | Excess | Along CMB |
|---|---|---|---|---|---|
| NVSS | 16.2 ± 4.4 (published 15.4) | 22 | 4.3 | 2.1σ | 13.7 ± 3.7 (+2.5σ) |
| RACS-low | 20.6 ± 4.8 (published 18.0) | 16 | 4.5 | 3.5σ | 20.0 ± 3.9 (+4.0σ) |
| RACS-mid | 17.5 ± 4.8 | 38 | 4.4 | 2.5σ | 11.2 ± 3.5 (+1.9σ) |
| NVSS north of the equator + RACS-low south | 17.1 ± 4.7 | 23 | 4.4 | 2.9σ | 16.1 ± 3.4 (+3.4σ) |
| NVSS north + RACS-mid south | 20.2 ± 4.8 | 48 | 4.4 | 2.7σ | 9.5 ± 3.4 (+1.5σ) |

Errors come from leaving out 15 degree patches one at a time. In mock skies with only our motion and random noise, the NVSS + RACS-low result is 3.5σ;
with an added clustering dipole of 2 or 4 (total) it is 3.3σ or 2.5σ. The joint values for splits at -20° and +15°, and above 30 mJy, are 2.7-3.2σ.

## Attempts to explain it away
- **Sensitivity that drifts with declination**, the usual weakness of radio surveys. We let every 3 degree strip of declination have its own level and use only variation along the strip:
  15.6 ± 4.0 (NVSS), 20.4 ± 3.9 (RACS-low), 15.2 ± 3.6 (joint, 2.5σ). The excess stays.
- **Flux scale.** An excess of 12 needs a brightness error of about 1.4% across the sky. NVSS and RACS-low disagree by almost that much overall (1.9%), but along the CMB direction by only
  0.2-0.4%, worth 2-3 of the 12-16. An error common to both would not show. RACS-mid cannot serve as a check, as [its scale was adjusted to NVSS](https://arxiv.org/abs/2306.07194).
- **Galactic plane, nearby structure, multi-part sources.** Cutting 20 or 30 degrees around the plane, removing the supergalactic plane, or merging sources within 2 arcmin changes little,
  except that the errors grow (NVSS beyond 30 degrees: 1.1σ).
- **A few odd cells matter.** In NVSS, the Orion nebula, M87 and Fornax A raise the dipole from 16.2 to 19.0. They are masked above.

## Why less than the published significance
Our mapping of the same surveys agrees with theirs. Our errors are larger (4.4 against 3.5 for NVSS). Also, the published combination method
([Wagenveld et al. 2023](https://arxiv.org/abs/2305.15335)) takes the catalogues "as independent tracers", but 68% of the NVSS area we use is also in RACS-low, so many galaxies enter twice. We use each part of the sky once.
Böhme et al. do not mention correcting for this in the text we read. They also include LoTSS, which we did not.

## Limits
- [Oayda et al. 2024](https://arxiv.org/abs/2406.01871) find that removing known nearby sources lowers the dipole, and that those sources point near the CMB direction. We test that in [`LOCAL_SOURCES.md`](LOCAL_SOURCES.md).
- Expected values are those of Böhme et al. at 20 mJy, used for all flux cuts.
- We tried many cuts; the tables show the main one fixed by the published analysis.

## Data
In `DIPOLE_DATA/radio`: `nvss.csv` (ra, dec, l, b, mJy) from HEASARC `heasarc_nvss.tdat.gz`; `racs_low.csv` and `racs_mid.csv` from the CASDA TAP tables
`AS110.racs_dr1_sources_galacticcut_v2021_08_v02` and `AS110.racs_mid_25arcsec_sources_v01` (ra, dec, gal_lon, gal_lat, total flux, peak flux, noise, sbid), all above 8 mJy.
