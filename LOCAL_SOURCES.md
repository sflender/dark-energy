# Do nearby galaxies cause the radio excess?

[`RADIO_DIPOLE.md`](RADIO_DIPOLE.md) finds 3-4 times the dipole our motion predicts. Nearby galaxies clump towards roughly the same direction, so we removed radio sources that match
known ones and refitted. Script 28. Lists: [2MRS](https://arxiv.org/abs/1108.0669) (43,490 galaxies with redshifts, median 0.028) and the 2MASS extended source catalogue
(850,405 galaxies with K<13.8).

**Conclusion: nearby galaxies explain about a fifth to a quarter of the excess. Most of it remains, at about 2.5σ (2.6-2.8σ along the CMB direction). Nearly all of the effect comes from the
closest galaxies; going deeper changes little.**

## NVSS north of the equator + RACS-low south, above 20 mJy, units of 0.001 (expected 4.4)
| Removed | Share of NVSS / RACS sources | Dipole | Excess | Along CMB |
|---|---|---|---|---|
| Nothing | 0 | 17.1 ± 4.7 | 2.9σ | 16.1 (+3.4σ) |
| 2MRS, z<0.01 | 0.1% / 0.1% | 15.9 ± 4.7 | 2.6σ | 14.8 (+3.1σ) |
| 2MRS, z<0.05 | 0.6% / 0.7% | 15.3 ± 4.7 | 2.4σ | 14.1 (+2.9σ) |
| 2MASS, K<12.5 | 1.2% / 1.2% | 15.1 ± 4.6 | 2.4σ | 13.7 (+2.8σ) |
| 2MASS, K<13.8 | 3.1% / 3.0% | 16.1 ± 4.5 | 2.6σ | 13.9 (+2.8σ) |
| 2MASS, K<13.8, 60 arcsec around each | 6.0% / 5.7% | 16.5 ± 4.6 | 2.5σ | 13.3 (+2.6σ) |

With 2MASS K<13.8 removed, NVSS alone goes from 16.2 to 13.9 (1.5σ) and RACS-low from 20.6 to 18.2 (2.9σ). The version blind to declination goes from 15.2 (2.5σ) to 13.2 (2.0σ).
The removed sources are themselves lopsided by 8-10% (about 3 standard errors), 13-19 degrees from the CMB direction.

## A trap
Cutting 200 kpc circles around the 2MRS galaxies, to catch separate radio lobes, at first removed the whole excess (0.2-0.3σ left). Cutting the same circles at positions shifted by 10-20 arcmin did nearly the
same (0.4-0.5σ). The circles take out sky as well as sources, and more sky where nearby galaxies are dense. After correcting each cell for its lost area, the shifted cuts give back 16-17
along the CMB direction and the real ones 15. All rows above include this correction.

## Limits
- Galaxies beyond the 2MASS depth (roughly z of 0.1 to 0.2) are not removed. The effect stops growing with depth, but larger structures further away are not excluded.
- Radio galaxies with faint or obscured hosts, and lobes far from their host, are missed.
- Changes between rows are more certain than the values, since all rows share most of their sources.
- [Oayda et al. 2024](https://arxiv.org/abs/2406.01871) did a similar removal with 2MRS and nearby NED galaxies and also found a smaller, still large, dipole.

## Data
In `DIPOLE_DATA/local`: `heasarc_twomassrsc.tdat.gz` from HEASARC, and `xsc.csv` from IRSA TAP: `select ra, dec, k_m_k20fe, r_k20fe from fp_xsc where k_m_k20fe < 13.8`.
