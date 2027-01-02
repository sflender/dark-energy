# Can the tomographic redshift dipole measure our speed?

**Short answer: in our tests, not for quasars cut to a redshift range on the real sky. In simulations it appears to work because of the order of two steps.**
Not peer reviewed, and we have not yet heard from the authors.

The method ([da Silveira Ferreira & Marra 2024](https://arxiv.org/abs/2403.14580), JCAP) sorts objects into very narrow redshift bins and looks for our Doppler shift inside each bin.
Their [code](https://github.com/pdsferreira/tomographic-redshift-dipole) is public, which made this check possible. It removes a trial speed from every redshift, sorts into bins again, and keeps the speed with the least scatter inside bins.
Our fast version reproduces their chi-squared to 1 part in 10⁹.

## Planting a known speed
Quasar samples are cut to a redshift range. A boost moves the sharp ends of the sample, and the order matters:

- **Cut, then boost:** the ends move with the boost, so they reveal it. The eBOSS quasar mocks are distributed already cut to 0.8 < z < 2.2, so a boost added to them comes after the cut.
- **Boost, then cut:** the real sky. Our motion shifts the redshifts first and the survey cuts afterwards, so the ends stay put and reveal nothing.

20 eBOSS quasar mocks, 0.9 < z < 2.1, 1,000 km/s planted towards the CMB dipole (`scripts/39`):

| bins | cut, then boost | boost, then cut (real sky) |
|---|---|---|
| equal number (their public code) | +1112 ± 55 | **+204 ± 88** |
| equal width (as described in the paper, our version) | +962 ± 65 | **−129 ± 49** |

Real catalogues, same test (`scripts/40`; single skies, so each number has an error of a few hundred km/s):

| sample | cut, then boost | boost, then cut | speed as observed |
|---|---|---|---|
| eBOSS, equal number / width | +1040 / +1682 | −432 / +333 | 341 / 825 (published 611 +242 −257) |
| DESI, caps separate | +1010 / +945 | +279 / −460 | 359 / 300 |
| DESI, one sky | +976 / +1015 | −106 / −14 | 103 / 113 |

The estimator returns a few hundred km/s from real data even though it does not follow a planted speed, in directions that change with the binning.
A value near 370 is therefore not evidence for the CMB speed, and a different value is not evidence against it.

## Limits
- Only quasars were tested. The 2024 headline (196 km/s) also uses galaxies, where cuts at z = 0.9 and 0.75 could have been made in either order.
- The paper does not discuss the order. We infer it from the mock files and the published instructions. With bins at fixed redshift edges our version is unstable in both orders, so we draw nothing from it.
- [Wu & Xia 2026](https://arxiv.org/abs/2608.30914) say they use this estimator, but their code is not public. Their exact procedure may differ.
- This is about one method. It does not say our speed differs from 370 km/s, and it says nothing about dark energy.
- A possible fix is an estimator that uses the shape of the whole redshift distribution (`scripts/30`), with much larger errors.
