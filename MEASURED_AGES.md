# The published ages behind the age correction

[Son et al. 2025](https://arxiv.org/abs/2510.13121) average three host samples to get their slope of -0.030 ± 0.004 mag/Gyr. We found the published ages for versions of all three,
matched them to Pantheon+, and repeated the fit before and after the standard corrections. Script 24; results in `results/measured_ages.json`.

**Conclusion: with standard-corrected Pantheon+ brightnesses these hosts show no significant age trend (-0.002 ± 0.008 mag/Gyr). Much of the trend in the only sample with
ages from spectra comes from a few supernovae whose galaxy redshift differs strongly from that of their cluster.**

## Which ages are spectroscopic
Only Kang et al. Earlier notes here said the claim rests on spectroscopic ages; that was wrong for the other two samples.

| Sample | Ages from | Hosts | In Pantheon+ |
|---|---|---|---|
| [Kang et al. 2020](https://arxiv.org/abs/1912.04903) | Absorption lines in spectra; early-type galaxies | 34 | 28 |
| [Rose et al. 2019](https://arxiv.org/abs/1902.01433) (R19) | Colours | 103 | 66 |
| Gupta et al. 2011 (G11), original ages | Colours | 206 | 165 |

The re-measured ages of [Chung et al. 2025](https://arxiv.org/abs/2411.05299) are in a journal supplement we could not download. They give a steeper G11 slope (-0.047) than the
original ages (-0.016 here).

## Slopes [mag/Gyr], age errors included
Our fit reproduces the Kang et al. slopes from their own table: -0.054, -0.021, -0.027 for their three age models (published -0.051, -0.021, -0.027).

| Sample | Published residuals | Pantheon+, no host or bias correction | Standard corrections | and host mass fitted | and stretch, colour fitted |
|---|---|---|---|---|---|
| Kang (YEPS ages) | -0.054 ± 0.022 | +0.013 ± 0.028 | +0.015 ± 0.028 | +0.016 ± 0.028 | +0.011 ± 0.030 |
| Kang (TMJ11 ages) | -0.021 ± 0.007 | +0.001 ± 0.010 | +0.002 ± 0.011 | +0.003 ± 0.011 | 0.000 ± 0.012 |
| R19 | -0.038 ± 0.010 | -0.015 ± 0.014 | -0.009 ± 0.014 | -0.011 ± 0.017 | -0.011 ± 0.018 |
| G11 | -0.016 ± 0.008 | -0.014 ± 0.009 | -0.003 ± 0.009 | -0.001 ± 0.011 | -0.012 ± 0.013 |
| R19 + G11, z<0.2 | | -0.020 ± 0.011 | -0.010 ± 0.011 | -0.007 ± 0.013 | -0.015 ± 0.016 |
| All three (YEPS) | | -0.011 ± 0.008 | -0.002 ± 0.008 | -0.003 ± 0.009 | -0.009 ± 0.011 |

The Pantheon+ columns also remove a linear redshift trend. [Chung et al. 2026](https://arxiv.org/abs/2605.21586) object that a wide redshift range flattens the slope; the z<0.2 row
addresses that and is indeed somewhat steeper, but not significant.
The combined slope is 3.5σ from -0.030 with standard corrections, and 1.9σ with everything fitted.

## Why the spectroscopic sample loses its trend
The same 28 supernovae, YEPS / TMJ11 ages, published residuals and errors:

| Change | Slope |
|---|---|
| As published | -0.054 ± 0.025 / -0.022 ± 0.008 |
| Group or cluster redshifts from Pantheon+ instead of galaxy redshifts | -0.029 ± 0.026 / -0.012 ± 0.009 |
| and large-scale motions corrected | -0.020 ± 0.024 / -0.010 ± 0.008 |
| Or: simply leave out the four galaxies that differ by more than 500 km/s | -0.031 ± 0.023 / -0.013 ± 0.008 |

The four are the hosts of SN 1999ej, 2003ic, 2005al and 2007ci. Galaxies in a cluster move at up to about 1000 km/s, which at z = 0.015 shifts the brightness residual by 0.3-0.5 mag.
Leaving them out also lowers the scatter (0.205 to 0.169 mag). The remaining difference comes from light curves, the colour coefficient and the weights.
We assume the published residuals use the redshifts in their table 1; the last row does not depend on that.

## Limits
- This does not show there is no age effect: the combined error allows about half of the proposal at 2σ with standard corrections, and nearly all of it with everything fitted.
- The three Kang age models differ by about a factor of two in scale, which is as large as the differences under discussion.
- R19 drops from -0.037 (published, same hosts) to -0.015 before any host correction. We did not trace why in detail; part is the weighting.
- Recent work with ages near the supernova itself finds a strong step between young and old: 0.16 mag at 4.9σ for 56 supernovae with host mass fitted
  ([Zhang et al. 2026](https://arxiv.org/abs/2607.09199)). We have not tested that.
- [Murakami et al. 2026](https://arxiv.org/abs/2604.16597) find only 1.5 Gyr of age change over cosmic time, from 6,983 hosts, which would make any correction small.
