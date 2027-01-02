# Are supernovae in older galaxies brighter?

The age correction ([`AGE_CORRECTION.md`](AGE_CORRECTION.md)) rests on a claimed slope of -0.030 ± 0.004 mag per Gyr of host age
([Son et al. 2025](https://arxiv.org/abs/2510.13121)). We look for it in DES at fixed host mass and redshift. Script 23; results in `results/host_age.json`.

**Conclusion: a weak trend of the claimed sign remains, about a third of the proposed size and only 2σ from zero. At face value the full size is disfavoured
at about 4σ, but our ages are rough model ages, and a wrong age scale could hide a larger effect. This does not settle the question.**

## Method
1451 DES supernovae at z<0.9, after removing likely core-collapse supernovae (probability > 0.1, or more than 4σ from the Hubble diagram). Host ages come from a simple star-formation model
(delayed exponential, starting at z=3) applied to the catalogue star-formation rates, and are extended to all hosts through rest-frame colour. Redshift is removed in 8 bins. An injected
-0.030 trend is recovered as -0.0297; with a quarter of the ages shuffled, as -0.022.

## Slope in mag/Gyr
| Distances | Colour ages | Star-formation ages |
|---|---|---|
| No host or bias correction | -0.0235 ± 0.0038 | -0.0205 ± 0.0037 |
| Published | -0.0064 ± 0.0028 | -0.0069 ± 0.0030 |
| Published, host mass fitted as well | -0.0093 ± 0.0048 | -0.0074 ± 0.0044 |
| Same, stretch and colour terms also fitted | -0.0108 ± 0.0049 | -0.0086 ± 0.0044 |

Before the standard corrections we see most of the claimed slope. The corrections remove most of it, as
[Wiseman et al.](https://arxiv.org/abs/2601.13785) found in other data (-0.022 to -0.007). The "published" row does not vary host mass, which correlates with age at 0.76, so the
rows below it are the fairer test.

## What makes it stronger or weaker
Published distances. The first three rows fit host mass as well; the last two fit stretch and colour terms but not mass:

| Choice | Slope |
|---|---|
| z<0.6 | -0.0137 ± 0.0050 |
| Stricter contamination cut | -0.0109 ± 0.0049 |
| No contamination cut | -0.0230 ± 0.0075 |
| Hosts above 10^10 solar masses | -0.0186 ± 0.0054 |
| Hosts below 10^10 solar masses | -0.0060 ± 0.0080 |

- The massive-host result is the strongest (3.4σ). It is one of several subsets we tried, so it counts for less than that.
- Core-collapse contamination imitates the effect, because it is faint and occurs in young galaxies.

## Does the gap shrink with distance, as ageing predicts?
Unclear. Redder minus bluer half at fixed mass: -0.067 ± 0.021, -0.032 ± 0.023, -0.030 ± 0.021, +0.021 ± 0.024 mag from low to high redshift; predicted -0.064, -0.055, -0.045, -0.020.
That looks like 0.75 ± 0.22 of the proposal. But the median is the most favourable place to split: other colour splits give between -0.2 and 0.65 (script output).
The overall slope uses all the information and gives 0.31 ± 0.16.

## Effect on acceleration today
Supernovae alone, motions corrected, with the error of the slope included:

| Assumed size (1 = proposal) | Pantheon+ | DES-Dovekie |
|---|---|---|
| 0 | 7.0σ | 5.8σ |
| 0.31 ± 0.16 (our fit) | 4.0σ | 3.4σ |
| 0.62 ± 0.18 (massive hosts only) | 2.6σ | 2.1σ |
| 0.62 ± 0.32 (if true age differences are half of ours) | 1.9σ | 1.5σ |

These use the 5.4 Gyr age change of Son et al. With the 1.9 Gyr of Wiseman et al. the effect is about a third as large.

## Limits
- Host ages are model ages from photometry. Dust reddens galaxies like age does. The age scale error is not in the quoted uncertainties.
- Host age is not the age of the star that exploded; the proposal assumes both give the same slope.
- The published ages behind the claimed slope, one sample of which is spectroscopic, are tested in [`MEASURED_AGES.md`](MEASURED_AGES.md).
