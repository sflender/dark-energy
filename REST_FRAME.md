# Is the lopsided sky caused by motion?

Quasars and radio sources show a count dipole 2-4 times larger than our 370 km/s predicts ([quasars](QUASAR_DIPOLE.md), [radio](RADIO_DIPOLE.md)). If motion causes it, we move at about 860 km/s
relative to distant matter, and that matter drifts relative to the CMB. Supernovae sit in the same matter, so they test this. Script 29.

**Conclusion: supernovae do not show the extra motion. Pantheon+ at z>0.05 rejects its full size, as the quasars require it, at 3.3σ (5σ if nearer ones are used). Published work on
DESI quasar redshifts and galaxy clusters agrees. So the count excess is probably not motion. Known theory has no good alternative within a standard universe, which makes a
problem in the counts more likely, but we have not found that problem.**

## 1. The two count dipoles agree with each other
| | Speed if motion | Extra, relative to the CMB value |
|---|---|---|
| CatWISE quasars | 857 ± 102 km/s towards (242, +29) | 547 km/s, 4.4σ |
| NVSS + RACS-low, nearby galaxies removed | 1338 ± 377 km/s towards (208, +53) | 1057 km/s, 2.6σ |
| Combined | 886 ± 98 km/s | 5.1σ |

They differ by 1.2σ. The combined 5.1σ counts random errors only. It excludes the selection effects discussed in the quasar note, which alone move that result between 1 and 4.6σ.

## 2. Supernovae
Fraction of the quasars' extra velocity (547 km/s) present in supernovae. 0 means at rest with the CMB, 1 means the quasars are right about motion. The errors include the galaxy motions expected in ΛCDM.

| Sample | Fraction found | Full size rejected at |
|---|---|---|
| Pantheon+, z>0.023 | -0.02 ± 0.20 | 5.2σ |
| Pantheon+, z>0.05 | -0.04 ± 0.31 | 3.3σ |
| Pantheon+, z>0.05, free offset for each survey | -0.13 ± 0.33 | 3.5σ |
| Pantheon+, z>0.1 | -0.36 ± 0.48 | 2.8σ |
| DES-Dovekie with its nearby sample, z>0.05 | -0.17 ± 0.41 | 2.8σ |

The larger radio velocity is rejected more strongly (6.8σ for Pantheon+ at z>0.05), but that ignores the large error of the radio value itself. Pantheon+ and DES share most of their nearby supernovae.

**Would we see it?** If we leave our own motion uncorrected, the same fit should find 370 km/s. It finds 0.75 ± 0.26 of it (z>0.023) and 0.85 ± 0.40 (z>0.05). The test works.

## 3. Published evidence pointing the same way
- [Horstmann et al. 2022](https://arxiv.org/abs/2111.03055): supernovae give 249 ± 51 km/s. That is 2.4σ *below* the CMB value, the opposite direction from the counts. This is the same idea as ours, with older data.
- [Wu & Xia 2026](https://arxiv.org/abs/2608.30914): the redshifts, rather than the numbers, of DESI quasars give 358 ± 52 km/s. This is the most direct test, as it uses distant quasars. In the
  same data the *count* dipole is too large, which they blame on leakage and incompleteness. We have not checked their analysis. [Chen et al. 2026](https://arxiv.org/abs/2606.00551) find 444 ± 204 km/s.
- [Planck 2013](https://arxiv.org/abs/1303.5090): clusters at average z = 0.18 have no bulk flow above 254 km/s (95%).

## 4. What is left
- **Motion:** disfavoured by the above, including versions where a very large-scale perturbation gives the CMB its own dipole, since these also need about 800 km/s relative to matter.
- **A real lopsidedness in the number of sources:** [Domènech et al. 2022](https://arxiv.org/abs/2207.01569) find that perturbations larger than the horizon cannot produce it, and smaller ones allowed by the CMB are too weak.
  It would need a universe that is not built on the standard uniform background.
- **Errors or selection effects in the counts:** possible, and there are signs of them in the quasar colours. But quasar and radio surveys would need separate errors in similar directions.

## Limits
- Supernovae are nearer (mostly z<0.15 where they have weight) than the quasars (z about 1). Matter could in principle drift at one distance and not the other; only the DESI result tests the quasars' own distance.
- The test of motion does not depend on dark energy: the offset and the expansion history are free.
- [Sorrenti et al. 2022](https://arxiv.org/abs/2212.10328) find that the Pantheon+ dipole points away from the CMB direction by about 3σ, and that flow corrections matter. Our z>0.05 results are the same with and without them.
