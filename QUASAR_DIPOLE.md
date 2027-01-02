# The lopsided quasar sky

Our motion (370 km/s relative to the CMB) should make about 0.7% more quasars appear ahead of us than average, and as many fewer behind.
[Secrest et al. 2021](https://arxiv.org/abs/2009.14826) (Sarkar is a co-author) found twice that, at 4.9σ. If real, it questions the large-scale uniformity that the standard
model assumes. We repeated the measurement from their public catalogue (1.6 million WISE quasars) and from the independent selection Quaia (Gaia + WISE). Scripts 25 and 26.

**Conclusion: the excess is in the data and we reproduce it at about 4σ. But its size and direction depend on how the sample is selected, and the quasars' average
colour varies across the sky in a way our motion does not predict. It is an open anomaly, not yet evidence against a uniform universe. It says nothing direct about dark energy.**

## Dipole, in units of 0.001
"Excess" compares the full vector with the CMB expectation. "Along CMB" fixes the direction to the CMB dipole.

| Sample | Dipole | Direction (l, b); CMB (264, 48) | Expected | Excess | Along CMB |
|---|---|---|---|---|---|
| CatWISE, W1<16.4, their correction | 16.1 ± 1.9 (published 15.5) | (242, +29) | 6.9 | 4.4σ | 12.4 ± 1.5 (+3.6σ) |
| with dust, depth, zodiacal and star templates | 13.9 ± 3.5 | (243, +41) | 6.9 | 3.1σ | 12.7 ± 1.5 (+3.8σ) |
| more than 40° from the Milky Way's plane | 12.4 ± 2.5 | (234, +37) | 6.9 | 1.9σ | 10.4 ± 1.7 (+2.1σ) |
| bluer half | 17.0 ± 2.6 | (281, +21) | 6.9 | 3.1σ | 11.3 ± 2.1 (+2.1σ) |
| redder half | 20.9 ± 2.6 | (210, +26) | 6.9 | 5.6σ | 13.4 ± 2.0 (+3.2σ) |
| Quaia G<20 | 18.3 ± 2.9 | (301, +27) | 8.0 | 3.1σ | 12.7 ± 2.2 (+2.1σ) |
| Quaia G<20, more than 40° from the plane | 11.1 ± 3.7 | (268, +48) | 8.0 | 0.4σ | 11.1 ± 2.5 (+1.2σ) |
| Quaia G<20.5 (deeper, less pure) | 19.4 ± 2.3 | (335, +36) | 6.8 | 6.6σ | 13.4 ± 1.7 (+3.8σ) |

None of 3,000 mock skies with only our motion, and the measured noise, reached the CatWISE dipole (largest 13.9). The significance is 4.3σ, or 3.8σ and 2.8σ if quasar clustering adds
a random dipole of 1 or 2 per axis. [Published work](https://arxiv.org/abs/2510.23769) finds the clustering part marginal.

## Reasons for caution
- **Tiny errors matter.** The excess equals a dipole of 7 thousandths of a magnitude in W1 or 4 in W1-W2, the colour that defines the sample.
- **The average colour is itself lopsided**, by 2.7 ± 0.4 thousandths (6.2σ) towards (171, +7), near the Galactic anticentre. A Doppler shift does not change the colour of a power-law spectrum.
  As the colour cut goes from 0.8 to 1.1, the dipole turns from 25° to 58° away from the CMB direction.
- **Removing it as if it were a calibration error** gives an excess anywhere from 1.1σ to 4.6σ, depending on the cut and on which band is at fault. The offset needed also changes with the cut
  (10, 9 and 6 thousandths), so a single calibration shift is not the right description. This is a sensitivity test, not a correction. The part along the CMB direction stays at 10-13
  (expected 7), 0.9-3.1σ high.
- **Quaia depends heavily on its completeness map.** Without the map its dipole is 45.

## Literature
- The colour dependence is known: [Panwar et al. 2024](https://arxiv.org/abs/2405.16853) blame unidentified Galactic contamination of the redder quasars, yet find 4.7σ without them.
- [Mukherjee & Bhattacharya 2026](https://arxiv.org/abs/2612.50140) compare two reductions of the WISE images: this changes the colour dipoles but does not remove the excess.
- [Bashir et al. 2026](https://arxiv.org/abs/2511.00822): 3.3-3.6σ. [von Hausegger et al. 2026](https://arxiv.org/abs/2510.23769) (with Sarkar): still anomalously high.
- [Williams et al. 2026](https://arxiv.org/abs/2612.35505): about 3σ in both catalogues, 1-2σ with the direction fixed, and "does not present a significant challenge to cosmic isotropy". Our fixed-direction
  CatWISE value is higher than theirs; they use a different completeness map.
- [Mittal et al. 2024](https://arxiv.org/abs/2311.14938): Quaia agrees with the CMB once regions near the plane are removed, as we find for G<20.

## Limits
- CatWISE and Quaia both use WISE, so they are not fully independent. Radio surveys, which are, are in [`RADIO_DIPOLE.md`](RADIO_DIPOLE.md).
- The expected values for Quaia are from Mittal et al.; we did not rederive them, nor for subsets.
- Noise is treated as independent between sky pixels. Our mask is slightly stricter than the published one (1.28 against 1.36 million quasars).
- SPHEREx, an infrared survey with different systematics, is the natural next test.
