# What creates the hint that dark energy is changing?

**Short answer: no single measurement creates it, but two carry most of it: one DESI galaxy bin (LRG2, z = 0.71) and, in the DES supernova sample, the nearby supernovae.
Neither is shown to be wrong, and a hint this size would often look this fragile even if it were real.**

Strengths are in Gaussian sigma for two extra parameters (w0, wa). Data: DESI DR2 BAO + CMB + the named supernovae. Code: `scripts/41_evolving_drivers.py`.
This goes one step beyond the README table, which relaxed two *assumptions*: the brightness calibration of nearby supernovae and Planck's large-angle polarisation (optical depth, tau).

## 1. Remove one thing at a time
Full CMB likelihood. The first column reproduces the README.

| Supernovae | all data | no LRG2 | no nearby supernovae | neither |
|---|---|---|---|---|
| none | 2.8 | 1.9 | | |
| Pantheon+ | 2.7 | 2.2 | 2.7 | 2.0 |
| Union3 | 3.7 | 3.1 | 2.9 | 2.2 |
| DES-Dovekie | 3.2 | 2.7 | 1.8 | 1.3 |

- **LRG2 is the only DESI bin that matters much.** Removing any other bin changes the strength by at most about 0.3 (compressed CMB).
- **Nearby supernovae carry the DES signal but not the Pantheon+ one.** For Union3 the two nearest bins matter, mostly the one at z = 0.1.
- With DES, dropping the nearby supernovae gives a weaker hint (1.8) than using no supernovae at all (2.8): the distant DES supernovae on their own pull back towards a constant.

## 2. What is disagreeing?
If dark energy is constant, all probes must give the same matter density:

| Probe | matter density |
|---|---|
| DESI BAO | 0.297 ± 0.009 |
| CMB | 0.315 ± 0.007 |
| CMB without the polarisation prior on tau | 0.305 ± 0.010 |
| Pantheon+ | 0.331 ± 0.018 |
| DES-Dovekie | 0.330 ± 0.015 |
| DES-Dovekie, distant only | 0.305 ± 0.020 |
| Union3 | 0.356 ± 0.027 |

BAO and the CMB differ by 2.2σ (1.5σ without LRG2, 0.5σ without the tau prior). BAO and supernovae differ by 1.7 to 2.1σ. The hint is the sum of these mild disagreements, each of which would be unremarkable alone.

## 3. How large would an error have to be?
- **Nearby supernovae** (compressed CMB): making them 0.036 mag brighter takes DES below 1σ; 0.014 takes it below 2σ. For Pantheon+ it is 0.022 and 0.004. Union3 needs 0.038 to fall below 2σ.
  [Efstathiou 2024](https://arxiv.org/abs/2408.07175) noted that the result relies on relative calibration to within 0.01 mag, and found differences averaging 0.04 mag between catalogues for the original DES-SN5YR release
  (both as described by the [DES team](https://arxiv.org/abs/2511.07517), whose DES-Dovekie update, used here, recalibrated the data). So 0.014 is a demanding level, and even 0.036 is the size of differences once noted. The DES team traced those to expected improvements in its analysis (Vincenzi et al. 2025), not to a mistake.
- **LRG2:** no shift of a single number within 3σ removes the hint. Its two distances sit only 0.7σ and 1.8σ from the constant-dark-energy fit (no supernovae), so it is influential rather than an outlier.
- **Older data at the same distance:** with the SDSS value instead of LRG2, the strength falls from 2.4 to 1.6 (no supernovae) and 2.8 to 2.3 (DES); with LRG2's own first-year value, to 1.9 and 2.7 (compressed CMB).
  These older values have larger errors and share some galaxies with DR2, so part of the fall is simply lost information.

## 4. Is this fragility suspicious?
We simulated skies with a hint as strong as observed, and removed the most influential item in each (compressed CMB).

| | data | fluke with constant dark energy | dark energy really changing |
|---|---|---|---|
| DES: signal lost by removing the worst item | 75% | 11% of skies lose as much | 15% |
| BAO + CMB: signal lost by removing the worst bin | 52% | 27% of skies lose as much | 18% |

So depending on one item is common in both cases. **It does not show that the hint is a mistake, and it does not separate a fluke from a real effect.**

## Verdict
The hint rests on a few percent-level measurements agreeing with each other. The nearby supernovae are the less secure part, because teams using largely the same objects disagree (see [`SUPERNOVAE.md`](SUPERNOVAE.md)).
We found no evidence of an error in LRG2. New independent nearby supernovae and DESI's next release test the two parts separately.

## Others found this first
- [Ó Colgáin et al.](https://arxiv.org/abs/2504.04417): LRG2 has the greatest influence on w0 in DR2.
- [Kim et al. 2026](https://arxiv.org/abs/2607.28918): the BAO evidence sits in LRG2, which also changed most between releases, and a correction for having seven bins leaves no rejection of a constant.
- [Capozziello et al.](https://arxiv.org/abs/2512.10585): without the nearby supernovae in DES-SN5YR, a constant is enough.
- [Ong et al. 2026](https://arxiv.org/abs/2603.05472): Bayesian evidence finds no preference for change with DES-Dovekie.

## Limits
- The no-supernova numbers were checked with separately written code (compressed CMB): 2.41σ with all bins and 1.50σ without LRG2, against 2.37 and 1.47 here. The supernova and full-CMB numbers were not.
- Removing data always costs strength. Sections 3 and 4 and the single-bin scan use the compressed CMB, which gives lower baselines (2.3 to 3.3).
- The simulations fix the signal strength using a linear approximation and keep skies close to the observed value. The DES-SN5YR original release was not repeated.
- We did not test for errors shared by several BAO bins, or other dark-energy shapes, and SPT or ACT primary CMB data are not included.
- Union3 is public only in bins, and its z = 0.1 bin may contain distant-survey objects.
