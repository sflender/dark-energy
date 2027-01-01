# Registered predictions for DESI's next BAO release

Registered 2027-01-01, before any DESI BAO cosmology result beyond DR2 was public (arXiv and
web searched that day; none found). The git history is the record. This file, `score.py` and
`hypotheses.json` are frozen: changes go under "Amendments", dated, with the reason.

## Read this first
**DESI's next BAO release will probably not settle the question by itself.** Given what DR2,
the CMB and supernovae already say, the three explanations predict nearly the same new
distances. If dark energy really evolves as fitted, the chance that our rule declares it
favoured (ln B > 3) is 1% if the error covariance shrinks to 0.6 of DR2, and 20% if it
shrinks to 0.3. An "inconclusive" score is the expected outcome, not a failure of the test.
The decisive measurements are predictions 3 and 4.

## The three explanations
Each is fitted to DESI DR2 BAO + Planck + ACT lensing + DES-Dovekie supernovae.

| Name | Meaning | Omega_m | Optical depth |
|---|---|---|---|
| evolving | w0 = -0.81 ± 0.05, wa = -0.68 ± 0.21, data taken at face value | 0.313 | 0.059 ± 0.007 |
| offset | cosmological constant; low-z supernovae miscalibrated against DES | 0.302 | 0.065 ± 0.006 |
| high_tau | cosmological constant; Planck's large-angle polarisation misled us | 0.299 | 0.089 ± 0.011 |

## Prediction 1: BAO distances
For the new covariance = 0.6 x DR2. Errors include new measurement noise. `score.py`
recomputes them for the covariance actually released.

| z | Quantity | DR2 | evolving | offset | high_tau |
|---|---|---|---|---|---|
| 0.295 | D_V/r_d | 7.942 | 7.930 ± 0.041 | 7.945 ± 0.039 | 7.937 ± 0.039 |
| 0.510 | D_M/r_d | 13.588 | 13.459 ± 0.086 | 13.485 ± 0.084 | 13.473 ± 0.085 |
| 0.510 | D_H/r_d | 21.863 | 22.063 ± 0.212 | 22.141 ± 0.211 | 22.129 ± 0.211 |
| 0.706 | D_M/r_d | 17.351 | 17.375 ± 0.092 | 17.412 ± 0.091 | 17.398 ± 0.091 |
| 0.706 | D_H/r_d | 19.455 | 19.668 ± 0.165 | 19.698 ± 0.164 | 19.690 ± 0.164 |
| 0.934 | D_M/r_d | 21.576 | 21.619 ± 0.084 | 21.657 ± 0.083 | 21.642 ± 0.083 |
| 0.934 | D_H/r_d | 17.641 | 17.602 ± 0.101 | 17.591 ± 0.099 | 17.588 ± 0.099 |
| 1.321 | D_M/r_d | 27.601 | 27.676 ± 0.161 | 27.703 ± 0.161 | 27.688 ± 0.161 |
| 1.321 | D_H/r_d | 14.176 | 14.166 ± 0.112 | 14.129 ± 0.110 | 14.129 ± 0.110 |
| 1.484 | D_M/r_d | 30.512 | 30.306 ± 0.375 | 30.327 ± 0.375 | 30.312 ± 0.375 |
| 1.484 | D_H/r_d | 12.817 | 12.882 ± 0.254 | 12.844 ± 0.254 | 12.845 ± 0.254 |
| 2.330 | D_H/r_d | 8.632 | 8.657 ± 0.050 | 8.634 ± 0.050 | 8.636 ± 0.050 |
| 2.330 | D_M/r_d | 38.989 | 38.988 ± 0.262 | 38.982 ± 0.262 | 38.968 ± 0.262 |

Shared by all three: z = 0.510 D_M/r_d should fall and z = 0.510, 0.706 D_H/r_d should rise
from their DR2 values, i.e. those DR2 points are partly fluctuations.

**Rules** (`python predictions/score.py MEAN.txt COV.txt`):
- An explanation is *rejected* if its predictive p < 0.0027 and *strained* if p < 0.05.
- ln B = evolving against the better of the two cosmological-constant explanations. Above 3
  (5): evolving favoured (strongly). Below -3 (-5): cosmological constant favoured (strongly).
  In between: inconclusive, and we will say so.
- These BAO data cannot separate `offset` from `high_tau` (0% of simulations reach |ln B| > 3).
  We will not claim they do.

## Prediction 2: significance without supernovae
DESI + compressed CMB, exactly as `detest/fast.py` computes it (DR2: 2.4 sigma).
Median and 68% range:

| Truth | Covariance x 0.6 | Covariance x 0.3 |
|---|---|---|
| evolving | 2.5 (1.9 to 3.0) | 2.9 (2.0 to 3.6) |
| offset | 2.0 (1.5 to 2.5) | 1.6 (0.9 to 2.2) |
| high_tau | 2.1 (1.5 to 2.5) | 1.7 (1.0 to 2.3) |

A result near 5 sigma would surprise every explanation here. Modest growth (to about 3
sigma) is not confirmation, and a modest fall (to about 2) is not refutation.

## Prediction 3: an independently calibrated low-z supernova sample
Replace the external low-z supernovae in DES with an independent, separately calibrated
sample, and fit a cosmological constant plus a free low-z step:

| Explanation | Predicted step (mag) |
|---|---|
| evolving | +0.032 ± 0.010 |
| offset | 0.000 |
| high_tau | 0.000 |

DES-Dovekie now gives +0.036 ± 0.012, which evolving dark energy *and* a calibration error
both explain. Repeating it with independent calibration separates them. An uncertainty of
about 0.01 mag or better is needed. For Pantheon+, evolving predicts +0.012 ± 0.003;
the existing measurement is -0.009 ± 0.009, already about 2 sigma low.
**Rule:** 3 sigma combined from a prediction rejects that explanation.

## Prediction 4: optical depth without Planck's large-angle polarisation
`high_tau` predicts 0.089 ± 0.011; the others about 0.06 ± 0.007.
**Rule:** an independent measurement 3 sigma (combined errors) from 0.089 rejects `high_tau`.

## Limits
- The parameter fits are conditional on DES-Dovekie. Another supernova sample would move
  `evolving`, towards a stronger signal for Union3.
- We assume DR2's galaxies are reanalysed consistently within the new release. If DESI changes
  its method, DR2-matched predictions weaken. Bins that cannot be matched, or whose errors did
  not shrink, are flagged and scored without the DR2 correlation.
- Parameter posteriors are Gaussian. An MCMC on the compressed likelihood moved the predicted
  distances by at most 0.06 of the expected new error.
- The covariance factors 0.6 and 0.3 are our assumptions, not DESI's.
- `offset` and `high_tau` could both be true. They are registered separately for simplicity.
- The one-parameter form w = w0/sqrt(a) is not registered: BAO would not separate it from
  `evolving`, given the sensitivity above.
- This scores three chosen explanations. All three could be wrong.

## Amendments

**2027-01-01, amendment 1 (error in Prediction 3, Pantheon+ sentence only).** A bug counted the 203 DES
supernovae inside Pantheon+ as low-z. The text above is left as registered, but its last two Pantheon+
numbers are void. Corrected: `evolving` predicts +0.026 ± 0.008 for Pantheon+ (not +0.012 ± 0.003), and the
existing measurement is +0.014 ± 0.011 (not -0.009 ± 0.009). That is consistent with `evolving` (0.9 sigma)
and with zero (1.4 sigma), so the "already about 2 sigma low" remark is withdrawn. `sn_step.json` was
regenerated. Nothing else changes: DES predictions, BAO predictions, `score.py`, `hypotheses.json` and all
rules are untouched. No new DESI data had been released.
