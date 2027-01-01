# Why do DES and Pantheon+ differ?

The case for evolving dark energy rests partly on whether nearby supernovae are fainter, relative
to distant ones, than a cosmological constant allows ("the step"). DES-Dovekie says +0.036 +- 0.012
mag and Pantheon+ +0.014 +- 0.011. The two samples share 191 nearby supernovae (of DES's 197) and
148 distant ones, so their distances can be compared object by object.

## Findings
**1. They disagree less than we first said.** An earlier version of this repository had a bug (see
README). Both samples point the same way. They share supernovae, so their errors are correlated and the
gap of about 0.02 mag has no simple significance; treating them as independent gives 1.3 sigma.

**2. For the same supernovae, the gap comes from bias corrections.** DES minus Pantheon+, nearby minus
distant:

| Ingredient | Contribution (mag) |
|---|---|
| Measured brightness | -0.004 +- 0.005 |
| Stretch correction | +0.004 +- 0.008 |
| Colour correction | -0.014 +- 0.013 |
| Host-galaxy correction | +0.007 +- 0.002 |
| **Bias correction** | **+0.043 +- 0.005** |
| Redshift | -0.001 +- 0.001 |
| **Total** | **+0.036 +- 0.008** |

Bias corrections adjust for faint supernovae being missed and for the assumed intrinsic scatter. The
teams do not differ on what was observed but on that modelling. Foundation, the largest nearby source,
shows it clearly (+0.043 +- 0.007, 117 objects).

**3. But that comparison is not fair to DES.** The distant DES supernovae shared with Pantheon+ were
selected for spectroscopy. In DES's own distances they are 0.078 +- 0.013 mag brighter than other DES
supernovae at the same redshift. DES's corrections are built for its full sample, not this subset. Using
only the shared distant objects raises the DES step from +0.035 to +0.076. So the 0.036 mag
object-by-object offset cannot simply be subtracted from DES.

## What this means
The offset of about 0.04 mag found by arXiv:2408.07175 in the original DES release is still there after
recalibration, and DES's reply (arXiv:2501.06664), that scatter modelling and selection explain it, is
supported by what we see. This is mostly a confirmation of both papers with newer data.

The comparison **does not show that either sample is wrong**, and it cannot detect an error both
share, because both use largely the same nearby observations. Only new, independently calibrated nearby
supernovae can do that (Prediction 3).

## Caveats
- We cannot split the bias term into selection and scatter-model parts without rerunning both
  teams' simulations.
- The shared-subset brightness offset is largest at z < 0.3 (-0.105), which is not obviously what a
  simple faintness limit would do. Spectroscopic selection also depends on host galaxy, and residual
  contamination in the unshared sample may add to it. We have not identified the cause.
- The table uses unweighted means with bootstrap errors.

Code: `scripts/13_sn_compare.py`, `scripts/14_sn_selection.py`.
