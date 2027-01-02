# Is cosmic acceleration directional?

Test of the "tilted observer" claim of Sarkar and collaborators
([2411.10838](https://arxiv.org/abs/2411.10838), [2606.09650](https://arxiv.org/abs/2606.09650)) on Pantheon+ and DES-Dovekie.
Scripts 20 and 21; results in `results/directional*.json`; injection tests in `tests/test_directional.py`.

**Conclusion: the directional signal is real in Pantheon+ but local, and it has the size that ordinary galaxy motions
produce in the standard model. Allowing for it does not remove the all-sky acceleration.**

## Pantheon+
Their model is q0 = q_m + q_d·n exp(-z/S), with redshifts not corrected for galaxy motions. Direction fixed to the CMB dipole, published magnitudes:

| Frame | Dipole, ours | Dipole, paper (C1) | q_m, ours | q_m, paper |
|---|---|---|---|---|
| Heliocentric | 5.6σ | 5.2σ | -0.38 | -0.37 |
| Local Group | 11.0σ | >7σ | -0.47 | -0.41 |
| CMB | 4.8σ | 5.0σ | -0.40 | -0.39 |
| CMB, motions corrected | 1.8σ | not in that table | -0.50 | |

In the heliocentric frame our best q_d and S (-29, 0.010) differ from theirs (-6.3, 0.024).

- **It is local.** In the CMB frame with free direction: 6.1σ for z>0.01, 5.6σ for z>0.02, 2.4σ for z>0.03, 0.3σ for z>0.05.
- **A plain bulk velocity does as well.** 277 km/s towards (l, b) = (309, 11) improves -2lnL by 43 with 3 parameters; the q0 dipole by 47 with 4.
- **The standard model expects it.** Mock ΛCDM skies with the correlated galaxy motions of linear theory give a dipole at least as strong 36% of the time. Without such motions none of 4000 mocks does. (CMB frame, linearised statistic.)
- **The acceleration stays.** With the dipole included, q_m<0 is preferred at 5.4-5.7σ in the three uncorrected frames. Without a Taylor expansion (any Ω_m, Ω_Λ, free velocity dipole) non-accelerating models are disfavoured at 5.6σ, and at 4.2-4.4σ with the correlated motions in the error budget.

## DES
- The DES fields lie 106-133° from the CMB dipole, so DES alone cannot measure a dipole.
- The 1619 DES supernovae at z>0.1, with no nearby sample, disfavour non-accelerating models at 5.1σ. They are far beyond the local flow.
- The full sample shows no significant non-fading magnitude dipole (1.5σ; 0.6σ with motions corrected).
- Its nearby part shows the same flow weakly (2.3σ, CMB frame). Of those 197 supernovae, 191 are also in Pantheon+, so this is not independent.

## Where we differ from the paper
Their q_m≈0 comes from analysis C2, which drops the published sample- and redshift-dependent light-curve corrections; their C1 has q_m of about -0.4, like ours.
In our simplified C2-like rebuild (one population, no corrections) q_m is -0.27 to -0.38, nonzero at 3.3-3.5σ. Restoring the corrections gives 6.4-6.8σ.
So the strength of the evidence does depend on these corrections, but we do not reproduce q_m≈0. Our rebuild lacks their full covariance with systematics, which
would lower our significances, so this point is not settled.

## Limits
- Supernova age corrections, which push q_m positive in 2606.09650, were not tested here; see [`AGE_CORRECTION.md`](AGE_CORRECTION.md).
- All fits with Ω_m and Ω_Λ assume a uniform universe at large distances. The relativistic tilted model has no worked-out distance prediction that we could fit.
- Agreement with ΛCDM motions does not show that the tilted explanation is wrong, only that the dipole does not require it.
- The quasar and radio-galaxy dipole anomaly is separate and untouched by this test.
