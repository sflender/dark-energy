# Does supernova ageing remove the acceleration?

[Son et al. 2025](https://arxiv.org/abs/2510.13121) propose that distant supernovae come from younger stars and are therefore fainter after
standardisation, by 0.030 mag per Gyr. [Sah, Rameez & Sarkar 2026](https://arxiv.org/abs/2606.09650) apply this to argue that expansion is not accelerating.
Script 22; results in `results/age_correction.json`. The correction curve is traced from Son et al. fig. 2 (vector data).
A is its size: 1 as proposed, 0 for the standard analysis. At A = 1 supernovae at z=1 are made 0.16 mag brighter.

**Conclusion: at full size the correction removes the supernova evidence that expansion is accelerating today. It does not remove
dark energy: no model we tried without it fits, and the corrected data need a dark energy that changes with time.**

## Check
With DESI BAO and the compressed CMB we get q0 = +0.060 (Pantheon+) and +0.174 (DES-SN5YR) for the corrected data; published: 0.065 ± 0.060 and 0.178 ± 0.061.

## Supernovae alone: preference for acceleration today (any Ω_m, Ω_Λ)
| Data | A=0 | A=0.36 | A=1 | A where it drops below 2σ |
|---|---|---|---|---|
| Pantheon+, CMB frame, velocity dipole free | 6.2σ | 4.2σ | 0.8σ | 0.79 |
| Pantheon+, motions corrected | 7.0σ | 5.0σ | 1.6σ | 0.93 |
| DES-Dovekie, full | 5.8σ | 4.0σ | 1.0σ | 0.78 |
| DES supernovae only, z>0.1 | 5.1σ | 4.3σ | 2.9σ | 1.42 |

A = 0.36 keeps the 0.030 mag/Gyr but uses the 1.9 Gyr age change of [Wiseman et al. 2026](https://arxiv.org/abs/2601.13785). Their slope after standard
corrections (0.007 mag/Gyr, consistent with zero) would make it about 0.08.
With the Taylor expansion and fading dipole of Sarkar's group, q_m goes from -0.48 to -0.12 (CMB frame) and the acceleration from 5.7σ to 1.4σ. They find a
positive q_m in their C2 analysis. The dipole does not change (6.1σ).

## Dark energy after the correction (A = 1)
χ² for supernovae + DESI BAO, free ruler and magnitude, no CMB:

| Model | Pantheon+ | DES-Dovekie |
|---|---|---|
| Free expansion history (6 bins) | 53 | 40 |
| ΛCDM | 145 | 147 |
| Timescape | 116 | 105 |
| Constant expansion rate | 241 | 228 |
| Matter and curvature only | 282 | 265 |
| Flat, matter only | 1805 | 1911 |

With the CMB, w0wa dark energy fits the corrected data as well as the uncorrected (59.9 against 60.4; 43.5 against 45.0), with w0 = -0.45, wa = -1.55
(Pantheon+) and -0.40, -1.73 (DES-Dovekie).

## Did it ever accelerate?
We compared a free deceleration history with one where expansion never accelerates (q ≥ 0 everywhere; flat, no CMB, 6 bins).
This is a broader question than today's q0.

| Data | Δχ² | Simulations of the best never-accelerating history that reach it |
|---|---|---|
| DESI BAO only (no supernovae) | 16.0 | 0 of 300 |
| Pantheon+, A=1 | 15.2 | 1 of 200 |
| DES-Dovekie, A=1 | 10.4 | 3 of 200 |
| Pantheon+ + BAO, A=1 | 20.5 | 0 of 200 |
| DES-Dovekie + BAO, A=1 | 20.9 | 0 of 200 |

So past acceleration is still preferred, at very roughly 3σ. This is a hint and not a detection: without the z=0.934 DESI bin BAO alone drops to 4.3, and
with free curvature corrected DES supernovae alone give 0.5. Without the correction the supernova values are 117 and 135.

## Is the correction right?
Its physical basis is tested separately in [`HOST_AGE.md`](HOST_AGE.md). Its size in combination with DESI and the CMB depends on the assumed model:
- w0wa: A = 0.56 ± 0.43 (Pantheon+), 0.63 ± 0.40 (DES-Dovekie). Neither 0 nor 1 is excluded.
- ΛCDM: A = -0.22 ± 0.12 and -0.24 ± 0.11. This excludes A = 1 only if ΛCDM is assumed, so it is no argument against someone who doubts ΛCDM.

Wiseman et al. argue that the host-mass correction already absorbs the effect and that the age change is overestimated.

## Limits
The correction depends on redshift only, as in both papers, not on each supernova's own host. The uncertainty of its shape and slope (±0.004) is not propagated.
All fits assume a universe that is uniform on large scales.
