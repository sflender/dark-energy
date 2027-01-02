# Is dark energy really evolving? Stress tests of the DESI DR2 signal

Step 1 of a longer plan: establish how much of the preference for evolving dark
energy (w0-wa, "CPL") over a cosmological constant (LCDM) survives its two
weakest links, before spending effort on theory.

## Results

Preference for evolving dark energy, DESI DR2 BAO + CMB + the named supernovae.
Full CMB: Planck 2018 plik-lite TTTEEE, low-l TT bins, tau prior, ACT DR6 + Planck lensing.

| Supernovae | Published | Baseline | Free low-z SN step | tau free | Both free |
|---|---|---|---|---|---|
| none | 3.1 | 2.8 | n/a | 1.5 | n/a |
| Pantheon+ | 2.8 | 2.7 | 2.6 | 2.0 | 1.6 |
| Union3 | 3.8 | 3.7 | 2.8 | 2.9 | 1.8 |
| DES-SN5YR (superseded) | 4.2 | 4.1 | 2.3 | 3.6 | 1.0 |
| DES-Dovekie | 3.2 | 3.2 | 1.9 | 2.5 | 0.4 |

All in Gaussian sigma from delta chi2 with 2 extra parameters. Published: DESI DR2
(arXiv:2503.14738, table 6) and DES-Dovekie (arXiv:2511.07517).

**Low-z step.** With LCDM, DES-Dovekie wants its external low-z supernovae shifted by
+0.036 +- 0.012 mag relative to DES, and Pantheon+ wants +0.014 +- 0.011: same direction,
smaller. See [`SUPERNOVAE.md`](SUPERNOVAE.md) for where the difference comes from.
(Step sizes, and the prior-width scan in `results/offset.json`, use the compressed CMB.)

**Simulated universes** (2000 per hypothesis, compressed CMB, DES-Dovekie). Fraction
landing near the observed pair (signal strength, signal strength with a free step):

| Truth | Fraction |
|---|---|
| LCDM, no calibration error | 0.2% |
| LCDM + 0.036 mag low-z step | 11.6% |
| Evolving dark energy | 12.8% |

Pure chance is a poor explanation. A calibration step and evolving dark energy are
equally good, so this pattern cannot tell them apart.

**Optical depth.** Without the large-angle polarisation prior, LCDM prefers tau ~ 0.09
(Planck: 0.054 +- 0.007) and the SN-free signal falls to 1.5 sigma.

## Correction, 2027-01-01
The first version flagged the 203 DES supernovae inside Pantheon+ as low-z. It therefore reported
a Pantheon+ step of -0.009 +- 0.009, a signal that *strengthened* to 3.3 sigma with a free step, and
a disagreement between the samples. All three were wrong. Corrected above; a regression test was
added. Only Pantheon+ results with a free step were affected.

## Is the acceleration directional?
[`DIRECTIONAL.md`](DIRECTIONAL.md): is the acceleration only in one direction (Sarkar)? The dipole is local and expected; the acceleration stays.

## Does supernova ageing remove the acceleration?
[`AGE_CORRECTION.md`](AGE_CORRECTION.md): at the full proposed size it removes the supernova evidence for acceleration today, but not the need for dark energy.

[`HOST_AGE.md`](HOST_AGE.md): do DES supernovae in older galaxies come out brighter? Weakly, at about a third of the proposed size, with an uncertain age scale.

[`MEASURED_AGES.md`](MEASURED_AGES.md): the published host ages behind the claim, redone with Pantheon+. No significant trend after the standard corrections.

## Follow-up checks
[`EVOLVING_DRIVERS.md`](EVOLVING_DRIVERS.md): the hint of changing dark energy leans on one DESI bin and, for DES, on nearby supernovae. Neither is shown to be wrong.

[`TIMESCAPE_KEY_POINT.md`](TIMESCAPE_KEY_POINT.md): the DESI point that hurts timescape most looks sound. Timescape is disfavoured at 5.7σ with it and 2.9σ without it.

## Is the quasar sky too lopsided?

[`QUASAR_DIPOLE.md`](QUASAR_DIPOLE.md): we reproduce the excess at about 4σ, but it depends on sample selection and the average quasar colour varies across the sky. Open anomaly.

[`RADIO_DIPOLE.md`](RADIO_DIPOLE.md): radio galaxies from independent telescopes show an excess too, at about 3σ.

[`LOCAL_SOURCES.md`](LOCAL_SOURCES.md): removing known nearby galaxies takes away about a fifth to a quarter of that excess.

[`REST_FRAME.md`](REST_FRAME.md): supernovae do not share the extra motion that the quasar and radio counts would need, so motion is probably not the cause.

[`DESI_QUASARS.md`](DESI_QUASARS.md): hunting for the cause. Part of the quasar excess looks like a colour-calibration drift, the rest is unexplained. DESI DR1 cannot settle it.

[`GAIA_QUASARS.md`](GAIA_QUASARS.md): quasars chosen by Gaia alone, without WISE, show no excess along the CMB direction once dust is calibrated. This points to the WISE sample, not to motion.

[`REDSHIFT_DIPOLE_METHOD.md`](REDSHIFT_DIPOLE_METHOD.md): a published way to measure our speed from quasar redshifts does not respond to planted speeds when the steps follow the real sky.

## Draft paper
[`paper/timescape.pdf`](paper/timescape.pdf): a ruler-free test of timescape with DESI. Draft, not peer reviewed.

## The size of the cosmological constant
See [`COSMOLOGICAL_CONSTANT.md`](COSMOLOGICAL_CONSTANT.md).

## Registered predictions
[`predictions/PREDICTIONS.md`](predictions/PREDICTIONS.md) fixes, ahead of DESI's next release, what each
explanation predicts and the rules for rejecting it.

## Could there be no dark energy at all?
See [`NO_DARK_ENERGY.md`](NO_DARK_ENERGY.md): simple matter-only models fail on BAO and on supernovae
separately. Timescape fits supernovae but is rejected by DESI at about 6 sigma in a test where the
BAO ruler cancels; the effect of DESI's assumed geometry is about 30 times too small to rescue it.

## Not new
The low-z offset was raised in arXiv:2408.07175 and disputed by DES in arXiv:2501.06664.
The tau dependence is in arXiv:2504.16932 and arXiv:2504.21813. This is an independent
reproduction that frees both together across samples; no claim of priority is made.

## Caveats
- Freeing a parameter always costs significance. It shows what the signal *relies on*,
  not that the SN calibration or Planck polarisation is wrong.
- A 0.036 mag step is large relative to quoted calibration errors, and the SN covariances
  already include calibration systematics. tau ~ 0.09 is in strong tension with Planck.
- Union3 is public only in bins, so its "step" is the two bins at z <= 0.1: a cruder test.
- Low-l EE is a Gaussian tau prior; lensing uses the CMB-marginalised covariance; Planck is
  plik-lite rather than DESI's baseline CamSpec. No SPT or ACT primary CMB.
- Simulations use the compressed CMB, and each truth sits at its own best fit to these data.
  Two hypotheses fitting equally well is not the same as equal probability.
- Significances are profile-likelihood. Bayesian evidence is generally less favourable.

## Reproduce
    pip install -r requirements.txt
    export DE_DATA=...       # holds clones of CobayaSampler/sn_data and bao_data
    export PLANCK_LITE=...   # clone of heatherprince/planck-lite-py
    export ACT_LENS=.../v1.2/  # ACT_dr6_likelihood_v1.2.tgz from NASA LAMBDA
    export PYTHONPATH=.:scripts OPENBLAS_NUM_THREADS=1
    python -m pytest tests
    python scripts/01_offset.py
    python scripts/02_mocks.py 2000
    python scripts/03_fullcmb.py
    python scripts/04_cmb_variants.py
    python scripts/05_predict.py      # rewrites registered inputs: do not commit changes
    python scripts/06_forecast.py
    python scripts/07_sn_step.py
    python scripts/08_no_dark_energy.py
    python scripts/09_no_de_robustness.py
    python scripts/10_ap_only.py
    python scripts/11_geometry_bias.py
    python scripts/12_ap_sdss.py
    export DES_SN=...        # clone of des-science/DES-SN5YR (commit c9a4fca)
    python scripts/13_sn_compare.py
    python scripts/14_sn_selection.py
    python scripts/15_vacuum_energy.py
    python scripts/16_boss_crosscheck.py
    python scripts/17_paper_checks.py
    python scripts/18_paper_figure.py
    python scripts/19_updated_data.py
    python scripts/20_directional.py
    python scripts/21_directional_checks.py
    python scripts/22_age_correction.py
    python scripts/23_host_age.py
    python scripts/24_measured_ages.py
    python scripts/25_quasar_dipole.py      # needs healpy; DIPOLE_DATA: zenodo 4448512 in catwise/, 8060755 in quaia/
    python scripts/26_dipole_colour.py
    python scripts/27_radio_dipole.py
    python scripts/28_local_sources.py
    python scripts/29_rest_frame.py
    python scripts/30_desi_redshift_dipole.py   # DIPOLE_DATA/desi: DESI DR1 LSS v1.5 QSO files
    python scripts/31_quaia_tomography.py
    python scripts/32_slices.py
    python scripts/33_clean_sample.py
    python scripts/34_dust_split.py
    python scripts/35_desi_counts.py
    python scripts/36_catwise_spectra.py
    python scripts/37_bright_stars.py           # DIPOLE_DATA/stars: Gaia counts, see the script
    python scripts/38_colour_drift.py
    python scripts/39_tomographic_2024.py      # needs a C compiler; data and code listed in the script
    python scripts/40_tomographic_data.py
    python scripts/41_evolving_drivers.py
    python scripts/43_timescape_key_point.py
    python scripts/45_gaia_quasars.py           # DIPOLE_DATA/gaia: made from the public Gaia DR4 archive by scripts/get_gaia.sh
    python scripts/46_gaia_dust.py

Data commits used: sn_data 61d9643, bao_data bb0c1c9, planck-lite-py 2c0d0f6.
Third-party data are not redistributed here.
