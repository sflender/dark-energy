# Does one DESI point decide against timescape?

**Short answer: the point looks sound, and timescape stays disfavoured without it, but only at about 3σ. The 5.7σ headline does depend on it.**
Not peer reviewed. Same ruler-free test as the [draft paper](paper/timescape.pdf) (only D_M/D_H at each redshift). Code: `scripts/43_timescape_key_point.py`.

The point is DESI DR2's combined luminous red galaxy (LRG3) and emission line galaxy (ELG1) bin at z = 0.934. Its D_M/D_H is 1.223 ± 0.019.

## 1. Leaving points out
| Left out | LCDM chi2 | Timescape chi2 | Timescape rejected at |
|---|---|---|---|
| nothing | 6.1 | 45.6 | 5.7σ |
| z = 0.934 | 4.6 | 15.3 | **2.9σ** |
| any other single point | 2.4 to 6.1 | 37.9 to 45.5 | 5.3 to 5.9σ |
| z = 0.934 and 1.321 | 2.8 | 7.3 | 1.9σ |
| z = 0.934 and 0.706 | 4.0 | 9.2 | 2.2σ |

LCDM fits well in every case (at most 1.6σ off with one or two points removed). Using all distances with one constant, free ruler gives the same picture: 5.7σ, and 2.9σ without z = 0.934.
Removing two points chosen for hurting timescape most is not a fair test, but it shows that no single remaining point is decisive.

## 2. Is the point trustworthy?
Nothing we checked marks it as faulty.

- **Not an outlier.** The other five bins predict it to 1.2σ (flat evolving dark energy), 1.3σ (LCDM) and 1.1 to 1.5σ (smooth curves with no cosmology). The bin that sits oddest is z = 0.51, at up to 1.9σ.
  Within timescape the same comparison is 5.9σ off. The point is a little low in every case.
- **Both galaxy types agree.** Using only LRG3 timescape is rejected at 4.2σ, only ELG1 4.7σ. ELG1 is lower than LRG3 by 1.7σ (DESI's own number), and LRG3 alone has a poor fit quality (p = 0.013).
- **It did not move.** It lies 8.6 ± 2.5% below timescape in DR1, and 8.3 ± 1.7% in the data added since (approximate: this assumes the added data are independent of DR1).
- **DESI's own checks** ([2503.14742](https://arxiv.org/abs/2503.14742)) put the systematic error on the ratio at 0.33%. The unified-tracer paper ([2608.27830](https://arxiv.org/abs/2608.27830)) finds no tracer-dependent problem.
- **How wrong must it be?** To bring timescape below 4σ it must rise 3.5%, and below 3σ 6.3%. That is 2.2 and 4 times its error, and 11 and 19 times DESI's systematic error. No shift of this point alone gets timescape below 2.6σ.
- [Chavan & Guha Sarkar](https://arxiv.org/abs/2612.40706) report a 2.0 to 2.8σ (local) dip near z = 1. They measure it relative to z = 0.51, which is itself high, so part of the dip comes from that point.

## 3. New: the test without reconstruction
The draft paper's main gap is reconstruction, a step that sharpens the signal using LCDM growth. DESI also publishes results from before that step (2608.27830, table XII; DR1 [2404.03000](https://arxiv.org/abs/2404.03000), table 15). Errors are larger.

| Data | LCDM | Timescape | Key bin relative to timescape |
|---|---|---|---|
| Reconstructed, unified tracer | 1.0σ | 5.6σ | −8.4 ± 1.6% |
| Nothing reconstructed: DR2 z > 0.8, DR1 below, Lyα | 0.4σ | **2.9σ** | **−7.7 ± 2.5%** |
| The same, finer bins | 0.5σ | 1.9σ | −7.5 ± 3.3% (z = 0.90) |
| The same as row 2, without the key bin | 0.6σ | 1.6σ | |

The offset is the same size before reconstruction, so reconstruction does not create it. The evidence is weaker because the errors are larger. Both versions use the same galaxies, so this is a check and not new evidence.
This closes part of the gap. The other part, assuming LCDM to turn redshifts into distances, remains.

## 4. Evidence without the key bin
- **SDSS galaxies below z = 0.8 plus DESI above z = 1.1** (no key bin, no DESI galaxies below 0.8): LCDM 0.9σ, timescape **2.7σ**. BOSS at z = 0.38 and 0.51 is 9.9 ± 3.4% and 6.4 ± 3.3% below timescape, the same direction as DESI. The two share some errors.
  eBOSS at z = 0.70 does *not* show it (−0.9 ± 3.8%).
- This is not independent of DESI's own 2.9σ: both use the DESI points above z = 1.1, and the two surveys share sky. Do not multiply them.
- **No other survey measures this ratio well near z = 0.93.** eBOSS emission line galaxies at z = 0.845 give 1.02 ± 0.14, too weak to help.

## 5. Simulations (100,000 per model)
| | If LCDM is true | If timescape is true |
|---|---|---|
| Full chi2 for timescape at least 45.6 | 64% | 0 of 100,000 |
| Without the key bin, chi2 at least 15.3 | 94% | 0.34% |
| Without the key bin, LCDM fits better by at least 10.7 (observed) | 94% | 0.033% (3.6σ) |
| Key bin is the one that matters most | 70% | 19% |

- One bin carrying most of the weight is expected: it is the most precise one.
- Without it, LCDM would typically give 4.4σ against timescape. We see 2.9σ, in the lowest 6%. Losing this large a share from one point happens in 4% of LCDM skies. So the key bin probably scattered low by chance, and the other bins are a little kinder to timescape than expected. This is mild, not alarming.

## 6. What could still save timescape
- **Assumed geometry.** DESI converts redshifts to distances with LCDM. Its tests cover distortions up to about 3%; at z = 0.934 timescape differs from that geometry by 6.6%. Our own simulation finds at most 0.2% error, without reconstruction or timescape growth.
  Without the key bin, a shared error of 1.5% in all bins already makes timescape acceptable (p > 0.05). With it, 5.5% is needed. Only redoing the analysis of the galaxy maps with timescape geometry settles this. It cannot be done from published distances.
- **Growth of structure in timescape** has no full theory, so its effect on the BAO shape cannot be tested.
- **Two or more flawed bins.**

## What can fairly be said
"Timescape is disfavoured at 5.7σ if DESI's z = 0.934 bin is right, and we found no reason to doubt it. If that bin is ignored, about 3σ remains." This says nothing about other theories without dark energy.

We searched for a published test of timescape against DESI BAO (web search, 2027-01-02) and still found none. Related: [DES 2024](https://arxiv.org/abs/2406.05048) with SDSS BAO.
[Ó Colgáin et al.](https://arxiv.org/abs/2504.04417) had already noted ELG1 as a mild outlier (1.8σ, in LCDM matter density).

The leave-one-out table in section 1 was reproduced with separately written code. The other sections were not.
