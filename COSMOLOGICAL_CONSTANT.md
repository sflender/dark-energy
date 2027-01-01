# Why is the cosmological constant so small?

First step: say exactly what the "120 orders of magnitude" is, then test proposed answers against
fixed questions. Numbers: `scripts/15_vacuum_energy.py`. Nothing here is a new solution.

## 1. What the mismatch really is
Observed dark energy: 2.6e-47 GeV^4, or (2.3 meV)^4.

| Estimate | Times observed |
|---|---|
| Sum all quantum fluctuations up to the Planck scale | 10^118 to 10^123 |
| Same, up to energies already tested (10 TeV) | 10^60 |
| Lorentz-respecting calculation, known particles | 10^53 to 10^54 |
| Shift when the Higgs field switched on | 10^55 |
| Shift when quarks became confined | 10^44 |
| The electron alone | 10^33 |
| One 50 meV neutrino | 10^3 |

- **"120" is a cutoff artefact.** It assumes physics is unchanged to the Planck scale and uses a cutoff that
  breaks relativity. Done properly (arXiv:1105.6296, 1205.3365) it is about 55 orders.
- **It is not a failed prediction.** Theory allows a free constant that can be set to cancel these terms. The
  problem is that it must cancel them to some 55 digits, and be reset every time a heavier particle
  or a further quantum correction is included ("radiative instability").
- **The electron alone is enough.** No unknown high-energy physics is needed to have the problem.
- **Cancelling today is not enough.** The vacuum energy changed by 10^55 and 10^44 times today's value during
  the early universe's phase transitions, yet ends up tiny afterwards.

## 2. What an answer must do
1. Cancel contributions from known particles, at every order.
2. Survive phase transitions.
3. Survive gravity's own quantum corrections.
4. Evade Weinberg's no-go theorem: a field that locally adjusts itself to cancel vacuum energy needs
   fine-tuning of its own.
5. Explain the observed value, not only "small".
6. Predict something testable.

## 3. First-pass map
| Idea | 1 Particles | 2 Transitions | 3 Gravity loops | 4 No-go | 5 Value | 6 Test |
|---|---|---|---|---|---|---|
| Supersymmetry | only if unbroken; about 10^60 left | no | no | n/a | no | not seen at LHC |
| Unimodular gravity | yes, as a source | shift becomes a new constant | debated | sidesteps | no, free constant | none distinctive |
| Sequestering (1309.6562) | yes, all orders | yes, small | later version (1606.04958) | global, not local | no | original: universe ends in collapse |
| 5D lapse (2604.08659, 2608.12460) | yes | claimed similar to sequestering | open | global | no; leftover Casimir terms | open |
| Continuous-spin gravity (2612.23161) | one loop only | open | open | open | no | possibly, via its spin scale |
| Many vacua + selection (hep-th/0004134) | does not cancel; selects | yes | yes | sidesteps | rough range | very hard |
| Holographic limit (hep-th/9803132) | limits the cutoff | open | open | sidesteps | right order | simplest version has the wrong w (hep-th/0403052) |
| Evolving field (quintessence) | no | no | no | no | no, put in by hand | yes, w(z) |

What the map shows:
- **No idea passes everything.** Those that cancel vacuum energy best do not predict the leftover value. Those
  that address the value do not cancel anything.
- **Evolving dark energy would not solve this.** It adds a requirement: a field lighter than 1.5e-33 eV, when
  even the electron's gravitational-strength effect on such a mass is about 1e-17 eV.
- **Galaxies limit the value.** Weinberg's argument, that a much larger constant would stop galaxies
  forming, allows very roughly 10 to 200 times the observed value. That is the nearest thing to an explanation
  of the size, but it needs many universes with different values.

## 4. What to do next
Check the two newest cancellation claims, since they are least examined: does continuous-spin gravity
still cancel at two loops, and through a phase transition?

## Caveats
Table entries are our reading of abstracts and reviews (arXiv:1502.05296, 1309.4133), not full
derivations, and several are disputed among experts. The Higgs and QCD shifts are tree-level or order-of-magnitude.
The galaxy bound uses an approximate fluctuation amplitude.
