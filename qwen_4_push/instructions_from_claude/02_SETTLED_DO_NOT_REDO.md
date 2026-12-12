# Settled: do not redo without a genuinely new ingredient

## Failed or ruled out (2026-12-10 / 12-11)

| idea | lane | why it failed |
|---|---|---|
| Velocity-keyed stiffness S(Delta_u) | STV1 | Lean `no_velocity_key`: the clock is held in wells, so Delta_u ~ 0 there; SPARC discs are slower than forest gas |
| Pre-feedback baryon charge law | FXG11 A3 | the boost rises with mass while the demand falls; SPARC is boosted most; the budget is broken |
| Tidal-shear and formation-epoch keys for G10c | FXG10 A1 | the tide bound is ~200x too small; (A) gives no epoch dependence |
| Two-halo, miscentring, Sigma_crit, boost, m for G13a | FXG13 A6 | the data are above the model, so every correction widens the gap |
| Vlasov / transient / carrier fluid for G13a | FXG13 A4/A5 | falls short |
| Gated core cold component | CCC1 | a new assumption; fails SLACS and G-OUT-all |
| Velocity, density, potential and time stiffness keys | OSP2, PJ1, STV1, ... | about 25 one-stiffness lanes failed |
| DeepSeek's G13a "flip" (1.81) | VG13, Astra | the hollow-shell mass formula gives 8/7 where the true value is 1 |
| Mirror clock P18M as is | HCK1 A4/A5 | ill-posed wherever Q < 1 |
| Box exhaustion of the bare S2b energy | SOB1 A5 | the energy is unbounded below |
| Galaxy weighted Hardy on R^3 | ELV1 A4 | Lean no-go (far-field capacity zero) |
| Neon's ∫\|grad u\|^3 space for S2b | SOB1 A7 | form B is quadratic at high gradient, not cubic |
| An aether vector for S12d | not run | a new field; it would be a new postulate |

## Proved (cite; do not re-prove)
- S18-chart: Hilbert's variation PROVED in Lean (HIL1.hilbert_variation), so Carroll (4.66) is matched, not cited. It covers the black-hole branch through the horizon (BHS1 A9, BHW1) on the smooth class, with VarOK repaired (BHS1 A11).
- S2b: uniqueness on R^3 (SOB1 A6); weak local existence modulo Poincare–Wirtinger (SOB1 A9).
- S14b: the results listed under B3 of 01_OPEN_QUESTIONS.md.
- Slip: c = 0 at first order from the radial equation (SLP1; Astra Radial.lean).
- SRA1: the exact static density of (A); P eliminated by its own equation, giving the law's h(u) = u - ln(1 + u).

## Published (v2, 2026-12-11)
- Spine: 10.5281/zenodo.25110474
- Full chain: 10.5281/zenodo.25110479
- Black hole: 10.5281/zenodo.25110485

## Strong-lens fact for quoting
On the 70 SLACS lenses of Auger et al. 2009, form B gives f_DM(<R_E) = 25% (canonical) / 28% (alt) with Chabrier stars, against 60% from the lens data. With Salpeter stars it gives 18% / 20% against 31%. Chabrier is short by about 4 sigma; Salpeter matches, just (SLX1, 5d342945ed).
