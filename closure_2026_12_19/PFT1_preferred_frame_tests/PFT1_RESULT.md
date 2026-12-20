# PFT1 result: preferred-frame tests of the CONE1 khronon window

**Word: PFT1-FRAME-SURVIVES** (5/5 checks; dipole radiation NOT EVALUABLE; Cherenkov and string theory not addressed).

Criteria: `FROZEN_CRITERIA.md` (66655efcbe) and `CHARTER_ADDENDUM_A1.md` (7d7746cced), both committed alone before any
script or number. Script `pft1_frame.py` (9dbfa9578e, committed before the graded run); graded output `pft1_frame.out`,
`pft1_results.json` (exit 0, 225 s). Frozen v3s κ = 1/2 FITTED. Law, a0 and κ untouched; no gate word moves; footings
computed separately and never pooled.

## What was asked

Carl's frozen theory has a preferred frame (khronon + P). CONE1 found its healthy subluminal window, with candidate
β = 1e-3, η = 1.25 γ_L, γ_F = γ_L, μ_K = 0, L★ = 24 pc, and noted that its PPN and BBN bounds were never checked. PFT1
checks them, along with the gravitational-wave speed and binary-pulsar radiation. This is link 2 of the no-go chain: if
the frame had died, CNG1 and CNG2 would apply to whatever realisation was left.

## Checks

| Check | Result | Number | Bound |
|---|---|---|---|
| C0 calibration (P-free khronometric vs BPS 1007.3503 eqs. 87–91) | PASS | U k²/m = 1 (G normalisation); transverse coefficient −4 (GR); α1 = −4α exact; α2 and G_cos/G_N within 1.7e-4 of eq. (91); reference constant over λ' to 1e-251 | 10 max(α, λ') |
| O1 PPN α1, α2 at 1 AU (both backgrounds, θ grid, both footings) | PASS | max abs(α1) = 6.5e-13; max abs(α2) = 2.0e-14; abs(γ − 1) ≤ 1.7e-18 | weak 1e-4 / 1e-7; strong α̂1 in [−3.5e-5, 3.3e-5], abs(α̂2) < 0.8e-9 |
| O2 G_cos/G_N | PASS | G_cos/G = 2/(2 + 3β) = 0.998502; max abs(G_cos/G_N − 1) = 1.5e-3 | ≤ 1/8 (BBN) |
| O3 tensor speed at 100 Hz | PASS | worst c_T − 1 = 2.6e-35 (1 AU background); 4e-150 cosmological (numerical floor) | −3e-15 ≤ c_T − 1 ≤ 7e-16 |
| O4 non-tensor radiation, double pulsar, weak field | PASS | max fraction 7.5e-14 of the quadrupole power | < 1.3e-4 |

Backgrounds: (a) the record's Solar-System convention (C5/CONE1: P̄ from the Galactic external field x_e = 2.60 canonical /
2.154 alt, local lapse gradient GM/r²); (b) local saturation u0 = a0 y/(1 + y). (c), with P̄ from (a) and no lapse
gradient, is information only and gives the same numbers as (a) to the printed digits.

## How the effects scale (information)

The preferred-frame effects come from the P field's mixing with the lapse. They act like a scale-dependent khronometric
α, so they are not of exact PPN 1/r form. They grow with distance roughly as r²:

- record background (a): α1 ≈ −6.5e-13 at 1 AU, −3.2e-17 at 1e9 m, flattening to ~−3e-18 at 1e4 m;
- local saturation (b) along the y grid: α1 = −4.1e-8 and α2 = 1.3e-9 at y = 1e3 (r = 3.8e13 m ≈ 250 AU, canonical);
  α1 = −2.4e-11 at y = 1e6 (8 AU); below 1e-16 inside 1e9 m.

The weak-field bounds would be reached only around 2,000 AU (α2 = 1e-7), where no PPN test exists and the linear,
screened analysis is near its edge. At the pulsar scales where the strong-field bounds live (orbits ~1e9 m, neutron
stars ~1e4 m), α1 and α2 are 1e-17 or smaller. The α2 point at 250 AU (1.3e-9) exceeds the strong-field number 0.8e-9,
but that bound applies to pulsar systems, not to 250 AU. This is reported, not graded.

## Mutations (each writes `_MUTATE_` outputs, exit 1)

| Mutation | Registered bite | Outcome |
|---|---|---|
| M1 add α a_ia^i, α = 1e-2 (P kept) | O1 | FAILS as registered: α1 = −0.04, α2 = 0.045 (O4 also fails: fraction 0.54) |
| M2 tensor ξ = 1 − 1e-12 | O3 | FAILS as registered: c_T − 1 = −5.0e-13 |
| M3 β = 10 | O2 | FAILS as registered: G_cos/G_N − 1 = −0.94 |

The mutation runs print words from the O5 scan. M2 and M3 print CANDIDATE-EXCLUDED-WINDOW-SURVIVES because O5 rescans
only O1 and O2 over (β, η). This limitation of O5 does not touch the graded run, where O5 is not reached.

## Lean

`PreferredFrame.lean` has 6 theorems: α1 vanishes at α = 2β; α1 = −4α at β = 0; abs(G_cos/G_N − 1) ≤ 3λ'/2 at
α = β = 0; the candidate meets the BBN bound; c_T = 1 at ξ = 1; and the conditional word. Build exit 0, standard axioms
only (`PreferredFrame_axioms.out`). The false twin `PreferredFrame_MUTATE.lean` fails on exactly its three false claims,
exit 1.

**Correction to the charter's Lean item (a):** the charter asked for abs(α1) ≤ 4abs(α)/(1 − abs(β_kh)). That is false
when β_kh ≠ 0: α = 0, β_kh = 0.1 gives 0.89. The certificate proves the two true statements the lane uses instead.

## What this does and does not say

- The preferred frame of Carl's frozen theory passes every preferred-frame bound tested, by 8 or more orders of
  magnitude at the graded scale. Link 2 of the string no-go chain does not close: CNG1 and CNG2 cannot be applied by
  killing the frame.
- Dipole radiation needs neutron-star sensitivities, which were not computed: NOT EVALUABLE.
- Strong-field bounds were transferred with zero sensitivities (charter caveat).
- Linear order in GM and O(v²) only. The y ~ 1 transition region is outside the PPN regime and not tested.
- Gravitational Cherenkov radiation (CHER1, CUT1) remains the open threat to the subluminal window. PFT1 does not
  address it.
- Nothing here is for or against string theory.

## Disclosures

1. Pre-run smoke tests were run on the P-free system only; no candidate number was computed before the script commit.
   C0 passed. The radiation solver first missed the doubly degenerate tensor roots, for two reasons: row-max scaling
   normalised away the decoupled tensor rows, and the null threshold sat below the ~1e-150 accuracy of double roots. It
   was fixed by scaling with term magnitudes and a 1e-100 null threshold. Both are in the script's commit message.
2. Addendum A1 corrected two charter items before any number: y at 1 AU is about 6e7, not 5e10; and C0's tolerance was
   changed to leading-order agreement, because BPS eq. (91) is a leading-order formula.
3. The α̂2 bound (1.6e-9) was halved to 0.8e-9 for an unchecked convention factor. This is conservative.
4. The O3 log line is printed cumulatively per footing, so lines repeat. This is cosmetic.

## References (checked)

Blas, Pujolàs, Sibiryakov, arXiv:1007.3503 (JHEP 04 (2011) 018), Sec. 5.4 eqs. (85)–(91); Yagi, Blas, Barausse, Yunes,
arXiv:1311.7144 (BBN 1/8 after eq. 28; solar-system α1 1e-4, α2 1e-7); Shao & Wex, arXiv:1209.4503; Shao et al.,
arXiv:1307.2552; LIGO/Virgo/Fermi/INTEGRAL, arXiv:1710.05834; Kramer et al., arXiv:2112.06795; Freire et al.,
arXiv:1205.1450.
