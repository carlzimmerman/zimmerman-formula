# SPC2 — result: **SPC2-FRONTS-CONFIRMED**

Pre-registered re-test of SPC1's causality check S2. SPC1's word, SPC1-BRANCH-OPEN, rested on a reading of S2 chosen
after its graded numbers were seen. Here the reading was frozen before any number:
- charter d6776bc34c;
- addendum A1 2955f19a70;
- addendum A2 0eb58ef792;
- scripts and Lean ee9fe74f30.

Every front speed of the khronon + P equations was determined two independent ways:
- **F1**, the exact principal symbol: the leading coefficient in k of det M(ck, k), with exact rational backgrounds. It
  uses no finite k and no mode solver.
- **F2**, the large-k limit of the phase speeds, from SPC1's own mode ladder at kL★ = 1e12 to 1e24, with the frozen
  convergence rule.

The candidate is β = 1e-3, η = 0.99 γ_L, γ_F = γ_L, μ_K = 0, L★ = 24 pc. The grid is SPC1's 168 points: 2 footings ×
12 backgrounds, including the cosmic ray's own field y = 1e8, × 7 angles.

Information only. No gate word moves. Frozen v3s κ = 1/2 stays FITTED. Footings are never pooled. Nothing here is for
or against string theory.

## Graded checks

| Check | Result | Value |
|---|---|---|
| P0 control (canonical, y = 0, θ = 0) | PASS | F1 vs CONE1 closed form 2.4e-99, F2 vs closed form 3.7e-39 (bound 1e-12) |
| P1 hyperbolicity (F1) | PASS | 168/168 points: principal symbol well formed (degree 20 in k, 5 in c²), five real, finite, positive c² |
| P2 F1 = F2 | PASS | 168/168 converged, 0 UNRESOLVED, worst relative difference 2.0e-32 (bound 1e-10); largest F2 last-step change 2.0e-26 |

**What this settles.** Every characteristic speed is finite and real at every point of SPC1's grid, including the cosmic
ray's field. The two independent methods agree to 32 digits there. S2 therefore holds on a pre-registered rule.
SPC1-BRANCH-OPEN can now be quoted without the post-hoc caveat on S2. Its other conditions are unchanged: the z = 3
completion works only for Λ_HL ≲ 2.6 eV (SPC1 S4), and SPC1's window and exclusions stand as recorded.

Why SPC1's frozen recipe failed at y = 1e8, which mutation M2 reproduces below: kL★ = 1e5 and 1e6 are not yet
asymptotic in that background. The front itself is unchanged there.

## Reports

**P5, F1 vs CONE1's closed form** {γ_L Δ/η, γ_F/η, γ_F/η, 1, 1}. The largest relative difference per background
grows smoothly from 2.4e-99 at y = 0 to 8.6e-16 at y = 1e8. The closed form is exact at y = 0. Elsewhere the background
moves the principal symbol by less than 1e-15.

**P3 window** (2 footings × y ∈ {0, 999, 1e8} × 3 angles, at each η of SPC1's scan):

| η/γ_L | 1 − 1e-12 | 1 − 1e-6 | 1 − 1e-3 | 0.99 | 0.9 | 0.8 | 0.5 | 0.25 | 0.1 |
|---|---|---|---|---|---|---|---|---|---|
| P1 = P2 pass | 18/18 | 18/18 | 18/18 | 18/18 | 18/18 | 18/18 | 12/18 | 18/18 | 12/18 |

- The worst F1/F2 difference is 2.0e-32 wherever both were computed.
- The 12 shortfalls are all at y = 0: η/γ_L = 0.5 and 0.1, both footings, all three angles. There, F1's numeric root
  finder (mpmath `polyroots`, dps 300) raised NoConvergence.
- The post-run information script `spc2_p3_exact_info.py` factors the same exact principal symbol square-free. At every
  one of those points the roots are:
  - X = 1 with multiplicity 2 (the tensors);
  - X = γ/η with multiplicity 3 (scalar = vector at zero field: X = 2 at η/γ_L = 0.5, X = 10 at 0.1).
- So all five roots are real and positive, and the shortfall is the root finder failing on an exact repeated root, not a
  failure of hyperbolicity. η/γ_L = 0.99 has the same triple root, which polyroots happened to resolve.
- As frozen, the P3 table reads 12/18 at those two η. It is a report only and changes no word.

**P4 O3, information.** At η/γ_L ≥ 0.999, with SPC1's tensor identification (|ω/k − 1| < 1e-15):
- the tensors satisfy |c_T − 1| ≤ 1.7e-20;
- at all 54 points a non-tensor (vector) mode lies within 1e-3 of the light cone (1.5e-12 at η/γ_L = 1 − 1e-12).

So PFT1's O3 selector, which takes modes inside a 1e-3 window as tensors, picks up the vector there. Read with the
correct tensor, these points would pass O3. SPC1's recorded window is not changed. A re-registration of PFT1's selector
would be needed for that.

**P4 η/γ_L = 0.8, information.** SPC1's one UNRESOLVED strength (alt footing, y = 1, θ = 0, kL★ = 2.4e-9) is
not resolved here either. C5's root finder did not converge at dps 1600 or dps 3200, even with CHER1 A3's k(1 + 1e-6)
nudge. η/γ_L = 0.8 stays excluded from the window by an UNRESOLVED strength.

## Mutations (each bit as registered; exit 1)

| Mutation | Registered bite | Result |
|---|---|---|
| M1 η → −η | P1 fails | 168 of 168 points fail P1 |
| M2 SPC1's kL★ = 1e5/1e6 recipe in place of F2 | P2 fails | 12 of 168 points fail, all at y = 1e8; F1 vs recipe 5.4e-4 to 8.0e-3, against the 1e-10 band |
| M3 η halved in F1 only | P2 fails | 168 of 168 points fail, worst relative 1.0 |

## Lean

`SuperluminalFronts.lean` proves three theorems; the build exits 0 and uses standard axioms only (`propext`,
`Classical.choice`, `Quot.sound`):
- **front_limit:** a 1/k² approach gives the limit beyond k = √(A/ε) + 1.
- **roots_real_positive:** a quadratic with b > 0, c₀ > 0 and b² ≥ 4c₀ has both roots real and positive.
- **agree_chain:** two δ-agreements give a 2δ-agreement.

The false twin `SuperluminalFronts_MUTATE.lean` makes three false claims and fails with exactly 3 errors, exit 1.

## Disclosures

- **Known before chartering.** SPC1's information script had already seen agreement with the closed form at 27 sampled
  points, so a pass was expected. What is new here: the frozen rule, the full grid, and an independent method (the exact
  principal symbol).
- **Smoke test.** A scratch test of three points before the graded run found A1's convergence rule failing on
  tensor-mode round-off (1e-88 to 2.5e-58). A2 set a 1e-30 floor before the graded run. Nothing at the two unconverged
  points was compared.
- **Two crashes, both in the P4 η = 0.8 report item.** In both, the graded lines had already printed and were
  identical. Both logs are kept in `first_run_crash/`.
  - The first run crashed on C5's NoConvergence. Fixed in a6010c5b84.
  - The second crashed because my fix named an exception the mpmath module does not define. Fixed in c00f112861.
  - The graded run was then repeated whole: `spc2_fronts.out`, `spc2_results.json`, 423 s.
- **The P4 O3 item** was replaced in A1 by a report, because PFT1's selector is inside its committed script.

## Files

- Criteria: `FROZEN_CRITERIA.md`, `CHARTER_ADDENDUM_A1.md`, `CHARTER_ADDENDUM_A2.md`.
- Scripts: `spc2_symbol.py`, `spc2_fronts.py`, `spc2_p3_exact_info.py` (post-run information).
- Graded run: `spc2_fronts.out`, `spc2_results.json`.
- Mutations: `spc2_fronts_MUTATE_M{1,2,3}.out`, `spc2_results_MUTATE_M{1,2,3}.json`.
- Information: `spc2_p3_exact_info.out`.
- Lean: `SuperluminalFronts.lean`, `SuperluminalFronts_MUTATE.lean` and their `*_build.out` / `*_axioms.out`.
