# TCV1 result — coarse-graining cannot rescue exact 1/2; TVP-3 needs the quantum-expectation reading

> **Corrected 26 December 2026.** "The flagship already excludes a classical draw per galaxy" does not stand: the fit of each galaxy's star masses hides such a draw (`deepseek_push/another_kappa_attempt/K19_DATA_SIDE.md`). TCV1's own argument, numbers and word do not use it and stay.

2026-12-17. Charter `FROZEN_CRITERIA.md` committed alone (local `2b370b2af8`) before the script.
Script `tcv1_one_patch.py`: normal **7/7 PASS** (exit 0). MUTATE (`KAPPA_TCV1_MUTATE=1`, L_T = 1 Mpc)
**4/7** (exit 1): Y5/Y6 fail as declared, and **Y3 also fails, which was not declared** (see Notes).
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.

**Verdict: `CG-FAILS-TO-AVERAGE` → `TVP3-NEEDS-QUANTUM-EXPECTATION`.**

## Numbers

| averaging region | form | N_eff (independent cells) | sd log10 kappa_local | P(within 0.02 / 0.05 / 0.10 dex of 1/2) |
|---|---|---|---|---|
| horizon, R = c/H_Lambda = 5.37 Gpc | V | 1.039 | 0.205 dex | 0.087 / 0.215 / 0.412 |
| horizon | S | 1.192 | 0.187 dex | 0.094 / 0.231 / 0.441 |
| SPARC volume, R = 128 Mpc | V | 1.000 | 0.210 dex | 0.085 / 0.210 / 0.404 |
| SPARC volume | S | 1.000 | 0.210 dex | 0.085 / 0.210 / 0.404 |

Single coherent draw (R-1): 0.2099 dex (Gamma formula, MC 0.2101). Correlation time 72.9 Gyr
against an age of 13.8 Gyr: time averaging adds no independent cells. MC variance agrees with the
exact separation-pdf quadrature to < 1e-4 (e.g. horizon V 0.641370 vs 0.641381).

Information only (I1, ungraded): share of <|A|^2> in modes with Bose occupation > 1:
V 0.354, S 0.013 (design-time estimate 0.35 / 0.01, disclosed in the charter).

## Reading

- The flagship already excludes a classical draw *per galaxy*. TCV1 adds that the classical
  *coarse-grained* reading fails too: TVP's field is coherent over the whole horizon, so even
  averaging over everything one observer can see leaves 1.04-1.19 independent cells. A classical
  TVP field gives a local kappa that is a random number with ~0.2 dex spread around 1/2, not 1/2.
  Under that reading, the record's kappa = 1/2 would be a ~1-in-5 coincidence at the 0.05 dex
  level.
- Of the flagship's three surviving readings (ensemble / quantum / coarse-grained), only the
  ensemble = quantum (Gibbs-state) expectation value gives kappa = 1/2 exactly. TVP-3 should
  name this: **a0^2 = Tr(rho_Gibbs |A|^2)**, a quantum expectation value, not the value of a
  classical field. This adds an assumption the paper treats as optional today; it does not break
  the derivation.
- I1 supports that this is not a strained reading: for the scalar-gradient form (K16) only 1.3 %
  of <|A|^2> sits in classically occupied modes; for the vector form 35 %. The thermal de Sitter
  field is mostly quantum, so a quantum expectation is the natural reading. Whether a galaxy's
  dynamics responds to the expectation value (and not to a decohered realisation) is the physical
  question this leaves open, and it belongs with TVP-1/TVP-T as a named input.

## Notes on the run

- **Undeclared MUTATE failure:** with L_T = 1 Mpc the |A|^2 correlation is short-range, and the
  400k-pair Monte Carlo cannot resolve v (standard error 41 % and 80 % for the S form; 1.3-1.7 %
  for V), so Y3 fails. The exact quadrature gives the same vanishing v, and the verdict flips as
  declared (sd log10 kappa_local <= 0.002 dex, CG-AVERAGES). The check failed, not the verdict
  logic.
- One fix before the first complete run: I1's mode integral to infinity overflowed; the totals are
  now the exact Gamma(p+1) zeta(p+1) (pi^2/6, pi^4/15). Graded numbers were unaffected (they had
  printed before the crash and are unchanged).
- Declared approximation: flat-space thermal correlator out to the horizon, where de Sitter
  curvature is O(1). The conclusion (N_eff ~ 1, spread ~ 0.2 dex) sits 4x above the 0.05 dex line.
