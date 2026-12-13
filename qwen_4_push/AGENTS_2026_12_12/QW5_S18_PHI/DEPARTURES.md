# DEPARTURES — QW5_S18_PHI

Deviations from `FROZEN_CRITERIA.md`, each with what changed and why. None changes a frozen claim's content.

- **D1 — helper names.** The frozen criteria named the bridge's analytic content as `pd_add_of_diff`,
  `pd_const_mul_of_diff` and `Jet.ext'`. The lane proves it as `pd_add_mul` (one lemma covering the sum with
  a constant multiple), uses the record's own `pd_const_mul` (`BHS1.A5`, no differentiability hypothesis
  needed), and calls the extensionality lemma `jet_ext`. Content unchanged; every frozen target keeps its
  frozen name (`Jp_eq_vj`, `Phi_eq_vj`, `densityFactor_pos`, `densityFactor_eq`, `Sg_j0_pg`, `Phi_cont_pg`,
  `lip_bound_pg`, `action_hasDeriv_pg`, `dSm_eq_integral_Phi`, `first_variation_value_bridge`,
  `stealth_action_stationary_pg`, `witness_varPG`).
- **D2 — `densityFactor` is a definition.** The frozen criteria speak of "the density factor"; the lane
  names it `densityFactor (G : M4) : ℝ := Sg G` (the inverse volume element `sqrt(-g)^{-1}` of the matter
  density `Ldens`). Its positivity (F3a), constancy across the bridge (F3b) and chart value (F3c) are stated
  as frozen; the definition itself carries no claim.
- **D3 — `dF0` renamed in two statements.** `lip_bound_pg` and `first_variation_value_bridge` bind the
  derivative value as `dF0'` because `dF0` is a section variable of the file; the statements are A7's
  (`lip_bound`) up to that renaming. Content unchanged.
- **D4 — F9 uses the derived gravitational form.** `stealth_action_stationary_pg` takes
  `HilbertIntegratedPG` (the wave-4 lane's derived form of A7's supplied hypothesis) in place of A7's
  `HilbertIntegrated`. This is the frozen F9 statement; A7's `HilbertIntegrated` is entailed by
  `QW4S18.hilbertIntegrated_A7_closed`, so nothing is weakened.
- **D5 — `Phi_cont_pg` keeps A7's `ε`-window hypothesis.** The frozen F4 is A7's `Phi_cont` with
  `VarOK → VarPG`; A7's statement carries the hypothesis that `det G < 0` and `Q > 0` hold along the
  variation on the support at the given `ε`, and the port keeps it verbatim. It is not a weakening: it is
  the continuity domain of the record's density (the density is a quotient by `sqrt(det G)` and `Q`).
- **D6 — twin failure modes.** Twin 1 (wrong base clock) fails with a type mismatch against `Jp_eq_vj`;
  twin 2 (density factor 2) fails in `ring` (the identification carries the factor exactly 1); twin 3 (no
  `|ε|` factor, no window) fails with `unsolved goals` on `|Phi| ≤ C`. All three are content failures inside
  the twin files; all three controls compile.
- **D7 — peak memory measurement.** `build_s18_phi.py` runs each Lean process under `/usr/bin/time -l` and
  reports the maximum resident set size of the largest one; the number is in `qw5_s18_phi_build.out` and in
  the results JSON.
- **D8 — no first kill fired.** No numeric threshold exists in this lane (no measured quantity, no physical
  constant enters: every statement is in the record's own units `K, mu, gam, Lam, M`), so there is no
  first-kill line; the twin/control table is the whole control report. K1/K2/K3 of the criteria did not fire:
  the bridge is an identity (not "up to a factor"), `lip_bound` needed no weakening, and `VarPG` is not empty
  (`witness_varPG`).
- **D9 — the wave-4 lane modules are imported, not copied.** `build_s18_phi.py` indexes
  `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/` as a read-only module root and compiles
  `QW4S18_Integrated` and `QW4S18_MatterPG` from source in the same run; their SHA-256 is anchored before and
  after. No file of that lane is edited, and this lane's statements do not depend on the wave-4 lane's
  *captures*, only on its compiled theorems.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
