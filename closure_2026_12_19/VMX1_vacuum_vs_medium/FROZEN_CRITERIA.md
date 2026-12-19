# VMX1 — is the a0 effect a property of the vacuum or of a medium, and does either branch give a no-go on local, unitary, causal UV completions (string theory included)?

Lane `closure_2026_12_19/VMX1_vacuum_vs_medium`. Charter written **before** this lane's
script, Lean file, outputs or note, and committed alone. Information only; adopts nothing;
changes no gate word; **frozen v3s κ = 1/2 FITTED unchanged; footings never pooled; no
existing/tracked file edited.** All record files are read at the pinned commit
`fec044c743` (`git show fec044c743:<path>`), never from the live tree. **Exception:** AMP1
(`closure_2026_12_19/AMP1_amplitude_positivity`) and TCC1
(`closure_2026_12_19/TCC1_transplanckian_bounds`) were untracked work of another session when
this charter was written. If they are committed by the time the script runs, they are read at
that commit (hash recorded); otherwise from the live tree with each file's sha256 recorded,
and cited as "uncommitted at read time". If absent, T2(c)/T4 cite them as unavailable and
decide the point from the primary literature named here.

## Question

The canonical law is

\[
a_0=\kappa\,c\sqrt{G\rho_{\rm DE}},\qquad \kappa=1/2\ \text{(FITTED)} .
\]

A no-go against string theory *as a whole* must break something every string vacuum obeys:
unitarity, causality, Lorentz invariance **of the vacuum**, no exact global symmetries,
weak-gravity. A low-energy effect that lives in a **medium or background** (a condensate, a
cosmological state) can break Lorentz symmetry and carry non-analytic kinetic behaviour while
the vacuum obeys every one of these; superfluid dark matter (Berezhiani–Khoury, PRD 92 (2015)
103510) is the standard existence proof. So the only route to a fundamental exclusion is:

1. the data force the effect to be a property of the **vacuum** (branch V), and
2. a vacuum-level deep-MOND structure is forbidden for every local, unitary, causal UV
   completion, and
3. no medium realisation can mimic the branch-V data.

VMX1 decides each of 1–3 with the record in hand and reports which verdict word the three
together allow. **It does not search for new data** (the record's high-z and environment
searches are done; A0ZB5).

## Branches (frozen definitions)

- **Branch V (vacuum).** After the law's own nonlinear response (its own external-field
  effect, with the reading each source lane used stated), the deep-MOND scale is the same in
  every environment; its only dependence is on the cosmic dark-energy density ρ_DE(z), and it
  is constant if w = −1.
- **Branch M (medium).** The deep-MOND scale, or the residual after the law, depends on local
  environment (host surface density, gas fraction, group membership, quiescence, local matter
  density) beyond the law's own external-field effect.
- The law's own external-field effect never counts toward M. A residual counts toward M only
  if it survives the controls its own lane ran, on both footings.

## Part D — the data, as the record already reports it (no re-analysis)

Each item is read from its own result file at `fec044c743`; VMX1 quotes the lane's own word
and numbers and assigns one class: **CONSTANT** (consistent with no environment dependence at
a stated precision), **VARIES** (dependence survives the lane's own controls on both footings),
**UNSETTLED** (unpowered, not evaluable, no verdict, or systematics declared untested).
Re-analysing any item is a new lane, not VMX1.

| item | environment axis | source (at `fec044c743`) |
|---|---|---|
| E1 | galaxy-to-galaxy, surface brightness, gas fraction | SB2 replication (σ_int 0.176 dex, β +0.120 ± 0.035): `deepseek_push/AGENTS_2026_12_17_KRXIV_HARVEST/SB2_SPARC_replication_2612_25635.md`; R1 type-control addendum (commit `553795f573`); TSC1 `closure_2026_12_17/TSC1_tvp_a0_scatter/TSC1_RESULT.md` |
| E2 | groups, quiescence | `closure_2026_12_15/GQS1_group_quiescence_note/`; DGA1 `closure_2026_12_17/DGA1_desi_groups_assumption_audit/REPORT.md` |
| E3 | ultra-diffuse galaxies | ZUD1 `closure_2026_12_18/ZUD1_zhou_udg_independent_sample/RESULT.md` and `ADDENDUM_A1_RESULT.md` |
| E4 | isolated-lens profiles | LSI1 `closure_2026_12_16/LSI1_spectroscopic_isolation_lensing/`; LIP1 `closure_2026_12_16/LIP1_li_isolated_profile_test/`; SNL1 `closure_2026_12_13/SNL1_snells_nearby_lenses/` |
| E5 | wide binaries (Galactic field) | WB3D1 `closure_2026_12_11/WB3D1_bare_law_on_36_binaries/`; WBC companion notes `closure_2026_12_16/WBC1_*` to `closure_2026_12_18/WBC16_*` (contamination status only) |
| E6 | redshift | A0ZB5 `closure_2026_12_08/A0ZB5_a0_tracks_dark_energy/RESULT.md`; AZT1 `closure_2026_12_03/AZT1_a0_of_z_consistency/` |

Pre-stated reading for E1: the measured σ_int and β are larger than TSC1's TVP prediction
(σ_int ≤ 1.8e-3 dex) by ~100×. R1 says the gas-dominated residual survives the type control,
but kinematic systematics are untested. E1 is therefore **VARIES** only if the source states
that kinematic systematics have been controlled; otherwise **UNSETTLED**. If a file listed in
the table is not present at `fec044c743`, the item is UNSETTLED with that reason stated.

**Data word.**
- **DATA-VACUUM** iff no item is VARIES, and at least two independent items (different axes)
  are CONSTANT with stated precision ≤ 0.05 dex on both footings.
- **DATA-MEDIUM** iff at least one item is VARIES on both footings.
- **DATA-UNSETTLED** otherwise.

## Part T — the theory, four avenues (declared)

- **T1 — flat-limit lemma (Lean).** Since a0 = κc√(Gρ_DE) → 0 as ρ_DE → 0, for any fixed
  baryonic mass M the deep-regime radius r_M = √(GM/a0) → ∞, so the law reduces to Newton/GR
  at every finite radius in the flat limit. Flat-space positivity and causality bounds
  (Adams–Arkani-Hamed–Dubovsky–Nicolis–Rattazzi, JHEP 10 (2006) 014) are statements about the
  ρ_DE = 0 vacuum, where the law contributes nothing. **Pre-registered expectation:** T1 holds,
  so no flat-space bound can produce a no-go in either branch; a branch-V no-go must come from
  de Sitter. Report numerically r_M for M = 10^11 M_⊙ as ρ_DE is scaled down by 10^k, k = 0…6.
- **T2 — vacuum-level deep-MOND structure in de Sitter.** Realise branch V minimally as a
  Lorentz-invariant scalar with kinetic function F(X), deep regime F ∝ X^{3/2}. Decide, exactly:
  (a) F is **non-analytic at X = 0** (its second derivative diverges), so it is not the
      Wilsonian EFT of any vacuum with an analytic effective action; state what that does and
      does not exclude;
  (b) the propagation speeds of small fluctuations around a static, spacelike-gradient
      background (sympy, symbolic in F), and whether any mode is superluminal for F ∝ X^{3/2};
  (c) whether any de Sitter unitarity statement on record (AMP1: spectral positivity, leaf /
      island bounds, Higuchi m² ≥ 2H²) is an **equality or exclusion** that F ∝ X^{3/2} at scale
      a0 ~ cH violates, or only an inequality it can satisfy. AMP1's result (inequalities only)
      is cited, not re-derived.
  A branch-V exclusion exists only if (a), (b) or (c) gives a statement that every local,
  unitary, causal UV completion obeys **around a de Sitter background** and that F ∝ X^{3/2}
  breaks. A statement valid only around flat space does not count (T1).
- **T3 — medium existence.** Check that at least one realisation with an analytic, unitary UV
  Lagrangian produces the deep-MOND X^{3/2} behaviour as a medium effect (Berezhiani–Khoury
  superfluid: phonon Lagrangian ∝ X√|X| from an analytic UV theory below T_c). Record whether
  its scale is free (it is a parameter there) and whether it can be set to κc√(Gρ_DE).
  **Frozen rule:** a free parameter that *can* be set to the law's value counts as existence;
  a no-go needs impossibility, not lack of a derivation. Also record which branch-V data (if
  any) a medium realisation could *not* mimic (e.g. exact environment independence including
  inside clusters, where a superfluid phase breaks down).
- **T4 — universal string statements already on record.** Cite, not re-derive, WGC1
  (`closure_2026_12_19/WGC1_weak_gravity_festina`), TCC1 (`closure_2026_12_19/TCC1_transplanckian_bounds`),
  the dS swampland entry K640 and AMP1. State for each whether it gives an exclusion of the law
  or only a bound. Swampland **conjectures** never count as exclusions.

## Verdict words (lane word; both footings must agree, else the lower word)

- **VMX1-VACUUM-NOGO** — DATA-VACUUM **and** T2 gives a de Sitter-valid exclusion **and** T3
  shows a branch-V observable no medium realisation can mimic. Only under this word may a
  note say: "no local, unitary, causal UV completion produces the law; string theory is one
  such completion". Never a string-specific claim.
- **VMX1-CONDITIONAL-NOGO** — T2 and T3 give the exclusion, data word DATA-UNSETTLED. The note
  states the conditional and names the measurement that would decide it.
- **VMX1-MEDIUM** — DATA-MEDIUM. A no-go is impossible; report the environment axis.
- **VMX1-NO-NOGO** — T2 gives no de Sitter-valid exclusion, or T3 finds a medium realisation
  that mimics every branch-V observable on record. Report the obstruction exactly.

A fail is verified as hard as a win: VMX1-NO-NOGO needs the same exact statements (Lean or
sympy) as VMX1-VACUUM-NOGO.

## Deliverables

- `vmx1_vacuum_medium.py`: reads Part D sources at `fec044c743`, writes each item's class with
  the quoted word and numbers; T1 numbers; T2(b) symbolic speeds; writes `vmx1_results.json`;
  exit 0 only if every check runs.
- **Mutation** (`VMX1_MUTATE=1`, separate outputs `vmx1_results_MUTATE.json`,
  `vmx1_vacuum_medium_MUTATE.out`): replace F ∝ X^{3/2} by the analytic F ∝ X + X² and set
  every E-item to CONSTANT; T2(a) must flip to analytic and the data word to DATA-VACUUM. The
  run must exit 1 (the bite lines are one-sided, from computed values).
- `VacuumMedium.lean` (pinned Mathlib): T1 limit (a0 → 0, r_M → ∞ as ρ → 0⁺); non-analyticity
  of x ↦ x^{3/2} at 0 (second derivative unbounded on (0, ε)); the verdict function as a
  decidable map from (data word, T2, T3) to the four words. `VacuumMedium_MUTATE.lean` must
  fail to build. Axioms report captured.
- `VMX1_RESULT.md`: verdict word, the Part D table with classes, T1–T4 statements, and one
  plain paragraph on what can and cannot be said about string theory.

## Not re-opened

AMP1, NONLOCAL1, WGC1, TCC1, BIMETRIC1, TSC1, A0ZB5, AZT1 and every κ/α no-go on record are
cited as they stand. No gate word moves under any VMX1 outcome.
