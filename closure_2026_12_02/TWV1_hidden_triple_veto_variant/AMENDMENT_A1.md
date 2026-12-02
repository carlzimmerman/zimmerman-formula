# TWV1 Amendment A1: the public analysis's extra quality cuts, as labelled variants

Written 2026-12-02 at the owner's word ("Yes, freeze it"). Committed alone, before any A1 code and before any RUWE
value of a catalogue star is read. (Coverage only was checked: all 14,832 component ids of the base catalogue are
present in the RUWE join file; no value was looked at.) The V0-V3 rows of FROZEN_CRITERIA.md are unchanged; their fits
are queued. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. Information
only: the registered result is unchanged; no theory verdict.

## 0. What changed in the claim

The public analysis's author replied (paraphrased): the 7 tables cut only 11.4 %; the rest of the removal comes from
stacked quality cuts: gbms_multiples (m >= 3) plus third-neighbour isolation, RUWE < 1.15, RV checks, a
colour-magnitude cut and "IPD < 0.15", leaving 3,988 pairs. The 7 tables named: nss_two_body_orbit,
nss_acceleration_astro, rvs_two_body_orbit, nss_multiple_orbits, nss_non_linear_spectro, resolved pairs beyond 4.05
arcsec, vari_eclipsing_binary. (His first post gave 1,554 kept pairs; which number the 0.99 refers to is not stated.)
The table part matches TWV1's V1 count (under 10 % here). A1 tests the largest non-table cut we can apply exactly.

## 1. Data (read only)

- Base catalogue as FROZEN_CRITERIA.md Section 2 (sha256 43badf73...).
- RUWE: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/VRUWE_ruwe_join.npz` (gaiadr4.gaia_source ruwe by
  source_id), sha256 `18b1809d9874f960aae50bbaaab368441bbd9f87fe1aa7c66a6a359b02000e3d`. Not committed (size); the
  code refuses any other hash. A catalogue star with a missing or NaN RUWE stops the run (check C3).

## 2. Rows (VARIANT, information only)

- **R1 (headline): RUWE < 1.15 on both stars** (strict), on the 7,416 pairs. Print N kept, N removed, and the frozen
  pipeline's fit per footing (VET1 child-fit path, gated), shift = (gamma_R1 - gamma_ref) / sigma_ref with VET1's
  words (line 2.0; N >= 1000 else NOT EVALUABLE).
- **R2: R1 plus the V1 union veto** (both applied). Same printout.
- **R3: the pairs R1 removes, alone**, fitted if N >= 1000, else N only.
- **R4: random-removal null at R1's kept N**, 5 draws, seed 20261202 + 100 + k; spread of gamma-hat and sigma_fit per
  footing. No word. This separates a smaller sample from a selection effect.

## 3. Not covered (named, not run)

- "IPD < 0.15": two readings. If it is ipd_frac_multi_peak as a fraction (15 %), the registered cut (<= 2 %) is
  already stricter and the cut does nothing here. If it is ipd_gof_harmonic_amplitude, that column was not fetched.
  Not run either way; the author may be asked which.
- gbms_multiples, vari_eclipsing_binary, third-neighbour isolation, his RV checks and his CMD cut: definitions not
  given or tables not held. The registered catalogue already has its own RV screen, triple search and chance-alignment
  cut; they are not his.

## 4. Statements allowed, fixed now

- If R1's word is "Consistent with contamination" (shift <= -2): "On our 7,416 DR4 pairs, the RUWE < 1.15 cut alone
  moves gamma-hat from A to B (N kept). A tighter RUWE cut removes pairs with unresolved companions, but it can also
  select by other star properties; this variant cannot tell which, and the registered result is unchanged."
- If "No contamination signal from this veto" (|shift| < 2): "On our 7,416 DR4 pairs, RUWE < 1.15 does not move
  gamma-hat (A to B, N kept); the drop to about 1 in the public analysis is not reproduced by this cut alone here."
- If "Veto raises gamma-hat" (shift >= 2): the fit lines and word only.
- R4's spread is quoted beside R1 whatever the word. No theory verdict in any case; statistical error only.

## 5. Twins and checks

- **C3.** Every component of the base catalogue has a finite RUWE in the pinned file; else stop.
- **C4.** Every component has RUWE < 1.4 (the registered cut), confirming the file matches the catalogue's own cut;
  else stop and report.
- **T3 (bite).** Set one star's RUWE to 1.20 in 100 pairs drawn (seed 20261202) from pairs R1 keeps; R1 must remove
  exactly those 100 more. **T3 mutant** (`TWV1_MUTATE=2`: remove only if BOTH stars fail) must FAIL T3.

## 6. Order

This file alone; then code + C3/C4/T3 (no fit), committed; then R1-R4 fits, queued behind V1-V3 and the heavy-job gate,
committed as produced; then a RESULT.md with Section 4's sentence.
