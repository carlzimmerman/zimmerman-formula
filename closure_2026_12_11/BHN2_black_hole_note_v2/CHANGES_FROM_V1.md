# BHN2: changes from version 1 of the black-hole note, one row per PNF1 entry not graded FAITHFUL

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Version 1: BHN1, DOI 10.5281/zenodo.25096659 (kit `closure_2026_12_10/BHN1_black_hole_note_DRAFT/`, pin ea13aed406).
Version 2: this kit, pin 236a6924cb. Entry numbers and version-1 line numbers are those of the fidelity check PNF1
(`closure_2026_12_11/PNF1_published_note_fidelity/PNF1_BHN1.md`, first reading, and `PNF1_BHN1_PASS2.md`, second
reading). The rows are every entry graded STRONGER IN PROSE (21 in the first reading, entry 56 added by the second)
and the one entry graded WEAKER IN PROSE (24); no entry was NOT DECIDED. "V2 §" names the section of the version-2
note. The audit (A15) checks that every such entry has a row here and is named in the note's section "Changes from
version 1".

The common cause of 18 of the rows: version 1 read the class `BHS1.A7.VarOK` (`BHS1/Stationary.lean`) as smooth
(C^∞). It asks `ContDiff ℝ ⊤`, which in the pinned Mathlib is the analytic level; with compact support inside the
chart it holds only the zero variation (`HIL1.varOK_trivial`; `BHS1.A11.old_varOK_zero`; the wide-domain copy:
`NVA1.D.varOKH_trivial`, `BHS1.A11.oldH_varOK_zero`). Version 2 uses the smooth classes `HIL1.A7s.VarOKs`
(`HIL1_Matter.lean`, `ContDiff ℝ ∞`, compact support in `D6 (US M Lam)`), `HIL1.Variation` and `FEQ1.MVar` (smooth,
symmetric δg, compact support in an open U), whose non-emptiness is proved (`HIL1.varOKs_nontrivial`,
`BHS1.A11.varOK_nonvacuous`, `BHW1.horizon_variation`, `BHW1.interior_variation`).

| entry | V1 line | version 1 said | version 2 says (where) | Lean names | why the new sentence is exact |
|---|---|---|---|---|---|
| 2 | 25-28 | abstract: the hole "makes the action of (A) stationary under every smooth variation of all fields with compact support in the chart domain", "conditional on one cited textbook statement" | abstract: for every C^∞ variation of all four fields with compact support in the chart domain and symmetric metric variation, the total action difference (Einstein-Hilbert part defined in Lean plus the matter part) has derivative 0 at ε = 0; nothing about gravity cited (abstract, box, V2 §6) | `HIL1.total_action_stationary`, `FEQ1.hole_total_stationary` | conclusion is `HasDerivAt (fun ε => dS Lam K (giS s M Lam) δ.G ε + ∫ Phi ...) 0 0`; hypotheses s^2 = 1, W, F continuous, W'(0) = 0, W(0) = F(0) = 0, F differentiable at 0, `VarOKs`, `hsym`; no premise on gravity. "Difference" because `dS` is S[G + εδG] − S[G]; the matter integral's background value is 0 |
| 6 | 28-29 | abstract: "the vanishing of the divergence integral ... [is a] Lean theorem" (for the smooth variations) | the vanishing of the divergence integral holds on the smooth class `HIL1.A7s.VarOKs` (V2 §5 (c)); version 1's theorem held only for δ = 0 (erratum box) | `HIL1.A7s.div_integral_zero`; `BHS1.A7.div_integral_zero`, `HIL1.varOK_trivial` | the smooth copy takes `VarOKs`, whose members are C^∞ with compact support in the chart; the old one takes `VarOK` = {0} |
| 7 | 29 | abstract: "the derivative-integral interchange [is a] Lean theorem" | interchange on the smooth class (V2 §5 (d)) | `HIL1.A7s.action_hasDeriv` | `HasDerivAt (fun ε => ∫ Phi ...) (∫ Dfv ...) 0` for every `VarOKs` δ, with s^2 = 1 and the W, F hypotheses |
| 11 | 37-38 | abstract: S18 reads "OPEN under A9" and "S18-chart PROVED MODULO NAMED CLASSICAL THEOREM" (record words, no note on the class) | abstract prints the spine's words at the pin (row word OPEN, A21; Reading 2 as printed) and adds that Reading 2 rests at the pin on version 1's zero-class theorems, that DRV1 A22 flags, without grading it, that A7's class may be the zero class, and that DRV1 has not regraded S18; V2 §7 states that Reading 2 rests at the pin on `BHS1.A7.stealth_action_stationary` and `BHS1H.A9.stationary_on_wide_domain`, whose classes hold only the zero variation, that DRV1 A22 flags, without grading it, that A7's class may be the zero class (A22-D4) and says nothing of A9's copy, and that the later lanes' patches are not applied | DRV1 RESULT.md A19-A22 (facts `drv_r1`, `drv_r2`, `drv20_r2`, `drv21_s18`, `drv22_flag`) | the words are the record's, read by script at the pin; what they rest on is now said beside them; no word is said to have changed |
| 12 | 45-50 | box: "every admissible variation, the matter action of (A) has first variation 0 ...; and, given HilbertIntegrated, ... the total" | box: the total (gravity action difference plus matter action) has derivative 0 for every `VarOKs` variation with symmetric δg; no premise; second item for the wide chart; third item the correction | `HIL1.total_action_stationary`, `FEQ1.hole_total_stationary`, `BHW1.wide_total_stationary`, `BHW1.wide_value_ne_zero` | hypothesis list as in the theorem (every s with s^2 = 1, M, Λ, μ_K, γ_L, K; W, F continuous, differentiable at 0, W(0) = W'(0) = F(0) = 0); class and symmetry stated |
| 14 | 51-53 | box: "Cited, not proved: HilbertIntegrated, i.e. Carroll eq. (4.66) ... variations of compact support inside the chart domain (a subclass of Carroll's)" | box and V2 §6: Hilbert's variation proved on a chart for C^∞ symmetric compactly supported variations; on the hole `HIL1.hilbert_sds` is version 1's premise for the Lean-defined `dS`; version 1's premise over `VarOK` fixed the functional only at the zero variation | `HIL1.hilbert_variation`, `HIL1.hilbert_sds`, `BHS1.A11.old_premise_zero` | H2's statement: `Background U Gf`, `Variation U dG Kc` ⇒ `HasDerivAt (dS Lam K Gf dG) (∫ Σ sq·EinG/(4K)·dG) 0`; V3: the old premise holds for the zero functional and for a point evaluation |
| 15 | 54-55 | box: Reading 2 "S18-chart PROVED MODULO NAMED CLASSICAL THEOREM" | box: the record's grading printed as at the pin, with "at the pin it rests on version 1's zero-class theorems, and DRV1 A22 flags, without grading it, that A7's class may be the zero class. DRV1 has not graded the later lanes; their patches for the spine are not applied" (V2 §7) | as entry 11 | as entry 11 |
| 19 | 80-81 | "a machine-checked statement that it is a stationary point of (A)" | "machine-checked statements that it is a stationary point of (A) in the sense of the box" (V2 §1) | as entry 2 | the box states the sense: action difference, smooth class, symmetric δg |
| 24 | 121-126 | closed forms "for a general C^2 v" (weaker in prose) | "for every v that is twice differentiable on an open set of non-zero radii" (V2 §3) | `BHS1.A5.Gam_cf`, `Ric_cf`, `Rs_cf`, `Ein_cf` | Lean asks U open, r ≠ 0 on U, v with derivative v1 and v1 with derivative v2 at every r ∈ U; no continuity of v'' |
| 31 | 143 | `mu_metric_var`, `mu_clock_var`: "at any jet" | metric variation at any jet with det g < 0 and Q^2 > 0; clock variation at any jet with Q^2 > 0 (V2 §4) | `BHS1.A6.mu_metric_var`, `BHS1.A6.mu_clock_var` | hypotheses `hd : det4 G < 0` and `hq : 0 < -Σ G^ab T_a T_b` (metric); `hq` only (clock) |
| 32 | 144-145 | `var_*`: derivatives along each slot at P = 0, ∂P = 0 | adds: the metric slot also asks det g < 0 and Q^2 > 0, the clock slot Q^2 > 0; both hold on the background (V2 §4) | `BHS1.A6.var_G`, `BHS1.A6.var_T1` | `var_G`: P = dP = 0, `det4 j.G < 0`, `0 < -Σ ...`; `var_T1`: P = dP = 0 and the Q hypothesis |
| 37 | 159-161 | "An admissible variation (Var, VarOK) is a family of smooth (C^∞) fields ..." | V2 §5: the admissible class is `HIL1.A7s.VarOKs` (C^∞, `ContDiff ℝ ∞`); version 1's `BHS1.A7.VarOK` asked `ContDiff ℝ ⊤` and held only the zero variation (erratum box) | `HIL1.A7s.VarOKs`, `BHS1R.A7.VarOK`, `BHS1.A7.VarOK`, `HIL1.varOK_trivial` | the structure fields are read in source: `cG cT cP cl : ContDiff ℝ ∞`, `hK : IsCompact K`, `hKD : K ⊆ D6 (US M Lam)`, supports in K |
| 42 | 173 | (c) `div_integral_zero`: ∫ ∂_b J^b = 0 | (c) `HIL1.A7s.div_integral_zero` on the smooth class (V2 §5) | `HIL1.A7s.div_integral_zero` | statement takes `VarOKs M Lam δ K` only |
| 43 | 173-174 | `matter_first_variation_zero`: ∫ D = 0 | `HIL1.A7s.matter_first_variation_zero`, with s^2 = 1 and W(0) = W'(0) = F(0) = 0 (V2 §5) | `HIL1.A7s.matter_first_variation_zero` | hypotheses read in source: s^2 = 1, `HasDerivAt W 0 0`, W 0 = 0, `HasDerivAt F dF0 0`, F 0 = 0, `VarOKs` |
| 44 | 175-177 | (d) `action_hasDeriv`, with `window` and `lip_bound` | (d) `HIL1.A7s.action_hasDeriv` with `HIL1.A7s.window`, `HIL1.A7s.lip_bound`; W, F also continuous; the integral is the matter action difference since the background density is 0 (V2 §5) | `HIL1.A7s.action_hasDeriv`, `HIL1.A7s.window`, `HIL1.A7s.lip_bound` | as entry 7 |
| 45 | 179 | A7's word "S18: PROVED MODULO HILBERT (cited, D41 proved)" | the word printed, then: in the Lean it pinned, "D41 proved" held only for the zero variation; on the smooth class D41 is proved by the copies (V2 §5) | `HIL1.varOK_trivial`, `HIL1.A7s.*` | record word kept as the record's; its content stated exactly |
| 46 | 182-187 | "The only statement about gravity is HilbertIntegrated: for every admissible variation with symmetric δg^mn, δS_grav = ∫ ..." | V2 §6: Hilbert's variation is a Lean theorem (displayed equation for the action difference ΔS_grav) for every C^∞ symmetric compactly supported variation on an open chart set | `HIL1.hilbert_variation`, `HIL1.Background`, `HIL1.Variation`, `HIL1.dS`, `HIL1.LEH` | display equals H2's conclusion with `dS` written as ΔS_grav; audit A4e checks the display and the Lean conclusion at the pin |
| 47 | 188-189 | "Lean defines no gravity action, so δS_grav is an abstract function dSgrav ... and the premise is what identifies it" | V2 §2: HIL1 defines `LEH` and the action difference `dS`; V2 §6: its derivative is proved; table row "meaning of δS": version 1's `dSgrav` was fixed by the premise only at δ = 0 | `HIL1.LEH`, `HIL1.dS`, `HIL1.hilbert_variation`, `BHS1.A11.old_premise_zero` | definitions read in `HIL1_Defs.lean`; the action itself is not defined, only the difference |
| 55 | 220-221 | table row "variations: smooth, compact support inside the chart domain (VarOK) against 'vanish at infinity' — subclass (premise weaker)" | row: C^∞, symmetric, compact support inside the open chart set (`HIL1.Variation`, `HIL1.A7s.VarOKs`); version 1's `VarOK` was the zero class; relation: A8's word printed, "now a subclass with non-zero members" (V2 §6) | `HIL1.Variation`, `HIL1.A7s.VarOKs`, `HIL1.varOKs_nontrivial` | class read in source; non-emptiness proved |
| 56 | 222 | table row "meaning of δS: dSgrav, abstract — this identification is the cited content" (second reading) | row: "version 1: dSgrav, abstract, fixed by the premise only at δ = 0; now `HIL1.dS`, defined in Lean, its derivative proved" (V2 §6) | `HIL1.dS`, `HIL1.hilbert_sds`, `BHS1.A11.old_premise_zero` | as entry 47 |
| 58 | 227 | record words "The matter theorems (a)-(d) are unchanged; they hold for any delta G, symmetric or not" | V2 §5: (a), (b) hold for every δg; (c), (d) on the smooth class, symmetric or not; V2 §6 prints A8's sentence with "(in the Lean version 1 pinned, (c) and (d) held only for δ = 0)" | `BHS1.A7.first_var_line`, `BHS1.A7.chart_identity`, `HIL1.A7s.*` | (a) and (b) take no class (`chart_identity`: δ.P differentiable); (c), (d) take `VarOKs`, no symmetry hypothesis |
| 60 | 228 | "The word A8 proposed for S18 is PROVED MODULO HILBERT (cited by equation ...; D41 proved)" | "The word A8 proposed for S18 was ...; its 'D41 proved' rested on the zero class" (V2 §6) | `HIL1.varOK_trivial` | record word kept; its content stated |
| 63 | 235-236 | Reading 2 with scope "(A)'s action is stationary on the chart domain between the horizons ..." | V2 §7 prints A19's words and A20-A22's, then: Reading 2 as printed rests at the pin on classes that hold only the zero variation; A22 flags, not graded, that A7's class may be the zero class (A22-D4), and says nothing of A9's copy; S18 not regraded; the later lanes' content in V2 §5-6 | DRV1 RESULT.md; `BHS1.A7.stealth_action_stationary`, `BHS1H.A9.stationary_on_wide_domain`, `HIL1.varOK_trivial`, `NVA1.D.varOKH_trivial` | as entry 11 |

## Changes made after the two readers of version 2's draft

Both readers of the draft read every Lean-backed sentence against its declaration. Their entries graded stronger in
prose or not decided are applied; where they differed, the stricter wording is taken. The ones that touch a PNF1 entry
are in the table above (entries 11, 14, 15, 63) or below (entry 21, the standing scope). The rest are sentences new in
version 2:

- abstract and Zenodo description: the hypotheses on W and F of the stationarity theorem (continuous, differentiable
  at 0, W(0) = W'(0) = F(0) = 0; these make the background matter density zero, so the matter part is a difference
  too); where W(0) + gamma_L F(0) is not 0 the metric Euler-Lagrange expression at the hole is not zero
  (`BHS1.A6.ELg_value`);
- abstract and description: the wide chart contains the horizon and the region inside it (the black-hole interior for
  s = +1; for s = -1 the white-hole region) and, for Lambda > 0, the cosmological horizon and the region beyond it;
  V2 §6 and §8 say "the horizon f = 0" in place of "the black-hole horizon";
- box and V2 §6: K ≠ 0, with the note that the Lean statements have no such hypothesis only because Lean's x/0 = 0
  makes the K = 0 case trivial (`HIL1.hilbert_variation`, `HIL1.total_action_stationary`);
- box and V2 §6: `BHW1.wide_value_ne_zero` with its parameters (s = 1, M = 1, Lambda = 0, mu_K ≠ 0, K ≠ 0, W, F as
  above, clock 2T, some admissible variation, a non-zero derivative);
- erratum box, box and table: "constrained nothing" replaced, everywhere, by "fixed the functional only at the zero
  variation" (`BHS1.A11.old_premise_zero`: the old premise holds for the zero functional and for a point evaluation);
- V2 §6: the repaired copies take `BHS1R.A7.HilbertIntegrated`, resp. `BHS1RH.A7.HilbertIntegrated`;
  `BHS1.A11.new_premise_rejects_eval` is stated for s = 1, M = 1, Lambda = 0;
- V2 §6: `FEQ1.hole_total_stationary` is stated on `HIL1.A7s.VarOKs` with symmetric δg, turned into `FEQ1.MVar` by
  `FEQ1.mvar_of_varOKs`; V2 §5: `HIL1_Matter.lean` is a copy of A7's matter part (not of the whole file);
- V2 §3: `BHS1.A5.CovariantELForm` is a named premise that no later lane proves; A6 and FEQ1 derive the equations
  from the density instead, and `FEQ1.hole_densities_zero` shows FEQ1's derived equations vanish at the hole;
- V2 §7: A22's flag is conditional ("may be") and about A7's class only.

## Changes made in round 2 (differential read against a second, independent version 2)

Each sentence below was checked against its declaration at the pin 236a6924cb before it was written.

- Domain (abstract, box, Section 3, Section 6, limits, Zenodo description): every stationarity statement is on
  `BHS1.A6.D6` (sin θ > 0), not sin θ ≠ 0; A5's explicit geometry is on `BHS1.A5.D` (sin θ ≠ 0); "off the axis" for
  BHW1's chart is now "sin θ > 0" (the set `D6 (UW M Lam)` of `BHW1.wide_total_stationary`). FAITHFUL entry 23 above.
- Non-empty classes (box, erratum box, Section 6): `HIL1.varOKs_nontrivial` holds when the chart domain is not empty
  (hypothesis `hne`); `BHS1.A11.chart_point` shows it is not empty at M = 1, Λ = 0 (the point r = 4, θ = π/2);
  `FEQ1.mvar_nontrivial` gives, on any open U, a member non-zero at a given point in every field;
  `HIL1.variation_nontrivial` and `HIL1.flat_first_variation_ne_zero` (Λ ≠ 0, K ≠ 0, flat inverse metric) show
  that Hilbert's variation is not about zero.
- Matter part (abstract, Section 5): the Lean statements of HIL1 and FEQ1's hole theorem differentiate the matter
  action itself (`∫ BHS1.A7.Phi`), not a difference; it equals the difference because the background density is 0 at
  every point (P = 0, λ = 0, Q = 1 by `BHS1.A5.Q_one` at every x, W(0) = F(0) = 0). BHW1 uses `FEQ1.dStot`, a
  difference in both parts.
- `HilbertVariation` (Section 4): no Lean theorem at the pin proves `BHS1.A6.HilbertVariation`; HIL1's
  `isELDensity_einstein` and `elDensity_unique` give uniqueness only among continuous symmetric densities; the
  stationarity theorems do not use it. Version 2 never said it was a consequence; the sentence is added so no reader
  infers it. The abstract's "no statement about gravity is cited" is now "these stationarity theorems cite no
  statement about gravity" (A6's pointwise theorem still takes the premise).
- Bifurcation sphere (limits): `BHS1H.A10.bifurcation_path`, `no_limit_Tp`, `no_limit_Tm` cited with their scope
  (Λ = 0, M > 0, the slice t = 0).
- Restated copies (Sections 5 and 6): the copies `BHS1R` / `BHS1RH` keep version 1's premise; the zero functional
  meets `BHS1R.A7.HilbertIntegrated` on the hole for every s with s^2 = 1 and every M, Λ, K
  (`BHS1.A11.new_premise_zero`), and meets the second copy's premise in `a9r_hypotheses_inhabited`'s tuple; so the
  copies' premise says nothing about gravity on the hole.
- K = 0 (box): at K = 0 Lean's x/0 = 0 also turns W(K|P|) into W(0) = 0 (`BHS1.A6.Ldens`).
- The law's own potential (Section 2 in full; abstract, box, Section 6, limits, this section and the Zenodo
  description refer to it): the integrated theorems (`HIL1.total_action_stationary`, `FEQ1.hole_total_stationary`,
  `BHW1.wide_total_stationary`, and `HIL1.A7s.action_hasDeriv`) take `Continuous W` on the whole real line. The
  law's potential `SRA1.Wlaw a0 K s = a0^2/K (-(s/a0) - log(1 - s/a0))` meets W(0) = 0 (`SRA1.Wlaw_zero`) and, for
  a0 > 0, K > 0, W'(0) = 0 (`SRA1.lg_W0`), but is not continuous on the whole line (it diverges as s rises to a0;
  Lean's log 0 = 0 makes a jump there; not itself a Lean statement). So the theorems do not cover the law's W as
  stated; a version with continuity only near 0 is not a Lean statement at the pin. Version 1 left W generic
  ("W and F are continuous functions, differentiable at 0, ..."), never calling it the law's potential; version 2
  says so explicitly.
- Abstract and description: one sentence that version 2 both corrects sentences of version 1 and reports lanes that
  landed after version 1's pin, in their own section with their ids and words.
- `hsym` is now typeset as a hypothesis name (`\texttt`), not as a Lean declaration.

## FAITHFUL entries edited

Sentences of version 1 that PNF1 graded FAITHFUL and that version 2 still edits. The audit (A17) finds every
FAITHFUL entry whose version-1 sentences are not in version 2 word for word and checks that it has a row here and is
named in the note's section "Changes from version 1".

| entry | V1 line | version 1 said | version 2 says | why |
|---|---|---|---|---|
| 1 | 11, 16 | title "..., Modulo the Hilbert Variation" | title without "Modulo the Hilbert Variation" | `HIL1.hilbert_variation` proves the variation on a chart; nothing is cited |
| 3 | 28 | abstract: "The explicit geometry, all matter variations, the chart identity, ... are Lean theorems" | abstract rewritten around the corrected claim; the same statements are in V2 §3-5 and the Zenodo description | the abstract now carries the correction, the W, F hypotheses and the limits |
| 4 | 28 | as entry 3 | as entry 3 | as entry 3 |
| 5 | 28 | as entry 3 | as entry 3 | as entry 3 |
| 8 | 29-31 | "One statement is cited, not proved: Hilbert's variation ..." | "Hilbert's variation is proved in Lean on a chart; no statement about gravity is cited" | true at version 1's pin; overtaken by HIL1 |
| 9 | 32-34 | limits: chart domain only; "the horizon and the interior are not covered" | limits: one chart; r = 0, the axis and the bifurcation sphere not covered; the wide chart covers the horizon | true at version 1's pin; overtaken by BHW1 |
| 10 | 35-36 | "Only the background with P = 0 is treated: no perturbations and no stability" | "the P = 0 sector only; no stability or uniqueness claim" (abstract); perturbations OPEN (V2 §8) | abstract rewritten; same content |
| 13 | 52 | box: Λ term "proved in Lean as Sg_line" | the box no longer carries the cited-premise item; `Sg_line` is stated in V2 §4 and the comparison table | the premise is no longer cited |
| 16 | 56-57 | box: "Not covered: the horizon and the interior; perturbations and stability" | box: "Not covered: r = 0, the axis, the bifurcation sphere; an atlas; boundary terms; the sector P ≠ 0; perturbations, stability and uniqueness" | as entry 9 |
| 20 | 89-90, 92-97 | "As written in the record (the gravity part in BHS1 A8's comparison table, the matter density in the header ...)" | adds "and in HIL1's definitions" | the gravity part now has a Lean definition (`HIL1.LEH`) |
| 21 | 98-100 | "with W(0) = W'(0) = F(0) = 0 in every theorem below" | "with W(0) = W'(0) = F(0) = 0 in every theorem below, pointwise or integrated", plus: continuity is used only by the integrated theorems; A5's `stealth_covariant` takes W(0) = F(0) = 0 and a free dW with dW(0) = 0 in place of W' | the draft of version 2 had narrowed the scope to the integrated theorems (both readers: a regression); restored for every theorem and made exact; audit A17 now checks the fixed form |
| 22 | 101-105 | "The gravity part has no Lean definition; it enters only through the cited premise" | "In version 1 the gravity part had no Lean definition. Lane HIL1 defines ..." | true at version 1's pin; overtaken by HIL1 |
| 23 | 115-121 | chart domain sentences: "r > 0, 0 < f < 1, sin θ ≠ 0 (in the matter lemmas sin θ > 0)"; "nothing here is proved there" (at the horizon) | A5's explicit geometry on r > 0, 0 < f < 1, sin θ ≠ 0 (`BHS1.A5.D`); A6's and A7's chart statements and every stationarity statement of HIL1 and FEQ1's hole theorem on r > 0, 0 < f < 1, sin θ > 0 (`BHS1.A6.D6`); BHW1 on r > 0, f < 1, sin θ > 0 | `BHS1.A5.D` is {sin θ ≠ 0}; `BHS1.A6.D6` is {sin θ > 0}, the set in `VarOKs.hKD`, `HilbertVariation`, `EinG_sds`, `hole_densities_zero` and `wide_background`; the horizon part is true at version 1's pin and overtaken by BHW1 |
| 27 | 130-131 | `stealth_covariant`: the covariant field equations ... all vanish | adds "as written by hand in the file" | the identification with (A)'s equations is the premise `CovariantELForm` (entry 28) |
| 28 | 133-134 | "at that stage the identification ... was a named premise" | "the identification ... is the named premise `BHS1.A5.CovariantELForm`. No later lane proves it: A6 and FEQ1 instead derive the equations from the density, and `FEQ1.hole_densities_zero` shows that FEQ1's derived equations vanish at the hole" | "at that stage" suggested a later lane had proved it (reader A of version 2) |
| 38 | 161-162 | "With D(x) ..., Lean (...) proves:" | adds the name `Dfv`, the jet j0, and "two statements that need no class:" | the class now matters; (a), (b) take none |
| 39 | 164-165 | (a) `first_var_line` at "Q > 0" | "Q^2 > 0" | the hypothesis is 0 < -g^ab T_a T_b, the notation of V2 §4 |
| 41 | 171-172 | no δT term ... "on the background;" | same sentence, ending with a full stop | punctuation only |
| 51 | 213 | table: "A8 adds hsym (departure D53)" | "A8 added hsym (departure D53); HIL1's `HIL1.Variation` is symmetric" | the table now reads against HIL1 |
| 54 | 219 | table: "S_H against S_grav of (5)" | "S_H against ΔS_grav of (6)" | HIL1 proves the derivative of the action difference |
| 64 | 245-246 | limits: "Chart domain only ... The horizon and the interior are not certified" | "One chart, not an atlas"; BHW1 through the horizon f = 0 | true at version 1's pin; overtaken by BHW1 |
| 66 | 250-251 | "Background only. P = 0 throughout." | "P = 0 and λ = 0 throughout" | λ = 0 is a hypothesis of every statement (second-reading observation 2) |
| 68 | 259-261 | "Cited premise ... The Einstein-Hilbert variation is not formalized here" | removed; V2 §6 states `HIL1.hilbert_variation` | true at version 1's pin; overtaken by HIL1 |
| 70 | 271-273 | MUTATE twin: "so the proofs bite"; "The archive carries the sources, ..." | "so the proofs of (a) and (b) bite; no twin of version 1 tested the class"; the archive sentence names the lanes' outputs | the twin did not test the class |

Second-reading observations 1 and 2 (empty domain for M ≤ 0, Λ ≤ 0; λ = 0 not in the abstract) are now stated
(V2 §3, abstract).

Unchanged and re-read against the Lean at the new pin (the three BHS1 files are byte-identical between the two pins):
the Lean statements of A5 (`sds_einstein`, `stealth_covariant`, `Q_one`, `Acc_zero`, `sds_free_fall`), A6's pointwise
theorems (`det_line`, `Sg_line`, `W_abs`, `W_sqrt`, the EL operators, `stealth_solves_A_hilbert`), `first_var_line`
and `chart_identity`; their sentences are version 1's except for the edits listed above, and the W, F hypotheses they
take are those of the standing scope (entry 21). The locator and D52 are unchanged.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
