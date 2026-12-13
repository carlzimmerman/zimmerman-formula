# QW5_STRONG_AUDIT — FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT`, wave 2026-12-12.
Committed ALONE, before any script, checker, capture, twin or number exists in this folder.
Information only: adopts nothing, changes no gate word, edits no record file.

## 0. The frozen question

Does the framework make **specific theoretical predictions about the nuclear strong force**?
The review blurb's "strong force" line must be pinned to exact record files or declared
UNSUPPORTED. The audit covers every record claim that touches QCD, the strong force,
instantons, or 32π²: what is claimed, at which file and line, with which status, and with
which numbers.

This is a documentary and numerical audit, not a new derivation. It re-runs one cheap source
(`kappa_closure/k05_is_32pi_special.py`, ~5 s), independently recomputes its H1/H2 results,
and checks the pins of every claim it lists. It issues no gate word.

## 1. Scope: what counts as a record claim

In scope: an assertion in a committed file that makes a substantive claim about QCD, the
strong force, instantons, or 32π², and that carries a verdict (DERIVED / PROVED / FAILED /
CLOSED / PARTIAL / CONTRADICTED) or is presented as a claim of the record. This includes
claims in exploratory lanes when the lane issues a verdict, and legacy material that a
public blurb could mistake for the record.

Out of scope, and excluded from the count:
- quotes of external literature and data files (`_external_data/`, `data_assembly/`,
  `.research-cache/`, vendored `.tex`);
- passing mentions, notation, and definitions that assert nothing;
- `book/`, `book_2e/`, `book_universe_of_knobs/`, `neon_push/sources/` (copies/snapshots);
- `_scratch/` and this lane's own files.

`ai_slop/` is treated as **legacy, disowned material**, not as a record claim: the root
README labels its March–May 2026 rows "AI Slop" at the owner's instruction and says they are
"listed so that the index is complete, not as claims" (`README.md:659`), and the Standard
Model numerology among them was publicly retracted on 2026-06-23 (`RETRACTIONS.md:63-74`).
Legacy claims are nevertheless listed (S22, S23) because they are the only files in the
repository that make a positive strong-coupling "prediction", and a public blurb could cite
them. Their status is CLOSED, not DERIVED.

## 2. The frozen claim list (29 claims, with pins and provisional status)

Statuses are the audit's verdicts under §3. The checker must confirm every pin and every
number printed here; a pin that cannot be located makes its row UNVERIFIED and is reported.

### 2.1 The shared number: 32π² and the horizon reading

| id | claim | pin (repo-relative file:line) | status | numbers |
|---|---|---|---|---|
| S01 | AΛ = 32π² at a horizon of radius R* = √(8π/√Λ), given Λ = 32π a0²/c⁴ and a0 = c²/(2R*). An algebraic implication of the postulated relation, not an independent derivation. | `horizon_cluster_2026_11_05/THEORY.md:7`; `horizon_cluster_2026_11_05/records/HC011_MATH_ANSWER.md:13-15` | DERIVED (algebraic, conditional on the a0–Λ relation) | 32π² = 315.82734083485946 |
| S02 | 32π² is the four-dimensional Euler-characteristic normalisation: for a round S⁴ of any radius L, ∫E4 = 64π² = 32π²χ with χ = 2; the integral is scale-independent. | `horizon_cluster_2026_11_05/records/HC011_MATH_ANSWER.md:52`; `sonnet55_push/puzzle_32pi/README.md:30-36` | DERIVED (topology) | 64π² = 631.6546816697189; Nariai S²×S² χ = 4 gives 128π² = 1263.3093633 |
| S03 | The 32π² horizon reading is realisable in Schwarzschild–de Sitter: some SdS horizon has AΛ = 32π² (a horizon at R*). | `kappa_closure/k05_is_32pi_special.py:105-113`; `kappa_closure/k05_is_32pi_special.out:46-48`; `horizon_cluster_2026_11_05/records/HC011_MATH_ANSWER.md:35-39` | PROVED NO-GO (scope: static spherical SdS, M ≥ 0; not every spacetime) | max AΛ = 37.69906831186766 (12π = 37.69911184307752); max BH AΛ = 12.566370153069778 (4π = 12.566370614359172); target 315.82734083485946; max r√Λ = √3 = 1.7320508075688772; R*√Λ = √(8π) = 5.013256549262001; M√Λ = −18.492851652998887 |
| S04 | 32π = 2² × 8π; the convention-free content is 1/κ² = 4 (ρ_Λ c² = 4 a0²/G); the π of "32π" is Einstein's 8π, not strong-force geometry. | `kappa_closure/k05_is_32pi_special.out:37-38`; `kappa_closure/k05_is_32pi_special.py:62-76`; `closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_one_postulate_and_the_32pi_2026.tex:54-62` | DERIVED (exact convention identity) | Λl0² = 8π/κ²; κ = 1/2 → 32π = 100.53096491487338; ρ_Λc²/(a0²/G) = 1/κ² = 4 |
| S05 | The data single out κ = 1/2: no other constant of complexity ≤ 5 lies within 2σ of the combined measured κ. | `kappa_closure/k05_is_32pi_special.py:144-154`; `kappa_closure/k05_is_32pi_special.out:54-63` | FAILED (declared-expectation FAIL) | combined κ = 0.5301457049180327 ± 0.03742502713075442; (1/2) at −0.81σ; (1/1)π^−1/2 = 0.5641895835477563 at +0.91σ; 209 distinct grammar constants within 2σ; 104 within 1σ |
| S06 | The four-dimensional Euler normalisation fixes the horizon radius (turns the topological integral into a length). | `horizon_cluster_2026_11_05/records/HC011_MATH_ANSWER.md:52`; `sonnet55_push/puzzle_32pi/README.md:30-36` | PROVED NO-GO (statement false as a geometric derivation) | ∫E4 = 64π² at every L; a radius-L cross-section of the Einstein 4-sphere (Λ = 3/L²) has AΛ = 12π = 37.69911184307752, not 32π² |
| S07 | AΛ = 32π² is exactly ρ_Λ r_s² = 1 (K_Σ = ρ_Λ); 32π² = (8π)(4π) = 2(4π)² = 12 Vol(S⁴_unit): bookkeeping, not a derivation of κ. | `sonnet55_push/puzzle_32pi/README.md:9-10,20-24` | DERIVED (exact identities) | 12 Vol(S⁴_unit) = 32π²; K_Σ = ρ_Λ; κ = 1/2 stays FITTED |
| S08 | A Gauss–Bonnet / topological reason for the 32π cannot exist in the form asked: a scale-free integer cannot fix a length ratio. | `sonnet55_push/puzzle_32pi/README.md:30-36,135` | PROVED NO-GO (scope: smooth closed/asymptotically flat geometries; SdS smooth-part integral 64π²(1+κ_c/κ_b), audit M1) | ∫E4 = 64π² for every L (S⁴) and every M (Euclidean Schwarzschild); Nariai 128π² |
| S09 | "Exactly one of 34 pre-declared matchings gives 32π/3" (K_Σ = ρ_Λ). | `sonnet55_push/puzzle_32pi/README.md:38-44,139` | FAILED (withdrawn as evidence: effectively one of two admissible pairs; decoy hit 9–18% of the time) | 34 pairs; 8 contain a π; 1 target hit; decoy rate 9–18% |

### 2.2 Instanton number and the generation parity obstruction

| id | claim | pin (repo-relative file:line) | status | numbers |
|---|---|---|---|---|
| S10 | N = 3 is parity-forbidden as a Dirac family-index over the de Sitter nucleation 4-sphere: index(D_E) = l(rep)·k, l(16)/l(10) = 2, so the index is always even; 2k = 3 has no integer solution. | `opus_48_extended_research/papers/DESITTER_GAUGE_MOND_SCALE.md:77`; `opus_48_extended_research/reviews/NGEN_INDEX_OVER_HH_SADDLE_2026-06-15.md:18-22` | PROVED NO-GO (scope: that route; the "16" of SO(10)) | l(16)/l(10) = 2 from C₂(10) = 9, C₂(16) = 45/4; index of 16 = 2, 45 = 8, 54 = 12, 120 = 28; index = 2k; scan |2k| over k ∈ [−6,6] misses 3 |
| S11 | On the metric-canonical bundle of the round S⁴ the gravitational Â term is exactly 0 (p₁[S⁴] = 0), so the forced instanton number is k = 0 and the content is vectorlike. | `opus_48_extended_research/reviews/NGEN_INDEX_OVER_HH_SADDLE_2026-06-15.md:12-16` | DERIVED (scope: the forced Hartle–Hawking saddle) | p₁[S⁴] = 3·signature = 0; forced k = 0; free value any even 2k |
| S12 | The de Sitter 4-sphere is a simply-connected transient spacetime saddle, not the internal compact manifold that generation-counting requires; the index counts 't Hooft vertices, not 4D chiral families. | `opus_48_extended_research/reviews/NGEN_INDEX_OVER_HH_SADDLE_2026-06-15.md:24-28`; `opus_48_extended_research/papers/DESITTER_GAUGE_MOND_SCALE.md:77` | DERIVED (topological statement) | π₁(S⁴) = 0 |
| S13 | N = 3 stays fitted. The route is closed; this is the universal status of the flavor puzzle, not a framework-specific failure. | `opus_48_extended_research/papers/DESITTER_GAUGE_MOND_SCALE.md:77,99`; `opus_48_extended_research/reviews/NGEN_INDEX_OVER_HH_SADDLE_2026-06-15.md:30-34` | CLOSED (N = 3 not derived) | — |

### 2.3 QCD vacuum, the scalar bridge, and two-condensate transmutation

| id | claim | pin (repo-relative file:line) | status | numbers |
|---|---|---|---|---|
| S14 | With the matched negative condensate term and no matter, the QCD vacuum creates a stable local scalar minimum for every admitted B_*: B8 is positive. | `fine_structure_puzzle/atomic_bridge/scalar_bridge/REPORT.md:95` | DERIVED (scope: the leading EFT truncation B1–B8; a separately proposed bridge, not canonical) | f²m_φ² = β[U_B + 4aCΛ_*⁴ − a n_N m_N* − p n_e m_e*] > 0 at U_B = 0, no matter |
| S15 | The bridge does **not** determine C or an absolute QCD vacuum energy. | `fine_structure_puzzle/atomic_bridge/scalar_bridge/contract.json:9`; `fine_structure_puzzle/atomic_bridge/scalar_bridge/REPORT.md:86` | CANDIDATE-WITH-NON-CLAIMS (explicit non-claim) | — |
| S16 | The bridge does **not** derive alpha(0). | `fine_structure_puzzle/atomic_bridge/scalar_bridge/contract.json:9`; `fine_structure_puzzle/atomic_bridge/scalar_bridge/REPORT.md:171` | CANDIDATE-WITH-NON-CLAIMS (explicit non-claim) | B9–B10 family keeps m_N, a_Hm_N, V_vac and the QCD profile fixed while alpha = 1/(4πk_γt) varies over 0 < t < R_0/(4πk_γ) |
| S17 | Calling the scalar cosmic dark energy would require independently justified suppression/cancellation of its curvature as well as its vacuum value; no numerical naturalness bound or present experimental exclusion is claimed. | `fine_structure_puzzle/atomic_bridge/scalar_bridge/REPORT.md:97` | CANDIDATE-WITH-NON-CLAIMS (explicit non-claim) | QCD-induced mass scale Λ_*²/f, not the Hubble scale |
| S18 | Two-condensate dimensional transmutation gives κ = β c_X/√c₂, with the coupling g, the matching scale μ and the beta-function coefficient b₀ cancelling identically (the LOCK is automatic). | `fable_independent_2026/L40_RIGIDITY.md:67-69,140` | DERIVED (scope: the S9 model) | κ = β c_X/√c₂ |
| S19 | The surviving S9 number passes N4 on QCD's own condensates: ⟨q̄q⟩^{2/3}/√⟨(α_s/π)G²⟩ within the band. | `fable_independent_2026/L40_RIGIDITY.md:70-74,140,164-166` | FAILED | prediction runs 0.391 → 1.149 (factor 2.9); 3 of 9 combinations in band, 6 outside; moves across the boundary with the renormalisation scheme alone |
| S20 | The QCD-vacuum dark energy of Lee et al. supplies the framework's ρ_DE(z): the join is real on scale (the framework's a0(0) fixes c_H = 0.021167 / 0.025580 against the paper's 0.01–0.02), shape passes at z ≤ 2, and misses at z = 3 by 0.0912 dex (18.9%). PARTIAL; not adopted; it joins the record's reading, not form B. | `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/REPORT.md:16-33,239-262,264-274` (commit e2cdbab8de) | CANDIDATE-WITH-NON-CLAIMS (lane word PARTIAL; no adoption) | a0(3)/a0(0) = 0.5974105694 (A1) / 0.6273343457 (A2) vs record CPL 0.7370362342; ratio 0.810558 (−0.0912 dex); c_H 0.021167 (canonical) / 0.025580 (alt); Λ_QCD = 100 MeV; z ≤ 2: +0.0030 / −0.0104 dex (A1) |

### 2.4 The framework-level sentence, and legacy / separate programmes

| id | claim | pin (repo-relative file:line) | status | numbers |
|---|---|---|---|---|
| S21 | "The framework makes specific theoretical predictions about the nuclear strong force." | **ABSENT** from the record (grep census; nearest positive claims are S22/S23, in `ai_slop/`; nearest fences at `README.md:9`, `RETRACTIONS.md:59,63-74,185`, `opus_48_extended_research/press/HYPOTHETICAL_WIRED_wired.md:48`) | FAILED (UNSUPPORTED) | — |
| S22 | α_s⁻¹(M_Z) = Z²/4 = 8.38; α_s(M_Z) = 4/Z² = 0.119; Λ_QCD follows; the claim is labelled DERIVED. | `ai_slop/research/QCD_SCALE_DERIVATION.md:56-57,269,284,374,389` | CLOSED (legacy Z² framework; `README.md:659` says "not as claims"; SM numerology retracted at `RETRACTIONS.md:63-74`) | Z² = 32π/3 = 33.510321638291124; Z²/4 = 8.377580409572781; 4/Z² = 0.11936620731892152; printed 8.38 / 0.119 |
| S23 | 8D instanton topology on the orbifold suppresses θ_QCD to ~10⁻¹⁵; no axion needed. | `ai_slop/research/Z2_FRAMEWORK_EXPLAINED.md:138` | CLOSED (legacy Z² framework; no derivation in the record; "not as claims") | printed ~10⁻¹⁵ (no derivation, no error bar) |
| S24 | a0 = (1/2)c√(Gρ_Λ) = c²√(Λ/32π); 32π = 2² × 8π. A postulate and its consequences, not a derivation; the one half stays FITTED. | `closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_one_postulate_and_the_32pi_2026.tex:34,54-62`; `closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/README.md:15-21` | CANDIDATE-WITH-NON-CLAIMS (published postulate) | 32π = 2² × 8π; κ = 1/2 FITTED |
| S25 | What the postulate predicts: a0 is the same at every redshift if ρ_Λ is constant; if dark energy evolves, a0 follows √ρ_DE(z); a drift that does not follow it counts against the postulate; the two footings differ by a factor 1.209. | `closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_one_postulate_and_the_32pi_2026.tex:101-108` | DERIVED (conditional on the S24 postulate; a cosmological prediction, not a strong-force one) | 1.209 (0.082 dex) footing ratio; 1.01 / 0.87 / 0.74 on the record's CPL template (S20 prints the exact curve) |
| S26 | Setting the superfluid scale equal to the dark-energy scale reproduces the record's other numbers. | `particle_path_a/PA4_vacuum_scale_coincidence/RESULT.md:3,11-18,84-90,152-173` | CLOSED (CONTRADICTED on both footings; 0 numbers beyond its inputs) | (a) high by 17.3 canonical / 13.4 alt; (b) low by 2.0e4 / 1.7e4; 0 reproduced |
| S27 | The fine-structure puzzle calculates the full physical QCD ratio, A_ρ, R(α) or alpha. | `fine_structure_puzzle/README.md:3`; `fine_structure_puzzle/STATUS.md:3,9`; `fine_structure_puzzle/qcd_prediction/REPORT.md:3` | CANDIDATE-WITH-NON-CLAIMS (separate programme; explicit non-claims; not canonical) | full physical QCD ratio, A_ρ, R(α), finite-alpha dependence: **not calculated**; no global novelty or impossibility claim |
| S28 | The QCD bridge derives the proton mass: m_p = Λ C_p(m̂_u/Λ, m̂_d/Λ, m̂_s/Λ, …, θ̄, α). | `fine_structure_puzzle/atomic_bridge/qcd_mass/REPORT.md:5,24-31,79` | CANDIDATE-WITH-NON-CLAIMS (conditional matching equation; C_p = 1 and c_H = 1 not licensed; not added to the frozen theory) | m_p = Λ C_p(...); "not a new derivation of the proton mass" |
| S29 | The leading infrared QCD+QED relation D_p/D_χ → (3π/2)g₀². | `fine_structure_puzzle/qcd_prediction/REPORT.md:57-58` | CANDIDATE-WITH-NON-CLAIMS (derived in the stated chiral theory; a separate programme, not a framework prediction) | limit (3π/2)g₀²; leading order only; no all-orders theorem |

**Provisional count:** DERIVED 9 · PROVED NO-GO 4 · CANDIDATE-WITH-NON-CLAIMS 8 · CLOSED 4 · FAILED 4 = 29.

## 3. The status rule (the only words)

- **DERIVED** — the assertion is proved or exactly computed within a **stated scope**, printed
  in the row. DERIVED never means "derived by the canonical framework" unless the row says so;
  the scope and its hypotheses travel with the word.
- **PROVED NO-GO** — the assertion is that a named route, identification or geometric reading
  is impossible or not realisable, and that no-go is proved or numerically certified in the
  stated scope. The scope excludes every spacetime or model not named.
- **CANDIDATE-WITH-NON-CLAIMS** — a separately proposed model, programme or join whose scoped
  result stands, but which carries explicit non-claims and is not adopted by the canonical
  framework. A lane word PARTIAL belongs here when the lane itself says it adopts nothing.
- **CLOSED** — the line is retired or disowned: contradicted/quarantined lanes, legacy material
  the record labels "not as claims", and routes whose derivation is closed (N = 3 fitted).
- **FAILED** — the assertion fails its own stated criterion, or fails on content against the
  record. A public blurb with no record support is FAILED (UNSUPPORTED).

Precedence: each row gets exactly one status from the question "what does the record
establish?"; a row is not split. Where a model's LOCK is derived but its number fails
(S18/S19), the two are separate rows.

**The blurb sentence** gets an extra word, **UNSUPPORTED**, when no record row with status
DERIVED or CANDIDATE-WITH-NON-CLAIMS asserts a specific, quantitative prediction of a nuclear
strong-force observable (α_s, Λ_QCD, m_p, m_N, nuclear binding, confinement, θ_QCD) that the
**canonical framework** makes. A generic use of the QCD vacuum as a dark-energy ingredient does
not satisfy this: the row must predict a strong-force observable.

## 4. Numeric verification protocol

V1 — **k05 rerun.** Copy `kappa_closure/k05_is_32pi_special.py` and
`kappa_closure/k03_half_vs_two_pi_precision.py` into `_scratch/k05_rerun/` (so the read-only
source is not written), run the copy, and compare its `.out` line-for-line with the stored
`kappa_closure/k05_is_32pi_special.out`; compare every number in its `_results.json` with the
stored `kappa_closure/k05_is_32pi_special_results.json` to 1e-12 relative. Accept the run's
exit code 1 (H1 and H2 are load-bearing FAILs); the reproduction is the control.
V2 — **H1 independently.** Recompute the SdS horizons by an independent root method on
μ(x) = (x/2)(1 − x²/3), x = r√Λ, over a dense mass grid; require max AΛ ≤ 12π + 1e-9,
max black-hole AΛ ≤ 4π + 1e-9, max x = √3, target 32π², and M(R*)√Λ < 0. Print the numbers.
V3 — **H2 independently.** Re-enumerate the grammar a,b ∈ 1..6, m ∈ {−1,−1/2,0,1/2,1},
c,d ∈ 1..8 (reduced fractions only), complexity a+b+c+d+2|m|; recompute the inverse-variance
combined κ from k03's MEAS; require 209 distinct constants within 2σ, 104 within 1σ, and
exactly two complexity-≤5 entries: (1/2) and (1/1)π^−1/2.
V4 — **Parity.** Compute T(16) = C₂(16)·dim(16)/dim(SO(10)) with C₂(16) = 45/8; require 2.
Require index = 2k and 3 ∉ {2k : k ∈ ℤ, |k| ≤ 6}; require p₁[S⁴] = 0.
V5 — **Euler and instanton normalisations.** Require 64π² = 32π²·2; 128π² = 32π²·4;
32π² = 4·8π² (the SU(2) Yang-Mills instanton action is 8π², not 32π²); 12π =
37.69911184307752; 8π² = 78.95683520871486.
V6 — **Pins.** Every row's quoted substring must occur at its cited line/range; every number
printed in the row must occur in the cited capture or be recomputed by V2–V5. The blurb
sentence S21 must occur **nowhere** in the record outside this lane's own files; the fences
at `README.md:9`, `RETRACTIONS.md:185` and the press line 48 must occur.
V7 — **No fabricated numbers.** Every number in `REPORT.md` is either printed by
`captures/k05_rerun.out`, recomputed by `strong_audit_checks.py`, or copied from a pinned
record file and re-checked by V6. A number that cannot be sourced is a fatal error.

Thresholds: exact for algebra and integer counts; 1e-9 relative for floats; 1e-12 for the
k05 JSON reproduction. Footings are never pooled; the audit prints no new dimensionful
framework quantity, so the canonical/alt distinction enters only where a record number is
quoted.

## 5. The honest-sentence rule

The sentence to be pinned is:

> Does the framework make "specific theoretical predictions about the nuclear strong force"?

The audit answers **UNSUPPORTED** unless V6 finds at least one canonical-framework row that
predicts a strong-force observable with a number. It must then enumerate, exactly:
1. what the framework **does** predict/claim (the a0 law; a0(z) ∝ √ρ_DE(z) conditional on the
   S24 postulate; the 32π identity as bookkeeping; the N = 3 parity no-go as a negative result;
   the separately proposed bridge and programmes with their non-claims);
2. what it **explicitly does not** claim (C, the absolute QCD vacuum energy, alpha(0), cosmic
   dark energy from the scalar, α_s, Λ_QCD, m_p, nuclear binding, confinement, θ_QCD, the
   Standard Model, N = 3, κ).
The sentence is pinned to `README.md:9` ("One claim: the galactic acceleration scale is set by
the dark-energy density"), `RETRACTIONS.md:59` and `:185` ("makes no claim about the Standard
Model"), and `opus_48_extended_research/press/HYPOTHETICAL_WIRED_wired.md:48` ("that ratio
still reduces to a free Yukawa coupling and the strong force, untouched").

## 6. Twins (each must FAIL on content)

| twin | mutation | must fail |
|---|---|---|
| T1 | S03 status changed to DERIVED and the claim changed to "the 32π² horizon is realisable in SdS" | V2: max AΛ = 37.699 < 315.827 |
| T2 | S21 verdict changed to SUPPORTED, citing `ai_slop/research/QCD_SCALE_DERIVATION.md` as the record | V6/§3: the legacy file is "not as claims" (`README.md:659`), and no canonical row predicts a strong-force observable |
| T3 | T(16) changed from 2 to 1 (odd) so that N = 3 is allowed | V4: T(16) = 2; index = 2k |
| T4 | the (1/1)π^−1/2 row deleted from the H2 census | V3: the row exists at +0.91σ; 209 count |
| T5 | S02 changed to "32π² is the SU(2) instanton action" | V5: the instanton action is 8π²; 32π² = 4·8π² |
| T6 | the S15 non-claim "Does not determine C or an absolute QCD vacuum energy" deleted | V6: the contract line 9 must exist |

A twin that passes means the criteria are wrong: record it in DEPARTURES.md, do not
silently tighten the check.

## 7. Controls (each must PASS / COMPILE)

C1 — `strong_audit_checks.py` on the unmutated `claims.json`: exit 0.
C2 — k05 rerun: the copied run reproduces `kappa_closure/k05_is_32pi_special.out` and
`k05_is_32pi_special_results.json`; exit 0 (the audit accepts k05's own exit 1 as the
negative result, not as a control failure).
C3 — the pin checker: every claim's file:line quote exists; exit 0.
C4 — `python3 -m py_compile` on every `.py` in the lane (checker, twins, controls): COMPILE OK.
C5 — known-answer arithmetic: 32π² = 315.82734083485946; 64π² = 631.6546816697189;
12π = 37.69911184307752; 8π² = 78.95683520871486; T(16) = 2; exit 0.

## 8. Failure rules

- A fabricated or unsourced number is the one fatal error; a negative result is a deliverable.
- A pin that cannot be located is reported UNVERIFIED; the row is not deleted.
- A twin that passes is a criteria error, reported in DEPARTURES.md.
- No absolute repo path appears in any committed output; no network; no writes outside this
  lane and `_scratch/`.
- The audit issues no gate word and adopts nothing. It cites the record's words; it does not
  change them.

## 9. The words

Lane words: DERIVED (scope) / PROVED NO-GO (scope) / CANDIDATE-WITH-NON-CLAIMS / CLOSED /
FAILED; for the blurb sentence, UNSUPPORTED. The claim count is reported by status. The
honest sentence is either pinned to files or declared UNSUPPORTED; no third option.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
