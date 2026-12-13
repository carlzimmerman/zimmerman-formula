# QW5_STRONG_AUDIT — REPORT

**Status: AUDIT COMPLETE.** 29 record claims touching QCD, the strong force, instantons or
32π², each pinned to file and line and assigned one status. **The review blurb's sentence —
"the framework makes specific theoretical predictions about the nuclear strong force" — is
UNSUPPORTED.** The framework makes no such prediction. k05's H1 and H2 are re-run and
independently recomputed: both FAIL, exactly as declared.

Claim count by status:

| status | count | ids |
|---|---|---|
| DERIVED (scope printed) | 9 | S01 S02 S04 S07 S11 S12 S14 S18 S25 |
| PROVED NO-GO (scope printed) | 4 | S03 S06 S08 S10 |
| CANDIDATE-WITH-NON-CLAIMS | 8 | S15 S16 S17 S20 S24 S27 S28 S29 |
| CLOSED | 4 | S13 S22 S23 S26 |
| FAILED | 4 | S05 S09 S19 S21 |
| **total** | **29** | |

Checker: **16/16 PASS** (`captures/checker.out`). Twins: **6/6 FAIL on content**
(`captures/twins.out`). Controls: **5/5 PASS/COMPILE** (`captures/controls.out`). k05 rerun:
**76/76 output lines identical**, every JSON number equal to 1e-12, k05 exit 1 (its
load-bearing H1/H2 FAILs) (`captures/k05_rerun.out`, `k05_repro_results.json`).

## 1. The honest sentence, pinned

> **No.** The framework makes no specific theoretical prediction about the nuclear strong
> force.

The record's own words, not this lane's:

- `README.md:9` — "**One claim: the galactic acceleration scale is set by the dark-energy
  density.**"
- `RETRACTIONS.md:185` — "**makes no claim about the Standard Model.**" (the same document at
  `:59` says "a theory of **gravity and the dark sector**, **not a theory of everything**").
- `opus_48_extended_research/press/HYPOTHETICAL_WIRED_wired.md:48` — "that ratio still reduces
  to a free Yukawa coupling and the strong force, untouched."
- `opus_48_extended_research/papers/DESITTER_GAUGE_MOND_SCALE.md:77` — "**The Standard Model
  is not produced**"; the one family-index route to N = 3 is a parity obstruction.

The blurb phrase occurs nowhere in the record as an affirmative claim. The only occurrence is
its own denial, in `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md:85` ("Any public
claim that the framework 'predicts the nuclear strong force' is unsupported"). The sentence is
therefore **UNSUPPORTED**, not merely unproved.

## 2. What the framework does predict / claim

1. **The a0 law and its one claim.** g_obs² − g_bar² = a0 g_bar, a0 = κ c √(G ρ_Λ),
   κ = 1/2 **FITTED**; a0 = c H_Λ/Z, Z = √(32π/3) = 5.78881; canonical a0 = 9.3603e-11 m/s²,
   alt a0 = 1.1312e-10 m/s², never pooled (`README.md:9`;
   `opus_48_extended_research/papers/DESITTER_GAUGE_MOND_SCALE.md:10`).
2. **The a0(z) prediction, conditional on the EQN1 postulate.** If ρ_Λ is constant, a0 is the
   same at every redshift; if dark energy evolves, a0 follows √ρ_DE(z); a drift that does not
   follow it counts against the postulate. The two footings differ by a factor 1.209
   (`closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_one_postulate_and_the_32pi_2026.tex:101-106`;
   `.../README.md:90`). The record's CPL table is 1.01 / 0.87 / 0.74 at z = 1 / 2 / 3
   (`qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/REPORT.md:97-99`). **This is a cosmological
   prediction, not a strong-force one.**
3. **The 32π bookkeeping identities.** 32π = 2² × 8π; the content is 1/κ² = 4; 32π² = (8π)(4π)
   = the four-dimensional Euler normalisation; AΛ = 32π² at R* = √(8π/√Λ) is an implication of
   the a0–Λ relation, not an independent derivation (S01, S04, S07). These are identities, not
   predictions.
4. **The N = 3 parity no-go.** The Dirac family-index over the de Sitter nucleation 4-sphere
   reduces to l(16)·k = 2k, always even; N = 3 is odd and therefore unreachable by that route,
   which is also the wrong object (S10–S13). This is a negative result.
5. **The scalar bridge's B8 conditional stability.** In a separately proposed leading EFT, the
   QCD vacuum creates a stable local scalar minimum for every admitted B_* when U_B = 0 and no
   matter is present (S14). The same document's non-claims are explicit (S15–S17).
6. **The QCD-DE join's measured coefficient.** In a candidate background, the framework's
   a0(0) fixes c_H = 0.021167 (canonical) / 0.025580 (alt), against the paper's stated
   0.01–0.02; the shape is delivered at z ≤ 2 and missed at z = 3 by 0.0912 dex (18.9%),
   word PARTIAL, not adopted (S20).
7. **The fine-structure programme's conditional QCD+QED ratio.** D_p/D_χ → (3π/2)g₀² in the
   stated chiral theory, leading order only — a separate programme, with alpha explicitly
   uncalculated (S27–S29 in `claims.json`).

## 3. What it explicitly does not claim

- **Does not determine C or an absolute QCD vacuum energy** —
  `fine_structure_puzzle/atomic_bridge/scalar_bridge/contract.json:9`; `.../REPORT.md:86`.
- **Does not derive alpha(0)** — same contract line; `REPORT.md:171`.
- **Calling the scalar cosmic dark energy would require independently justified
  suppression/cancellation of its curvature as well as its vacuum value; no numerical
  naturalness bound or present experimental exclusion is claimed** — `REPORT.md:97`.
- **Does not claim α_s, Λ_QCD, the proton mass, m_p/m_e, nuclear binding, confinement or
  θ_QCD.** No canonical row in the 29 predicts any of these. The only files that present a
  positive strong-force derivation **as the framework's** are the legacy `ai_slop/` ones
  (S22, S23), which the record labels "not as claims" (`README.md:659`) and whose Standard
  Model numerology it publicly retracted (`RETRACTIONS.md:63-74`, including `m_p/m_e` at
  `:70`). The fine-structure programme's conditional QCD+QED relations (S27–S29) are a
  separate programme, with alpha explicitly uncalculated and no claim of canonical status.
- **Does not produce the Standard Model or N = 3** —
  `DESITTER_GAUGE_MOND_SCALE.md:77`; `NGEN_INDEX_OVER_HH_SADDLE_2026-06-15.md:12`.
- **Does not derive κ** — k05's reading; L40's verdict table; κ = 1/2 stays FITTED.

## 4. The claim table (29 rows)

Full machine-readable table with every quote and number: `claims.json` (built by
`build_claims.py`). `pi` = 32π²-group, `in` = instanton/parity, `qv` = QCD vacuum/bridge,
`fw` = framework/legacy.

| id | status | claim (condensed) | pin |
|---|---|---|---|
| S01 | DERIVED | AΛ = 32π² at R*, algebraic implication of the a0–Λ relation | `horizon_cluster_2026_11_05/THEORY.md:7`; `.../HC011_MATH_ANSWER.md:13-15` |
| S02 | DERIVED | 32π² is the 4-D Euler normalisation: ∫E4 = 64π² = 32π²χ, χ = 2, scale-independent | `HC011_MATH_ANSWER.md:52`; `sonnet55_push/puzzle_32pi/README.md:30-31` |
| S03 | PROVED NO-GO | the 32π² horizon is realisable in SdS | `kappa_closure/k05_is_32pi_special.py:105-113`; `.out:46-48`; `HC011:35-39` |
| S04 | DERIVED | 32π = 2²×8π; content 1/κ² = 4; π is Einstein's 8π | `k05...out:37-38`; `EQN1...tex:60` |
| S05 | FAILED | data single out κ = 1/2 among complexity ≤ 5 | `k05...py:144-152`; `.out:54-62` |
| S06 | PROVED NO-GO | Euler normalisation fixes the horizon radius | `HC011:52`; `sonnet55...:30-33` |
| S07 | DERIVED | AΛ = 32π² ⇔ ρ_Λ r_s² = 1; 32π² = (8π)(4π) = 12 Vol(S⁴_unit) | `sonnet55...:12,15,21` |
| S08 | PROVED NO-GO | Gauss–Bonnet cannot fix a scale; topological invariant is scale-free | `sonnet55...:9-10,31-33,135` |
| S09 | FAILED | "exactly one of 34 matchings gives 32π/3" (withdrawn as evidence) | `sonnet55...:38-41,139` |
| S10 | PROVED NO-GO | N = 3 parity-forbidden: index = l(16)·k = 2k, always even | `DESITTER...:77`; `NGEN...:18-22,27-31` |
| S11 | DERIVED | forced k = 0 on the round S⁴ (p₁[S⁴] = 0), vectorlike | `NGEN...:18-22` |
| S12 | DERIVED | S⁴ is simply connected, not an internal generation manifold | `NGEN...:33-34`; `DESITTER...:77` |
| S13 | CLOSED | N = 3 stays fitted; route closed | `DESITTER...:77,99`; `NGEN...:30-31` |
| S14 | DERIVED | QCD vacuum stabilises the scalar minimum (B8 > 0) | `scalar_bridge/REPORT.md:95` |
| S15 | CANDIDATE-WITH-NON-CLAIMS | does not determine C or an absolute QCD vacuum energy | `scalar_bridge/contract.json:9`; `REPORT.md:86` |
| S16 | CANDIDATE-WITH-NON-CLAIMS | does not derive alpha(0) | `contract.json:9`; `REPORT.md:171` |
| S17 | CANDIDATE-WITH-NON-CLAIMS | calling the scalar cosmic DE needs independent suppression; no bound claimed | `REPORT.md:97` |
| S18 | DERIVED | two-condensate LOCK: κ = β c_X/√c₂, g/μ/b₀ cancel | `fable_independent_2026/L40_RIGIDITY.md:67-69,140` |
| S19 | FAILED | S9's number passes N4 on QCD condensates | `L40...:70-74,164-166` |
| S20 | CANDIDATE-WITH-NON-CLAIMS | QCD-DE join: c_H fixed, z ≤ 2 shape pass, z = 3 miss 18.9%; PARTIAL, not adopted | `QW5_QCD_DE_JOIN/REPORT.md:16-33,40-41,101-102,239-242,260-262,266-268` |
| S21 | FAILED (UNSUPPORTED) | "the framework makes specific theoretical predictions about the nuclear strong force" | **absent**; denial only at `FINAL_CLOSURE_2026_12_12.md:85` |
| S22 | CLOSED | α_s⁻¹ = Z²/4 = 8.38; α_s = 4/Z² = 0.119; Λ_QCD "derived" | `ai_slop/research/QCD_SCALE_DERIVATION.md:56-57,269,284,374,389` |
| S23 | CLOSED | 8D instanton suppresses θ_QCD to ~10⁻¹⁵ | `ai_slop/research/Z2_FRAMEWORK_EXPLAINED.md:138` |
| S24 | CANDIDATE-WITH-NON-CLAIMS | a0 = ½c√(Gρ_Λ) = c²√(Λ/32π), a postulate; κ FITTED | `EQN1...tex:34,60`; `README.md:20-21` |
| S25 | DERIVED | a0 constant if ρ_Λ constant, else ∝ √ρ_DE(z); footings differ by 1.209 | `EQN1...tex:101-106`; `README.md:90`; `QW5_QCD_DE_JOIN/REPORT.md:97-99` |
| S26 | CLOSED | superfluid scale = DE scale reproduces the record's numbers | `particle_path_a/PA4.../RESULT.md:3,13-18` |
| S27 | CANDIDATE-WITH-NON-CLAIMS | FSP calculates the full QCD ratio / A_ρ / R(α) / alpha | `fine_structure_puzzle/README.md:3`; `STATUS.md:3,9`; `qcd_prediction/REPORT.md:3` |
| S28 | CANDIDATE-WITH-NON-CLAIMS | QCD bridge derives m_p = Λ C_p(...) | `atomic_bridge/qcd_mass/REPORT.md:24-26,79` |
| S29 | CANDIDATE-WITH-NON-CLAIMS | D_p/D_χ → (3π/2)g₀² | `qcd_prediction/REPORT.md:57-58` |

The six `fine_structure_puzzle` files used by S14–S17 and S27–S29 are **untracked in the
worktree** (not in HEAD); their rows carry "worktree-only source (not in HEAD)" and are pinned
by content only. The checker's V6f enforces this declaration. This is a provenance finding
(D3), not a status change: they were CANDIDATE-WITH-NON-CLAIMS before and remain so.

## 5. k05 H1 and H2, re-run and independently recomputed

**V1 — reproduction.** k05 was copied to `_scratch/k05_rerun/` (the read-only source is never
written), run for 5.8 s, and compared with the stored record: **76/76 output lines identical**;
`checks` equal; every number in `_results.json` equal to 1e-12; k05 exits 1 because its two
load-bearing checks FAIL, as declared. This is the control, not a failure. The committed
`captures/k05_rerun.out` is that raw output with the lane termination line appended; the raw
copy lives in `_scratch/k05_rerun/` and is the comparison target.

**H1 [HEADLINE] — the 32π² horizon is not realisable in SdS.** The independent scan (200,002
masses with horizons, cubic roots) and the analytic bound μ(x) = (x/2)(1 − x²/3) ≥ 0 give:

| quantity | value |
|---|---|
| max AΛ over every SdS horizon | **37.69906831186766** (12π = 37.69911184307752) |
| max AΛ over black-hole horizons | **12.566370153069778** (4π = 12.566370614359172) |
| target | **315.82734083485946** (32π²) |
| max r√Λ | **1.7320508075688772** (√3) |
| R*√Λ | **5.0132565492620005** (√(8π)) |
| M√Λ needed at R* | **−18.492851652998887** (negative mass) |

**H1 FAILS as declared.** The record's own HC011 gives the same number, μ = −18.49285
(`horizon_cluster_2026_11_05/records/HC011_MATH_ANSWER.md:39`). The near-Nariai SdS hole whose
surface gravity is a0 has x_b = 0.9052257146978391, M/M_Nariai = 0.9869523914096905,
AΛ = 10.297306242974512 — not a horizon at R* (`k05_is_32pi_special_results.json`).

**The dispatch's number is wrong and is not used.** The lane brief quoted M√Λ = −4.87 for a
horizon at R*. The record and the rerun give **−18.492851652998887** (k05 `.out:48`;
HC011:39). A factor-3.8 discrepancy; see D2.

**H2 — the data do not single out 1/2.** Independent re-enumeration of the same grammar
(a,b ∈ 1..6; m ∈ {−1,−1/2,0,1/2,1}; c,d ∈ 1..8, reduced fractions; complexity
a+b+c+d+2|m|), with the inverse-variance combination of k03's two measurements:

| quantity | value |
|---|---|
| combined κ | **0.5301457049180327 ± 0.03742502713075442** |
| (1/2) | 0.5000 at **−0.81σ** |
| (1/1)π^−1/2 | **0.5641895835477563** at **+0.91σ** (complexity 5) |
| distinct grammar constants within 2σ | **209** |
| within 1σ | **104** |
| complexity ≤ 5 within 2σ | exactly two: (1/2) and (1/1)π^−1/2 |

**H2 FAILS as declared.** The one rival of complexity 5 is π^−1/2; the census's 209/104 counts
are reproduced exactly. The combination assumes the two k03 measurements are independent, as
k05 and k03 do; this audit repeats the assumption, it does not endorse it (D8).

**Reading (k05's own).** `32π` carries no geometry beyond the integer 4 = 1/κ²; its π is
Einstein's 8π. The horizon reading describes a horizon no spacetime with this Λ can have, and
the data cannot pick 1/2 out of the simple constants around it. The one-half can only come from
dynamics — which k01–k04 show the present action class does not supply
(`kappa_closure/k05_is_32pi_special.out:74`).

## 6. The one genuine shared number: 32π², and the parity obstruction

32π² is genuinely shared by three statements, all identities:

1. **The framework's area relation.** AΛ = (4πR*²)(8π/R*²) = 32π² at R* = √(8π/√Λ), given
   Λ = 32πa0²/c⁴ and a0 = c²/(2R*) (S01).
2. **The four-dimensional Euler normalisation.** For a round S⁴ of any radius L,
   E4 = 24/L⁴, volume = 8π²L⁴/3, so ∫E4 = 64π² = 32π²χ with χ = 2, at every L; the integral is
   scale-independent (S02; `HC011:52`). The Nariai S²×S² carries 128π² (χ = 4).
3. **Four times the Yang–Mills instanton action.** The SU(2) instanton action is 8π²|k|, so
   32π² = 4 × 8π². **32π² is not the instanton normalisation**; the instanton enters the parity
   argument separately, as the integer winding k multiplied by T(16) = 2.

The shared number is **bookkeeping, not a bridge to the strong force**:

- The geometric reading of 32π² is closed: the Euler integral is scale-free and cannot fix a
  radius (S06); the SdS horizon reading is realisable only with a negative mass (S03), and
  every SdS horizon has AΛ ≤ 12π (H1).
- The instanton parity obstruction is a no-go: index(D_E) = l(16)·k with
  l(16)/l(10) = 2 from C₂(10) = 9, C₂(16) = 45/4; T(16) = C₂·16/45 = 2; the index is always
  even (2k), and 3 is not in the reachable set |2k| over k ∈ [−6,6] (S10). The forced
  metric-canonical bundle on the round S⁴ has p₁[S⁴] = 3·signature = 0, so k = 0 and the
  content is vectorlike (S11). The S⁴ is also simply connected — a spacetime saddle, not an
  internal manifold — so the index counts 't Hooft vertices, not 4D families (S12).
- The record's own audit of the 32π² puzzle reaches the same conclusion: "I found no
  Gauss–Bonnet (or other topological) reason, and I can show that none can exist in the form
  asked … Nothing beyond the ½ (the fitted κ) is explained"
  (`sonnet55_push/puzzle_32pi/README.md:9-15`); κ = 1/2 stays FITTED (`:84,102,120,128,131`).
- **Correction to `FINAL_CLOSURE_2026_12_12.md:71-85`:** it calls the 32π² reading
  "instanton/Euler". Strictly, 32π² is the Euler characteristic normalisation; the Yang–Mills
  instanton action is 8π². The parity argument uses the instanton number, not 32π². This is a
  wording correction only; no gate word changes (D4).

## 7. The "strong force" line: what a blurb may have misread

The only files in the repository that make a positive, quantitative strong-coupling claim are
legacy `ai_slop/research/` files from the earlier Z² framework (last touched 2026-06-01):

- `α_s⁻¹(M_Z) = Z²/4 = 8.38` and `α_s(M_Z) = 4/Z² = 0.119`, explicitly labelled "DERIVED"
  (`ai_slop/research/QCD_SCALE_DERIVATION.md:56-57,389`). With Z² = 32π/3 = 33.510321638291124,
  Z²/4 = 8.377580409572781 and 4/Z² = 0.11936620731892152.
- `8D instanton topology … suppresses θ_QCD to ~10⁻¹⁵`
  (`ai_slop/research/Z2_FRAMEWORK_EXPLAINED.md:138`).
- `α_s = Ω_Λ/Z = 0.11827` (`ai_slop/research/MASTER_SUMMARY.md:46,100`).

The record **disowns** these: the 31 March–May 2026 rows are "labelled 'AI Slop' at the
owner's instruction … listed so that the index is complete, **not as claims**; the Standard
Model numerology among them was publicly retracted on 2026-06-23"
(`README.md:659`; `RETRACTIONS.md:63-74`). The retraction explicitly includes `m_p/m_e` and
calls it "QCD-over-a-Yukawa, 41 orders from a₀/Λ" (`RETRACTIONS.md:70`). The current record's
press note says the same in plain words: "that ratio still reduces to a free Yukawa coupling
and the strong force, untouched" (`HYPOTHETICAL_WIRED_wired.md:48`).

A blurb that cites α_s = 4/Z² or θ_QCD ~ 10⁻¹⁵ is citing **the disowned Z² framework, not the
record**. A blurb that cites the QCD-vacuum scalar bridge or the fine-structure programme is
citing **separately proposed, non-canonical work with explicit non-claims**. Neither supports
"the framework makes specific theoretical predictions about the nuclear strong force".

## 8. Twins and controls

**Twins (each must FAIL on content; each did, with its expected check):**

| twin | mutation | failed check | capture |
|---|---|---|---|
| T1 | S03 status → DERIVED, "horizon realisable" | V2b (max AΛ 37.699 < 315.827) | `twins/T1.out` |
| T2 | S21 verdict → SUPPORTED, cites ai_slop | V7 (legacy is "not as claims") | `twins/T2.out` |
| T3 | T(16) → 1, N = 3 allowed | V4b (T(16) = 2; index = 2k) | `twins/T3.out` |
| T4 | S05 status → DERIVED | V3b (π^−1/2 at +0.91σ; 209/104) | `twins/T4.out` |
| T5 | 32π² → "the SU(2) instanton action" | V5b (instanton action is 8π²) | `twins/T5.out` |
| T6 | S15 non-claim row deleted | V6e (the contract line must exist) | `twins/T6.out` |

**Controls (each must PASS/COMPILE; each did):** C1 unmutated checker 16/16; C2 k05 rerun
reproduces 76/76 lines and all JSON numbers; C3 all 61 pins resolve verbatim; C4 all 6 lane
`.py` files compile; C5 known-answer arithmetic. Captures in `controls/C*.out`; summary in
`captures/controls.out`.

## 9. Departures (full text in DEPARTURES.md)

- **D1** — The frozen rule said the blurb phrase must occur "nowhere in the record"; the only
  occurrence is a **denial** at `FINAL_CLOSURE_2026_12_12.md:85`. The checker implements "no
  affirmative occurrence". The frozen file is unchanged; this is an interpretation, not a
  word change.
- **D2** — The dispatch's M√Λ = −4.87 is not the record's number. k05 and HC011 give
  **−18.492851652998887**. The audit uses the record's number and flags the dispatch's.
- **D3** — Six `fine_structure_puzzle` files named as sources are **untracked in the worktree**
  (not in HEAD): `README.md`, `STATUS.md`, `atomic_bridge/scalar_bridge/REPORT.md`,
  `atomic_bridge/scalar_bridge/contract.json`, `atomic_bridge/qcd_mass/REPORT.md`,
  `qcd_prediction/REPORT.md`. Their rows are CANDIDATE-WITH-NON-CLAIMS with "worktree-only
  source (not in HEAD)"; no claim rests on them. If the owner wants them in the record, they
  need a commit; until then they are not record claims.
- **D4** — `FINAL_CLOSURE_2026_12_12.md:71-85` says "32 pi^2 instanton/Euler". 32π² is Euler;
  the instanton action is 8π². Wording only.
- **D5** — `WAVE5_STATUS.md` lists QW5_QCD_DE_JOIN as running; it has landed at commit
  e2cdbab8de with word PARTIAL. S20 pins the landed report.
- **D6** — S09 ("one of 34") is included as FAILED because the record's own audit calls it
  uninformative (`sonnet55...:139`: effectively one of two admissible pairs; decoy hit 9–18%).
- **D7** — A stale zero-byte `.git/index.lock` (17:03, no process, no open handle) was removed
  at ~17:12 after bounded polling; no foreign file was staged. Process note only.
- **D8** — H2's combined σ assumes the two k03 measurements are independent, as k03/k05 do;
  the audit repeats the assumption and does not test it.
- **D9** — k05's exit 1 is its declared negative result (H1/H2 FAIL); the reproduction control
  accepts it as reproduction, not as a control failure.

## 10. Open steps, named

1. **The scalar bridge and the FSP QCD programme are untracked.** If they are to count as part
   of the record, they need a commit and a commit pin; today they are worktree-only.
2. **QCD-DE at z = 3.** The landed lane is PARTIAL: the central fit misses the record's CPL
   value by 0.0912 dex (18.9%); the paper's own 68% box contains a passing background
   (0.68, 0.95) → 0.729699, 0.0043 dex. A z ~ 3 a0 measurement is the discriminator.
3. **The exact M√Λ number.** Any future dispatch quoting the 32π² horizon must use
   −18.492851652998887 (or say which mass normalization it means); −4.87 is not the record's.
4. **The 32π² / instanton wording** in `FINAL_CLOSURE` should distinguish 32π² (Euler) from
   8π² (instanton action).
5. **The review blurb's source.** The phrase is not in the record; the nearest positive claims
   are the disowned ai_slop ones. If the blurb is public, it should be corrected; this lane
   does not edit it.
6. **No gate word moves.** The framework's strong-force status is unchanged: none claimed.

## 11. Files and reproduction

- `FROZEN_CRITERIA.md` — committed alone first (3097f5a24f).
- `claims.json` — the 29-row table (built by `build_claims.py`).
- `strong_audit_checks.py` — 16 checks (V1–V7), exits 0/1.
- `run_k05_rerun.py` — copies k05 to `_scratch/`, reruns, compares; `k05_repro_results.json`.
- `twins/` — six mutated claims tables, `run_twins.py`, six `.out` captures.
- `controls/` — `run_controls.py`, C1–C5 captures.
- `captures/` — `k05_rerun.out`, `checker.out`, `twins.out`, `controls.out`.
- `strong_audit_results.json` — checker results and numbers.

Run order (from the repository root):

```
python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/build_claims.py
python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/run_k05_rerun.py
python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/strong_audit_checks.py
python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/twins/run_twins.py
python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/controls/run_controls.py
```

Footings: canonical a0 = 9.3603e-11 m/s² and alt a0 = 1.1312e-10 m/s², quoted separately
where a record number is used; this audit computes no new dimensionful framework quantity, so
it pools nothing.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
