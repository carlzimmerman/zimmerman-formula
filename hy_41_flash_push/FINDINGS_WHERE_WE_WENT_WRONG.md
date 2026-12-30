# Where we went wrong, 2–30 December 2026

Evidence-led audit of 7,359 commits (`_raw_commits_since_dec2.txt`), the page of all lanes,
`STANDING.md`, `RETRACTIONS.md`, `REVIEW` / `RESULT` / `ERRATA` pages, and the 30 December
independent audit (`astra_63_push/framework_audit_2026_12_30/README.md`).
**Information only; adopts nothing; moves no gate word; κ = ½, 5.41 and L\* FITTED; footings never pooled.**

---

## Part A — The ten structural root causes

These are the reasons the programme is stuck, not merely a list of bad numbers. Each is a
*class* of error that recurred across many lanes.

### A1. Law-first, action-second inversion (the circularity at the centre)
`FTC2_the_whole_theory/THE_WHOLE_THEORY.md:62` says plainly: *"This function was chosen so that
the law comes out."* The action's `W(|P|)` / `E(D)` was constructed to yield
`g_N = g²/(a0+g)`. `NCC1` then proves (`law_iff_equal`) that `Equal`,
`Q(s) = s − s²/a0 + …`, is **equivalent** to the law; `HFA1` reproduces the same `Q` with a
helper field and admits its potential shape, size, branch and the push=weight match are all
inserted. **Consequence:** every apparent "derivation of the law from the action" is a
consistency check of a fitted kernel. The genuine open problem is not deriving the law from
`W` but deriving `W` (or its geometric equivalent) from a principle that does not already
contain the law. Do not count another action-consistency theorem as progress.

### A2. The shared-push no-go was structural, and we kept tuning it
`CLO1_where_it_breaks_and_what_would_save_it/RESULT.md:§2` proves a sharp contradiction:
one push shared by all calm charge at strength `s` fails small satellites for `s ≥ 0.2`
(`HPS1`: 21/21 and 20/20 broken) and fails merged equal halves for `s < 0.83`. The two
constraints never meet. Yet 18 rule sets (`CLO1`), four versions of the joining rule
(`LTS1`→`LTS2`→`LTS3`→`LTF1`), and "one push for all, weakened between halos" were tried
inside that same local-strength space. **What was missing:** a non-local/topological label
for halo membership (Door D01/D02), not a different threshold speed.

### A3. The scorecard is not a like-for-like object
- `EVP1` T5 was T4 under a second name (`EVP1_every_part_at_once/DEPARTURES.md`, corrected
  `c59eafd427`); T7 and T8 received passes for mergers and satellites from *unspecified*
  standard simulations with no matching run or citation (30 Dec audit §2). Holding only
  those two credits open takes T8 from 15 to 13 and T7 from 13 to 11 on alt.
- `OTC1` and `OTC2` (frozen 22 Dec to grade one written theory by one set of rules) were
  **never run** and closed on 27 Dec; their questions remain unanswered.
- Gate G8 flipped MET → NOT DECIDED (`CARLS_DECISION_2026-12-26_G8_NOT_DECIDED.md`) because
  a missed control had been changed after the reading; card 9/5/3 → 8/5/4.
- `WRD1` found 24 lanes where the printed word, title or quoting page says more than the
  lane's own frozen rules give by the letter (11 too hard on our theories, 6 too kind).
- `37b6e9da0f` recorded total closure by decision; withdrawn 3 min 38 s later in `cf625573c0`
  after the repair named by LTS1 was actually run. A stopping decision limits a version; it
  is not a proof of impossibility.

**Consequence:** hours spent maximizing a 17-row card were partly optimizing a moving target.
Any future comparison must regrade every theory under ONE identical, committed rule set.

### A4. Search and grading implementation bugs
- **EVP1** (`astra_63_push/framework_audit_2026_12_30/README.md §1`): the restarted subset
  search discards feasible points saved by earlier local searches, so a failed restart can
  label an already-solved group "excluded". The code minimizes a capped sum and ranks by
  miss count + cost, while `FROZEN_CRITERIA.md:61` specifies the **largest excess**
  (minimax). Regrading the two saved parameter sets in full confirms both pass AGC 114905,
  Milky Way, dwarfs and cosmic budget, failing only p7 by 9.6517 / 9.4958 on canonical
  (reproduced exactly by `door04_evp1_frontier.py`).
- **WPD2 addendum A1**: the frozen ceiling line fails on made-up skies and had to be
  replaced from 240 mocks; **LTS3 K4** is a known answer that "cannot fail as the program is
  written, so it is no evidence" (`b654f5bf01`); **LTF1** criteria chosen after first
  results were known, with 8 control runs reused (`LTF1/DEPARTURES.md`); **LTS2 rule M2**
  applies threshold 100 to a *sum* while `lts2.py:34` (inherited by `lts3.py:22`) tests the
  terms separately (30 Dec audit §3).
- **MGL6 G0** vs P1: a crude K5 per-point-median estimator gives a *negative* fixed-M/L
  SPARC slope −0.1569 ± 0.0220, which is an artefact; the proper per-galaxy χ² fit gives
  +0.0873 ± 0.0380 (`door09_fixed_ml_control.py` reproduces both).

### A5. Post-hoc criteria, "not evaluable" churn, and word inflation
`LTS1` A1–A4, `LTS2` A1, `LTF1` A1, `WPD2` A1, `EVP1` A1: repeated mid-lane repairs after
failed known answers. `LTS3` froze "no fifth version whatever the word" (`c83c0d665b`).
The record's own rule 5 ("Never say the theory is closed") was violated more than once.
**Fix:** commit the decision rule and its known-answer battery alone before any voting run,
and never accept a criterion that cannot fail.

### A6. Data-reduction and sign errors misread as physics
| lane / date | error | consequence |
|---|---|---|
| `TID4`, 27 Dec | wrong sign in the cluster-tide squeeze; omitted `2(A²−B²)` in second program | no word changed after refit, but two programs were wrong for days |
| `CAE1`, 30 Dec | anisotropy "definite sign" and "floor" withdrawn (H. Lee's kernel-dependent result, zenodo.24962904); size 2.8–3.0 → +10% own evaluation | errata-only v2, zenodo.25798861 |
| `CMI9`, 27 Dec | "ghost-free" / "healthy", memory time, "exactly zero" in outside field withdrawn | errata-only v9, zenodo.25697849 |
| `RGV7`, 27 Dec | "perturbatively stable", "Ostrogradsky-free", "λ ≤ 3.2×10⁴ yr", "unique/forced" withdrawn | errata-only v7, zenodo.25696000 |
| `HBR2`, 29 Dec | 31 h of AGC 252652 was archive minutes counting multiple recorders; true ≈ 7.5 h | no number moved |
| `WPD6`, 29 Dec | WPD6's explanation of light Gaia SB2 masses does not hold (came at least in part from the split) | WPN1 draft corrected (`ac04f03ef8`) |
| `WCP2`, 27 Dec | mended curve program reads ~8% slow on 30 unseen pilot galaxies | our own reduction was wrong, not the discs |
| `WBM28`, 27 Dec | hot stars (BP−RP < 0.6) make both programs run away to 4–10× | no word |
| `RGS1`, 22 Dec | corrected disc sizes removed the "every halo share ruled out" exclusion in `NWT/SYNTHESIS.md` | stale summary persisted |
| `A0S1`/`MGL6` | −0.1569 fixed-M/L slope was an estimator artefact; per-SD units change "κ/4" to "κ/2" | see Door D12 |

### A7. Prior-art attribution lag
- `NCC1` (25 Dec) `Equal` is Blanchet & Le Tiec 2008 eq. 4.22 (`NCC1/RESULT.md` note of
  28 Dec); the law is Milgrom 1983; the even clock is borrowed (arXiv 2004.12549,
  2306.10672); the HFA1 helper without derivatives is Bekenstein 2004; two-state calm/stirred
  cold dark energy is Berezhiani & Khoury 2015; settling onto the law by losing motion is
  Famaey, Khoury & Penco 2017. `FTC2 §13` lists these.
- Repeated "novel" claims were rediscoveries. Every new claim needs a prior-art census
  against `GWP4N/PRIOR_ART.md`, `PAF1/PRIOR_ART.md`, `BLW7_prior_art/RESULT.md`,
  `lane-algebra-pitfalls` and `DOORS.md` before it is announced.

### A8. κ derivation effort spent on weight-homogeneous bounds
>1,000 routes (`kappa_1000`) plus the `a0-prefactor-audits.md` reference close this door
*in the class of bounds that contain no a0*: since `a0 = κc√(Gρ)` is homogeneous of degree 1
in κ, any relation among `(S, A, ρ, H, M_P)` is κ-invariant. Topology selects S³ but leaves
κ free; periodic phases give `2πp/q` and cannot equal 1 by `irrational_pi`; Gauss–Bonnet
is scale-free (`32π² = 8π × 4π`, bookkeeping, not a derivation: `sonnet55_push/puzzle_32pi/`,
`BHE1`); all eight exact-half invented principles collapse to `κ² = 1/N_eff` with `N_eff = 4`.
**Conclusion:** stop hunting κ by new bounds; κ stays FITTED until a principle fixes a
*length* (a0/cH bridge) rather than a shape.

### A9. Stale quotes and footing confusion
- Superseded κ = 0.530146 ± 0.037425 still propagated into likelihoods and "nearest rival"
  claims while the allowed quote was 0.450 ± 0.073 (`lane-algebra-pitfalls`).
- Canonical (`ρ_Λ`, H_Λ = 55.77 km/s/Mpc) vs alt (`ρ_crit`, H0 = 67.4) are distinct
  physical footings and are never pooled; several summary pages conflated "critical density"
  wording with the H_Λ chain.
- `STANDING.md` §5 repriced the cluster factor "17×" (relative to McGaugh's 1.20e−10) to
  **21.6× canonical / 17.9× alt** relative to *this* framework's a0, and warned that
  "shared across the whole relativistic-MOND family" is argued in-corpus, not a published
  theorem.

### A10. Rule proliferation instead of a geometric principle
`SYN7–9` tested 58 equations from outside physics: 19 renamed the interpolation, 38 failed,
1 passed between lanes (`SYN_joins_and_outside_equations/SYNTHESIS.md`). The calm-charge form
carries 11–12 numbers by hand (`K = 500`, `q = 0.15`, `w_b = 900`, `D0 = 0.0741`, `eps = 0.003`,
`κ = ½`, `5.41`, plus the meeting/joining rules). Every repair so far added a rule or a
threshold instead of a *geometric closure* (a free boundary, a level-set topology, a
variational inequality). That is what the 12 doors below try to change.

---

## Part B — Chronological error ledger (2–30 December)

| date | item | what went wrong | pointer |
|---|---|---|---|
| 2–11 Dec | `FXG11`, `FDP1`, `FXG13`, `FREECOLD`, `FLK1`, `DRV1 A1–A19`, `SPINECLOSE`/`SPINE2`/`SPINE3` | The G11a "Model U" cold-halo campaign found no route to a pass; `SPINECLOSE` / `SPINE2` narrowed three named theorems and refuted S2b's sharp form; "26 open" was a misreading (26 PROVED). The outer-lensing failure was later shown to be a p6/p7 + neighbour problem, not a halo-profile problem (Door D05). | `closure_2026_12_10/FXG11/RESULT.md`, `closure_2026_12_11/SPINE3/RESULT.md`, `b341d09533` |
| 15–20 Dec | `BHE1`, `KCL1`, `CMPL11` | 32π² misattributed to Gauss–Bonnet; 20 Dec CMPL11 errata: "bounded K(Q) reverses/dissolves Blanchet & Skordis's 455× no-go" was misattributed and overstated. | `RETRACTIONS.md:1080`, `sonnet55_push/puzzle_32pi/README.md` |
| 21 Dec | `NWT/SYNTHESIS.md` | Ruled out every halo share; corrected 22 Dec by `RGS1` (right disc sizes), but the stale claim survived on several pages. | `closure_2026_12_22/RGS1_right_disc_sizes/RESULT.md` |
| 21 Dec | `A0S1` state law | Filed +0.1312 ± 0.0345 dex slope and crude −0.1569 fixed-M/L slope; `MGL6` later showed the latter is an estimator artefact and the former's per-SD coefficient is κ/2, not κ/4. | `muse_glimmer_push/MGL6_p1_sparc_refit/RESULT.md` |
| 22 Dec | `OTC1`, `OTC2` | Frozen to grade one theory by one rule set; never run, closed 27 Dec. | `closure_2026_12_22/OTC1_one_theory_one_card/STATUS.md` |
| 23 Dec | `GWP14` / `FTC1` | Calm-charge form put on record as the theory (9/5/3), then demoted same afternoon after `MWF1` / `HPS1` / `DHC1`. | `STANDING.md` addenda 24 Dec |
| 24 Dec | `FTC2` / `CRD1` | Action unstable: slowest ripple of a 1e11 galaxy grew by e in 1.35 / 1.34 yr (`EWG1`); G8 FAILED; ripple outran light (`RSG1`, `LCC7`). | `FTC2/THE_WHOLE_THEORY.md` line 9 |
| 25 Dec | `STA1` action | Stable in every place tested, but ripple millions × c and large ripples ended the solution. | same |
| 26 Dec | Even clock `OWH13`/`OWH14` | Removed the push's own ripple (0/72 patches), but G8 was first written MET with a missed control, corrected to NOT DECIDED (card 9/5/3 → 8/5/4). | `CARLS_DECISION_2026-12-26_G8_NOT_DECIDED.md` |
| 26 Dec | `WRD1` | 24 lanes' printed words say more than their own frozen rules. | `closure_2026_12_26/WRD1_words_against_their_own_rules/RESULT.md` |
| 27 Dec | `TID4`, `GRH3`, `GRH5`, `GFL2C`, `WCP2`, `WBM28`, `RGV7`, `CMI9`, `DSB2`, `SPS3–5` | Wrong sign in the tide squeeze; GRH3's law as written FAILS (found by blind second program); GRH5's first page overstated the end of the runaway; GFL2C softening row failed from a program setting; WCP2 8% slow; WBM28 hot stars; rapidity-gap and covariant papers errata; row 35 FAILS; SPS3/SPS5 EXCLUDED. | `closure_2026_12_27/` pages |
| 28 Dec | `37b6e9da0f` → `cf625573c0` | Premature "search for one set of rules closed" withdrawn 3m38s later. | `CLR1_closing_rule/ADDENDUM_11.md` |
| 28 Dec | `CLO1`, `LTS1`, `LTS2`, `EVP1`, `HFA1`, `GIC3`, `WBM32/33`, `NGV13` | Shared-push no-go; LTS1 NOT EVALUABLE by letter / HANG by second reading; LTS2 two known answers failed; EVP1 NO SET PASSES; HFA1 law from smooth action AT A PRICE; GIC3 no repair; fresh wide pairs FAVOUR NEWTON. | `closure_2026_12_28/` |
| 29 Dec | `LTS3`, `LTF1`, `WPD1–6`, `WPN1`, `HBR2`, `what_is_time` | LTS3 both HANG; LTF1 clean PASS on alt, no win; wide pairs 0.18–0.20 of the law's boost, eclipsing binaries back our mass formula (1.009 ± 0.011); WPD6 reason for light Gaia masses wrong; HBR2 minutes error; even clock borrowed, not derived. | `closure_2026_12_29/`, `what_is_time/README.md` |
| 30 Dec | `CAE1` v2, `astra_63_push` audit | Cluster anisotropy sign/floor/size withdrawn; audit finds EVP1 search exclusion contradicted by saved sets, T7/T8 unmatched credits, LTS2 M2 threshold bug. | `CAE1_ERRATA_NOTE.md`, `astra_63_push/framework_audit_2026_12_30/README.md` |

---

## Part C — What this means for the next move

The record is not short of simulations; it is short of **a geometric/topological selection
principle** that replaces the hand-set joining rule and the hand-set halo shape. The most
promising untried synthesis is `HFA1`'s smooth helper action combined with the even clock
(Door D04), and the obstacle/free-boundary formulation of the halo edge (Door D03/D11),
which already reproduces the recorded edge radii to 2–3% and yields a sharp lensing-ring
falsifier. Both are prepared in `scripts/`, with smoke tests passing.
