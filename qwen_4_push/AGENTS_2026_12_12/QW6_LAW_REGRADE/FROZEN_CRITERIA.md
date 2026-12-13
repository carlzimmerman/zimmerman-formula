# QW6_LAW_REGRADE — FROZEN CRITERIA (committed ALONE, before any script, number or capture)

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_LAW_REGRADE`, qwen_4_push wave 2026-12-12.
Source: `qwen_4_push/glm_suggestions/02_BREAKTHROUGH_PHANTOM_FOSSIL.md` section **F2**, read with
`argon_push/AG4_law_from_action/` (T7_n2) and the record's seventeen-row card
(`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`, `FREEZE.md`;
`qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` §1; `QW5_PACKAGE` §1).

This file is written and committed before the lane holds any script, number, JSON, capture or
twin. It is not edited after the run; corrections go to `DEPARTURES.md` append-only.

Standing: kappa = 1/2, the share 5.41 and L* are FITTED, never derived. Footings are never
pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`, every number printed
per footing. Rule 6 and P9 stay ADOPTED. Form B's second component is cold dark energy, never
a particle. This lane adopts nothing and changes no gate word.

---

## 0. The question, frozen

AG4_law_from_action (`argon_push/AG4_law_from_action/`, Lean `T7_n2_quadratic`,
`T7_n2_not_canonical`) proved that the frozen S2 action's unique static rest state is

  (CAN)   gbar = g^2 / (g + a0)            equivalently   g = (gbar + sqrt(gbar^2 + 4 a0 gbar))/2,

while the capacity-halved variant `K W_rem'(u) = u^2/(a0 - 2u)` has the rest state

  (QUAD)  g^2 - gbar^2 = a0 gbar           equivalently   g = sqrt(gbar^2 + a0 gbar),

which AG4 calls "a DIFFERENT theory" (tether capacity a0/2, not a0).

**Frozen question.** Re-grade the record's seventeen-row card under BOTH closures, with each
row's own committed harness and the SAME frozen thresholds, both footings separate. For every
row whose deciding number reads the closure, print that number under CAN and under QUAD. For
every row whose deciding number does not read the closure, say so and give the reason. Produce
the two tallies side by side and state one verdict:

- **CARD LAW-ROBUST** — no row's word moves on either footing; every law-dependent row's word
  is certified under QUAD by its own frozen threshold (exact recomputation, or a strict
  inequality proved from the closure's monotonicity when the row's deciding quantity is
  monotone in `nu`).
- **CARD LAW-DEPENDENT** — at least one row's word moves on at least one footing; list each
  moved row, its CAN word and number, its QUAD word and number, and the threshold it crossed.
- **OPEN (exact harness that could not be switched, why)** — a law-dependent row's deciding
  number cannot be recomputed under QUAD by the record's own harness, and the row's word is
  not certified by a proved inequality. The row and the exact missing switch are named.

## 1. The two closures, frozen as functions

For `y = gbar/a0 >= 0`:

  nu_CAN(y)  = 1/2 + sqrt(1/4 + 1/y)        (g = nu_CAN(gbar/a0) gbar)
  nu_QUAD(y) = sqrt(1 + 1/y)                (g = nu_QUAD(gbar/a0) gbar)

Both are the positive roots of their rest states. The following identities are frozen as
criteria (checked in `law_closures.py`, control C4):

- **I1** at `gbar = a0`: `nu_CAN(1) = 1.6180339887498949`, `nu_QUAD(1) = 1.4142135623730951`.
- **I2** high-g limit: `g - gbar -> a0` under CAN and `-> a0/2` under QUAD (to the stated
  order; printed at `gbar/a0 = 1e6` as `a0 (1 + O(a0/gbar))` and `a0/2 (1 + O(a0/gbar))`).
- **I3** deep limit: both `g -> sqrt(a0 gbar)` at leading order; the first correction differs
  and is printed.
- **I4** ordering: `nu_QUAD(y) < nu_CAN(y)` for every `y > 0`, with equality only as `y -> 0`.
  This is the lane's monotonicity theorem; every inequality argument below rests on it.
- **I5** not the same law: substituting the QUAD root into the CAN rest-state polynomial leaves
  `-a0 u` at `n = 2` (sympy residual nonzero); AG4's `T7_n2_not_canonical` is cited, not
  re-proved.
- **I6** both closures use the same `a0` per footing; the closure changes the interpolation,
  never the footing.

`nu_QUAD` is used with the SAME numerical inputs (same `gN`, same masses, same radii, same
data, same estimator) as the record's harness. No threshold moves.

## 2. The seventeen rows, frozen register

The card is the record's convention: parents G0, G10, G11, G13 are carried by G0b, G10c,
G11a, G13a; the seventeen rows are G0b, G1–G9, G10c, G11a, G12, G13a, G14, G15, G16
(`FRZ1 CLOSURE_SHEET.md` §2; `QW5_PACKAGE` §1). Adopted baseline: **10 PASSES / 4 FAILS /
2 NOT DECIDED / 1 NO-GO = 17**; the literal-frozen reading prints 10/5/2 beside it and is
never pooled with the adopted one.

Classification rule (frozen): a row is **D** (direct) iff its deciding number's committed code
path evaluates the closure `g(gbar)` (any of `nu`, `law_g`, `law_v`, `Mph`, `mph`, or the
explicit root) on the row's deciding quantity; **I** (indirect) iff the deciding number is a
measured datum, a label fixed by data, or a fit's content, and the closure enters only beside
as a prediction; **N** (none) iff no closure call is on the deciding path. The classification
is structural and is confirmed by the law-occurrence scan of control C6; a correction is a
DEPARTURES entry, never a silent change.

| row | decided by (record) | CAN number (record) | harness / source read | class (pre-registered) |
|---|---|---|---|---|
| G0b | `D_3 >= 1`; equivalently `A5 = 5.41/(C_law/M_b) >= 1` | `C_law/M_b = 8.9683 / 9.8998`; short `1.657726x / 1.829908x` | `QW4_G0B_FLUX/g0bf_cosmo.py` (`mph` from `CSD1/csd1_shells.py`); `QW5_FORMATION_NORM/norm_core.py` | D |
| G1 | `\|Q2\| <= 5.2e-27 s^-2` at L* = 24 pc, 24 cells | max Q2 `1.9e-34` | `C6_literal_cassini/c6_literal_cassini.py`; `c6_solver.routeF_Q2` | D |
| G2 | `gamma_v - 1` in `[0.1614,0.1814]` can / `[0.1917,0.2267]` alt; class C_M floor `1.1614` | `8.1e-6`; bare law `S4 = 1.147 / 1.207`; gap `0.0144` can | `CQ2_v3s_dr4_seal/cq2.py`; `FXG2_g2_fix/fxg2.py`; `QW5_G2_PATH` | D |
| G3 | `gamma-1 <= 9.8e-14` can / `1.3e-13` alt; Mars fraction of bound | Mars `0.173`; gamma remainder printed | `V3W_v3s_weak_spots/w1_ppn.py` | N (gamma−1 = 0 at O(GM); Mars a0-free) |
| G4 | `c_T = c`, `\|dv/c\| <= 5.1e-32 / 6.2e-32` | `5.1e-32 / 6.2e-32` | `V3W_v3s_weak_spots/w2_c6_rerun.py` | N (derivative structure; W_rem non-derivative) |
| G5 | slip `<= 5.9e-15`; `M_lens/M_dyn = 1` to `6.5e-5` | `5.9e-15`; `6.5e-5` | `V3W_v3s_weak_spots/w3_lensing.py` | N (a0-only predicted ratio; Psi1 = Phi1 at O(GM)) |
| G6 | `L* >= 21.7 pc` can / `22.9` alt; L* = 25 pc not rejected | floor `21.68 / 22.85` pc; L* = 25 pc | `D10_native_Lstar/d10_native_lstar.py` + `d10_solver.py` | D |
| G7 | no particle species | clause | `OWNER_DECISION_2026-11-09_FINAL_FORM_B.md` | N (ontology) |
| G8 | G8a/b/c by criterion B; A beside | clauses + limits | `H2N5_g8b_chain_certificate`, `H2N3` review | N (kinetic/health structure; no closure call) |
| G9 | `alpha1 = alpha2 = 0` at beta = 0 | leaf tilt `1.7e-7` of bound | `AX1_action_for_law/v3s`; `V3S_FINAL_VERDICT` | N (derivative structure) |
| G10c | HUD median and AGC upper 95% `>= -0.10` dex; central fraction clause | AGC `-0.727 / -0.765`; HUD `-0.647 / -0.686` | `RTG10_red_team_g10_rows/rtg10_g10c.py` | D |
| G11a | every radius group within `2 sigma`, `chi^2 p >= 0.01` | `+0.142 / +0.139` dex, `+6.2 / +6.0 sigma` | `FBR1_form_b_rows_at_p9/fbr1_g11a.py`, `fbr1_g11a_audit.py`, `fbr1_ko2B.py`; `RGK1` layout | N (adopted layout is NFW share at the outer radii; Mph caps only inside `x_set`) — confirmed by C6 |
| G12 | no MWB1 row EXCLUDED; LFL1 not preferring the rival | LFL1 chi2 `7.72 / 7.01` vs halo `7.24`; delta `-0.48 / +0.23` | `LFL1_like_for_like_milky_way/lfl1_score.py`; `KAP1_kdr4_scan.vc_rmv` | D |
| G13a | `\|Z\| <= 2` in both h cells | ZN4 `+4.408/+4.074` can, `+4.407/+4.070` alt | `QW5_CLUSTER_U_DYN/u_dyn_chain.py`; OTA1 driver; ZN1 native shape | N (BASE Z reads the ZN1 native shape, not the law; the U-shape candidate is an ingredient) — confirmed by C6 |
| G14 | CMB rows hold for the content (5.41 fitted) | likelihood `3732.7558` vs `3732.7550` | `CJ1_candidate_completion/SCORECARD.md` | N (a fit; no closure call) |
| G15 | registered post-DR4 label | `gamma-hat 1.1375 / 1.1575`; label UNDECIDED | `DP3_release_day/dr4_outcome_map.py` | N (measured gamma-hat; label data-only) |
| G16 | NOT DECIDED by decision; exact-field reading FAILS beside | `2.0 / 3.9` errors; pulsars `1.9–4.8 sigma` | `RKZ2/rkz2.py`, `RKZ3/rkz3.py`, `PSR1/psr1_field.py` | D (numbers); word fixed by decision |

Rows marked N are listed as UNAFFECTED in the report with the exact reason and the line of
the harness that shows the closure is absent (or enters only beside). They are still counted
in both tallies, carrying their frozen word.

## 3. Replication controls (must PASS; a failure stops the lane)

- **C1 — canonical reproduction, per adapter.** Every adapter, run with `nu_CAN`, must
  reproduce the record's printed deciding number within the declared tolerance (exact
  adapters: relative `<= 1e-9` or the printed precision; formula adapters: `<= 1e-6`; bounded
  adapters: the record's number must sit inside the adapter's own bracket). A miss is OPEN for
  that row, named, not silently widened.
- **C2 — the canonical tally.** The tally computed from the record's frozen words with
  `nu_CAN` must be exactly **10 PASSES / 4 FAILS / 2 NOT DECIDED / 1 NO-GO = 17**, and the
  literal-frozen reading exactly 10/5/2. This is the card control.
- **C3 — footing separation.** Every adapter runs canonical and alt separately; every printed
  pair is two numbers, never an average; the pooled-footing twin T4 must fail.
- **C4 — closure identities I1–I6.** At `gbar = a0` the roots are `1.6180339887...` and
  `1.4142135623...`; high-g slopes are `1` and `1/2`; deep leading terms agree; the ordering
  I4 holds on a frozen grid `y in {1e-6 .. 1e6}`; the sympy residual I5 is nonzero.
- **C5 — no absolute repo path** in any committed output; every path is repo-relative.
- **C6 — law-occurrence scan.** For each row, the committed harness text is scanned for the
  closure calls (`law_g`, `law_v`, `nu(`, `Mph`, `mph`, `sqrt(0.25`, `sqrt(1 + 4`, the
  explicit root). The scan must agree with the class in §2; a disagreement is a DEPARTURES
  entry and the class is corrected before any tally.
- **C7 — the card is not re-adjudicated.** No frozen threshold is changed; the words are the
  record's; this lane issues no gate word, only the two tallies and the verdict.
- **C8 — determinism.** Every script is rerun once; the JSON is byte-identical modulo the
  time/RSS fields.

## 4. Twins (each must FAIL on content; each exits nonzero)

- **T1 — swap the closures back.** The twin asserts `nu_QUAD` is the canonical law (or uses
  the CAN root where QUAD is required); it must fail I1/I4 and the adapter's QUAD identity.
- **T2 — drop a0/2.** The twin uses `g = gbar + a0/2` at high g as if it were QUAD but with
  the CAN deep-MOND term (a hybrid); it must fail I3/I5.
- **T3 — use `g = gbar + a0` for QUAD.** The canonical high-g limit mislabelled; must fail I1/I2.
- **T4 — pool the footings.** A single averaged number; must fail C3.
- **T5 — recycle the CAN numbers under the QUAD label.** A results JSON with QUAD numbers
  copied from CAN; must fail the closure identity at a printed node.
- **T6 — tally arithmetic.** A tally with a row moved without its number; must fail C2.
- **T7 — 16 rows.** Drop G16; must fail the 17-row sum.
- **T8 — threshold move.** Use the literal 10/5/2 as the adopted tally; must fail C2's
  adopted/literal separation.

A twin that PASSES means these criteria are wrong: that is a DEPARTURES entry, not a fix.

## 5. Failure rules

- A number quoted without its committed source or its committed script is not a result.
- A row whose adapter does not reproduce CAN (C1) is **OPEN (harness)**; its word is not
  claimed under QUAD.
- A word may be certified by a strict inequality only if the deciding quantity is proved
  monotone in `nu` on the row's inputs; the proof and the bracket are printed. Otherwise the
  exact number is required.
- No fabricated number. A honestly reported FAIL/OPEN is a deliverable; an invented PASS is
  the one fatal error.
- `_scratch/` inside this folder is untracked and is not a deliverable.

## 6. Words

`PASSES` / `FAILS` / `NOT DECIDED` / `NO-GO` are the record's frozen words, copied, never
issued here. The lane's own words are `CARD LAW-ROBUST` / `CARD LAW-DEPENDENT` /
`OPEN (exact harness that could not be switched, why)`, plus `PROVED (scope)` /
`PROVED MODULO <named step>` / `NOT EVALUATED` for the lane's own statements.

## 7. Deliverables

`FROZEN_CRITERIA.md` (this file, committed alone), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`law_closures.py`, `qw6_regrade.py`, `qw6_regrade.out`, `QW6_LAW_REGRADE_results.json`,
per-row adapter scripts and their captures under `adapters/`, `twins/` and `twins/controls/`.
No absolute repo path in any committed output.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
