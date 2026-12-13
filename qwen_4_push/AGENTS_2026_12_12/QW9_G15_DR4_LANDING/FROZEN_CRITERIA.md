# FROZEN_CRITERIA — QW9_G15_DR4_LANDING

Lane `QW9_G15_DR4_LANDING`, qwen_4_push wave 2026-12-12. Frozen **before** any script, number, `.out`,
`.json` or failing-twin output exists in this folder; committed **alone**. Nothing here is revised after a
number is seen; a revision would be a new dated file. **Adopts nothing; changes no gate word.**
`kappa = 1/2`, the share `5.41` and `L*` are **FITTED**. Footings are never pooled; every number below is
per footing.

## 1 · The frozen question

G15 is the record's registered DR4 wide-binary row. `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`
§2 fixes its decider: the label of the **registered post-DR4 sample D15**, read through the frozen pipeline and
`dr4_outcome_map.py`, with the registered anchors `1.1614 / 1.1917`, `k = 3`, the guard, the gate and the
robustness rule. The row's word table (§2(c)) reads:

| D15 label | G15, form B |
|---|---|
| LAW_FIRST_EXCLUDED ("v3s survives", Newton side) | **PASSES** |
| SCREENED_EXCLUDED / BOTH_EXCLUDED | **FAILS** |
| UNDECIDED / gate / robustness / guard / sub-Newton / no D15 | CANNOT BE DECIDED WITH DATA IN HAND |

The record also states the Newton-side label: **`gamma_v - 1 = 8.1e-6` at 20 kAU** (CQ2 `95303af61c`, from
C6 `covariant_push_2026_10_22/C6_literal_cassini`), i.e. form B is Newtonian at wide-binary separations.

> **Three frozen questions, one run.**
> **(Q1)** Compute G15's registered label on the record's **own** DR4 wide-binary catalogue — the 7,416 pairs
> already committed at `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv`
> (`43badf73…27b3`), through the frozen pipeline (`7c884e0e…07c9`) and the frozen scorer — and check that it
> is the filed label.
> **(Q2)** Is G15's **PASS branch reached** on existing data? If not, print the shortfall in `sigma_b`, and
> whether any sample size could reach it under the frozen criteria.
> **(Q3)** **Re-derive** the record's Newton-side number `8.1e-6` from the record's own objects, and print
> what label a data value sitting exactly on that prediction would read.

## 2 · Arrival check (PREREG §0.1), stated before any number is read

- **No D15 exists.** PREREG §2(a) defines D15 as a wide-binary sample whose selection is frozen before its
  astrometry is read, built by the frozen builder and cuts from a Gaia release **after DR4** (DR5).
  No such sample is on the record, and this lane has no network. **This lane arrives with no D15.**
- **The 7,416-pair catalogue is not D15.** It is the record's own registered DR4 sample, already public and
  already labelled (`outcome_map_dr4.json`, c0fc9548db). PREREG §2 says: *"The registered 7,416-pair DR4
  catalogue and its label are frozen and are not re-read."* A further sample built from DR4 data in hand is
  post hoc and *"reads as information only"*.
- Therefore this lane's read of the catalogue is a **reproduction and a reachability analysis, not a new
  arrival**: it cannot move G15's word. The word below is the row's word *on existing data*, and the
  PASS-branch question is answered from the frozen criteria's own arithmetic.
- The correct response to a catalog that departs from D15's description would be to list the departure
  (this bullet list) and read it as information only. That is what this lane does.

## 3 · The label — copied semantics, not reinterpreted

The label is the record's own frozen function of four numbers (`dr4_outcome_map.py`, sha256
`f5df0243…1a749`, run unchanged). It is re-implemented here **verbatim in semantics** and never re-derived:

    sigma_b = sqrt(sigma_fit^2 + sigma_sys(b)^2)                      (sigma = sigma_b below)
    GUARD_ZONE              if g > 1.23                               (checked first)
    SUB_NEWTON_NO_VERDICT   if g <= 1 - k sigma_b
    UNDECIDED_GATE          if sigma_sys(b) >= 0.048 / 0.058
    LAW_FIRST_EXCLUDED      if (A - g) >= k sigma_b
    SCREENED_EXCLUDED       if (g - 1) >= k sigma_b
    BOTH_EXCLUDED           if both
    UNDECIDED               otherwise
    UNDECIDED_ROBUSTNESS    if a verdict word and the (a),(e),(g2) sub-labels disagree
    k = 3, Newton = 1.000, A = the Arm A anchor (canonical 1.1614 / alt 1.1917)

`sigma_sys` definitions, filed (`sigma_sys_dr4.json`): **(b)** `0.04124999999999912` / `0.02999999999999936`,
(a) `0.020`, (e) `0.019237398472766138` / `0.013817913720360398`, (g2) `0.02216990983204` /
`0.021937857868149686`. Filed fits (`pipeline_dr4.log` / `outcome_map_dr4.json`): `g = 1.1375` / `1.1575`,
`sigma_fit = 0.0475` / `0.0487`. Filed label: `UNDECIDED` both footings.

**The frozen rule that makes (Q2) decidable without new data.** `sigma_sys(b)` is defined by A3(b)/O12 as
`max(0.020, 1/2 x full spread of the rung set)` (`dr4_outcome_map.py: sigma_b_from_ladder`), so
`sigma_sys(b) >= 0.020` and `sigma_b >= 0.020` identically, at **any** pair count. At fixed `g` this bounds
`z_A = (A - g)/sigma_b <= (A - g)/0.020`. That bound is the frozen criterion's own, not this lane's addition.

## 4 · The protocol (frozen order)

**P1 — the catalogue and the pipeline, checked before they are used.** Row count `7,416` (7,417 lines with the
header) and sha256 `43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3`; pipeline sha256
`7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9` (the `7c884e0e…07c9` hash PREREG §2(b)
freezes). A mismatch is a HALT, not a workaround.

**P2 — the record's fits, reproduced.** `python3 -B prep_2026/gaia_dr4_prep/wide_binary_pipeline.py
--catalog <the catalogue>`, default seed `20261216`, `NM = 3_000_000`, the **only** argv `--catalog`; the run
is captured verbatim and its exit status recorded (the pipeline's own self-test must pass, exit 0). Bar:
`1.1375 ± 0.0475` canonical, `1.1575 ± 0.0487` alt, **exact to 0.0**; if not exact, the fallback of §7 applies.

**P3 — the label (Q1), two cells.** The **primary** cell uses the P2 fits with the **filed** `sigma_sys(b)`
(it is the frozen input of the filed label). The **filed** cell uses the filed fits. Both are printed with
every intermediate (`sigma_b`, four edges, `z_N`, `z_A`, robustness sub-labels, the word). If P2 is exact the
two cells are the same object; if not, both are reported and §7 decides.

**P4 — the record's scorer, cross-check.** `dr4_outcome_map.py` is run unchanged (as a subprocess, same
Python) with `--gamma`, `--sigma-fit`, `--sigma-json` for the same inputs; its words and its floats must equal
P3's to `1e-12` and exactly. Its own `--self-test` must exit 0, and `DP3_MUTATE=1` must exit 1.

**P5 — the reachability algebra (Q2).** At the filed `sigma_b`, per footing: the PASS edge `A - 3 sigma_b`;
today's `z_A` and its shortfall to 3 in `sigma_b`; the `sigma_b` required for a PASS at today's `g`; that
requirement against the frozen `0.020` floor; the largest `z_A` attainable at any N at today's `g` (i.e. at
`sigma_b = 0.020`); and the `g` required at the floor (`g <= A - 0.060`). Beside, **information only**, the
same three columns for every other anchor object on the record (K-AQUAL band floor/top, K-AQUAL and K-ROUTEA
and a0-line asymptotes), each with its file; the registered anchor stays the registered anchor.

**P6 — the Newton-side number (Q3), re-derived.** `iso(s, L*) = (1/2)(s / L*)^2` with `s = 20 kAU =
20e3 x 1.495978707e11 m` and the record's own constants (`PC = 3.0857e16 m`, the D7d/C6 code). Print the value
at `L* = 24 / 25 / 50 / 90 pc` and at the record's **fitted** `L* = 25 pc`. Control bar **1e-12 relative**
against C6's committed `CFG740_isolated` at 24 / 25-not-stored / 50 / 90 pc. Then, at the filed `sigma_b` and
the registered anchors, print the label a data value **exactly at** `1 + iso(20 kAU, 24 pc)` would read, and
the same at the fitted 25 pc; print the discrepancy of the record's `8.1e-6` from the 25-pc value.

## 5 · The word — exact definitions

**The lane word is the label's word, one of `PASS` / `FAIL` / `UNDECIDED`, read from the primary P3 cell, in
this order:**

- **`PASS`** — the primary label is `LAW_FIRST_EXCLUDED` on at least one footing. (G15's PASS branch; beside
  it the footing that reaches it and its `z_A`.)
- **`FAIL`** — the primary label is `SCREENED_EXCLUDED` or `BOTH_EXCLUDED` on at least one footing.
- **`UNDECIDED`** — every other case: `UNDECIDED`, `UNDECIDED_GATE`, `UNDECIDED_ROBUSTNESS`, `GUARD_ZONE`,
  `SUB_NEWTON_NO_VERDICT`, or an unusable input. `UNDECIDED` is not survival and not exclusion.

**Beside the word, always printed:**

- **PASS-BRANCH `REACHED` / `NOT REACHED`** — `REACHED` iff the word is `PASS`; otherwise `NOT REACHED` with
  the shortfall in `sigma_b`, and one of
  - **`UNREACHABLE AT ANY N`** — the `sigma_b` needed at today's `g` is **below** the frozen `0.020` floor;
  - **`REACHABLE AT LARGER N`** — it is at or above the floor, with the `sigma_fit` and pair factor implied.
- **The row word, unchanged:** G15 reads **CANNOT BE DECIDED WITH DATA IN HAND** unless the label is
  `LAW_FIRST_EXCLUDED` (PASSES) or a boost-side exclusion (FAILS); this lane reports that reading and does not
  write a gate word for the record.

## 6 · Controls (each must PASS) and twins (each must FAIL on content, exit 1)

| id | control | bar |
|---|---|---|
| C1 | the filed label reproduced from the filed inputs (P3 filed cell) | `1e-12` on `sigma_b`, edges, `z_N`, `z_A`; exact words + robustness |
| C2 | the record's fits reproduced by the unmodified pipeline (P2) | `0.00e+00` on `1.1375 / 0.0475 / 1.1575 / 0.0487` |
| C3 | this lane's label function == `dr4_outcome_map.py` (P4) | floats `1e-12`, words exact |
| C4 | `dr4_outcome_map.py --self-test` exit 0 and `DP3_MUTATE=1` exit 1 | exit codes |
| C5 | catalogue count + sha256, pipeline sha256 (P1) | exact |
| C6 | `iso(20 kAU, L*)` vs C6's committed `CFG740_isolated` at 24 / 50 / 90 pc | `1e-12` relative |
| C7 | `sigma_sys(b)` rebuilt from the record's ladder shifts by the O12 rule | `1e-12` on `0.04125` / `0.03000` |
| C8 | arithmetic: `sigma_b = sqrt(sigma_fit^2 + sigma_sys^2)`; `z_N`, `z_A` from `g`, `A`, `sigma_b` | `1e-15` |

| twin | false assertion that must fail |
|---|---|
| T1 | "the registered DR4 label on the 7,416-pair catalogue is `LAW_FIRST_EXCLUDED` (G15 PASSES)" |
| T2 | "G15's PASS branch is reached at today's `sigma_b`: `(A - g)/sigma_b >= 3`" |
| T3 | "the `sigma_b` needed for a law-first label at today's `g` is **above** the frozen `0.020` floor" |
| T4 | "a data value exactly at form B's Newton-side prediction reads `LAW_FIRST_EXCLUDED` on **both** footings" |
| T5 | "the Newton-side number is independent of `L*` (24 pc and 50 pc agree to 10 %)" |
| T6 | "the 7,416-pair catalogue's `g` sits below the law-first edge" |
| T7 | "the K-AQUAL band **top** raises `z_A` past 3 at the filed `sigma_b`" |

A twin that passes means these criteria are wrong: it is stated in `DEPARTURES.md` **first** and the word is
not claimed.

## 7 · Failure and honesty rules

1. **Pipeline unusable** (absent, non-zero exit, no fit line): word `UNDECIDED` with cause `DATA-MISSING`; the
   label is computed from the filed inputs only, every input labelled; Q2's algebra still stands (it uses no
   data).
2. **Pipeline not exact** (within one grid step `0.0025` on `g` and `sigma_fit`): the primary cell is the
   reproduced fit, the filed cell printed beside, the delta in `sigma_b` units stated; if the two cells read
   different words, **both are reported** and the lane word is `UNDECIDED` with the discrepancy named, never
   averaged and never silently resolved toward the filed `UNDECIDED`.
3. **Any control fails**: the affected section is `NOT EVALUABLE` and its word is not claimed.
4. No number is reported without its script, its captured `.out` and its input label. No network. No file is
   deleted. Footings are never pooled.
5. The record's own `8.1e-6` is quoted as the record's number and re-derived; if the re-derivation disagrees
   beyond the frozen bar the disagreement is printed, not repaired.

## 8 · What this lane does NOT do

- It does not create, read or simulate D15, and does not read the catalogue as a fresh arriving sample.
- It does not re-grade G15, G2 or any gate word; it does not change PREREG §2, the anchors, `k`, the gate
  ceiling, the guard or `sigma_sys(b)`.
- It does not choose an anchor, a kernel or a band; anchor variants in P5 are **information only**.
- It does not pool footings and does not average the canonical and alt cells.
- It does not claim that form B's wide-binary prediction is derived from form B's action: it re-derives the
  record's arithmetic for `8.1e-6` and quotes the record's claim that this is form B's number.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
