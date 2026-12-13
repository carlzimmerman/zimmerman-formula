# QW6_GATE_SCOPE · FROZEN CRITERIA (committed ALONE, before any script, number or capture in this folder)

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_GATE_SCOPE`, qwen_4_push wave 2026-12-12.
Scope: Astra's `instructions_from_astra/05_GATE_CORRECTIONS.md`, the two gate-scope corrections,
computationally verified. Information only; adopts nothing; changes no gate word. kappa = 1/2,
the share 5.41 and L* are FITTED. Footings canonical (`a0 = 9.3603e-11 m/s^2`) and alt
(`a0 = 1.1312e-10 m/s^2`) are computed, reported and compared SEPARATELY; never pooled. No
network; no fabricated number. Every number this lane prints comes from a committed read-only
file or from a script committed in this folder that reads only committed files.

This file fixes, before any computation: the questions, the statistics, the thresholds, the
catalog construction, the controls, the twins, the failure rules and the words. Nothing here
is changed after a number is seen; a change would be a new dated file (DEPARTURES).

## 0 · The four words, and when each is used

- **VERIFIED** — every arithmetic and statistical claim under test reproduces, to the stated
  tolerance, from the committed files; the claim's own interpretation of each statistic is
  correct. Used for Test 1 (G10c).
- **CONTRADICTED** — at least one claim under test fails to reproduce, or its stated statistic
  is misidentified. Used for either test; the failing number is printed.
- **PASS** — Test 2 (G11a): the aggregate control reproduces Astra's certified numbers AND
  every W1 host demand saturates in the joint spatial allocation with zero overdrawn cell on
  every graded catalog.
- **NO-GO** — Test 2 (G11a): the aggregate control reproduces AND the arithmetic reproduces AND
  the max-flow/min-cut proves a deficiency on realistic halo spacing, with the deficient cut
  and its deficit printed. A NO-GO is a deliverable, not a failure of the lane.

No fifth word. A `VERIFIED`/`PASS` that is not reproduced is the one fatal error; a honestly
reported `CONTRADICTED`/`NO-GO` is a result.

## 1 · Test 1 (G10c): the HUD deficit restatement

**Frozen question (Astra 05 §G10c).** Is the G10c HUD deficit the upper-endpoint distance
`0.185` / `0.223` dex, not the `0.322` / `0.359` figures; is each of the four numbers the
statistic it is claimed to be; does a uniform rescaling of predicted accelerations have to
reach about 65% / 60%; and does the fixed-seed bound in `astra_63_push/join/RESULT.md` hold
(any eight J rows improving without limit cannot reach the line)?

Committed inputs (read-only): `closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv`,
`.../hcr1.json`, `.../RESULT.md`; `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`
§5; `astra_63_push/join/{replay.py,seeded.py,four.cpp,results.json,seeded.json,join.csv,RESULT.md,CRITERIA.md}`;
`astra_63_push/gravity/Leverage.lean`; `real_research/data/alfalfa_*.tsv`;
`closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py`;
`closure_2026_11_19/FRD1_frida_udg_sealed_prediction/{prediction_table.csv,frd1_results.json,frd1.out}`;
`qwen_4_push/AGENTS_2026_12_11/QW4_A4_HUD_JOIN/REPORT.md`; `qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md`
A1/A4; `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` (only as quoted by PRX1).

**C1 · Reproduction.** Rerun `astra_63_push/join/replay.py` unchanged. PASS iff the three
committed intervals reproduce with `max_error <= 1e-4` dex as the script itself asserts, and
the printed `median` and `ci95` equal `results.json`. The published values under test are:
canonical median `-0.4221`, upper 95% endpoint `-0.28486403547885253`; alt median `-0.459`,
upper endpoint `-0.3228960907214518`; R1+NFW at canonical J median `-0.3607`, upper
`-0.2645286816227703`.

**C2 · Statistic identification.** With `L = -0.10`:
- upper-endpoint deficit `u_f = L - upper_f`; require `u_can = 0.18486403547885253` and
  `u_alt = 0.2228960907214518`, printing both to 6 dp (`0.184864` / `0.222896`, i.e. the
  quoted `0.185` / `0.223` at 3 dp);
- median distance `m_f = L - median_f`; require `m_can = 0.3221` and `m_alt = 0.3590`;
- require that `0.322` and `0.359` are **not** upper-endpoint deficits: no committed interval's
  upper endpoint lies at `-0.422` or `-0.459` (the medians), and the two pairs differ by
  0.137 / 0.136 dex.
PASS iff every equality holds at the printed precision and the assignment (median vs upper
endpoint) is the one Astra states. A claim that `0.322/0.359` are endpoint deficits is
CONTRADICTED by construction.

**C3 · Uniform-rescaling arithmetic.** A uniform rescaling of predicted accelerations by a
factor `q < 1` at fixed measured velocity moves `Delta = log10(g_obs/g_pred)` by `-log10 q`.
The factor that brings each upper endpoint exactly to the line is therefore
`q_f = 10^(L - upper_f)`. Require `q_can = 0.65352...`, `q_alt = 0.59846...` and the rounded
statement "about 65% / 60%". The arithmetic PASSES iff `|q_f - claim_f| <= 0.5 percentage
points` for claim `65%` / `60%`. Also print the same factor for the medians (context only, not
graded), and the shift each factor would impose on the other statistic.

**C4 · Fixed-seed upper-endpoint bound.** Rerun `astra_63_push/join/seeded.py` unchanged
(it compiles `four.cpp` in a temp dir; 4,000 draws, seed 11, 105-row denominator). PASS iff
(a) the printed JSON equals `seeded.json` byte-for-byte (scores `D_B_can_J = 34`,
`D_B_alt_J = 16`, `D_LCDM_R1NFW_J = 70`, planted `200`, `tested = 4780230` each);
(b) each graded score is `< 100`; (c) the percentile arithmetic is verified independently:
with `n = 4000` draws the 97.5% linear percentile is `(39 s_3899 + s_3900)/40`, so at least
100 of the 4,000 medians must reach the line, and a bound `< 100` flips at most `M < 100`
draws — the upper endpoint cannot reach the line under any eight-row improvement;
(d) an independent recomputation from the committed table of the recorded maximising
quartet's score reproduces the same integer for each of the three tables. The bound is a
statement about the *fixed* J settings and the *fixed* sample; refitting J, changing the
population model, the sample size or the field law is a new test and is not covered.

**C5 · FRD1, separately.** Read `FRD1_frida_udg_sealed_prediction/prediction_table.csv`,
`frd1_results.json`, `frd1.out` and `QW4_A4_HUD_JOIN/REPORT.md`. Report the eight graded
objects and the twelve predicted objects SEPARATELY from the 105 HUDs; the exact-AGC overlap
is zero; the join's own power statement (`0.239 dex` at 2 sigma against a 0.10 dex line) is
reported as the reason a join could not have decided G10c. No word of FRD1 or HCR1 is merged,
changed or re-graded here. PASS iff the row counts (105 HUD, 8 graded, 12 predicted) and the
zero-overlap statement reproduce from the committed files.

**C6 · Is a SLACS failure a different test?** From `01_OPEN_QUESTIONS.md` A1's committed table,
take `R = 1.86 / 1.79` (SLACS inside the Einstein radius, Chabrier) and `R = 1.17 / 1.13`
(Salpeter), where `R` is the observed-to-predicted ratio inside the Einstein radius. Print, per
footing, `Delta_R = log10 R` — the log-acceleration the missing central mass represents. Then:
(i) the two diagnostics differ in statistic (G10c: a *median and upper 95% endpoint of a
per-object log-residual* against a `-0.10` line; SLACS: a *central mass ratio inside one
radius*), in sample (105 gas-rich HUDs vs massive ellipticals inside R_E), and in sign of the
repair (`Delta_R > 0` means more predicted central acceleration, which *lowers*
`Delta = log10(g_obs/g_pred)` at fixed measured velocity);
(ii) the shift a Chabrier-side SLACS repair would impose on the HUD median is `-Delta_R`
(algebra: `Delta -> Delta - log10 R`), i.e. `-0.2695` canonical / `-0.2529` alt, moving the
canonical median from `-0.422` to about `-0.692` — away from the line;
(iii) therefore neither a SLACS failure nor a SLACS repair is a G10c test result.
PASS iff (i)-(iii) follow with the printed numbers; the claim that SLACS is a different
diagnostic is then VERIFIED, not assumed.

**Test 1 verdict.** `VERIFIED` iff C1-C6 all pass; `CONTRADICTED` if any fails, with the
failing number, the claim and the recomputed value printed side by side.

## 2 · Test 2 (G11a): the joint spatial allocation

**Frozen question (Astra 05 §G11a).** Does the committed supply arithmetic reproduce
(`F = 0.59972`, `S = 0.24838`, demand `0.23848`, available `0.40028` at `z = 0.3`); do the
local numbers reproduce (lightest debit `53.50%` at `z = 0.3`, `69.13%` at `z = 0`; two
overlapping withdrawals exceed the available density); does `Overlap.lean`'s exact two-host
bound reproduce (`shared fraction <= 0.6624` at `z = 0.3`, `<= 0.2718` at `z = 0`, unrounded
before deciding); and does a **joint spatial allocation** on the committed halo/void catalog
saturate every W1 host demand with zero overdrawn cell, or return a deficient cut?

Units and the record's own definitions (all read, none invented):
- `D = Delta_ta = 11.81` (`FDP1`/`CFG556`), `SHARE = 5.41`, `X = 59.4861236732721` canonical /
  `59.50285020948403` alt at the frozen node (`log10 M_b = 10.75`, `z = 0.3`, `RGK1`).
- The record's debit: `debit(F, m) = m (D - F) / ((1 - F) ((7/2)^3 - 1))`, exactly as encoded
  in `astra_63_push/gravity/Overlap.lean` and in `certify.check_supply`'s
  `max_local_depletion`. "Available uniform field in the shell `[1, 3.5] x_ta`" is normalized
  to 1 per host; a host's demand in those units is `w_i * debit(F, 1)` with `w_i` the row sum
  of `compensated.json`'s `tenths_of_XMb` (`1.0, 1.0, 1.0, 0.8` for bins 1-4).
- `F`, `S`, `E` (= demand `d_tab`), `A = 1 - F` at both epochs are `compensated_results.json`'s
  `supply` block, which `certify.check_supply` computes from `pop.npz` and the four-bin weights.

**G1 · Aggregate control.** Recompute `F, S, E, A, aggregate_depletion, max_local_depletion,
volume` at `z = 0.3` and `z = 0` from the committed Tinker08 accounting (`CFG556` formulas,
`z`-0 normalisation; the `population.py` path) and the four-bin weights. PASS iff every value
equals `compensated_results.json`'s `supply` block to a relative `1e-12`, and the printed
rounded statement matches Astra's `F = 0.59972`, `S = 0.24838`, demand `= 0.23848`,
available `= 0.40028` at `z = 0.3`. This is a necessary check only: it says nothing about
where the charge is.

**G2 · Local arithmetic.** Print, per epoch: `debit(F, 1)` (the heaviest row),
`debit(F, 0.8)` (the lightest row), `2 * debit(F, 0.8)` and `2 * debit(F, 1)`. PASS iff
`debit(F, 0.8) = 0.5350387` at `z = 0.3` (53.50% at 2 dp) and `0.6912966` at `z = 0`
(69.13% at 2 dp), both sums exceed 1, and `debit(F, 1)` equals the committed
`max_local_depletion` (`0.6687983144` / `0.8641206908`). The "two overlapping uniform
withdrawals exceed the available density" statement is PASS iff both `2 * debit > 1` hold.

**G3 · Exact two-host bound.** From `Overlap.lean`'s `equal_capacity`
(`Feasible (1-c) (1-c) c x y <-> c <= 2 - x - y`) and `feasible_iff`
(`Feasible a b c x y <-> x <= a+c and y <= b+c and x+y <= a+b+c`), the exact equal-capacity,
two-full-withdrawal condition is `c <= 2 - 2 d` with `d = debit(F, 1)`. Require, **unrounded**:
`c_max(0.3) = 0.6624033712...` and `c_max(0) = 0.2717586183...`, i.e. the quoted `0.6624` /
`0.2718` at 4 dp. PASS iff the unrounded values reproduce to `1e-10` and the rounding is
correct (round-half-even on the 5th decimal is not needed at these digits). The derivation
must be checked in Lean: `Overlap.lean` and `Leverage.lean` compile from source into an empty
folder OUTSIDE the repository, with the record build folder off the search path, exit 0, and
`#print axioms` lists only `[propext, Classical.choice, Quot.sound]`.

**G4 · The catalog (frozen construction).** The record holds no spatial catalogue (QW5_DONOR
D11, `CLOSURE.md` step 4). The catalog is therefore a deterministic function of committed
quantities; only the *arrangement* is free, and both sides of that freedom are graded:
- **Hosts.** The four W1 bins of `compensated.json` at the epoch. Number density per bin `n_i`
  = the committed Tinker08 mass-function counts inside that bin (CFG556, `z`-evolved), in
  `Mpc^-3`; the control `W(0)/W5 = 1` to `1e-12` reproduces `fdp1`'s own `K_mf_z0`. Turnaround
  mass `M_ta,i = (1 + 1/5.41) X M_b,i` with `M_b,i` the mass-function-weighted mean baryon mass
  of the bin; `V_ta,i = M_ta,i / (D * rho_bar)`; `R_ta,i = (3 V_ta,i / 4 pi)^(1/3)`;
  `R_out,i = 3.5 R_ta,i`, `R_in,i = R_ta,i`. These are the record's own `Delta_ta` geometry, the
  one its debit formula is written in.
- **Primary (graded) catalog — clustered, "realistic halo spacing".** 64 catalogs, seeds
  0..63: `N = 216` hosts uniform in a periodic cube of side `L = 6 a`, `a = n_tot^(-1/3)`,
  `n_tot = sum_i n_i`; bin assigned by the golden-ratio sequence `u_k = frac(k * (sqrt(5)-1)/2)`
  over hosts ordered by the seed's random key, so the counts follow `n_i / n_tot`.
- **Control catalog — homogeneous, the record's own model.** The same 216 hosts on a simple
  cubic lattice at spacing `a` (x fastest), bins by the same golden-ratio rule over `k` itself.
  This is the most favourable arrangement consistent with the committed density; it is a
  CONTROL, not the graded object.
- **Cells.** Cubic grid, `h = a/6`, 36^3 cells per box, periodic. Each cell's inventory is the
  uniform background in that cell, counted ONCE: `cap(c) = h^3` (field density 1). Access
  fraction `f(h, c)` = fraction of the cell's volume inside host `h`'s shell `[R_in,h, R_out,h]`,
  computed by the deterministic 4^3 sub-point midpoint rule; `cap(h -> c) = f * h^3`. A host may
  draw only from cells inside its own shell; the cell's total outflow to all hosts is capped at
  `h^3`; the host->cell capacities are not summed into the cell cap (the cell cap is the hard
  constraint), which is what "cap outgoing flow at remaining inventory" means here.
- **Flow.** `source -> host` capacity `= w_i * debit(F, 1) * V_shell,i` (Mpc^3, field density 1);
  `host -> cell` as above; `cell -> sink` capacity `= h^3`. Max-flow by Dinic on the integer
  scaling `1e-4 Mpc^3` per unit. Demands saturate iff `flow >= sum(demand) * (1 - 1e-9)`;
  "zero overdrawn cell" iff every cell's total outflow `<= h^3 (1 + 1e-9)`.
- **Exact pair certificate (grid-free).** For every pair of hosts with `s < R_out,i + R_out,j`
  (periodic minimum image), compute the exact lens union volume of the two spherical shells and
  test `d_i V_i + d_j V_j <= |shell_i u shell_j|`. A failing pair is a valid min-cut of size 2
  and is printed with `s`, the overlap fraction of the smaller shell, the demand sum and the
  union inventory.

**G5 · Verdict.** `PASS` iff G1-G3 pass AND every one of the 65 catalogs (64 clustered + 1
homogeneous) saturates with zero overdrawn cell. `NO-GO` iff G1-G3 pass AND any catalog returns
a deficient cut (max-flow deficit or an exact failing pair), with the cut, its demand, its
inventory and the deficit printed; the smallest exact pair cut is reported as the witness.
`CONTRADICTED` iff G1, G2 or G3 fails. The homogeneous control's result is reported beside the
word either way: a saturating homogeneous control with a deficient clustered catalog says the
record's model passes only in the most favourable arrangement, and the word is still NO-GO.

**G6 · Twins (each must FAIL on content).**
- `T-IGNORE-OVERLAP`: every host's shell inventory counted in full, no shared-cell cap (the
  "pair check is enough / count the field twice" error). Must saturate where G5 finds a
  deficiency and must violate the cell cap; FAILS the frozen cell-cap clause.
- `T-NEG-DENSITY`: allow the host to draw more than its accessible inventory (negative final
  density). Must show a total withdrawal above the inventory in at least one cell; FAILS the
  nonnegativity clause `sum_h f(h,c) <= 1`.
- `T-DROP-CAP`: remove the `cell -> sink` capacity (unbounded inventory). Must saturate every
  catalog trivially with total flow above the true available field; FAILS the "background
  counted once" clause.
Each twin is a committed script under `twins/`; each must print `TWIN FAILS AS REQUIRED`.
A twin that passes means these criteria were wrong: that is a DEPARTURES entry, not a fix.

**G7 · Controls (each must compile/pass).**
- `K1` the aggregate block equals `compensated_results.json` (same as G1, rerun inside the
  twin harness).
- `K2` the exact pair criterion, in the equal-shell limit `R_i = R_j`, reproduces
  `c <= 2 - 2d`: at `c = c_max + 1e-6` it reports infeasible and at `c_max - 1e-6` feasible.
- `K3` the two-sphere union volume agrees with a 2e6-point deterministic Monte Carlo to `2e-3`
  relative for three test geometries.
- `K4` a zero-demand catalog (all `w_i = 0`) saturates with flow 0 and zero overdrawn cells.
- `K5` a planted deficient pair (`d = 0.99`, coincident shells) is caught by both the flow and
  the exact pair certificate.
- `K6` the flow solution conserves: `sum(source->host) = sum(host->cell) = sum(cell->sink)`
  to `1e-9`, and every cell's outflow equals its inflow.
- `K7` `Overlap.lean` + `Leverage.lean` compile from source, standard axioms only
  (the same build as G3; the build log and axiom report are captures).
A control that fails is a lane failure, reported as such.

## 3 · Failure rules and hygiene

- A number quoted without its committed source file or its committed script is not a result.
- Any tolerance is printed with the number it applies to. No threshold moves after a run.
- `_scratch/` inside this folder is untracked and is not a deliverable.
- Commits: `FROZEN_CRITERIA.md` alone first (this file), then the result commit; pathspec only;
  `git diff --cached --name-status` before every commit; no absolute repo path in any committed
  output.
- Every committed file of this lane ends with the termination line, verbatim:
  `qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.`

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
