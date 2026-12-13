# QW7D_G0B_PHASE — frozen criteria (one statistic, both G0b clauses)

Lane `qwen_4_push/AGENTS_2026_12_12/QW7D_G0B_PHASE`, wave 2026-12-12. This file is
committed **ALONE FIRST**, before any script, run, number or JSON of this lane exists in
this folder. Read with `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` and
`qwen_4_push/AGENTS_2026_12_12/WAVE5.md`. Read-only inputs, all pinned in `SOURCES.md`:
QW4_G0B_FLUX (the frozen `D_3`), QW5_G0B_POST (the continuation and the wall-off step),
QW5_G0B_SURFACE (the derived fold surface), QW5_G0B_PHASE (the phase average and its
cycle rule), QW5_FORMATION_NORM (`A5`), QW5_ACTION_TERM (`Q_req`, `P_EX`/`P_DON`), the
CSD1 stored runs (the device's own series), FRZ1's `CLOSURE_SHEET.md` and PRX1's
`PREREG_OPEN_ROWS.md` (the G0b row as registered).

Lane question. G0b's row carries **two clauses**. WAVE_STATUS's named open item for
G0b asks for "a phase-average or phase-pinned surface statistic + the wall-off
regularization of U(y) -> a0 + the continuum phase-space core". QW5_G0B_PHASE supplied
the phase average at the derived fold surface and measured it (`D_bar = 0.025495`
canonical / `0.023443` alt, FAIL). What it did **not** do is the question this lane
asks: **can ONE statistic, built only from the record's own objects and with no new
fit, satisfy BOTH of G0b's clauses at the 5.41 share — and if not, what is the exact
ceiling and ratio gap?** The record's own current answer is a single sentence
(`qwen_4_push/AGENTS_2026_12_12/IMPOSSIBILITY_SCOPE_2026_12_13.md` section 2): "G0b —
row-inconsistent, not theory-impossible. The row carries two unequal clauses:
D3 >= 1 needs 8.9683/9.8998 M_b while the share is 5.41 M_b (ratio
1.657726/1.829908)." This lane tests that sentence with a statistic rather than
restating it.

## 1. The two clauses, copied from the record (not paraphrased)

From the record's own requirement string for the G0b row
(`qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/package.json`, roster entry `G0`, which
carries `G0b`; cert. `800891f37d` row G0b):

> rule 6's charge delivered by the action's own clock flow at moving R3: **D_3 >= 1 on
> both footings** and **A5 = 5.41/(C_law/M_b) >= 1**.

Frozen, verbatim in meaning:

- **C1 (the delivery clause).** `D_3 >= 1` on each footing separately, where
  `D_3 = Q(R_3)/C_law(R_3)` is the delivered charge over the law's own charge at the
  record's third caustic.
- **C2 (the share clause).** `A5 = X/(C_law/M_b) >= 1` on each footing separately with
  `X = 5.41` FITTED: the law's own charge at that surface must fit inside the per-halo
  share.
- The CLOSURE_SHEET's sentence for the same row (`G0 (via G0b) ... the clock's own flow
  gives 1-7 % (2-12 % seeded) of rule 6's charge`) and PRX1 section 8's registered
  reading ("G0b stays FAILS until a lane with criteria frozen first derives rule 6's
  charge from the action's own clock flow") are the same two clauses. Nothing in this
  lane changes a word of either.

**Arithmetic consequence, frozen here as the *definition* of the test (not as a new
result):** C1 needs a delivered charge `Q >= C_law`; C2 needs `Q <= X M_b`. Hence a
statistic `S` with charge normalization `<C_law>_S` is **jointly satisfiable** iff
`<C_law>_S <= X M_b`, i.e. iff `A5(S) >= 1`. The two clauses contradict each other at
any surface whose law charge exceeds the share, and they do not contradict each other at
any surface whose law charge does not. That is the whole content of "row-inconsistent",
and it is a property of the **surface the statistic is evaluated at**, not of the
delivery magnitude.

## 2. What may not change

The law, `kappa = 1/2` (FITTED), `X = 5.41` (FITTED), `L*` (FITTED), the device, the two
arms, the surface definitions, the benchmark mass, the 5 % arm band, and G0b's gate word.
Footings are never pooled: canonical `a0 = 9.3603e-11 m s^-2`, alt `a0 = 1.1312e-10
m s^-2`. No network. No fit: every surface, series, mass, share and benchmark used here
is read from a committed record file or produced by the record's own device at the
record's own settings. The only quantities this lane computes are **weighted means of
committed series** and their exact arithmetic consequences.

## 3. The three statistics (all frozen before any number)

A **statistic** is a functional of the record's own per-output series
`(t, R_s(t), Q_s(t), C_law(R_s(t)))` producing **one number per footing** at a named
surface. Exactly three are frozen; no fourth is admitted, and no value is selected
after the fact.

### S1 — the record's one-phase reading at `R_3` (the frozen benchmark)

`S1 = D_3` at `log10 M_b = 10.75`, `z = 0.3`, read from QW4_G0B_FLUX's committed
`K5_bench` (`0.08569697400929531` canonical / `0.07770124482766187` alt) — a bilinear
interpolation of the device's `9 / 10.45 / 11.5` cells in `log10 M_b` and `z = 0, 2.2`.
Its charge normalization is the same interpolation's `C_law/M_b`
(`8.968268269898465` / `9.89978881654255`).
**This reading is read, never recomputed.** It is the reading the gate's `D_3` names.

### S2 — the phase average at `R_3` (new; QW5_G0B_PHASE open step 3)

`S2 = Dbar_R3`, the **mean over complete oscillation cycles of the per-cycle time
average of `D = Q(R_3)/C_law(R_3)`**, with the cycle rule, window, sampling and
quadrature **inherited verbatim** from QW5_G0B_PHASE FROZEN_CRITERIA sections 5.1-5.4:

- window `W = { k : 0.20 <= z_k <= 0.55 }`, endpoints included, in redshift — no phase
  is chosen;
- with `M` = the median of `R_3` over the outputs in `W`, an **upward crossing** is a
  consecutive pair both in `W` with `R_3(k) < M <= R_3(k+1)`, at the linearly
  interpolated time; a **complete cycle** is a pair of consecutive upward crossings
  strictly inside `W`; `n_c >= 5` is required for the statistic to exist;
- trapezoid in `t` on the output samples, with `D` and `C_law` linearly interpolated at
  a cycle boundary;
- `Dbar_R3 = (1/n_c) sum_c trapz_c(D) / (t_b - t_a)`; `<C_law>_S2` is the same
  cycle-weighted mean of `C_law(R_3)` (equal weight per complete cycle).

Sources for S2, per cell, and this is frozen now:

- `log10 M_b = 10.45` and `11.5`, both footings: the **committed CSD1 stored runs**
  `csd1_<footing>_M<mass>_N2400_A11.3.json` (0.02 Gyr cadence, 667 outputs), columns
  `t_since_start_gyr`, `z`, `R_3_kpc`, `D_k3`, `Claw_k3`. These are the record's own
  device series and are the only surfaces stored at those masses.
- `log10 M_b = 10.75` (the benchmark mass): the record stores **no** `R_3` series at
  this mass (QW5_G0B_POST D5). This lane therefore runs the **record's own device** —
  `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5` with CSD1's insertions
  at `c7b3195af1`, arm `B` (the frozen device: wall and reflection on, every
  substitution off), both footings, `N = 2400`, the device's own `0.02` Gyr cadence,
  everything else the device's — and reads `R_3`, `D_k3` and `Claw_k3` from its own
  `nhit` counter exactly as CSD1 does. The direct `10.75` value of `S1` is printed
  beside the record's interpolated `S1`; **the record's `S1` is not re-read, regraded or
  replaced**, and the direct cell is not substituted for it.

### S3 — the phase average at the derived fold surface (QW5_G0B_PHASE's statistic)

`S3 = Dbar_fold`, the same estimator applied to `D = Q(R_fold)/C_law(R_fold)` at the
**continuation-derived fold surface**, whose definition is inherited verbatim from
QW5_G0B_SURFACE FROZEN_CRITERIA section 2 and restated here so every number carries its
own copy:

1. `J_i = (r_{i+1}-r_i)/(X_{i+1}-X_i)`, the exact derivative of the piecewise-linear
   label map; a **fold point** is a label `i` with `J_{i-1} J_i < 0`, radius `R_i = r_i`;
2. turned-around material is `r <= R_ta(t)`, `R_ta` the device's own `v <= 0` column;
3. `R_fold(t) = max { R_i : R_i <= R_ta(t), R_i > 0 }`, zero (undefined) if the set is
   empty;
4. `Q(t)` = sum of `dM_i` over shells with `r_i <= R_fold(t)` (the fold shell included);
   `C_law(R) = mph(R)` with the device's own `law_g`; `D(t) = Q/C_law`.

Measured in the arm the record uses for this surface, QW5_G0B_POST's **`MS`** (S1 exact
rank enclosed charge in force and wall radius; S2 reflection disabled, `r < 0` mirrored
with `v -> -v`), at `N = 2400` and the lane's dense `0.002` Gyr cadence (ten times the
device's; the device's `dt` rule does not read `out_dt_gyr`, so the trajectory is the
device's — a control, not an assumption). Both footings. `<C_law>_S3` is the same
cycle-weighted mean of `C_law(R_fold)`; its value against QW5_G0B_PHASE's committed
`C_over_Mb_cyclemean` (`1.050819334587166` / `1.2085647117348741`) is a control.

## 4. Clause 2 on a breathing surface: the frozen normalization rule

C1 and C2 must be evaluated **on the same object with the same weights**, or they are
not one statistic. Frozen:

- For `S1` (one phase, one output): `<C_law>_S1 = C_law(R_3)` at that output.
- For `S2`, `S3` (averages): `<C_law>_S = ` the **cycle-weighted mean** of
  `C_law(R_s(t))` over the same complete cycles that carry the statistic (equal weight
  per complete cycle). This is the record's own convention: QW5_G0B_PHASE's charitable
  clause already uses exactly this object (`1 - X/<C_law/M_b>` with the cycle weights,
  its `P5`), and QW5_ACTION_TERM's `A5` is the same ratio at a single surface.
- **Clause 2 value:** `A5(S) = X M_b / <C_law>_S = X / <C_law/M_b>_S`.
- **Clause 1 charge requirement:** `Q_req(S) = <C_law>_S` (in `M_b`), i.e. the charge
  that makes the statistic read exactly 1 under its own weights; `Q_req(S)/(X M_b) =
  1/A5(S)`.
- **Joint satisfiability:** `A5(S) >= 1` on that footing. A delivered charge
  `Q_req(S)` then satisfies C1 exactly and C2 with `Q_req <= X M_b` at the same time.

**Declared sensitivities, printed beside and never substituted for the primary:**

1. **pointwise**: `max_t C_law/M_b` over `W`, and the count and fraction of outputs with
   `C_law/M_b > X` — the strictest reading of C2 (a surface that breathes through the
   share cannot be covered at those phases);
2. **profile-scaled**: `Q_peak/S`, where `Q_peak = max_t Q` over `W` — the charge needed
   if the record's own delivery profile keeps its shape and only its amplitude is
   raised (the minimal assumption for "no new fit"); printed with its ratio to the
   share;
3. **median** instead of mean for `<C_law>`; and the plain whole-window trapezoid mean
   (no cycle trimming).

A statistic is declared **jointly satisfiable** on a footing iff the *primary*
`A5(S) >= 1`. The sensitivities do not decide the word; they are printed with their
numbers so a reader can see how much the choice of weights buys.

## 5. The decision rule (frozen; one of two words, nothing else)

- **`SINGLE-STATISTIC-PASS`** iff **at least one** of `S1`, `S2`, `S3` has
  `A5(S) >= 1` on **both** footings (separately). The report then names that statistic,
  prints `A5`, `Q_req`, `Q_req/(X M_b)` and the statistic's **measured value** with its
  clause-1 shortfall (`1/S`) per footing.
- **`ROW-INCONSISTENT`** iff **no** frozen statistic has `A5 >= 1` on both footings.
  The report then prints the exact ceiling `max_S A5(S)` per footing and the ratio gap
  `min_S <C_law>_S/(X M_b)`.
- In **either** case the report prints, per footing and per statistic: the measured
  value, `1/S` (the clause-1 shortfall), `<C_law>/M_b`, `A5`, the three sensitivities,
  and the sentence **"G0b's gate word is unchanged: FAILS."** A `SINGLE-STATISTIC-PASS`
  says only that the row's two clauses can be jointly satisfied by that one statistic; it
  is **not** a gate word, **not** a delivery claim, and **not** a regrade.

## 6. Gates (fixed here; all must pass for the lane to speak)

Every gate prints `[name] measured: <value>` / `threshold: <rule>` / `PASS|FAIL`.

- **G1 — the harness is the device (null arm).** Arm `B`, canonical, `log10 M_b = 10.45`,
  `N = 2400`, `0.02` Gyr: bit-identical to the committed stored run
  `csd1_canonical_M10.45_N2400_A11.3.json` over all 72 columns and every shared output
  (max relative deviation `<= 1e-9`, NaN positions identical).
- **G2 — the fold statistic is QW5_G0B_PHASE's.** The lane's own `S3` from its own dense
  runs reproduces QW5_G0B_PHASE's committed `D_bar` (`0.025495183807590457` /
  `0.023443169850174583`) to `<= 1e-6` relative, and `<C_law>_S3` reproduces
  `C_over_Mb_cyclemean` to `<= 1e-6` relative.
- **G3 — the surfaces exist where the statistic needs them.** In every graded cell:
  `R_s > 0` and `C_law > 0` at every output in `W` (coverage `1.0`), `n_c >= 5`, finite
  `P_bar`; and the lane's `B` runs at `10.75` reach `z <= 0.05` with no stop condition.
- **G4 — conservation.** In every lane run: label charge `|sum dM - q_total|/q_total
  <= 1e-12`; the exact count ledger at the moving surface (side `r <= R_fold`, CSD1's
  convention) residual `<= 1e-12`; `max Q/q_total <= 1`.
- **G5 — the record's numbers are readable and agree.** `S1 = 0.08569697` / `0.07770124`
  and `C_law/M_b = 8.968268 / 9.899789` from QW4's committed JSON to `<= 1e-6`
  relative; `A5 = 0.603236 / 0.546476` recomputed as `5.41/8.9683` and `5.41/9.8998`
  to `<= 1e-6`; `D_3`'s charitable `Q_req = 3.5583 / 4.4898 M_b` read from
  QW5_ACTION_TERM.
- **G6 — the estimator is right on known answers.** On a sinusoid
  `D = d0 + d1 sin(2 pi t/P)`, a two-state switch, and an asymmetric piecewise-linear
  shape sampled at the lane cadence, the cycle mean is recovered to `<= 1e-9` relative
  and the cycle count is exact; the trapezoid error falls by `>= 50` when the cadence is
  divided by 10.
- **G7 — the arithmetic is exact.** Every ratio the word depends on (`A5`, `1/A5`,
  `C_law/X`, `1.657726`, `1.829908`, `Q_req/(X M_b)`) is recomputed in `decimal` at 30
  digits from its printed inputs and agrees to `<= 1e-9` relative.

A failed gate makes the lane's word `OPEN (exact step)`; it never weakens a gate and
never suppresses the measured number.

## 7. Twins and controls

Twins must **FAIL on content** (exit 1, with the catching numbers printed). Controls
must **pass** (exit 0). A twin that passes means the criteria were wrong and
`DEPARTURES.md` must say so.

**Twins**

- **T1 — ratio of averages masquerading as the average of ratios.** Present
  `<Q>/<C_law>` as the phase average. Catch: `|ratio - Dbar|/Dbar >= 0.20` on both
  footings (the Jensen gap QW5_G0B_PHASE measured at 0.650 / 0.665).
- **T2 — a phase maximum masquerading as the statistic.** Present `max_t D` as the
  phase-independent statistic. Catch: `max_t D / Dbar >= 5` on both footings and
  `max_t D >= 1` while `Dbar < 1`.
- **T3 — the `R_3` reading masquerading as the fold statistic.** Present `S2` as `S3`.
  Catch: `|S2 - S3|/S3 >= 0.20` on both footings.
- **T4 — the patch's whole charge masquerading as the share.** Replace `X = 5.41 M_b` by
  the device patch's own charge `q_total = 9.5120e13 M_sun = 1691.5 M_b`. Catch: this
  would declare the `R_3` row jointly satisfiable (`A5_patch = 188.6 >= 1`) against the
  record's own I10 (`A5_share = 0.603236 < 1`); the twin exits 1 on the frozen share
  being `5.41 M_b` exactly, and the two `A5` values are printed.
- **T5 — a pinned phase masquerading as the phase-independent statistic.** Present the
  pericentre-pinned reading as the statistic. Catch: `D_peri / Dbar >= 2` on both
  footings.

**Controls**

- **C1 — null-arm reproduction** (G1), 72 columns x every shared output, bit-identical.
- **C2 — dense-cadence equivalence**: the lane's dense `MS` run reproduces
  QW5_G0B_SURFACE's committed single-phase `D` at `z = 0.3` (`0.0935316469025393` /
  `0.004192728874592202`) to `<= 1e-4` relative.
- **C3 — fold-statistic reproduction** (G2), both footings, `<= 1e-6`.
- **C4 — record reader** (G5), all four numbers.
- **C5 — analytic estimator and quadrature order** (G6).
- **C6 — exact arithmetic** (G7), `decimal`, 30 digits.

## 8. Words this lane will use

- `SINGLE-STATISTIC-PASS` / `ROW-INCONSISTENT` exactly as defined in section 5, always
  with the statistic named and the numbers printed per footing.
- `OPEN (exact step)` iff a gate G1-G7 fails.
- The lane writes no gate word, adopts nothing, regrades nothing, and claims closure
  only for the scope measured: **joint satisfiability of G0b's two clauses by one
  statistic built from the record's own objects.** It says nothing about whether the
  action can deliver that charge (QW5_ACTION_TERM's `P_EX`/`P_DON` are untouched), and
  nothing about the wall-off regularization of `U(y) -> a0` or the continuum
  phase-space core, which stay open and are named in the report.

## 9. Runs this lane will make (fixed here, so the report cannot drift)

Exactly five device runs, each from the record's own device and settings:

| id | arm | footing | `log10 M_b` | `N` | cadence | purpose |
|---|---|---|---|---|---|---|
| R1 | `B` | canonical | 10.45 | 2400 | 0.02 | G1 null control, bit-identical |
| R2 | `B` | canonical | 10.75 | 2400 | 0.02 | the `R_3` series at the benchmark mass |
| R3 | `B` | alt | 10.75 | 2400 | 0.02 | the `R_3` series at the benchmark mass |
| R4 | `MS` | canonical | 10.75 | 2400 | 0.002 | `S3`, dense, G2/C2/C3 |
| R5 | `MS` | alt | 10.75 | 2400 | 0.002 | `S3`, dense, G2/C3 |

No ladder, no new mass, no new arm, no new surface. The `10.45`/`11.5` `R_3` series are
read from the committed CSD1 runs and are not rerun.

## 10. Hypothesis set attached to every number

The 2400-shell device `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5` with
CSD1's insertions at `c7b3195af1`: `A = 11.3`, `z_i = 10`, scaled grid
`X in [0.03, 15] XM`, `EPS = 1 kpc`, `FW = 1.2` (inactive in `MS`), KDK leapfrog with
the device's own `dt` rules, `mode = hubble`, `law = on`, `mu_K = 0`; arms `B` (frozen
device) and `MS` (QW5_G0B_POST S1/S2); stop thresholds `r_min < 1e-3 kpc`, wall cap
2700 s, step cap 4e6; footings through KD1's settings (`kd1.json`, `c4008a456c`), `a0`
per footing; `M_b = 5.6234132519e10 M_sun` at `log10 M_b = 10.75`; `X = 5.41` FITTED;
`C_law = mph` (CSD1's own); `Q` includes the shells at the surface; `R_ta` is FLD1's own
`v <= 0` column. No random draws, no network, no CMB input anywhere in the chain.
Nothing here is evidence about `5.41`, `kappa` or `L*`; all three stay FITTED.

## 11. Deliverables and commit discipline

`FROZEN_CRITERIA.md` (this file, alone first); `REPORT.md`; `DEPARTURES.md`;
`SOURCES.md`; the engine/analysis/twin/control scripts with their `.out` captures and
`QW7D_G0B_PHASE_results.json`; `twins/` and `twins/controls/`; `_scratch/` holds the run
JSONs and is untracked and uncommitted. Pathspec commits only, with a private
`GIT_INDEX_FILE` seeded from `HEAD`; `git diff --cached --name-status` before every
commit; anything foreign is unstaged; `index.lock` is polled in a bounded loop and never
deleted; no absolute repo path in any committed output; every committed file ends with
the termination line below; footings never pooled; no fabricated number — a measured
FAIL is the deliverable.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
