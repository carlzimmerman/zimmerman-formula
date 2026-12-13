# QW7D_G0B_PHASE — one statistic, both G0b clauses: the fold phase average carries them, `R_3` does not

**Word: `SINGLE-STATISTIC-PASS`.** One statistic, built only from the record's own objects
and with no fit, satisfies **both** of G0b's clauses at the 5.41 share: `S3`, the phase
average of `D = Q/C_law` at the record's own continuation-derived fold surface. On the
statistic's own cycle weights its clause-2 value is **`A5 = 5.148364` canonical /
`4.476384` alt** (both `>= 1`): the law's charge at that surface averages
`<C_law/M_b> = 1.050819 / 1.208565`, so the charge clause 1 needs is
**`Q_req = 1.050819 / 1.208565 M_b` = `0.194236 / 0.223395` of the share**, and the
5.41 share covers that requirement **5.15x / 4.48x**. The measured value of that same
statistic is **`D_bar = 0.025495184` canonical / `0.023443170` alt — 39.223x / 42.656x
below clause 1** — so what stands between G0b and its target at that surface is
**delivery magnitude, not conservation**.

At the record's `R_3` no statistic can satisfy both clauses, and this lane measures why:
`C_law(R_3) = 8.968268 / 9.899789 M_b`, `A5 = 0.603238 / 0.546476 < 1`, the share short by
**1.657721x / 1.829906x** (the record's I10 pair, re-derived from its own `C_law/M_b`).
The phase average cannot even be formed there: over `z = 0.20-0.55` the `R_3` surface is
**secular** — one median crossing, `n_c = 0` in all six graded cells — so the phase lottery
QW5_G0B_PHASE found is a property of the derived fold surface, not of `R_3`.

`G0b`'s gate word is unchanged: **FAILS**. This lane writes no gate word, adopts nothing,
and regrades no record number. `kappa = 1/2`, `5.41` and `L*` stay FITTED; footings are
never pooled.

Criteria `FROZEN_CRITERIA.md` committed ALONE first at `142c43a992`, before any script,
run or number of this lane existed. `AMENDMENT_A1.md` (gate G6's three analytic-control
defects only) committed alone at `9a4bf61a67` before the corrected G6 run. Every number
below is produced by `scripts/qw7d_driver.py` (five runs), `scripts/qw7d_analyze.py`,
`twins/qw7d_twins.py` or read from a committed record file named inline; the merged record
is `QW7D_G0B_PHASE_results.json`, the captures `qw7d_driver.out`, `qw7d_analyze.out` and
`twins.out`.

## 1. The two clauses, and what "one statistic" has to mean

Copied from the record (its own requirement string for the row,
`qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/package.json`, roster entry `G0`):

- **C1 (delivery):** `D_3 >= 1` on each footing — delivered charge equals the law's charge
  at the surface.
- **C2 (share):** `A5 = 5.41/(C_law/M_b) >= 1` on each footing — the law's charge at that
  surface fits inside the per-halo share `X = 5.41` (FITTED).

Because `D = Q/C_law` and C2 caps `Q`, the pair is jointly satisfiable at a surface **iff
that surface's law charge fits inside the share**; nothing about the delivery magnitude
enters that condition. The criterion was frozen before any number: `A5(S) = X/<C_law>_S`
with `<C_law>_S` the **same weights** as the statistic (the record's own
cycle-weighted charitable normalization, `QW5_G0B_PHASE`'s `1 - X/<C_law/M_b>`), and
`satisfiable iff A5(S) >= 1` on both footings.

Three statistics were frozen in advance (criteria section 3), no fourth admitted:

| id | what | source |
|---|---|---|
| `S1` | the record's one-phase `D_3` at `R_3`, `log10 M_b = 10.75`, `z = 0.3` | QW4_G0B_FLUX `K5_bench`, **read, not recomputed** |
| `S2` | the phase average at `R_3` (PHASE's cycle rule, window `z in [0.20, 0.55]`) | the four committed CSD1 series at 10.45 / 11.5 + this lane's `B` runs at 10.75 |
| `S3` | the phase average at the derived fold surface (PHASE's statistic) | this lane's dense `MS` runs at 10.75, controlled against PHASE's committed values |

## 2. The result table (per footing, never pooled)

| statistic | measured value (can / alt) | `<C_law>/M_b` (can / alt) | `A5` (can / alt) | `Q_req` as x the share | clause-1 shortfall |
|---|---|---|---|---|---|
| **`S1` `R_3` one phase** | 0.085696974 / 0.077701245 | 8.968268 / 9.899789 | **0.603238 / 0.546476** | **1.657721x / 1.829906x (over)** | 11.669x / 12.870x |
| **`S2` `R_3` phase average** | **does not exist** (n_c = 0, six cells) | 7.5678 / 8.3598 (whole-window) | **0.714871 / 0.647148** | **1.398855x / 1.545242x (over)** | 11.73x / 12.95x (whole-window D) |
| **`S3` fold phase average** | **0.025495184 / 0.023443170** | **1.050819 / 1.208565** | **5.148364 / 4.476384** | **0.194236 / 0.223395 (inside)** | 39.223x / 42.656x |

Read plainly.

1. **`S3` is the single statistic that carries both clauses.** `A5 = 5.148364 / 4.476384`
   on both footings; the share covers the clause-1 charge 5.15x / 4.48x; a delivered charge
   of `1.050819 / 1.208565 M_b` (19.4% / 22.3% of the share) would make it read exactly 1
   and stay inside the share at the same time.
2. **`S1` and `S2` cannot.** At `R_3` the law's charge is `8.968268 / 9.899789 M_b` and the
   share is `5.41`: clause 1's charge exceeds the entire share by `1.657721x / 1.829906x`.
   The whole-window reading of the same surface (`S2`'s only available value, since the
   phase average does not exist) is `7.5678 / 8.3598 M_b`, still `1.399x / 1.545x` over.
3. **The measured delivery fails clause 1 by 39.2x / 42.7x at the fold**, and by
   11.7x / 12.9x at `R_3`. The word `SINGLE-STATISTIC-PASS` is therefore a statement about
   the **joint satisfiability of the row's two clauses**, not about the delivery: `G0b`
   still FAILS, and the report says so wherever the word appears.

## 3. Why `R_3` fails, and why it cannot even be phase-averaged

`R_3` is a wall-reflection counter, not a caustic that breathes. Over the frozen window the
committed series and this lane's `B` runs give:

| cell | `R_3` range in `W` (kpc) | median crossings | complete cycles | `D` range in `W` |
|---|---|---|---|---|
| canonical 10.45 (stored) | 51.79 - 64.88 | **1** | **0** | 0.07259 - 0.07857 |
| alt 10.45 (stored) | 51.76 - 64.85 | 1 | 0 | 0.06571 - 0.07118 |
| canonical 10.75 (lane `B`) | 65.28 - 81.76 | 1 | 0 | 0.08184 - 0.08850 |
| alt 10.75 (lane `B`) | 65.22 - 81.70 | 1 | 0 | 0.07415 - 0.08025 |
| canonical 11.5 (stored) | 116.46 - 145.83 | 1 | 0 | 0.11071 - 0.11922 |
| alt 11.5 (stored) | 116.33 - 145.68 | 1 | 0 | 0.09950 - 0.10812 |

`R_3` rises monotonically through the window (a factor 1.25 in radius), so the level-crossing
detector finds exactly one median crossing and **no complete cycle**: the phase average at
`R_3` is not constructible, at any mass. What `R_3` has instead is a smooth, phase-quiet
one-phase reading — which is why `S1` is representative of its window (the direct
`B`-run output nearest `z = 0.3` reads `0.085182` vs the record's interpolated `0.085697`,
`0.9940x`; alt `0.078301` vs `0.077701`, `1.0077x`, printed as a side-number and **not**
substituted). The conclusion is structural: **the `R_3` reading has nothing to average, and
its problem is not its phase — it is its normalization.**

## 4. Why the fold passes: the normalization falls below the share

At the derived fold surface the law's charge is a different number. Over the same window,
with the same cycle weights, `<C_law/M_b> = 1.050819 / 1.208565` — an order of magnitude
below `R_3`'s `8.968` / `9.900`. (`S3` reproduces QW5_G0B_PHASE's committed `D_bar`
`0.025495183807590457 / 0.023443169850174583` **exactly**, rel `0.0`, and its
`C_over_Mb_cyclemean` to `6.2e-13`.) That single fact decides the row's consistency: the
clause-1 charge is `1.05 / 1.21 M_b` and the share is `5.41`, so both clauses can hold at
once — with `5.148x / 4.476x` of headroom.

The phase structure that made `S3` necessary is unchanged from QW5_G0B_PHASE: 29 / 26
complete cycles, `P_bar = 0.1002 / 0.1024` Gyr, phase range `0.00446-1.06858` /
`0.00398-0.90857`, and **2 of 1521** canonical outputs with `D >= 1`
(`z = 0.391613`, `0.357229`; `D = 1.034305`, `1.068581`; `R_fold = 0.8769`, `0.8728` kpc;
`Q = 0.009212`, `0.009429 M_b` = **0.170% / 0.174% of the share**). At those two phases
both clauses do hold at once — which is exactly the phase lottery `T2` shows is not a
statistic (max/mean `41.9x / 38.8x`).

## 5. The sensitivities, and the one place the pass is thin

Frozen in the criteria before the numbers; printed beside, never substituted:

| sensitivity | canonical | alt |
|---|---|---|
| pointwise `max_t C_law/M_b` (`A5` at the tightest phase) | 2.3566 (`2.2957`) — 0/1521 outputs above the share | 31.5106 (`0.1717`) — **141/1522 outputs above the share** |
| profile-scaled `Q_peak/S` (record's profile shape, one amplitude) | 0.412 M_b = **0.076x** the share | 29.194 M_b = **5.396x** the share |
| median-C `A5` | 4.9164 | 3.9097 |
| whole-window `A5` | 5.0079 (stat 0.024822) | 1.7462 (stat 0.022281) |
| pericentre pin / apocentre pin | 0.443054 / 0.004908 | 0.444610 / 0.004348 |

Read plainly. **Canonical's pass is robust under every frozen reading**: no output at the
fold touches the share, the profile-scaled requirement is 7.6% of it, and both normalized
readings (`4.92`, `5.01`) are well above 1. **Alt's pass is average-only**: its fold surface
breathes through `C_law = 31.51 M_b` at the widest excursion (141 of 1522 window outputs
above the share; the profile-scaled reading needs `5.396x` the share). The frozen primary
reading — the record's own cycle-weighted charitable normalization — is what decides the
word, and on it both footings pass. `DEPARTURES.md` D4 states this choice and its cost
plainly; there is no reading on which the *canonical* pass is in doubt, and the alt's
`SINGLE-STATISTIC-PASS` is printed as average-only wherever it appears.

The pins are not a passing statistic either: the pericentre pin reads `0.443054 / 0.444610`
(still **2.26x / 2.25x** short of clause 1, though its charge is trivially inside the share),
and the apocentre pin `0.004908 / 0.004348`. A pin satisfies clause 2 and fails clause 1; it
is printed because it is the most favourable single phase, and `T5` catches it as a
masquerade (`17.4x / 19.0x` the average).

## 6. The mass dependence of the `R_3` reading (a finding about the row, not a rescue)

The same construction at the record's other stored masses:

| cell | `<C_law>/M_b` at `R_3` | `A5` | `Q_req` as x the share | whole-window `D` | clause-1 shortfall |
|---|---|---|---|---|---|
| canonical 10.45 | 4.2796 | **1.2641** | 0.7911 (inside) | 0.075629 | 13.22x |
| alt 10.45 | 4.7252 | **1.1449** | 0.8734 (inside) | 0.068522 | 14.59x |
| canonical 10.75 | 7.5678 | **0.7149** | 1.3989 (over) | 0.085240 | 11.73x |
| alt 10.75 | 8.3598 | **0.6471** | 1.5452 (over) | 0.077246 | 12.95x |
| canonical 11.5 | 31.3684 | **0.1725** | 5.799 (over) | 0.115230 | 8.68x |
| alt 11.5 | 34.6997 | **0.1559** | 6.414 (over) | 0.104350 | 9.58x |

So the row's **inconsistency at `R_3` is mass-dependent**: at `log10 M_b = 10.45` the share
does cover the law's charge at `R_3` (`A5 = 1.26 / 1.14`, inside), at the benchmark mass
`10.75` it does not (`0.71 / 0.65`), and at `11.5` it is far from covering it
(`0.17 / 0.16`). The gate's deciding cell is the benchmark, and there the row is
inconsistent by `1.3989x / 1.5452x` on the whole-window reading and `1.657721x / 1.829906x`
on the record's one-phase normalization. This does not soften G0b: the delivery at 10.45 is
still `13.2x / 14.6x` short of clause 1.

## 7. Gates, twins, controls

**Gates: 7/7 PASS** (`qw7d_analyze.out`).

| gate | measured | word |
|---|---|---|
| G1 null arm bit-identical to the committed CSD1 run | max rel dev **0.000e+00**, 72 columns x 667 rows, 0 NaN mismatches | **PASS** |
| G2 fold statistic reproduces QW5_G0B_PHASE | `D_bar` rel **0.0**, `<C_law/M_b>` rel **6.2e-13** | **PASS** |
| G3 surfaces exist where needed | `S3` exists and passes on both footings (2 blocks); **6 `S2` cells NOT CONSTRUCTIBLE** (n_c = 0); 4/4 runs reach `z <= 0` with no stop | **PASS** |
| G4 conservation | label charge `<= 1.65e-16`; count ledger `7.2e-6 .. 8.4e-5 M_sun` absolute, `<= 4.5e-19` of `q_total` and `<= 1.3e-13` of the net crossings | **PASS** |
| G5 record reader | `D_3` rel 0.0; `C_law/M_b` exact; `A5 = 0.603238 / 0.546476` | **PASS** |
| G6 analytic estimator (**AMENDMENT A1**) | sin `1.59e-16`, switch `0.0`, piecewise `2.10e-03` with halving `2.000`, quadrature ratio **100.00**, `n_c = 6` | **PASS** |
| G7 exact arithmetic (`decimal`, 30 digits) | 6/6 at rel `0.0` | **PASS** |

G3's `S2` row is the honest shape of the lane: the statistic does not exist because `R_3`
does not breathe (section 3). It is reported as **NOT CONSTRUCTIBLE**, and the decision is
invariant to how it is classified: on its own whole-window reading `S2` has
`A5 = 0.7149 / 0.6471 < 1`, so it could not be the winning statistic under either
treatment.

**Twins 5/5 FAIL ON CONTENT; controls 6/6 PASS** (`twins.out`):
`T1` ratio-of-averages `0.6475 / 0.6634` relative gap; `T2` phase maximum `41.91x / 38.76x`
the average (and `>= 1` at two outputs); `T3` the `R_3` reading substituted for the fold
statistic `2.343 / 2.295` relative; `T4` the patch's `3375.0 M_b` as the "share" would read
`A5 = 376.3 / 340.9` against the record's `0.6032 / 0.5465`; `T5` the pericentre pin
`17.38x / 18.97x`. Controls: `C1` bit-identical; `C2` the dense run reproduces SURFACE's
single-phase `D` at `z = 0.3` **exactly** (`0.0935316469025393 / 0.004192728874592202`,
rel 0.0); `C3` the fold statistic rel 0.0 / 6.2e-13; `C4` the record's four numbers exact;
`C5` the analytic estimator and quadrature order; `C6` the `decimal` arithmetic.

## 8. What this establishes, and what it does not

It establishes, per footing and with numbers: the device and the two arms are the record's
(bit-identical null arm, exact reproduction of SURFACE's single-phase `D` and of PHASE's
`D_bar`); the phase average at `R_3` **does not exist** because `R_3` is secular
(one median crossing, `n_c = 0` in all six cells); the row's two clauses **cannot** be
satisfied at `R_3` (the share short by `1.657721x / 1.829906x` on the record's own
normalization, `1.3989x / 1.5452x` on the whole-window one); they **can** be satisfied by
**one** statistic at the record's own derived fold surface, with `A5 = 5.148364 / 4.476384`
and a clause-1 charge of `1.050819 / 1.208565 M_b` = `0.194236 / 0.223395` of the share
(canonical robust under all frozen readings, alt average-only); and the measured value of
that statistic is `0.025495184 / 0.023443170`, i.e. **39.223x / 42.656x** below clause 1.

It does not: deliver the charge (the 39x / 43x gap is measured, not closed); produce a
mechanism, a term or a donor (`QW5_ACTION_TERM`'s `P_EX` / `P_DON` are untouched); regularize
`U(y) -> a0`; provide a continuum phase-space core; re-read, regrade or replace `S1`
(`0.08569697400929531 / 0.07770124482766187` stays the record's `D_3`); reopen `G0b`; or
change any gate word. `5.41`, `kappa` and `L*` stay FITTED and nothing here is evidence
about them.

## 9. Remaining open steps (named)

1. **A charge that reaches the statistic's threshold.** The fold statistic needs
   `1.050819 / 1.208565 M_b` inside the fold surface (19.4% / 22.3% of the share) and the
   record's flow delivers `0.0268 / 0.0283 M_b`; the 39.2x / 42.7x magnitude gap is the live
   obstruction at the fold, and it is a transport problem (`P_EX`), not a conservation one.
2. **A phase-independent statistic at `R_3`** is impossible by construction (secular
   surface); what `R_3` needs is a **normalization** change, and the only routes are the
   owner's target re-read (`QW5_ACTION_TERM` I10) or a mass-dependent reading of the share
   (the row is inside at `log10 M_b = 10.45`, outside at 10.75 and 11.5).
3. **The wall-off regularization of `U(y) -> a0`** (QW5_G0B_POST D7) — untouched here; it is
   what would let the wall-off arms run at `log M_b = 9` and what makes the inner shell
   oscillate through the singular passage.
4. **The continuum phase-space core** (QW5_G0B_SURFACE open step 1) — the fold delivery is
   resolution-limited (`N = 2400`, one shell at the caustic); a converged `D_bar` needs a
   continuum representation.
5. **A device-calibrated pressure arm** and the **caustic-adapted transport identity** —
   unchanged, still open.
6. **The alt's pointwise reading**: a fold-surface statistic that is healthy at *every*
   phase would need the alt excursion (to `266.4 kpc`, `C_law = 31.51 M_b`) excluded by a
   record-derived criterion; none is frozen here, and the alt's pass is printed
   average-only.
7. **5.41 stays FITTED**; nothing here is evidence about it.

## 10. Hypothesis set attached to every number

The 2400-shell device `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5` with
CSD1's insertions at `c7b3195af1`: `A = 11.3`, `z_i = 10`, scaled grid `X in [0.03, 15] XM`,
`EPS = 1 kpc`, `FW = 1.2` (inactive in `MS`), KDK leapfrog with the device's own `dt` rules,
`mode = hubble`, `law = on`, `mu_K = 0`; arm `B` (the frozen device: wall and reflection on)
for the `R_3` series, arm `MS` (QW5_G0B_POST S1/S2) for the fold; stop thresholds
`r_min < 1e-3` kpc, wall cap 2700 s, step cap 4e6; footings through KD1's settings
(`kd1.json`, `c4008a456c`), `a0` per footing; `M_b = 5.6234132519e10 M_sun` at
`log10 M_b = 10.75`; `X = 5.41` FITTED; `C_law = mph` (CSD1's own); `Q` includes the shells
at the surface; `R_ta` is FLD1's own `v <= 0` column; window `z in [0.20, 0.55]`;
level-crossing cycles at the window median; trapezoid quadrature with linear interpolation
at cycle boundaries; `n_c >= 5` for a statistic to exist. No random draws, no network, no CMB
input anywhere in the chain.

## 11. Reproduction

```
cd qwen_4_push/AGENTS_2026_12_12/QW7D_G0B_PHASE
python3 -B scripts/qw7d_driver.py      # 5 runs, 3 workers: R2-R5 in 788 s (495.7 / 507.2 / 446.8 / 341.3 s) + the R1 smoke (264 s)
python3 -B scripts/qw7d_analyze.py     # S1/S2/S3, the decision, G1-G7 -> QW7D_G0B_PHASE_results.json
python3 -B twins/qw7d_twins.py         # twins 5/5 fail on content, controls 6/6 pass -> twins.out
```

Read-only inputs: `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/
csd1_{canonical,alt}_M{10.45,11.5}_N2400_A11.3.json`, `fable52_push/FLD1_fold_reach/
fld1_shells.py`, `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py`,
`closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json`, QW4_G0B_FLUX's, QW5_G0B_SURFACE's and
QW5_G0B_PHASE's committed results — pinned in `SOURCES.md`. The lane's own engine and lib
are QW5_G0B_PHASE's committed files copied with five mechanical substitutions (D1).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
