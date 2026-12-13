# QW6_GATE_SCOPE · REPORT: Astra's two gate-scope corrections, computed

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_GATE_SCOPE`, qwen_4_push wave 2026-12-12. Criteria
`FROZEN_CRITERIA.md` committed ALONE first at `70650192a5`, before any script, number or capture
existed in this folder. Information only; adopts nothing; changes no gate word. kappa = 1/2, the
share 5.41 and L* are FITTED. Footings canonical (`a0 = 9.3603e-11 m/s^2`) and alt
(`a0 = 1.1312e-10 m/s^2`) are computed, reported and compared SEPARATELY; never pooled. No
network; no fabricated number. Every number below is produced by a committed script of this lane
from committed read-only files, or read from a committed record file named inline.

## 0 · The two words

| test | word | headline |
|---|---|---|
| **Test 1, G10c** | **VERIFIED** | 17/17 checks. The HUD deficit is `0.184864 / 0.222896` dex on the upper 95% endpoint, not `0.322 / 0.359` (which are the **median** distances); the uniform rescale is `65.33% / 59.86%`; the fixed-seed bound `M = 34 / 16 / 70 < 100` forbids the endpoint reaching `-0.10` under any eight-row improvement; FRD1 is separate; SLACS is a different test with the opposite sign. |
| **Test 2, G11a** | **NO-GO** | 25/25 checks. The aggregate control reproduces Astra exactly (`F 0.59972, S 0.24838, demand 0.23848, available 0.40028`), the local numbers reproduce (`53.50% / 69.13%`, both double withdrawals `> 1`) and the exact two-host bound reproduces (`0.6624033712 / 0.2717586183`). But the **joint allocation** saturates every host only in the record's homogeneous arrangement; on 56/64 (z = 0.3) and 64/64 (z = 0) unclustered catalogs at the committed mean spacing the min-cut is **deficient**, with an exact two-host witness. |

A `NO-GO` here is not a contradiction of Astra's arithmetic: every number in 05 §G11a reproduces.
It is the answer to Astra's own question — "saturate every host demand or return a deficient
cut" — and the answer is a deficient cut.

## 1 · Test 1 (G10c): the HUD deficit restatement

### 1.1 The intervals reproduce (`C1`)

Rerunning the committed join lane unchanged (`astra_63_push/join/replay.py`, 4,000 draws, seed
11, 105-row denominator) returns, from `hcr1_table.csv` and the HIW1 width errors:

| chain | median | 95% interval | max bootstrap error |
|---|---:|---|---:|
| canonical J | **-0.4221** | [-0.501681, **-0.284864**] | 3.88e-5 dex |
| alt J | **-0.4590** | [-0.540073, **-0.322896**] | 3.40e-5 dex |
| R1+NFW at canonical J | -0.3607 | [-0.495429, -0.264529] | 3.91e-5 dex |

Deviation from the committed `join/results.json`: `0.0` in every field. The record's own
`HCR1/RESULT.md` states the same two shortfalls ("0.185 dex (canonical) and 0.223 dex (alt)"),
so Astra's restatement is the record's own number.

### 1.2 Which statistic each number is (`C2`)

With `L = -0.10`:

| quantity | canonical | alt | what it is |
|---|---:|---:|---|
| upper 95% endpoint | -0.284864 | -0.322896 | the graded statistic (PRX1 §5 uses the upper end) |
| `L - upper` | **0.184864** | **0.222896** | **the deficit Astra restates** |
| median | -0.422100 | -0.459000 | the central value |
| `L - median` | **0.322100** | **0.359000** | **the median distance — NOT an endpoint deficit** |

The two pairs differ by `0.1372 / 0.1361` dex. No committed interval endpoint lies at `-0.422` or
`-0.459`: `0.322 / 0.359` can only be the medians' distance from the line. Astra's assignment is
correct, and the larger pair is the *median* pair, exactly as 05 §G10c says.

### 1.3 The uniform-rescaling arithmetic (`C3`)

A uniform rescaling of predicted accelerations `g_pred -> q g_pred` at fixed measured velocity
moves `Delta = log10(g_obs/g_pred)` by `-log10 q`. To bring each upper endpoint to the line:

- canonical: `q = 10^(upper - L) = 10^(-0.184864) = 0.653335` → **65.33%** of the predicted
  acceleration;
- alt: `q = 10^(-0.222896) = 0.598555` → **59.86%**.

"About 65% / 60%" holds to 0.34 / 0.14 percentage points. Two consequences, printed:

- the same factor applied to the **median** moves it `-0.4221 -> -0.2372` (canonical) and
  `-0.4590 -> -0.2361` (alt), still `0.1372 / 0.1361` short of the line — one uniform factor
  cannot bring both statistics to `-0.10`; the endpoint is the binding one and needs the larger
  factor;
- a uniform rescale is the same factor at every radius, so it cannot repair a central-only
  defect without moving the whole rotation curve.

### 1.4 The fixed-seed bound (`C4`)

`astra_63_push/join/seeded.py` reran unchanged (exit 0, 70-88 s), compiled `four.cpp`, and
reproduced `seeded.json` **byte for byte**. The exhaustive search over all 4,780,230 quartets per
table gives

| table | max draws any eight rows can flip | planted control |
|---|---:|---:|
| Form B canonical J | **34** | 200 |
| Form B alt J | **16** | — |
| R1+NFW at canonical J | **70** | — |

Independent recomputation of the recorded maximising quartets from the committed table and the
seed-11 draws reproduces `34 / 16 / 70` exactly. The percentile arithmetic: with 4,000 draws the
97.5% linear-interpolated percentile is `(39 s_3899 + s_3900)/40`, so **at least 100 draws must
reach the line**. `M <= 70 < 100` for every table: even granting any eight existing J rows
*unlimited* improvement on every appearance, the upper endpoint cannot reach `-0.10` under the
fixed J settings, the fixed seed, the fixed 105-row denominator and the fixed row-wise
replacement protocol. Refitting J, changing the population model, the sample size or the field
law is a new test and is not covered by this bound.

### 1.5 FRD1, reported separately (`C5`)

The FRD1 sealed prediction table has **12** predicted objects and **8** graded (`i >= 35 deg`:
AGC 121790, 189096, 198477, 226721, 238961, 238984, 242019, 258576). The eight-object join to
HCR1's 105 has **8 rows and 0 exact AGC matches**; `QW4_A4_HUD_JOIN` states that an eight-object
join would resolve `0.239 dex` at 2 sigma against a `0.10 dex` line, so the join could not have
decided G10c even if it had been non-empty. FRD1's own words and HCR1's own word are untouched
and are not merged here.

### 1.6 Is a SLACS failure a different test? (`C6`)

From A1's committed table (read by regex, not transcribed):

| SLACS inside R_E | R (canonical / alt) | `log10 R` canonical / alt | effect of a repair on `Delta` |
|---|---|---|---|
| Chabrier IMF | 1.86 / 1.79 | +0.2695 / +0.2529 | **-0.2695 / -0.2529** |
| Salpeter IMF | 1.17 / 1.13 | +0.0682 / +0.0531 | -0.0682 / -0.0531 |

Three differences, with numbers:

1. **statistic** — G10c is a median and an upper 95% endpoint of a per-object log residual
   against a `-0.10` line; SLACS is a central observed/predicted mass ratio inside one radius
   (the Einstein radius). There is no percentile, no 105-object sample and no line in the SLACS
   row.
2. **sample** — 105 gas-rich HUDs against massive ellipticals inside `R_E`.
3. **sign** — the missing central mass is `Delta_R = log10 R > 0`; adding it at fixed measured
   velocity gives `Delta -> Delta - log10 R`. A canonical Chabrier-side SLACS repair would move
   the HUD median from `-0.4221` to **`-0.6916`**, away from the line. So a SLACS failure does
   not prove a G10c incompatibility, and a SLACS repair makes G10c worse.

**Test 1 verdict: VERIFIED** (17/17 checks). `0.185/0.223` are the endpoint deficits,
`0.322/0.359` are the median distances, the rescale is `65%/60%`, the bound is `M < 100`, FRD1 is
separate, SLACS is a different test.

## 2 · Test 2 (G11a): the joint spatial allocation

### 2.1 The aggregate control reproduces Astra exactly (`G1`)

`certify.check_supply` recomputed from `astra_63_push/population.py` run unchanged (into
`_scratch/`) and the four-bin weights of `compensated.json`:

| z | F | S | demand (E) | available (A = 1-F) | max local depletion | summed volume |
|---|---:|---:|---:|---:|---:|---:|
| 0.3 | **0.5997175348488395** | **0.2483780872238890** | **0.2384801068143911** | **0.4002824651511605** | 0.668798314392 | 0.931460621283 |
| 0 | 0.6927672749395244 | 0.2412540152742513 | 0.2313601513158699 | 0.3072327250604756 | 0.864120690841 | 0.914079522824 |

Deviation from `compensated_results.json`'s `supply` block: **exactly 0.0** on all 28 numbers
(both footings, both epochs). The rounded statement matches Astra's `0.59972 / 0.24838 / 0.23848
/ 0.40028` at z = 0.3. Aggregate demand/available `= 0.5958 < 1`: **the aggregate passes** — as
Astra says, a necessary check that says nothing about where the charge is.

### 2.2 The local arithmetic (`G2`)

The record's own debit, `debit(F, m) = m (11.81 - F) / ((1-F) (3.5^3 - 1))`, exactly as encoded in
`Overlap.lean`:

| z | debit(m=1) | debit(m=0.8) | 2 x lightest | 2 x heaviest |
|---|---:|---:|---:|---:|
| 0.3 | 0.6687983144 (66.88%) | **0.5350386515 (53.50%)** | **1.0700773030** | 1.3375966288 |
| 0 | 0.8641206908 (86.41%) | **0.6912965527 (69.13%)** | **1.3825931053** | 1.7282413817 |

`debit(F,1)` equals the committed `max_local_depletion` to 1e-15. Both lightest-debit sums exceed
1: **two overlapping uniform withdrawals exceed the available density at both epochs**, and the
heaviest pair exceeds it by 1.34x / 1.73x.

### 2.3 The exact two-host bound (`G3`)

`Overlap.lean`'s `equal_capacity` gives `Feasible (1-c) (1-c) c d d <-> c <= 2 - d - d`. With
`d = debit(F,1)`:

- z = 0.3: `c_max = 2 - 2 x 0.6687983144 = 0.662403371216` → **0.6624**;
- z = 0: `c_max = 2 - 2 x 0.8641206908 = 0.271758618317` → **0.2718**.

Unrounded before deciding, as required. The same statement is checked geometrically: at the
centre separation where the equal-shell overlap fraction equals `c_max`, the exact union volume is
`2 - c_max` shell volumes (`1.337596628784` / `1.728241381683`), and `2 d = 1` at that separation.
`Overlap.lean`, `Supply.lean` and `Leverage.lean` compile from source in an empty folder outside
the repository with the record build folder off the search path (12 axiom reports, all
`[propext, Classical.choice, Quot.sound]`).

### 2.4 The catalog and the joint allocation (`G4`)

The record holds no spatial catalogue (QW5_DONOR D11; `CLOSURE.md` step 4). The catalog is therefore
a deterministic function of committed quantities, and both sides of the one free choice — the
*arrangement* — are graded. Hosts: the four W1 bins at the committed Tinker08 number density and
the record's own `Delta_ta = 11.81` geometry; 216 hosts in a periodic cube of side `6a`,
`a = n_tot^(-1/3)`; cells `h = a/6` with the background counted once per cell; each cell connected
to every host whose shell `[1, 3.5] x_ta` reaches it; the cell's total outflow capped at its own
inventory; demands saturate or the flow returns a cut.

| z | bin | n (Mpc^-3) | `<log10 M_b>` | `R_ta` (Mpc) | `R_out` (Mpc) |
|---|---|---:|---:|---:|---:|
| 0.3 | 1 | 2.8199e-3 | 10.218 | 0.8413 | 2.944 |
| 0.3 | 2 | 9.1348e-4 | 10.655 | 1.1770 | 4.120 |
| 0.3 | 3 | 2.6203e-4 | 10.955 | 1.4815 | 5.185 |
| 0.3 | 4 | 1.8754e-4 | 11.170 | 1.7473 | 6.116 |

`n_tot = 4.1830e-3 Mpc^-3`, mean spacing `a = 6.2064 Mpc`; `sum n V_shell = 0.880680`, which is
the record's own summed-volume term `41.875 S / 11.81 = 0.8806801357` — the catalog reproduces the
record's accounting. At z = 0, `a = 6.2946 Mpc` and `sum n V_shell = 0.855420`.

**The homogeneous control (the record's own uniform-field model).** On the simple-cubic lattice at
the committed mean spacing the flow saturates **4/4** (both epochs, both footings), with **zero
overdrawn cells** and **zero failing exact pairs**. The closest pair has an overlap fraction
`0.0363` (z = 0.3) / `0.0295` (z = 0) against ceilings `0.6624 / 0.2718`; worst pair margins
`+125.53 / +50.03 Mpc^3`. Maximum cell multiplicity 3.00 / 3.20 hosts per cell, never above the
cell inventory.

**The clustered catalogs (realistic halo spacing).** 64 fixed-seed Poisson catalogs at the same
committed density — unclustered, hence a *lower* bound on real clustering at these separations:

| epoch | footing | catalogs with a deficient cut | median failing pairs | seed-0 flow / demand | unsatisfied hosts | unsatisfied demand |
|---|---|---:|---:|---:|---:|---:|
| 0.3 | canonical | **56/64** | 2 | 280,810,762 / 290,334,349 (96.7%) | 22 | **952.36 Mpc^3** |
| 0.3 | alt | **56/64** | 2 | 280,810,762 / 290,334,349 | 22 | 952.36 Mpc^3 |
| 0 | canonical | **64/64** | 64.5 | 308,622,464 / 378,625,859 (81.5%) | 101 | **7,000.34 Mpc^3** |
| 0 | alt | **64/64** | 64.5 | 308,622,464 / 378,625,859 | 101 | 7,000.34 Mpc^3 |

The **exact deficient cut** (grid-free, a valid 2-host min-cut), seed 0 at z = 0.3:

- hosts 103 and 156, both bin 3, centre separation `s = 1.2733 Mpc`, shell radii `5.185 Mpc` each;
- shell overlap fraction `c = 0.7979 > c_max = 0.6624`;
- demand `762.860 Mpc^3` against union inventory `685.567 Mpc^3` → **deficit 77.292 Mpc^3**.

At z = 0 the same pair: `c = 0.7951 > 0.2718`, demand `986.172` against union `687.516` →
**deficit 298.656 Mpc^3**.

**The flow is worse than the worst pair — multi-host conflicts are real.** At z = 0.3 seed 0 the
flow's min-cut deficit is `952.36 Mpc^3`, twelve times the smallest failing pair's `77.29 Mpc^3`,
with 22 hosts left unsatisfied: a pair check alone understates the deficiency, which is exactly
Astra's "a pair check alone misses multi-host conflicts". The flow verdict agrees with the exact
pair verdict on every catalog tested (`G4_flow_vs_pairs` PASS 4/4).

**Grid refinement.** The deficit does not shrink away: `952.36 -> 1071.77 -> 1121.88 Mpc^3` at
`h = a/6, a/9, a/12` (cells `46,656 -> 157,464 -> 373,248`). The saturating lattice flow is
`290,334,349` at both `a/6` and `a/9`. The NO-GO is not a discretisation artefact.

### 2.5 Twins and controls (`G6`, `G7`)

Twins, each committed under `twins/`, each must fail on content:

| twin | what it does | measured | word |
|---|---|---|---|
| `T1_ignore_overlap` | counts every host's shell in full, no shared-cell cap | declares saturation while **15,382 cells** are over-covered, 14,827 Mpc^3 over the cap | **TWIN FAILS AS REQUIRED** |
| `T2_neg_density` | lets a host draw above its accessible inventory | minimum final density **-2.998** in **11,016 cells** | **TWIN FAILS AS REQUIRED** |
| `T3_drop_cap` | removes the cell->sink capacity | saturates while **8,357 cells** are overdrawn, max cell over `44,272` units | **TWIN FAILS AS REQUIRED** |

Controls `K1-K8`: aggregate block exact (`0.0`), the pair criterion straddles `c_max` on both
sides, exact union vs 400k-point Monte Carlo within `0.06% / 0.31% / 0.17%`, zero demand gives zero
flow, a planted deficient pair is caught by both the flow and the pair certificate, conservation
exact, Lean build OK (12 axiom reports standard), and the refinement control. **8/8 PASS.**

### 2.6 What the two words mean together

- Astra's arithmetic is **all reproduced**: aggregate, local, and the exact two-host bound. The
  G11a table's aggregate supply is genuinely not the obstruction.
- The obstruction is **local, and stronger than the two-host bound suggests**. In the record's
  own homogeneous field every host can be served from its private volume; in any *arrangement*
  that is not a perfect lattice, close same-bin pairs (centre separation below about 1.35 Mpc
  for bin 1's 2.94 Mpc shells, 2.38 Mpc for bin 3's 5.19 Mpc shells) overlap by more than
  `c_max`, and a chain of such neighbours makes the deficit larger than any single pair.
- Therefore the frozen word is **NO-GO**: the joint allocation does not saturate every W1 host
  demand with zero overdrawn cell on realistic (unclustered) halo spacing.

## 3 · What this establishes, and what it does not

It establishes, with numbers and per footing:

- every G10c statistic in 05 §G10c: `0.185/0.223` endpoint deficits, `0.322/0.359` median
  distances, `65%/60%` uniform rescale, `M = 34/16/70 < 100` fixed-seed bound, FRD1 separate,
  SLACS a different test with the opposite sign;
- every G11a number in 05 §G11a: `F/S/demand/available = 0.5997175348 / 0.2483780872 /
  0.2384801068 / 0.4002824652`, lightest debit `53.50% / 69.13%`, exact bound
  `0.6624033712 / 0.2717586183` unrounded, two overlapping withdrawals `> 1`;
- the joint allocation: saturates on the record's homogeneous model (4/4), fails on 56/64 and
  64/64 unclustered catalogs, with an exact two-host cut (`77.292 / 298.656 Mpc^3`) and a larger
  flow min-cut (`952.36 / 7,000.34 Mpc^3`).

It does not: adopt any catalogue, derive the share, L*, kappa or a donor rule; claim the aggregate
supply fails; say that a *clustered* real catalogue must fail (the record holds no catalogue, and
a survey cone could differ); supply the transport; or change any gate word. The homogeneous
control passing means the record's aggregate arithmetic is not contradicted by this lane — only
its assumption that the field can be shared out as if arrangement did not matter.

## 4 · Remaining open steps (named)

1. **A committed spatial catalogue.** The record holds none; this lane synthesises one from the
   committed number density. A survey-cone catalogue (W1 positions plus a neighbour model) is the
   missing input for a survey-grade verdict.
2. **Which turnaround radius the supply condition means.** The record has two: the `Delta_ta`
   radius used by its debit formula (`R_ta = 1.266 Mpc` at `log10 M_b = 10.75`, both epochs) and
   the device's `x_ta` (`1.026 Mpc` at z = 0.3, `1.266 Mpc` at z = 0). In the device geometry at
   z = 0.3 the same debit is `(1.266/1.026)^3 x 0.6688 = 1.24 > 1` of the shell's own field, so
   *no* overlap at all would be tolerable: a changed debit geometry needs a fresh score even if
   its total is unchanged (Astra's own sentence).
3. **The exact minimal cut** over the full host set (submodular minimisation, not just pairs and
   the flow's grid discretisation), and whether a non-uniform allocation can reduce the flow's
   deficit below `952.36 Mpc^3` at z = 0.3.
4. **The transport.** The signed flux through `R_3` (`QW5_G11A_WITNESS` open 4) is still the
   missing surface; this lane allocates a static budget, not a flux.
5. **Inventory outside `[1, 3.5] x_ta`.** The allocation allowed only the shell. Whether the
   inner region (`< 1 x_ta`) or the host's own compensated addition may count as inventory is a
   record-owner decision; it would relax every constraint here.
6. **The G10c join.** Still empty by construction; a transportable population rule with a frozen
   estimator is the only route (`QW4_A4_HUD_JOIN`, Claude A4).

## 5 · Hypothesis sets

- **G10c numbers:** the committed HCR1 table and its 105 rows, the HIW1 width errors and the
  join's `sig` formula, 4,000 bootstrap draws with seed 11 and the 2.5/97.5 percentiles, the
  fixed row-wise replacement protocol of `join/CRITERIA.md` (a quartet can flip at most `M`
  draws), the 97.5% linear percentile `(39 s_3899 + s_3900)/40`, and the J corner settings frozen
  in `HCR1_CRITERIA.md`; SLACS `R` from A1's committed table; `log10 R` algebra with
  `Delta = log10(g_obs/g_pred)`. No new velocity, no refit, no new field law.
- **G11a aggregate/local numbers:** the FDP1/CFG556 Tinker08 accounting (`z`-0 normalisation,
  `Delta_ta = 11.81`, `Omega_m = 0.31377`, `h = 0.6736`), the four-bin weights
  `(1, 1, 1, 0.8)/10` of `compensated.json`, `F = 0.5997175348488395` at z = 0.3 and
  `0.6927672749395244` at z = 0, the record's debit `m(11.81-F)/((1-F) 41.875)`. Population
  accounting is footing-independent; the two footings enter the geometry only through `X`
  (`59.486123673272104` canonical / `59.50285020948403` alt, a 2.8e-5 relative difference).
- **G11a catalog numbers:** Tinker08 number densities `n_i` at each epoch, `M_ta = (1+1/5.41) X
  M_b` with `M_b` the mass-function-weighted mean of the bin, `V_ta = M_ta/(11.81 rho_bar)` with
  `rho_bar = RHO_M h^2 = 3.952e10 M_sun/Mpc^3`, shells `[1, 3.5] x_ta`, 216 hosts in a periodic
  cube `6a`, `h = a/6` (and `a/9`, `a/12` in the refinement control), 4^3 sub-point access
  fractions, cell inventory `h^3` counted once, integer flow scaling `1e-4 Mpc^3`.
- **Environment:** python 3.13, numpy, scipy 1.14 (`scipy.sparse.csgraph.maximum_flow`), Lean
  4.34.0-rc2 with the record's Mathlib revision `85e3a25e006c`; no network; no random draw outside
  the frozen catalog seeds (0..63) and the two fixed-seed controls.

## 6 · Fixed paragraph

These are statements about the committed HCR1 table and its fixed J corner, the FRD1 sealed
prediction, A1's SLACS rows, the FDP1/CFG556 population accounting at z = 0.3 and z = 0, the
record's uniform-field debit, `Overlap.lean`'s exact two-host test, and a catalogue synthesised
deterministically from the committed number density because the record holds none. They say that
the G10c deficit is `0.185/0.223` dex on the upper endpoint and that `0.322/0.359` are the median
distances; that a uniform rescale would need `65.33%/59.86%`; that the fixed-seed bound `M < 100`
forbids the endpoint reaching the line under any eight-row improvement; that FRD1 is a separate
sample and SLACS a different diagnostic with the opposite sign; that the G11a aggregate
(`F 0.59972, S 0.24838, demand 0.23848, available 0.40028`), the local debits
(`53.50%/69.13%`, both double withdrawals over 1) and the exact two-host bound
(`0.6624033712/0.2717586183`) all reproduce; and that the joint spatial allocation saturates on
the record's homogeneous model but returns a deficient cut on 56/64 and 64/64 unclustered
catalogues at the committed mean spacing, with an exact two-host deficit of `77.292/298.656
Mpc^3` and a flow min-cut of `952.36/7,000.34 Mpc^3`. They do not adopt a catalogue or a donor
rule, do not derive the share, L* or kappa, and change no gate word. kappa = 1/2, 5.41 and L* stay
FITTED; rule 6 stays ADOPTED, not derived.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
