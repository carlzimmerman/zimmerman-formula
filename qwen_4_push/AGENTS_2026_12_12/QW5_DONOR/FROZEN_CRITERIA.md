# QW5_DONOR · FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_DONOR`, qwen_4_push wave 2026-12-12. This file is
committed ALONE, before any script, number, capture or result JSON exists in this folder.
It is the frozen question, the frozen candidate enumeration, the frozen conditions and
thresholds, the frozen words and the frozen failure rules. Nothing in it may be changed
after this commit; departures are recorded in `DEPARTURES.md`, never by editing this file.

Footings are never pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`.
Every footing-dependent number is reported per footing. kappa = 1/2, the share 5.41 and L*
are FITTED. Rule 6 is ADOPTED, not derived. No network; no fabricated numbers; an honestly
reported OPEN or NO-GO is a deliverable. Pathspec commits only; `_scratch/` stays untracked.

## 1 · The frozen question

`QW5_G11A_WITNESS` (commit `dcc4d55139`; criteria `8eea034487`) found that its prescription
P* cannot be assembled, and named as its open step 3 "a donor population outside the primary
population with measured depletion (new rule/source; FDP1 overlap 91.4/93.1%)". Its K3 pair
measured the debit the six W1 CENTRAL rows require, `X M_b` per lens, against a donor stock of
`M3(3.5 x_ta) - M3(1.0 x_ta) = 0.000000 M_b` in the record's own layout: the overdraft is the
full debit. Its K1 pair measured the supply ceiling at `m <= A/F = 0.78004` against the
record's required `m >= 0.836789` canonical / `0.787286` alt.

**Frozen question.** Does a donor population exist OUTSIDE the W1 primary population (the four
mass intervals `10 <= log10(M_b/M_sun) < 11.3` of `astra_63_push/compensated.json`), committed
in the record's own data with a charge stock and a measured depletion or a depletion bound,
whose charge can pay the G11a debit `X M_b` per lens at `z = 0.3` per footing — ledger matched
exactly, final density nonnegative, no second copy of the phantom, spatial withdrawals not
exceeding the charge available in every volume element — or is the supply ceiling
`m <= A/F = 0.78004` a bound that cannot be lifted at all?

The answer is one of the three frozen words of section 5, decided mechanically from the
condition table of section 4.

## 2 · The frozen accounting (read-only record numbers)

All numbers in this section are quoted from committed record files (pinned in `SOURCES.md`);
none is computed by this lane before the freeze.

**2a · The ledger.** `M_b = 10^10.75 M_sun = 5.623413251903491e10 M_sun`. The frozen node is
`log10 M_b = 10.75`, `z = 0.3` (`RGK1`, commit `2b49fa87e9`). The region charge per lens is

    X_canonical = 59.486123673272104        X_alt = 59.50285020948403

(`closure_2026_12_10/FXG11_g11a_fix/fxg11_a2.json`, budget node, commit `d151e76608`). The
debit the six rows require is `X M_b` per lens = `59.486124 / 59.502850 M_b` =
`3.3459e12 M_sun` = the record's `P_patch` (`QW5_G11A_WITNESS`, `ONE_SHOT.md`). The
compensated table (`astra_63_push/compensated.json`, commit `74fbabafbb`) supplies the rows
`[0,0,0,5,5]`, `[2,2,2,0,4]`, `[0.5,0.5,3.5,2,3.5]`, `[0,1,1,2,4]` tenths of `X M_b`, i.e.
`1.0, 1.0, 1.0, 0.8` `X M_b` per body in the four mass intervals (edges `10.0`,
`10.477117573797676`, `10.846733971313824`, `11.06169800325293`, `11.3`).

**2b · The record's supply numbers at `z = 0.3`** (`astra_63_push/LENSING.md` section 3,
commit `f700a12b4a`; reproduced in `FDP1` `fdp1.json` rows `z|canonical` and `z|alt` at
`0.3`, commit `5090509fd7`):

| quantity | z = 0.3 | z = 0 (persistence row) |
|---|---:|---:|
| `F` (cold-charge fraction above the bin-1 region mass) | 0.5617840865190561 | 0.6567623774800423 |
| `A = 1 - F` (outside supply) | 0.4382159134809439 | 0.3432376225199577 |
| universal ceiling `A/F` | **0.780040** | 0.522620 |
| `E` canonical / alt (Model U's excess demand) | 0.23395952495528496 / 0.3133378835299614 | 0.4814245233100093 / 0.5948415021331583 |
| `D = E/A` canonical / alt | 0.5338909833210765 / 0.715030819033885 | 1.402598350890327 / 1.7330311804574132 |
| FDP1 budget word | feasible at `z = 0.3` | INFEASIBLE AT z = 0 |

**2c · The record's own supply theorem** (`astra_63_push/Supply.lean`, commit `74fbabafbb`;
the prose is `ONE_SHOT.md`):

    for 0 <= F, F <= 7/10, 0 <= S, S <= 1/4, 0 <= m, m <= 1:
        S*m <= 1 - F                                     (global supply)
        F + ((7/2)^3 - 1)*S < 1181/100                   (summed volume)
        m*(1181/100 - F) < (1 - F)*((7/2)^3 - 1)         (local shell density)

with the record's committed values `(F, S) = (0.69277, 0.24125)` at `z = 0` and
`(0.59971753, 0.24837809)` at `z = 0.3` (`population.py`, commit `74fbabafbb`). The record
prints the volume coverage `91.4% / 93.1%` (z = 0 / z = 0.3) and the peak local depletion
`86.4% / 66.9%`; demand at the earlier unbalanced `m = 0.96` profile used `75.3% / 59.6%` of
the available field. These are the record's own necessary checks; the record states they "do
not construct disjoint donors, prove transport, or establish positivity in overlapping
environments".

**2d · The record's required addition on the fixed shape** (`LENSING.md` section 3, `variants.json`
commit `f700a12b4a`; `chi2_48(0.99) = 73.68263852`): `m >= 0.836789` canonical / `0.787286`
alt.

**2e · The K3 donor stock.** The record's cold charge is `M3` constant beyond `x_ta`; the
committed stock in the debit shell `1.0 <= r/x_ta <= 3.5` is `M3(3.5 x_ta) - M3(1.0 x_ta) =
0.000000 M_b` (reproduced here from the `RGK1` layout, commit `2b49fa87e9`).

**2f · The two relevant populations, and why they are not the same population.**
`F = 0.5617840865190561` is the cold-charge fraction above the bin-1 region mass
(`log10 M_b = 10.223445774193328`); it includes the massive regions above `11.3` and excludes
the `[10.0, 10.2234)` slice of the first W1 bin. `S = 0.24837808722388893` is the
cold-charge fraction of the four W1 intervals themselves. `F - S` is dominated by the
`>= 11.3` regions. The W1 table applies to the four intervals only: `compensated.json` defines
no row above `11.3`. The universal reading (`m` applied to every region above the minimum
mass) is the reading of `LENSING.md` section 3 and of `QW5_G11A_WITNESS` C2; the selected
reading (the table applied to the four intervals) is the reading of `Supply.lean`'s `S`.
Both are the record's own; this lane computes both and never mixes them.

## 3 · The candidate donor populations (frozen enumeration)

A population is a candidate iff it is committed in the record's data, lies outside the four
W1 mass intervals, and has a charge stock expressible as a fraction of the cosmic cold charge
at `z = 0.3` (and, where possible, in `M_b` per lens). The frozen list is exhaustive for what
the record can distinguish; a row not on this list may not be added after the freeze.

| id | population | committed source | stock |
|---|---|---|---|
| **D0** | the record's own outer shell `1.0-3.5 x_ta` (the K3 debit shell) | `RGK1` `M3` layout, commit `2b49fa87e9` | `M3(3.5x) - M3(1.0x)` |
| **D1** | the low-mass field, `log10 M_b < 10.0` | Tinker08 mass function at `z = 0.3` via `population.py` unchanged, commit `74fbabafbb` | `1 - w(>= 10.0)` |
| **D2** | the massive regions, `log10 M_b >= 11.3` (split at the FDP1 `f = 1` crossing to expose the charge-poor part) | same | `w(>= 11.3)`, and `w(11.3 <= . < 12.4)` vs `w(>= 12.4)` |
| **D3** | the union outside the four W1 bins, `D1` union `D2` | same | `1 - S` |
| **D4** | the FDP1 outside field `A = 1 - F` (the `LENSING.md` supply), with FDP1's committed depletion numbers | `fdp1.json`, commit `5090509fd7` | `A` |
| **D5** | any other charged population with a committed stock and depletion in the record's data | enumerated in `SOURCES.md` | printed once; NOT PRESENT if none |

The overlap warning is carried as a frozen output of every row: the record's summed-volume
coverage `91.4% / 93.1%` and the local-depletion bound of section 4 C6.

## 4 · The frozen conditions

Every condition is evaluated on each footing separately; a candidate passes only if it passes
on BOTH footings. Numbers printed regardless.

**C1 — stock.** `Q_don > 0`, committed, expressed as a fraction of the cosmic cold charge at
`z = 0.3` and converted to `M_b` per lens where the row admits a conversion (the conversion is
printed). A row with `Q_don = 0` fails.

**C2 — depletion.** The row carries either (a) a committed **measured** depletion
`d_meas in (0, 1]` — a number in a committed record file that reports the population's own
depletion, not a demand ratio — or (b) a committed **bound** `d_max in (0, 1]`. The universal
bound is `d_max = 1` (nonnegative final density). The record's tighter bound is the local
shell clause `m(11.81 - F) < (1 - F)((7/2)^3 - 1)`, i.e. a peak local depletion of `66.9%` at
`z = 0.3` for `m = 1`. Which of (a) and (b) applies is printed on the row; a bound may not be
silently reported as a measurement.

**C3 — ledger and nonnegative density.** The demand at `z = 0.3` is the table's own:
`d_tab = 1.0*S_1 + 1.0*S_2 + 1.0*S_3 + 0.8*S_4`, with `S_i` the cold-charge fractions of the
four W1 intervals. The required depletion of the donor is `d_req = d_tab / Q_don`. PASS iff
`d_req <= d_max`, the delivered amount equals the debit exactly
(`|sum(delivered) - sum(debit)| <= 1e-12 * sum(delivered)`), and the final density fraction
`1 - d_req >= 0` on the donor's support.

**C4 — no second copy of the phantom.** Every unit counted once: the delivered positive
perturbation inside the recipients equals the total debited outside, with no term counted
twice. A doubled ledger leaves residual `+1.0` of the total; an absent debit leaves `+1.0`;
both must fire in the twins.

**C5 — spatial withdrawals.** In the record's own uniform-field model, total withdrawals from
each volume element must not exceed the charge available there across ALL overlapping hosts.
The lane prints (i) the summed-volume coverage `91.4% / 93.1%`, (ii) the overlap multiplicity
of the `1-3.5 x_ta` shells around the four-bin population, and (iii) the per-volume withdrawal
as a fraction of the local available charge. PASS iff that fraction is `<= 1` on both
footings. A candidate whose allocation requires a volume element to give more than it holds
fails.

**C6 — the ceiling attached to the actual recipients.** Two ceilings are computed and printed
separately; the applicable one is fixed by the recipient population, not chosen after the
numbers:

- **universal** (`m` applied to every region above the minimum mass, the `LENSING.md`
  section 3 / `QW5_G11A_WITNESS` C2 reading): `m F <= d A <= A`, i.e.
  `m <= A/F = 0.780040`;
- **selected** (the compensated table applied to its own four intervals, the `Supply.lean`
  reading): `S m <= 1 - F`, i.e. `m <= (1 - F)/S`, evaluated at the record's own
  `F = 0.59971753`, `S = 0.24837809`.

The applicable ceiling for the frozen W1 recipients is the **selected** one, because the
table's rows exist only on `10 <= log10 M_b < 11.3` (`compensated.json`). C6 PASS iff the
applicable ceiling is `>= m_min` of section 2d on both footings.

## 5 · The words, and the mechanical decision table

Vocabulary (exactly): **DONOR FOUND** / **NO-GO** / **OPEN (exact missing datum)**, plus
per-condition PASS / FAIL and per-candidate FINDING / NO.

- **DONOR FOUND** iff at least one candidate passes C1-C6 on both footings AND carries a
  committed **measured** depletion `d_meas` with `d_req <= d_meas` — the ledger closes with
  numbers, not with a bound.
- **NO-GO** iff no candidate passes and the applicable ceiling (C6, selected) is below
  `m_min` on at least one footing — the supply ceiling is proved for the actual recipients.
- **OPEN** iff no candidate passes with a measured depletion AND the applicable ceiling is
  `>= m_min` on both footings; the missing datum is named exactly, with its quantitative
  threshold `d_req` printed.

The word is decided before the report is written and is printed by the mechanical assembly
step. A candidate that passes C1-C5 with a bound but not with a measurement is reported as a
**conditional donor** (numbers printed) and does not by itself change the word.

## 6 · Twins and controls

Twins must FAIL on content (a twin that passes means the criteria are wrong and is recorded
in `DEPARTURES.md`); controls must run cleanly and reproduce the record's numbers.

| id | mutation | must fire |
|---|---|---|
| T1 | count the donor twice (delivered = `2 x` debit) | C3/C4: ledger residual = `+1.0` of the total |
| T2 | unmatch the debit (debit = 0) | C3/C4: residual = `+1.0` of the total |
| T3 | allow negative density (`d_req = 1/0.78004 = 1.2820` to cover the universal demand from `A`) | C3: final density fraction `-0.2820 < 0` |
| T4 | self-supply: use the primary population itself as the donor | C5: the primary cannot self-supply; summed-volume coverage `93.1%`, shells overlap |
| T5 | count the whole population above the minimum mass as recipients (the universal reading) | C3: `d_req = 0.561784/0.438216 = 1.2820 > 1` |

Controls: **K1** reproduce `F`, `A`, the universal ceiling `0.780040`, the `86.67%`
fraction and the `m_min` roots `0.836789 / 0.787286` from `variants.json`'s chi-square
polynomials; **K2** reproduce the K3 stock `0.000000 M_b` from the `RGK1` layout; **K3**
reproduce the debit `X M_b` and `P_patch = 3.3459e12 M_sun`; **K4** reproduce the mass-function
fractions `F(>=10) = 0.59971753`, `S = 0.24837809` and the four sub-bin weights by running
`astra_63_push/population.py` UNCHANGED into `_scratch/` (outside the repository) and printing
its (F,S) table; **K5** reproduce `FDP1`'s `E`, `D`, the peak local depletion `66.9%` and the
volume coverage `93.1%` at `z = 0.3` from committed files and the `Supply.lean` arithmetic;
**K6** reproduce `FDP1`'s `f` range `0.42-2.31 / 0.47-2.54` and the charge-poor crossing
`2.53e12 / 4.46e12 M_sun`.

## 7 · Numeric protocol

- The record's own machinery only: `astra_63_push/population.py` (which runs `fdp1.py`'s
  budget prefix through `replay.py`'s save-disabled `run`) executed UNCHANGED from the repo
  root, its `.npz` written into this lane's `_scratch/` (untracked, never committed);
  `RGK1`'s `rgk1_layout_eval.py` + `rgk1_layout.npz` loaded read-only.
- Every number printed with its script and its hypothesis set; every stepping script writes
  its capture `.out` and the machine-readable `QW5_DONOR_results.json`.
- Units: `r_M` inside the layout, `M_b = 10^10.75 M_sun`, `M_sun = 1.989e30 kg`,
  `pc = 3.0856775814913673e16 m`; no absolute repo paths in committed outputs.
- Footings separate everywhere; no averaging; no random draws; no network.

## 8 · Hypothesis sets

- Every population number: the record's Tinker08 mass function at the consistent redshift
  (CFG556 parameters, `Delta_ta = 11.81`, commit `038221231b`), the frozen cuts of
  `compensated.json`, charge-weighted fractions (not object counts), no host/neighbour
  overlap removal (the record holds no catalogue for it; the overlap is carried as C5's
  bound).
- Every ledger number: the record's `X` at the frozen node, the compensated table, the
  record's own debit convention (uniform in `1-3.5 x_ta`).
- Every supply number: FDP1's population accounting and its uniform-field model; the
  `Supply.lean` theorem's hypotheses (`F <= 0.70`, `S <= 0.25`, `m <= 1`, transfer `<= 1` per
  region).
- Environment: python 3.13.9, numpy 1.26.4, scipy 1.14.1; no network.

## 9 · What is not claimed

Not claimed: any derivation of the member's inner charge profile, of the share 5.41, of L*
or of kappa; any observed (data-measured) depletion that the record does not contain; any
transport solution or spatial donor assignment beyond the record's own uniform-field bound;
any device re-run; any change to `QW5_G11A_WITNESS`'s frozen word, to any gate word, or to
any record file. A negative or OPEN result is a deliverable.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
