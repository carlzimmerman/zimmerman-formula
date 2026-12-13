# QW5_DONOR · REPORT: the donor inventory outside the W1 primary — OPEN, with the supply arithmetic closed and the measurement missing

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_DONOR`, qwen_4_push wave 2026-12-12. Criteria
`FROZEN_CRITERIA.md` committed ALONE first at `f7c244ed63`, before any script, number or
capture existed in this folder. Information only; adopts nothing; changes no gate word.
kappa = 1/2; the share 5.41 and L* are FITTED. Footings canonical (`a0 = 9.3603e-11 m/s^2`)
and alt (`a0 = 1.1312e-10 m/s^2`) are computed, reported and compared SEPARATELY; never pooled.
No network; no fabricated number. Every number below is produced by the four committed scripts
of this lane from committed read-only files, or read from a committed record file named inline.

## 0 · Verdict

**OPEN (exact missing datum).** No population in the record carries a *measured* depletion, so
no candidate can be declared a donor under the frozen C2 clause. But the supply arithmetic is
NOT the obstruction, and the frozen `0.78004` ceiling is not the ceiling of the W1 table:

- **The inventory.** Outside the W1 four intervals (`10 <= log10 M_b < 11.3`) the record's own
  accounting (Tinker08 mass function at `z = 0.3`, run unchanged) holds `1 - S =
  0.7516219127761110` of the cosmic cold charge, split `0.4002824651511605` below `10.0` and
  `0.3513394476249504` at `11.3` and above. The record's own debit shell `1.0-3.5 x_ta` holds
  `M3(3.5 x_ta) - M3(1.0 x_ta) = 0.0000000000000000 M_b`: the shell cannot self-supply.
- **The ledger.** The table's own demand is `d_tab = 1.0 S_1 + 1.0 S_2 + 1.0 S_3 + 0.8 S_4 =
  0.2384801068143911` of the cosmic cold charge (the uniform `1.0 x S` reading is
  `0.2483780872238889`). Against the low-mass field D1 (`0.4002824651511605`) the required
  depletion is `d_req = 0.5957795496`, the final density fraction is `0.4042204504 > 0`, and
  per lens the stock is `95.8670 M_b` canonical / `95.8939 M_b` alt against the frozen debit
  `59.486123673 / 59.502850 M_b`. Against the whole outside D3 (`0.7516219127761110`) the
  numbers are `0.3172873259` and `0.6827126741`. Nonnegative density holds on every candidate
  that has any stock at all. **The ledger closes arithmetically.**
- **The ceiling.** `A/F = 0.7800433013263706` is proved and cannot be lifted by any donor:
  for any recipient set, `m F_R <= d Q <= 1 - F_R`, so `m <= (1 - F_R)/F_R`. That ceiling
  belongs to the **universal** reading (`m` applied to every region above the minimum mass).
  The W1 table's rows exist only on `10 <= log10 M_b < 11.3`, and the record's own `Supply.lean`
  clause uses the four-bin fraction `S`: `S m <= 1 - F`, i.e. `m <= 1.6115852635194199`. The
  applicable ceiling is therefore `1.61`, not `0.78`: `m <= 0.78004` does not bind the W1 table.
- **What is missing.** A committed *measured* depletion for a disjoint donor population outside
  the four W1 bins, at or above `d >= 0.5957795496` (D1) or `d >= 0.3172873259` (D3), plus the
  transport (signed flux) that moves the charge into each lens. The record holds no such
  measurement: FDP1's `D = 0.5338909833210765 / 0.7150308190338850` is a demand ratio, not a
  measurement (DEPARTURES D5).

The finding beside the word: G11A's K1 pair applied the addition to `F = 0.5617840865190561`
(the population above the bin-1 mass), while the W1 table applies to the four intervals
(`S = 0.2483780872238889`). At `m = 0.90` the universal demand `0.505605678` exceeds
`A = 0.4382159134809439` by `1.1538x`; the table's own demand `0.9 x d_tab = 0.214632096`
uses `49.0%` of the same `A`. The K1 conflict is a reading, not a supply fact, for the W1
population. `QW5_G11A_WITNESS`'s word is frozen and is not edited here (DEPARTURES D2).

## 1 · What was built, and from what

Four scripts and a common module, all pure functions of committed files:

- `scripts/qw5dn_common.py` - the read-only loaders (`compensated.json`, `variants.json`,
  `fdp1.json`, `fxg11_a2.json`, the `RGK1` layout), the **unchanged** run of
  `astra_63_push/population.py` into `_scratch/` (its only write; `replay.py` disables
  `fdp1.py`'s `save()`), the two ceilings, the record's three `Supply.lean` clauses, the
  uniform-field spatial model, and the `RGK1` shell stock.
- `scripts/qw5dn_inventory.py` - S1-S9 of `QW5DN_INVENTORY.out`: the ledger, the record supply
  numbers, the population accounting, the demand and ceilings, the candidate table, the
  invariant, the FDP1 context, the mechanical word; writes `QW5_DONOR_results.json`.
- `scripts/qw5dn_twins.py` - runs the five content twins and six controls; writes
  `QW5DN_TWINS.json`, `QW5DN_TWINS.out`.
- `scripts/qw5dn_assemble.py` - the mechanical word from the two JSONs; writes
  `QW5DN_ASSEMBLE.out`.

The frozen enumeration has six rows: D0 the record's own debit shell, D1 the low-mass field
below `10.0`, D2 the massive regions at `11.3` and above, D3 their union outside the four bins,
D4 the FDP1 outside field `A`, D5 "any other committed population" (none found; DEPARTURES D11).
Nothing outside this list was added after the freeze.

## 2 · The inventory: what exists outside the W1 primary

`population.py` unchanged prints its own `(F,S)` table at `z = 0.3`
`[(9.0, 0.7381), (9.5, 0.672), (10.0, 0.5997), (10.223445774, 0.5618), (11.3, 0.3513),
(12.0, 0.1911)]`; the exact sums from its `npz` are:

| population | log10 M_b | cold-charge fraction (vs RHO) | note |
|---|---|---:|---|
| W1 bin 1 | 10.000000-10.477118 | 0.0830555995026315 | recipient |
| W1 bin 2 | 10.477118-10.846734 | 0.0736864319094973 | recipient |
| W1 bin 3 | 10.846734-11.061698 | 0.0421461537642709 | recipient |
| W1 bin 4 | 11.061698-11.300000 | 0.0494899020474892 | recipient |
| **W1 primary (four bins)** | 10.0-11.3 | **0.2483780872238889** = `S` | the recipient set |
| **low-mass field (D1)** | < 10.0 | **0.4002824651511605** | disjoint donor candidate |
| **massive regions (D2)** | >= 11.3 | **0.3513394476249504** | disjoint, but partly a charge sink |
| **union outside (D3)** | outside 10.0-11.3 | **0.7516219127761110** | disjoint donor candidate |
| FDP1 outside field (D4) | above the bin-1 mass `10.223445774` | 0.4382159134809439 = `A` | NOT disjoint (contains `[10, 10.2234)`, `0.0379334517`) |
| record debit shell (D0) | `1.0-3.5 x_ta` | `0.0000000000000000 M_b` | the K3 zero |

Two more numbers fix what the massive candidate is worth: FDP1's `f = 1` crossings are
`2.532015e12` M_sun canonical / `4.463868e12` M_sun alt (log10 `12.403466 / 12.649711`), and
the charge above them - the part FDP1's own model makes *charge-poor* (`f < 1`, contributing
`-0.029889 / -0.017374` of `E`) - is `0.1075000808469793` canonical / `0.0687476375919018`
alt. The donor-capable part of D2 is therefore `[11.3, 12.403466) = 0.243839366778` canonical
and `[11.3, 12.649711) = 0.282591810033` alt, before any depletion is asked of it.

The record's own overlap warning is reproduced exactly: summed-volume coverage
`(F + 41.875 S)/11.81 = 0.9314606212827424` (`93.1%` at `z = 0.3`; the record's `91.4%` is the
`z = 0` row, quoted only).

## 3 · The ledger, per candidate and per footing

Units: "stock" is a fraction of the total cosmic cold charge at `z = 0.3`; "lens M_b" is the
same stock re-expressed per lens carrying the frozen debit `X M_b` (`Q_don x X_f / S`, in
`M_b`); `d_req = d_tab/Q_don`; final `= 1 - d_req`. The frozen bound is
`d_max = min(1, 0.6687983144) = 0.6687983144` (the record's local clause; DEPARTURES D1).

| id | stock | `d_req` | final | lens M_b can / alt | C1-C5 | C6 |
|---|---:|---:|---:|---:|---|---|
| D0 shell `1.0-3.5 x_ta` | 0.0000000000 | inf | -inf | 0.0000 / 0.0000 | nnnnY | Y |
| D1 low-mass field `< 10` | 0.4002824652 | **0.5957795496** | **0.4042204504** | **95.8670 / 95.8939** | YYYYY | Y |
| D2 massive `>= 11.3` | 0.3513394476 | 0.6787740700 | 0.3212259300 | 84.1452 / 84.1689 | YnnYY | Y |
| D3 union outside | 0.7516219128 | **0.3172873259** | **0.6827126741** | **180.0122 / 180.0628** | YYYYY | Y |
| D4 FDP1 field `A` | 0.4382159135 | 0.5442068612 | 0.4557931388 | 104.9520 / 104.9815 | YYYYY | Y |
| D5 other | 0.0000000000 | inf | -inf | 0.0000 / 0.0000 | nnnnY | Y |

Readings, all printed per footing and never pooled:

- **D0** is the K3 zero and fails C1 outright: `M3` at `3.5 x_ta` and at `1.0 x_ta` are the
  same number to the last digit (`59.4861236732721181` canonical, `59.502850209484031` alt -
  the layout is in its constant branch beyond `x_ta`, `x_ta = 112.124741687 r_M` canonical /
  `123.272717 r_M` alt, `x_set = 8.326409 / 9.149417 r_M`). The debit shell holds nothing.
- **D1** passes on a bound: stock `0.4002824652`, `d_req = 0.5957795496 <= 0.6687983144`,
  final `0.4042204504 > 0`, per-lens `95.867 / 95.894 M_b` against the `59.486 / 59.503 M_b`
  debit. This is the conditional donor.
- **D2** fails the frozen bound by `0.0099757556` in `d_req` (`0.6787740700 vs 0.6687983144`);
  under the pure nonnegativity bound `d <= 1` it would pass (`0.6788 < 1`). It is also the
  population FDP1's own model makes charge-poor at its top (`0.107500 / 0.068748` of the
  charge above the `f = 1` crossing is a sink, `E` contribution `-0.029889 / -0.017374`).
- **D3** passes on a bound and is the most comfortable row: `d_req = 0.3172873259`, final
  `0.6827126741`, per-lens `180.012 / 180.063 M_b`.
- **D4** passes arithmetically (`d_req = 0.5442068612`) but is NOT disjoint: `A` contains the
  `[10, 10.2234)` slice of the first W1 bin (`0.0379334517` of the charge). It is reported as a
  non-disjoint reference row, not as a donor.
- **C4/C6:** every row with a stock is a one-to-one positive/negative pair (residual `0` by
  construction); the applicable ceiling `1.6115852635` is above `m_min` on both footings
  (`0.836799450601 / 0.787294074757`; record `0.836789 / 0.787286`), so C6 is `Y` for every row.

The **uniform** reading of the frozen debit gives slightly larger values and is printed beside:
`d_uniform/Q_don = 0.6205070390` (D1), `0.7069461995` (D2), `0.3304561549` (D3),
`0.5667938557` (D4). The `0.960145` factor between the two is the fourth row's `0.8`
(DEPARTURES D4). The verdict does not depend on the choice: every row that passes on `d_tab`
also passes on `d_uniform` except D2, which fails both.

## 4 · The two ceilings, and the invariant

For any recipient population `R` with cold-charge fraction `F_R`, any disjoint donor population
with stock `Q <= 1 - F_R` and depletion `d in (0, 1]` (nonnegative final density), a
per-recipient addition `m` requires

    m F_R  <=  d Q  <=  1 - F_R      ==>      m <= (1 - F_R)/F_R .

The demand `m F_R` at `z = 0.3` is fixed by the population accounting alone; no donor inventory
changes it, and `d <= 1` is nonnegativity. Three evaluations:

| recipient set | `F_R` | ceiling | status |
|---|---:|---:|---|
| universal (every region above `10.223445774`) | 0.5617840865190561 | **0.7800433013263706** | proved; no donor can lift it |
| W1 four bins (the table's own rows) | 0.2483780872238889 | **1.6115852635194199** | the record's `Supply.lean` clause `S m <= 1 - F` |
| all non-recipient charge | 0.2483780872238889 | **3.0261200622686020** | if the whole outside may donate |

The record's own three `Supply.lean` clauses, evaluated at `z = 0.3` with the committed
`F = 0.5997175348488395`, `S = 0.2483780872238889`, `m = 1`: global supply
`S = 0.2483780872 <= 1 - F = 0.4002824652` OK; summed volume `F + 41.875 S = 11.0005499373 <
11.81` OK (coverage `0.931461`); local shell `m (11.81 - F) = 11.2102824652 <
(1 - F) 41.875 = 16.7618282282` OK (peak local depletion `0.668798314`).

The invariant is the answer to the frozen question's "prove the ceiling cannot be lifted" arm:
**it cannot be lifted for the universal recipient set** (`0.78004 < m_min = 0.836789 / 0.787286`,
1.0728x / 1.0093x over, G11A K1 reproduced), and **it is not the W1 table's ceiling**: the
table's four rows give the recipients `1.6115852635`, which is above `m_min` by `1.926x /
2.047x`. `m <= 0.78004` is a theorem about a mechanism that adds to every region above the
minimum mass; the W1 table is not that mechanism (`compensated.json` defines no row above
`11.3`).

## 5 · The finding beside the word: K1's `F` is not the table's recipient population

At `m = 0.90`, on `A = 0.4382159134809439` (both footings identical):

| reading | demand | vs A | verdict |
|---|---:|---:|---|
| universal, `m F` | 0.505605678 | 1.1538x over | fails (G11A K1, frozen) |
| table, `m d_tab` | 0.214632096 | 0.4897x of A | passes |
| uniform table, `m S` | 0.223540278 | 0.5101x of A | passes |

The two populations differ by `F - S = 0.313406` of the cosmic charge, dominated by the
`>= 11.3` regions (`0.3513394476`) minus the `[10, 10.2234)` slice (`0.0379334517`). `F` is the
FDP1 "primary population above its minimum mass"; `S` is the four W1 intervals the table
actually addresses. The record's own `LENSING.md` section 3 says the failing interpretation is
the "simplest interpretation as universally added cold charge"; the record's own `Supply.lean`
uses `S` and passes at `m = 1`; the record's own `LENSING.md` section 4 item 1 asks for the
charge-weighted share of the selected population, "unless a demonstrated donor term changes the
accounting". This lane's numbers say the donor term is not needed to make the W1 demand fit
inside `A` - what is missing is the donor's measured depletion, not the room.

It does NOT follow that G11A's word changes: its C2 clause was frozen as the universal reading
and its K1 fires under that clause. The record owner decides which object rule 6's supply
condition is meant to bound. This lane reports both and edits nothing (DEPARTURES D2).

## 6 · The spatial withdrawal and the overlap warning

In the record's uniform-field model (the only spatial model the record holds): the four-bin
receivers are one region per turnaround volume with volume fraction `S/11.81 = 0.0210311674`;
their `1-3.5 x_ta` shells have multiplicity `41.875 x S/11.81 = 0.8806801357`; the local fair
cold-charge density is `(1 + 1/5.41) X M_b` per region volume. Then:

- one debit `X M_b` against the outside charge inside its own shell: `0.0503521303` (5.04%);
- total withdrawal against the local fair charge: `0.0177501741` (1.78%);
- total withdrawal against the local outside charge: `0.0443441210` (4.43%);
- the record's own local clause: `0.6687983144` (its mixed-unit normalisation, DEPARTURES D1);
- summed-volume coverage: `0.9314606212827424` (`93.1%`, the record's warning).

C5 passes on both footings under either normalisation. But the record is explicit that
"aggregate supply alone is insufficient" (`CLOSURE.md` step 4) and that "91-93% summed volume
is a warning about overlap": the shells overlap heavily, and a *constructed* allocation that
gives every volume element's charge out at most once is a named open step (section 10.2), not a
pass of this lane. What this lane establishes is that no *density* obstruction appears in the
record's own model: the withdrawal is 4-5% of the locally available charge, and 67% only under
the record's own conservative local clause.

## 7 · The FDP1 context: a same-size demand is already payable at z = 0.3 in the record's model

| | canonical | alt |
|---|---:|---:|
| FDP1 `E` at `z = 0.3` | 0.2339595249552850 | 0.3133378835299614 |
| FDP1 `D = E/A` at `z = 0.3` | 0.5338909833210765 | 0.7150308190338850 |
| `d_tab/E` | 1.019322068 | 0.761095671 |
| FDP1 `D` at `z = 0` | 1.4025983508903270 | 1.7330311804574132 |

FDP1's own budget says the outside field pays a demand of `E` at `z = 0.3` with 53%/72% of `A`,
and is infeasible only at `z = 0` (D > 1) - "LATE (z_x 1.12 / 1.43); INFEASIBLE AT z = 0". The
G11a table demand `d_tab = 0.2384801068143911` is `1.019x / 0.761x` of `E`: the record has
already computed that a demand of this size is payable at the lensing epoch. That is context,
not a measurement: `D` is the fraction of `A` the demand would *use*, and it is not eligible
for C2 (DEPARTURES D5).

## 8 · Twins and controls

| id | mutation | measured | word |
|---|---|---|---|
| T1 | count the donor twice | delivered `0.476960213629`, debit `0.238480106814`, residual/delivered `0.500000000` | **FAILED AS REQUIRED** |
| T2 | unmatch the debit (debit = 0) | residual/delivered `1.000000000` | **FAILED AS REQUIRED** |
| T3 | allow negative density (`d = F/A`) | `d = 1.281980113539`, final `-0.281980113539` | **FAILED AS REQUIRED** |
| T4 | self-supply from the record's own shell | stock `0.000000000000 M_b`, `d_req` inf | **FAILED AS REQUIRED** |
| T5 | count every region above the minimum mass as recipient | `d_req = 1.281980113539`, `0.90 F/A = 1.153782102` | **FAILED AS REQUIRED** |
| K1 | record `F`, `A`, ceiling `0.78004`, `86.67%`, `m_min` roots | dev `0.0 / 0.0 / 4.2e-6 / 1.7e-5 / 1.2e-5 / 1.0e-5` | PASS |
| K2 | K3 stock from `RGK1` | `M3(3.5x) = M3(1.0x)` both footings, stock `0` | PASS |
| K3 | debit `X M_b`, `P_patch` | dev `0.0 / 0.0`; `P_patch` `3.345151e12 / 3.346091e12` vs `3.3459e12` | PASS |
| K4 | population.py unchanged | `0.5617840865 / 0.5997175348 / 0.2483780872` vs `0.5618 / 0.5997 / 0.24838` | PASS |
| K5 | FDP1 `E`, `D`, peak local `66.9%`, coverage `93.1%`, `z = 0` D > 1 | dev `0.0`; `0.668798 / 0.931461` | PASS |
| K6 | FDP1 `f` range, `f = 1` crossings, charge-poor contribution | `0.422687-2.309653 / 0.465424-2.539528`; `2.532015e12 / 4.463868e12`; `-0.029889 / -0.017374` | PASS |

Twins failing as required: **5/5**; controls passing: **6/6**.

## 9 · What this establishes, and what it does not

It establishes, with numbers and per footing:

- the inventory of every population the record's accounting can distinguish outside the W1
  four bins: `0.4002824651511605` below `10`, `0.3513394476249504` at `11.3` and above (of which
  `0.1075000808469793 / 0.0687476375919018` is a charge sink in FDP1's own model), and
  `0.7516219127761110` in union; the record's own debit shell holds `0.0000000000000000`;
- the table's demand `0.2384801068143911` (uniform `0.2483780872238889`) is covered by the
  low-mass field with `d_req = 0.5957795496` (final `0.4042204504`) and by the union with
  `d_req = 0.3172873259` (final `0.6827126741`), per-lens `95.867 / 180.012 M_b` against the
  `59.486 M_b` debit;
- the `0.78004` ceiling is proved for the universal recipient set and is **not** the W1 table's
  ceiling; the record's own `Supply.lean` clause gives the four-bin recipients `1.6115852635`;
- no population in the record carries a measured depletion; the exact missing datum and its
  threshold are named; the arithmetic ledger closes, the measurement does not exist;
- the spatial withdrawal in the record's uniform-field model is 4-5% of the locally available
  charge (67% under the record's own mixed-unit local clause, which also passes);
- FDP1's own accounting already finds a demand of `1.019x / 0.761x` this size payable at
  `z = 0.3` with `D = 0.5339 / 0.7150 < 1`; only `z = 0` is infeasible.

It does not: measure any population's depletion; construct a spatial donor allocation or the
transport flux; change `QW5_G11A_WITNESS`'s frozen word or any gate word; derive the member's
inner profile, the share 5.41, L* or kappa; re-run the device; or claim that the W1 table's six
scores are unobstructed - it claims only that the *supply* arithmetic does not obstruct them at
`z = 0.3`, and that the donor is the missing measurement.

## 10 · Remaining open steps (named)

1. **The measured depletion.** A committed measurement of a disjoint donor population's own
   depletion outside the four W1 bins, at or above `d >= 0.5957795496` (low-mass field) or
   `d >= 0.3172873259` (union). A new source or rule; the record holds none (DEPARTURES D5).
2. **The spatial donor allocation and the transport.** Total withdrawals from each volume
   element <= the charge available across all overlapping hosts (`CLOSURE.md` step 4), and the
   signed flux `4 pi R^2 (N R' - J_r) + S` integrated through `R_3` (README item 1). The
   overlap multiplicity `0.880680` and coverage `93.1%` are printed; no allocation is built.
3. **Which population the supply condition binds.** The universal reading's ceiling `0.78004`
   and the table reading's `1.6115852635` are different objects; the record owner decides which
   one rule 6's supply condition means (DEPARTURES D2). This lane does not decide it.
4. **The corrected-sign transport under the compensated table.** `QW5_G0B_POST` measured the
   transport identity `I/DeltaQ = 0.935-1.002`; a donor path through `R_3` at `~86.5 kpc` is
   still the missing surface (`QW5_G11A_WITNESS` open 4), untouched here.
5. **The six W1 rows at the surviving amount.** The table's six scores are the record's
   (CONTROLS here, as in G11A C1); no new source prescription was scored. A donor-built profile
   must still be reprojected through `population.py` + `response.py` before any adoption.

## 11 · Hypothesis sets

- **Inventory / population numbers:** the record's Tinker08 mass function at `z = 0.3` in the
  FDP1 accounting (`CFG556` parameters, `Delta_ta = 11.81`), charge-weighted fractions (not
  object counts), the frozen cuts of `compensated.json`, no host/neighbour overlap removal (the
  record holds no catalogue; the overlap is carried as the C5 bound), `population.py` run
  unchanged into `_scratch/`.
- **Ledger numbers:** `X = 59.486123673272104 / 59.50285020948403` at the frozen node
  (`log10 M_b = 10.75`, `z = 0.3`, `RGK1`), `M_b = 10^10.75 M_sun = 5.623413251903491e10 M_sun`,
  the rows `1.0, 1.0, 1.0, 0.8` tenths of `X M_b`, the record's debit convention (uniform in
  `1-3.5 x_ta`).
- **Supply numbers:** FDP1's population accounting and its uniform-field model; `Supply.lean`'s
  hypotheses (`F <= 0.70`, `S <= 0.25`, `m <= 1`, transfer `<= 1` per region), evaluated at the
  committed `F = 0.5997175348488395`, `S = 0.2483780872238889`.
- **Constants:** `c = 2.99792458e8 m/s`, `G = 6.674e-11`, `M_sun = 1.989e30 kg`,
  `pc = 3.0856775814913673e16 m`; `a0 = 9.3603e-11` canonical / `1.1312e-10` alt, never pooled.
- **Environment:** python 3.13.9, numpy 1.26.4, scipy 1.14.1, darwin; no network; no random
  draws. Runtime (the committed captures' own line): inventory 0.6 s, twins 4.2 s,
  assemble 0.00 s.

## 12 · Fixed paragraph

These are statements about the record's own population accounting at `z = 0.3`, its compensated
shell table, the FDP1 field-depletion budget and the `RGK1` layout, on the frozen W1 four mass
intervals and the frozen debit `X M_b`. They say that no population in the record carries a
measured depletion, so no donor is found; that the low-mass field and the union outside the four
bins have stock `0.4002824651511605` and `0.7516219127761110` and would pay the table's demand
`0.2384801068143911` with required depletions `0.5957795496` and `0.3172873259`, leaving
positive final density; that the record's own debit shell holds nothing; that the frozen
`0.78004` ceiling is proved for the universal reading and is not the W1 table's ceiling, whose
own `Supply.lean` value is `1.6115852635`; and that FDP1's own budget at `z = 0.3` already pays
a same-size demand with `D = 0.5339 / 0.7150 < 1`. They do not measure any depletion, construct
any allocation or transport, derive the share, L* or kappa, or change any gate word;
`QW5_G11A_WITNESS`'s word is frozen and untouched. kappa = 1/2, 5.41 and L* stay FITTED; rule 6
stays ADOPTED, not derived.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
