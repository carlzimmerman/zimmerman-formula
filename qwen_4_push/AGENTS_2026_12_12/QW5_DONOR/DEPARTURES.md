# QW5_DONOR · DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_DONOR`, wave 2026-12-12. Criteria
`FROZEN_CRITERIA.md` committed alone at `f7c244ed63`. Everything below is recorded honestly;
no threshold was moved after the freeze and no gate word of the record was changed.

**D1 (the record's local-depletion clause is in mixed units; used conservatively).**
`Supply.lean`'s third clause is `m (11.81 - F) < (1 - F) ((7/2)^3 - 1)`: the left side is in
`Delta_ta` units (a mass ratio) and the right in shell-volume units (`41.875`), so the printed
"peak local depletion `86.4% / 66.9%`" is not a physical density ratio. This lane uses the
clause as the frozen conservative bound `d_max = 0.668798314` at `z = 0.3` and ALSO computes a
transparent per-volume ratio in the same uniform-field model: one debit `X M_b` against the
outside charge inside its own shell is `0.050352130` (5.04%), and the total withdrawal against
the local outside charge is `0.044344121` (4.43%). Both pass; the two normalisations differ and
both are printed. No threshold moved.

**D2 (a criteria-level finding on the upstream C2 reading; the G11A word stands frozen).**
`QW5_G11A_WITNESS` C2 applies the addition `m` to `F = 0.5617840865190561`, the cold-charge
fraction of every region above the bin-1 mass `log10 M_b = 10.223445774193328` (the `LENSING.md`
section 3 universal reading). The compensated table has rows only on `10 <= log10 M_b < 11.3`;
the four intervals' own cold-charge fraction is `S = 0.2483780872238889`, and the table's own
demand is `d_tab = 0.2384801068143911`. The universal demand `m F` and the table demand
`m x d_tab/S` are different objects; at `m = 0.90` the first is `0.505605678` against
`A = 0.4382159134809439` (1.1538x over, G11A's K1) while the second is `0.214632096`, well
below `A`. The record's own `Supply.lean` uses `S`, not `F`, in `S m <= 1 - F` and passes at
`m = 1`. This is reported as a finding for the record owner; `QW5_G11A_WITNESS`'s frozen word
is not edited and no gate word changes.

**D3 (m_min bisection tolerance).** The roots reproduced here are `0.836799450601` canonical /
`0.787294074757` alt against the record's printed `0.836789 / 0.787286` - a `1.2e-5 / 1.0e-5`
relative difference from polynomial-root rounding, not a disagreement. Both are printed in
`QW5DN_INVENTORY.out`; the verdict uses the record's printed values for comparison and prints
both (as `QW5_G11A_WITNESS` D9 did).

**D4 (two debit normalisations, both printed).** The frozen K3 debit is `X M_b` per lens, the
row-1..3 amount; the fourth row is `0.8` tenths, so the table's population-weighted demand is
`d_tab = 0.2384801068143911` = `0.960145 x` the uniform `1.0 x S = 0.2483780872238889`. The
inventory reports `d_req = d_tab/Q_don` and `d_uniform/Q_don` beside it; no gate silently mixes
them.

**D5 (no measured depletion exists in the record).** The only depletion numbers in the record
are FDP1's `D = E/A = 0.5338909833210765 / 0.7150308190338850` at `z = 0.3`, which is the
fraction of `A` that Model U's *demand* would use - a demand ratio, not a measurement of any
population's own depletion. The `91.4% / 93.1%` volume fractions are overlap coverage, not
depletion. This is why no candidate passes C2 as a measurement and why the word is OPEN: the
exact missing datum is named with its threshold in the report. Nothing is assumed to be
measured.

**D6 (population.py normalisation).** At `z = 0.3` the Tinker08 grid weights sum to
`0.964098958659384` of `RHO`, not `1.0`; the record's own `A = 1 - F` convention counts that
remaining `3.6%` diffuse field inside the outside supply, and this lane uses the record's
convention unchanged (the demand and the supply are both vs `RHO`, so the inequality is
consistent). No rescaling was applied.

**D7 (A is not disjoint of the four bins).** `A = 1 - F` contains the `[10, 10.223445774)`
slice of the first W1 interval, `0.5997175348488395 - 0.5617840865190561 = 0.0379334517` of the
cold charge. Candidate D4 (the `LENSING` supply `A`) is therefore printed as NON-DISJOINT and is
not eligible for the disjoint-donor test; the disjoint candidates are D1 (`1 - F_cut10 =
0.4002824651511605`) and D3 (`1 - S = 0.7516219127761110`).

**D8 (the spatial test is the record's uniform-field model, not a constructed allocation).**
C5 computes the per-volume withdrawal against the charge available in the record's uniform-field
model (shell multiplicity `0.880680`, summed-volume coverage `0.931461` = `93.1%`), which is the
only spatial model the record holds; no spatial donor allocation or transport solution is
constructed. `CLOSURE.md` step 4's full assignment remains a named open step, not a pass of
this lane.

**D9 (no Lean in this lane; the invariant is arithmetic on committed numbers).** This is a
numeric lane in the pattern of `QW5_G11A_WITNESS`: the invariant
`m F_R <= d Q <= 1 - F_R` is evaluated exactly from committed numbers and the record's own
`Supply.lean` theorem is cited as the proved clause it evaluates; no Lean file was added or
rebuilt, and no lakefile was touched.

**D10 (the third-party print 93.1% is reproduced, not quoted).** The coverage
`(F + 41.875 S)/11.81 = 0.9314606212827424` reproduces `ONE_SHOT.md`'s `93.1%` to its printed
precision; the `91.4%` at `z = 0` is not recomputed here (it belongs to the `z = 0` row, where
this lane's question does not live) and is quoted with its source.

**D11 (D5 row of the candidate table).** The frozen enumeration's row D5 ("any other committed
population") is printed with stock `0.0` and the words "none found in the record": a search of
`closure_2026_12_09` / `closure_2026_12_10` finds no other population with both a committed
charge stock and a depletion (the only `deplet` files are FDP1's own). The row does not change
the word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
