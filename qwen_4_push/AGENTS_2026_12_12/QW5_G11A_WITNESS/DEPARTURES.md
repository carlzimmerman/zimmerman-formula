# QW5_G11A_WITNESS · DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS`, wave 2026-12-12. Criteria
`FROZEN_CRITERIA.md` committed alone at `8eea034487`. Everything below is a departure
recorded honestly; no threshold was moved and no gate word of the record was changed.

**D1 (criteria-number error, material, corrected).** `FROZEN_CRITERIA.md` C3 states the
debit as `22.604738 M_b` canonical / `22.611083 M_b` alt. That constant was transcribed from
a partial shell sum (`0.38 X`) before the frozen node's mass row was read: the applicable row
at `log10 M_b = 10.75` is `[2,2,2,0,4]` tenths of `X M_b`, which sums to `1.0 X M_b`.
**The correct debit is `X M_b = 59.486124 M_b` canonical / `59.502850 M_b` alt per lens**
(= `P_patch` = `3.3459e12 M_sun`). The clause's form, threshold and the K3 rule are
unchanged; the rule fires harder with the corrected constant (debit 59.49 M_b against a donor
stock of 0). The report and the JSON use the corrected value; the wrong constant is recorded
here, not hidden.

**D2 (two `R_3` radii in the record, 13.6% apart).** The device's benchmark `R_3` is the
radius where `C_law = mph(R_3)` gives `C_law/M_b = 8.9683 / 9.8998`, i.e. `86.53 / 86.48 kpc`
canonical / alt. The record's static layout's own junction radius is `x_set r_M` =
`76.20 / 76.17 kpc` (`RGK1` node `R3_kpc`). The rule-6 amount is defined on the former (the
frozen benchmark); the record's own static profile meets it exactly (`D = 1.000000`) only at
the latter and gives `D = 1.047799 / 1.029454` at the former. C4 is evaluated on BOTH; no
choice rescues the full member (`D = 0.909330 / 0.869185` at the device radius,
`0.806757 / 0.770998` at the settle radius). Which radius rule 6 means is the record owner's
decision, named in REPORT §7.8.

**D3 (two densities, both reported).** The member's **carrier** density `rho_C = C_u/(4 pi u^2)`
is not re-solved in this lane; the committed C5 minima `-5.602515e-05 canonical /
-4.217348e-05 alt` are read from `QW5_INNER_MATCH` section 5 (commit `0ee9ada7cc`). The
**charge** density `rho_Q = Q_u/(4 pi u^2)` is computed here (`-2.405846e-07 / -1.810896e-07`
in the debit shell). The full-support nonnegativity fails for both fields; the positivity on
`(0, x_ta]` holds for both (`+4.419e-07` worst carrier, `+1.0436e-06` worst charge).

**D4 (C1 scope).** The member is solved at the frozen node only (`log10 M_b = 10.75`,
`z = 0.3`). Its charge perturbation there equals the record's row-2 table to `8.35e-15`
(canonical) / `6.22e-15` (alt). The six rows are reproduced by the record's own machinery
from the record's own table; the per-mass-row member construction is the record's claim, not
re-solved here. C1 is therefore written as a CONTROL, exactly as `FROZEN_CRITERIA.md` C1
requires.

**D5 (C3(b) endpoint).** The perturbation at `3.5 x_ta` is evaluated at the exact endpoint
(`C(3.5 x_ta)` is the construction's face condition): `2.842e-14 / -7.105e-15 M_b`, i.e. the
ledger is counted once. The denser grid's last point (`3.5 x_ta (1 - 1e-12)`) gives
`1.83e-10 M_b`; that is a discretization of the last cell, not a physical residual, and it is
not used for the gate. No threshold change.

**D6 (C5 literal rule).** `FROZEN_CRITERIA.md` C5(b) passes iff `D_fold >= 1 - 1e-6`. At the
fold surface rule 6 asks nothing (`Q_req(fold) < 0`, because `C_law/M_b = 0.104806 / 2.356269`
is below the cosmic share `5.41`), so the clause is a literal frozen demand at a surface where
the demand does not exist; it is reported as such, and the report states that the real
rule-6 demand is at `R_3` (C4). The word is unaffected (C5 already fails literally and C4
fails separately).

**D7 (no device re-run).** The fold surface and its delivery are read-only from the committed
`QW5_G0B_SURFACE` and `QW5_G0B_PHASE` results (`7c7dc42cc4`, `156e40edbf`); this lane does not
re-run the 2400-shell device (its cost and its own open steps are the surface lane's). The
`R_fold` excursion used in C6 is the committed `Rf_min..Rf_max`, not a new trajectory; for a
static field the one-sided bound is trajectory-independent and the closed-loop net is exactly
zero, so no trajectory is needed for the two C6 gates.

**D8 (lane-internal twin dependencies).** T5 reads the lane's own `QW5GW_FLUX.json` and T3
uses the committed carrier minima inline; both are lane files/record numbers, not external
state. The twins' "FAILED AS REQUIRED" flag is driven by each twin's own printed rule test.

**D9 (m_min tolerance).** The bisection roots are `0.836799 / 0.787294` against the record's
`0.836789 / 0.787286` — a `1.0e-5 / 0.8e-5` relative difference from the bisection tolerance,
not a disagreement. The verdict and the report use the record's printed values for the
comparison with the ceiling and print both.

**D10 (energy clause).** C3(d) is gated by the formation continuation's own drift
(`1.512e-03` against `1e-4`, `QW5_FORMATION_CONT` M2 / `QW5_FORMATION_ENERGY` R3), not by the
ledger's arithmetic, which closes at 0 by construction (the debit equals the addition). The
clause is reported FAIL as frozen; the ledger itself is matched.

**D11 (density discontinuity at `x_ta`).** The record's reference layout truncates at `x_ta`
(M3 constant beyond it), so the charge density has a finite jump at `x_ta` (from `~1.4e-06`
just inside to `0` at and beyond it) and then the negative debit density. The positivity
minimum on `(0, x_ta]` is quoted on the open interval; the endpoint value `0` is not a
physical density.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
