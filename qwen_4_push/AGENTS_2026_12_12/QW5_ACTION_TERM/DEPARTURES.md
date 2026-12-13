# QW5_ACTION_TERM — departures

Every departure is disclosed, named, and traced to the file that shows it. None of them moves a
gate word, and none of them is a repair of a record file. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled; adopts nothing.

## D1 — THEORY.md's printed shell term is the energy integrand, not the Lagrangian

`astra_63_push/THEORY.md` prints

    S = int dtau { F[C,Q] + int_0^Lambda dlambda [Xdot^2/2 - (1+lambda)/X] }

and, twenty lines later, the law `X_tautau = -(1+lambda)/X^2 + W'(p(X))` and the energy
`int dlambda [Xdot^2/2 - (1+lambda)/X]`. Read as a Lagrangian with the standard Euler-Lagrange
equation, the printed bracket gives **both** wrong: the EL is `X_tautau = +(1+lambda)/X^2`
(outward) and the Hamiltonian energy is `Xdot^2/2 + (1+lambda)/X`. The printed **law** and the
printed **energy** are mutually consistent and both follow from
`L = Xdot^2/2 + (1+lambda)/X` (attractive potential `V = -(1+lambda)/X`). Exact, `channels.out`
A3 (both readings and both energies printed; residuals 0 against their own readings).

So the printed bracket is the energy integrand, and the Lagrangian needs the opposite sign. This
lane reads the action with the attractive potential, i.e. with the record's own law and energy,
and **no flux in this report depends on the sign** (the sign enters the force only). Not repaired:
the record file is read-only to this lane. Same family as `QW5_P_ELIM` D5, different object.

## D2 — G0b's frozen target has a conservation ceiling before the action does

`D_3 = Q/C_law(R_3) >= 1` needs `Q = C_law(R_3) = 8.9683 M_b` inside `R_3`, which exceeds the
whole cosmic share `5.41` by `1.6577x` canonical / `1.8299x` alt. This is `QW5_FORMATION_NORM`'s
own A5 (`5.41/(C_law/M_b) = 0.603236 / 0.546476 < 1`), quoted. Consequence: the frozen target is
unreachable by **any** conserving transport, independently of the action. This lane reports it
beside the result and writes no gate word; the charitable clause already exists in
`QW5_G0B_POST` P5 (`0.39676 / 0.45352`) and is the only live target.

## D3 — the fold channel's alt figure is a bound, not a delivery

`QW5_G11A_WITNESS` C6 gives the one-sided bound `0.1077 Q_req` canonical and `9.9914 Q_req` alt.
The alt bound exceeds the demand because its fold excursion reaches `Rf_max = 256.96 kpc`, past
`R_3 = 86.53 kpc`; it is the charge that *could* sit between the two extremes. The **measured**
delivery at the fold is `0.009933 M_b` canonical / `0.009889 M_b` alt (`D_fold = 0.093532 /
0.004193` times the lane's own `C_law(R_fold)`), i.e. `0.002791 / 0.002203 Q_req`, and the
closed-cycle net is `1.31e-12 / 2.39e-07` relative. This lane therefore calls the alt **OPEN**,
not a pass and not a no-go. A bound is not a mechanism.

## D4 — two donor statements that must not be confused

`QW5_G11A_WITNESS` K3's "donor stock `0.000000 M_b`" is about the **record's graded layout** (`M3`
is constant beyond `x_ta`). `QW4_G0B_FLUX` K7's "the required gain is inside the patch's supply"
(`59.5 M_b`, ledger residual `<= 2.9e-14`) is about the **device**. Both are quoted, separately,
and the report says which is which. The first says there is no population to debit in the graded
layout (`P_DON`); the second says the deficit is transport magnitude, not budget.

## D5 — a foreign-lane inconsistency, reported not repaired

`QW5_G11A_WITNESS`'s REPORT table (pin `dcc4d55139`) prints `C_law/M_b` at `R_fold` = `0.104806`
canonical / `2.356269` alt, while the same lane's `QW5_G11A_WITNESS_results.json` carries
`0.10619842087960041` / `2.358562786957955` (pair K2, field `C_law_fold`). The relative difference
is `1.3%` canonical / `0.08%` alt. This lane uses the **JSON** and prints both. No conclusion here
depends on it: both values are far below `5.41`, and the fold's measured fraction of `Q_req` is
`0.0028 / 0.0022` either way.

## D6 — one checker test was clarified after its first run (disclosed)

The first draft of `scripts/check.py`'s `T_K_FOLD` compared the fold's *one-sided bound* to
`Q_req` and therefore failed on the alt footing (`9.99 > 1`). The frozen criteria's own F3 already
says the alt bound is **not** a no-go and that "the *measured* N8 decides". The test was corrected
to compare the **measured** fold delivery (`0.00279 / 0.00220 Q_req`) and the bound is reported
beside it. Thresholds, word rule and the word are unchanged (W3 fires either way; the alt stays
OPEN either way). Disclosed because a checker definition moved after a number existed — the one
honest way to report it.

## D7 — the target tolerances and the record's rounding

The frozen `1e-6` agreement can hold only against the quantity's own precision. `Q_req` computed
from the rounded `C_law/M_b = 8.9683` matches the stored K2 value exactly (`0.0e+00`); computed
from the precise `8.968268270` it deviates `8.92e-6 / 2.49e-6`. The **charitable** target is the
opposite: from the rounded value it deviates `5.4e-6`, from the precise value `0.0e+00` against
the stored `required_once`. The checker therefore tests each form against the precision it belongs
to, and `targets.out` prints both. No threshold moved.

## D8 — a script filename collision, fixed before any commit

The lane's numeric script was first named `numbers.py`. With the script directory on `sys.path`,
it shadowed the standard library's `numbers` module and `sympy`'s `mpmath` import failed. Renamed
to `scripts/targets.py` before any commit; no number changed.

## D9 — the tau* source is the committed edge-family limit, not the in-flight lane

The rate and `t_form` in `targets.out` use `tau* = 210.1824` canonical / `242.2951` alt from
`QW5_FORMATION_TAU/REPORT.md` (`e930afd0f8`, word **OPEN**, tau* convention-dependent). The
in-flight lane `QW5_TAU_DEFECT` prints the same two centres (with `p_def = 1` and family
independence), but its results file was **untracked** when this lane read it, so it is not used as
a source. The energy (`Delta E`), the charge fractions and every conclusion of this lane are
independent of `tau*`; only the illustrative Msun/yr rate uses it.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
