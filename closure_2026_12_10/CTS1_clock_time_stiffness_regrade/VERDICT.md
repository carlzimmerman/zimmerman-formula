# CTS1 verdict: growth and lensing do not close a clock-time stiffness; a narrow late window is open under the capped host model

2026-12-10. The lead's reading of LEAN_RESULT.md, NUM_RESULT.md and NUM_RESULT_A1.md. It adds no number and no
theorem. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED; not theory closed. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Words

| part | canonical | alt |
|---|---|---|
| Lean (CTS1.lean, 15 declarations) | **SPLIT GROWTH LAW PROVED** | same |
| First result, as frozen (pre-correction lensing kernel) | ORIGINAL REASON **DOES NOT SURVIVE**; **WINDOW OPEN (linear response)**, sigma8 part NOT GRADED | same |
| A1, SHEET ROW R11 | **STALE ON THE STANDING KERNEL** | same |
| A1, LATE WINDOW, CAPPED HOST SET | **OPEN (linear response; X-COP unchanged)**, [0.912, 1.00] per Mpc | **OPEN**, [0.759, 0.765] per Mpc |
| A1, LATE WINDOW, UNCAPPED HOST BOUND | **EMPTY BY ROWS** (groups need >= 0.912, the bound is 0.3149) | **EMPTY BY ROWS** (0.759 against 0.3149) |

Rebuilt and re-run by the lead: Lean exit 0, standard axioms only, 0 sorryAx, twins M1-M4 exit 1 on the planted
claims; all four JSON outputs byte-identical. A1's MUTATE script exits 1 on a sub-check its author added (amplitude
shifts agree to 1.7e-8 against a 1e-8 tolerance, because the two runs measure from two reference fits that differ by
1.6e-9); the frozen parts of MUTATE (a), (b), (c) all pass. The rule was not changed afterwards.

## 2. What was found

1. **The action's own growth law is the split law, and it is now proved** (1+1 weak field, any smooth clock, any
   nowhere-zero m(theta), linear response W'(P) = K P): S_xx - m(theta) S = K N; the cold carrier holds the share
   m / (k^2 + m) of a mode and the law's field the rest; the clock is accelerated by rho_b plus the cold share only,
   while baryons and light feel all of N; the self-coupling never changes sign, and growth never stops (the growth
   root lies between f_b and 1). The record already held this factor for a constant stiffness (CP02's growth audit,
   2026-11-12, without a likelihood); the Lean proof from the Euler-Lagrange equations and the switched history are
   what is new here.
2. **The record's stated reason for closing time-only switches does not stand, for two independent reasons.**
   (a) It was graded on a lensing kernel the record itself corrected on 2026-11-07; on the standing kernel even the
   single-fluid term passes the lensing line at lambda_s 20 Mpc switched at z 0.5 (dchi2 0.006), so census row R11
   does not contradict R12. GL3 had already recorded this move; the requirement sheet of 2026-11-20 quotes the old
   numbers. (b) The single-fluid term is not the action's growth law (item 1).
3. **What still bites is late power, not lensing.** On the standing kernel the lensing gate has almost no power on a
   late switch (largest dchi2 on the whole step grid 0.042 in the split law, 1.21 single-fluid). The single-fluid
   term fails the late-power edge at the host bound (T^2 at 1 h/Mpc 0.58 against 0.835); the split law passes it
   (0.94 to 0.97), because a mode that has gone stiff keeps growing under the baryons.
4. **The rows that share the late epoch leave a narrow window, on one host model only.** With MK1's rows as printed
   (groups, SPARC, KiDS capped, Solar System), one stiffness at z <= 0.5 fits all of them only in [0.912, 1.00]
   (canonical) or [0.759, 0.765] (alt) per Mpc. MK1's "no value" came from rows that belong to different epochs
   (early clustering against KiDS) and from X-COP. A stiffness that depends on the clock's time meets the early rows
   at their own epochs. With SV5's uncapped host bound instead, the groups row leaves nothing.

## 3. What this does not show (limits)

- Linear response only. The corrected factor holds while the clock's gradient is well below a0; on the web that
  ratio reaches 0.6 (SV5). The quadratic term W'(P) - K P is not graded.
- Nothing nonlinear was evolved: not the conversion of a dust halo when the stiffness falls, not the charge supply,
  not clusters or the Bullet. X-COP is empty at every stiffness in MK1, so G11a stays FAILS.
- The OPEN word rests on the late-power edge 0.835, which is a data edge read off a single-fluid family (X29), and on
  MK1's capped host model, whose KiDS row MK1 itself calls a degeneracy between the share and the stiffness. The alt
  window is 0.8 % wide. The sigma8 part of the late-power row is NOT GRADED (its reference power file is absent).
- The history is fitted. The stiffness must fall from at least 17 per Mpc at z 2 to about 1 per Mpc by z 0.5; a step
  is the best case, power laws in cosmic time need q >= 4. That is at least two new numbers and derives nothing.
- The forest bound 17.02 was itself derived with the single-fluid term (TRACE.md section 3) and was taken as given.
- Lean is 1+1; the numbers assume the same Helmholtz form in three dimensions.

## 4. Consequences for the record (reported, not applied)

- **Requirement sheet SLR1, section 4 and rows H5 / R11:** "time-only switches of every form (SV5: A.R11 vs A.R12)"
  is not supported on the standing kernel. Erratum candidate; SLR1 is not edited here.
- **DJN1 A1 and JOIN_VERDICT.md:** the closure of a clock-time stiffness was cited there from the sheet. That citation
  does not hold; an append-only pointer to this lane is added to JOIN_VERDICT.md. DJN1's theorems are unaffected.
- **The one-stiffness list:** a clock-time stiffness is the one entry that is in the action's family, knows the
  epoch, and is not closed. It is a candidate at the lowest tier: linear response, one host model, fitted history.
- Rule 6 stays an input. The gate card is unchanged (10 / 4 / 2 and the G0b NO-GO).

## 5. The tests that would decide it (not run)

1. Evolve one shell model through the switch: does a dust halo's charge relax to the law's layout, and where does
   the energy go? (DJN1's equations in 1+1 are the starting point.)
2. Score the split law's T^2 shapes on raw KiDS-1000 with X29's scorer (needs the S0 reference power file).
3. Re-derive the forest bound with the split law, and grade the groups, KiDS and cluster rows at one window value
   with one host model.
