# SHL1 verdict: shells of the conserved charge through a falling clock-time stiffness

2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; not theory closed. Cold dark energy. Footings canonical / alt never pooled.
Criteria `FROZEN_CRITERIA.md` (committed alone), addendum `FROZEN_CRITERIA_A1.md` (committed alone before its script).

## Words

| word | value |
|---|---|
| Lean | **SHELL LAW PROVED** (T1 to T4, standard axioms, 0 sorryAx, four twins fail as planted) |
| numbers, as frozen and first run | **NOT EVALUABLE** (KA4 fails as frozen) |
| numbers, addendum A1, both footings | **RC BAND: LAYOUT NOT REACHED (A1)**; **LENS BAND: LAYOUT NOT REACHED (A1)**; **FOLD FIRST (A1)** |

An A1 word is weaker than a frozen word: the energy known answer was restated after the numbers were seen
(section 2 of the addendum lists what was seen). No gate, radius, mass, history, tolerance or word rule was changed.

## Why the frozen known answer failed, and what A1 checked

KA4 asked a 5 % kicked state at constant stiffness to conserve energy for 5 Gyr. The charge folds first (uniform
kick 0.021 Gyr, tapered kick 0.419 Gyr at 3.06 kpc). This is the model, not the code: in the stiff regime every
shell oscillates on its own period (T4c) with nothing to hold neighbours apart, so they drift out of phase and meet.
A1: energy up to the fold 8.9e-5 and 2.7e-4 of the kick energy (line 1e-3), H1 identity 1.5e-4 (line 0.02); and three
checks frozen before they were run: the 2.5 % tapered kick folds at 0.980 Gyr, 2.34 times the 5 % fold time (line 1.6
to 2.4); the 1e9 Msun H1 fold at twice the shells and half the step moves by 0.17 % (canonical) and 0.10 % (alt) (line
5 %); the 2e11 Msun canonical H1 run at twice the shells and half the step has no fold and moves by 0.00044 dex (line
0.005). Beside, not graded: the 2.5 % kick's energy drift up to its fold is 1.1e-3 of its own (four times smaller)
kick energy.

## Findings

1. **The shell law (Lean).** In a held static zone the law holds on the baryons plus the enclosed cold mass; a shell
   of enclosed charge q accelerates by a0 u^2/(1-u) - G(M_b+M_c)/r^2, u = G(q-M_c)/(a0 r^2), and is at rest exactly
   on the law. In the stiff limit the rest radius is r^2 = (G q/a0)(1 + q/M_b), the force is restoring, and the
   frequency is omega^2 = (2 g_N/r)(1 + g/a0): the layout relaxes on the baryons' own free-fall time. Periods
   (canonical, Hernquist baryons, Gyr at 10 / 30 / 100 / 300 kpc): 2.18 / 11.0 / 66.5 / 345 (1e9 Msun), 0.246 / 1.34 /
   8.41 / 44.2 (6e10), 0.129 / 0.703 / 4.53 / 24.1 (2e11).
2. **No damping.** The model is Hamiltonian; the falling stiffness pumps energy in (H1: +4.47e53 J for 6e10 Msun,
   +4.26e54 J for 2e11; the identity dH/dt = -(m_t/2K) int S^2 dV closes to 1.0e-4 to 2.0e-4 in all 12 runs). A step
   lifts H from -5.0e53 to +2.63e53 J (6e10 Msun): the charge is unbound at once.
3. **Slow history (H1, the forest floor from z 2 to 0.5).** 6e10 and 2e11 Msun follow the layout at 5 to 30 kpc
   (largest |D| over the last 2 Gyr 0.0017 / 0.0005 canonical, 0.0021 / 0.0008 alt) and lag at 200 and 300 kpc:
   D(t_0) = -0.152 / -0.295 (6e10 canonical), -0.163 / -0.307 (alt), -0.023 / -0.157 (2e11 canonical), -0.036 / -0.163
   (alt), with no sign change. 1e9 Msun folds 4.70 (canonical) / 4.29 (alt) Gyr after z 2 at 14.7 / 13.7 kpc, where
   its period is comparable to the switch time.
4. **Step histories (H2 at z 0.5, H3 at z 2).** Every mass folds soon after the step: about 1.8 Gyr (1e9 Msun, 8 kpc),
   0.210 / 0.225 Gyr (6e10, 8 kpc), 0.056 / 0.018 Gyr (2e11, 349 / 180 kpc). The damping row cannot be read: the run
   folds before its early window opens.
5. **The end state is not the law's layout far out, even at rest.** With the charge capped at 59.5 M_b and the
   stiffness at mu_f: log g_f / g_law(baryons) = +0.026 / +0.119 / +0.232 at 100 / 200 / 300 kpc (6e10 Msun, canonical)
   and -0.130 / -0.432 / -0.608 (1e9 Msun: its charge ends at 70 kpc). Edges of the charge, start -> end: 29.9 -> 69.9,
   87.4 -> 318.8, 113.7 -> 455.8 kpc (canonical).
6. **Flag.** The 2e11 Msun start states hold charge beyond the phantom's capacity once the cold mass is released
   (G q/(a0 r^2) up to 1.44 canonical, 1.28 alt, near 90 kpc); after a step the edge shells fold within 0.06 Gyr.

## Independent checks by the lead

Lean rebuilt from source (exit 0; twins exit 1; axiom and twin outputs identical to the agent's). `shl1.py` and
`--mutate` re-run: JSON identical apart from wall-time fields. Lead's scratch solver (separate code, interior
integration plus exterior shooting): edges of the charge and D(t_2) agree to the printed digits; a separate
stiff-limit integrator gives step fold times within 0.011 Gyr of the lane's. The agent corrected the lead: the
scratch period table disclosed in the criteria used a point mass, not the Hernquist baryons (0.170 against
0.246 Gyr at 10 kpc for 6e10 Msun); the table above is the Hernquist one.

## What this says about the clock-time stiffness (CTS1's open window)

For the frozen start, histories and masses, a clock-time stiffness that falls to CTS1's late window does not carry
the charge to the end state's layout in this smooth single-valued model: the dwarf folds even on the slowest allowed
history, massive galaxies lag at lensing radii by 0.15 to 0.31 dex, and any step folds within 0.02 to 1.8 Gyr.
CTS1's window was a statement at linear response on a capped host model; nothing here reopens or widens it, and
the one nonlinear route tried does not reach it. The candidate is not a member.

## Limits

An isolated galaxy with static baryons, started at rest in the static state of the forest-floor stiffness (a
choice). The spherical dynamics are a reduction of the record's Lagrangian, not a Lean statement. A fold ends what
the model can say; it is not a statement about a clock after a fold. NOT REACHED closes the candidate only for the
frozen start, histories and masses, and under A1. Clusters are not touched (X-COP unchanged). G11a stays FAILS;
rule 6 stays an input; the card is unchanged.

## Departures

The numbers agent's mutate outputs are named `shl1_num_MUTATE.*`: on this case-insensitive disk the frozen name
collided with the Lean twins' `shl1_mutate.out`, which was overwritten once and regenerated by the lead with
`build_shl1.sh` (identical to the copy saved before the overwrite). The other departures (the held core as a wall,
the kick profile, the field-residual floor, the crossing-time substep limiter, the energy quadrature) are listed in
`NUM_RESULT.md`; the Lean departures (form only) in `LEAN_RESULT.md`.

## Files

`SHL1.lean`, `mutate/`, `build_shl1.sh`, `shl1_axioms.out`, `shl1_mutate.out`, `LEAN_RESULT.md`; `shl1.py`, `shl1.out`,
`shl1.json`, `shl1_num_MUTATE.out`, `shl1_num_MUTATE.json`, `run_shl1.txt`, `TRACE.md`, `NUM_RESULT.md`; `shl1_a1.py`,
`shl1_a1.out`, `shl1_a1.json`.
