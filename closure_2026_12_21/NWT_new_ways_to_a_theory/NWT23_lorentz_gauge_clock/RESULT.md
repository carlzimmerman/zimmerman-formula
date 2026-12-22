# NWT23 RESULT

**FAILS AT step 6, the leftover falls into galaxies (canonical). FAILS AT step 6, the same (alt).**
What geometry gives for free all the same: the clock, general relativity, and a cold component. By the frozen table's own three conditions
(energy as a^-3, sound speed small, a statement on the amount: FREE START) the cold part is supplied; galaxies then reject it in the form
supplied. The law is not supplied: with this clock it cannot even be written.

Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Criteria `CANDIDATES.md`
(b1e74a170f, alone first); departures `DEPARTURES.md`. No blind review.

## In plain words

In this theory nobody assumes that space and time exist. There is one field that points somewhere, and a rule for comparing its direction from
place to place. Where the field is switched on, its length works as a clock and its changes work as rulers, and Einstein's gravity comes out.
Something is left over: a constant that the equations allow but do not fix, and it weighs exactly like cold matter that nobody put in. That is
a real gift, since the framework has had to put its clock and its cold component in by hand. The gift has a price. This clock always runs at
the same rate and always falls freely, so nothing about it can feel how strong a galaxy's pull is, and the galaxy law cannot hang on it. And
because the leftover falls like any cold matter, it gathers in galaxies, where the framework's measurements leave little room for it.

## The steps

| step | outcome | basis |
|---|---|---|
| Record check | theory not graded here before; four neighbouring results reused | CANDIDATES.md 0 |
| 1 the leftover | dust: 3 H^2 = 2 (m + M)/a^3, pressure 0. It adds to ordinary dust m with the same sign. M itself may be positive or negative: a positive amount is a choice | derived here for the flat cosmology from the polynomial action, with no metric put in; the general case READ (1807.01100 eq 4; 2306.00963 eqs 24 to 27) |
| 2 same as form B's charge? | the infinitely stiff limit of it, not the same object | below |
| 3 the law | EXCLUDED for this action; one rescue failed | Lean; below |
| 4 the amount | FREE START | M is a constant of integration |
| 5 health | passes at linear order with one hand of the curvature only (g_- = 0): waves at c, two wave states plus one dust state, positive energy if M > 0. Open: stream crossing | wave speed and sound speed READ (2507.00968 eqs 77, 105) |
| 6 galaxies | FAILS, both footings | shells here (reading L); DCS1 and RVL1 READ |

**Step 2.** Form B's clock has K(Q) = mu_K^2 (Q - 1)^2. At fixed charge its rate Q goes to 1 and its sound speed to 0 as mu_K grows, and its energy
becomes the charge: that limit is the geometric leftover. At finite mu_K they differ. At the record's lower limit from the first
minutes of the universe (8.89e6 per Mpc) form B has sound speed 0.18 km/s at z = 1100 and is stiff, not dust, at z = 4e8; the leftover is dust
at every time and has no such limit to meet. The record had the limit already (X-D2); what is new is an origin for it.

**Step 3.** The metric is made from the clock field, so the clock's rate is Q = 1 and its acceleration is 0 as identities, not as equations of
motion (Lean `clock_rate_one`, `clock_falls_freely`). So:
- K(Q) is a constant: the stiffness is not fixed, it is absent.
- J(Y), the coupling to the lapse's gradient that carries the law, is a constant too. No function of rate and acceleration gives
  g^2/(a0 + g) = g_N (`no_clock_function_gives_law`), on either footing. The action contains no acceleration scale.
- Rescue: a function of the clock's reading in front of the curvature. It would need the strength of gravity to drift by at least 7.4e-9 per
  year (canonical) or 8.2e-9 (alt), about 7e4 times what is allowed, with the wrong dependence on radius (estimate).
- Not covered: functions of curvature or torsion scalars built with the inverse metric. Those are free functions put in by hand.

**Step 5, rescue 2.** The other hand of the curvature gives the cold part pressure-like terms, but waves then travel at gamma c, with beta/alpha =
1 - gamma^2. GW170817 leaves |beta/alpha| below 6e-15, far too little to matter, and static solutions exist only at beta = 0 (READ).

**Step 6.** Extra mass inside 30 kpc of a 6e10 Msun galaxy, as a share of the baryons, at four angular momenta (0, 0.3, 0.5, 0.7 of circular):

| reading | canonical | alt |
|---|---|---|
| L, the law added by hand on the baryons | 6.10, 4.35, 2.82, 1.73 (limit 0.33) | 6.05, 4.52, 2.96, 1.81 (limit 0.19) |
| T, the theory alone, no law | 1.22, 1.17, 0.86, 0.81; its fail is the record's: cold halos with Newtonian gravity on SPARC 0.1535 against 0.0660 | the same |

DCS1 (READ) had excluded any cold dust coupled only to the metric, both footings (galaxies, groups, clusters, galaxy lensing). It applies here.
Nothing in the action can hold the leftover out: it couples to the metric only and has no pressure.

## Attack on this word

- The shell numbers depend on history. If the galaxy appears only at z = 6 or 2 in a perfectly smooth sea and every shell gets the largest
  angular momentum, reading L gives 0.057 / 0.004 (canonical) and 0.055 / 0.005 (alt), under the limits. A smooth sea is not what the theory
  gives, since the leftover clumps from the start like standard cold matter. With its own clump the same rows give 0.193 / 0.703 and 0.193 / 0.728:
  the most lenient corner passes on the canonical footing at z = 6 and sits just over the line on alt. The fail therefore rests on DCS1 and RVL1 as much as here.
- The field is smooth and single-valued, so its equations stop where streams cross (0.14 Gyr in the shells). What follows is not defined by the
  theory. The shells let streams pass through each other. If instead they vanished after one pass, the share would be 0.000 in reading L;
  but the leftover's charge is conserved, so nothing in the theory removes them. A completion beyond crossing is the missing calculation.
- With the inverse metric allowed, a second function could hold the law; that is form B with its choices put back.

## Controls

`nwt23.py` (run 3, all controls ok, exit 0); two earlier faulty runs kept (D1). MUTATE (the galaxy's pull on the leftover off): `nwt23_MUTATE.out`,
exit 1, word changed on both footings. Lean: `NWT23.lean` 8 theorems, exit 0, standard axioms on the six printed; the twin `NWT23_MUTATE.lean` fails 5 of 5.

## Supplied, chosen, not done

- **Supplied free:** the clock, the metric, general relativity, a cold component with zero pressure and zero sound speed, no stiffness to choose.
- **Still a choice:** the amount (5.41 stays FITTED) and its sign, dark energy, a0, the law, any rule that keeps the cold part out of galaxies.
- **Not done:** the theory past stream crossing; post-Newtonian numbers; a quantum strong-coupling scale; functions of torsion or curvature.

Sources: arXiv:1807.01100, arXiv:2306.00963, arXiv:2507.00968 v2.
