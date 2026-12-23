**VERDICT: objection (1) is right, and the system I submitted fails P1.** My earlier runs left out the G force. I called that force a harmless barrier, and that was wrong.

**(1) The edge, run with the push**

Units are a = 1, lump b = 1, as before. I applied the exact inward push per area, (1/K)[X'^2/(1+X'/a) - Phi], which is about g^2/2K. It acts on the outermost 2 per cent of h. I used c = 0.3, 1000 shells, S = 1 and p = 1. The table shows M_h(r)/target, averaged over the last quarter of each run.

| start | push | r=1 | 1.5 | 2 | 2.5 | 3 | 4 | 5 | 98% radius |
|---|---|---|---|---|---|---|---|---|---|
| P1 state | no | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 5.79 |
| P1 state | yes | 1.04 | 1.16 | 1.50 | 2.41 | 2.15 | 1.54 | 1.20 | 2.51 |
| uniform ball, radius 10 | yes | 1.04 | 1.16 | 1.51 | 2.42 | 2.15 | 1.54 | 1.20 | 2.51 |

- The rim is driven from 5.9 to about 2.5, and both starts reach the same wrong state.
- Spreading the push over 6 per cent of h gives the same result, with the 98 per cent radius at 2.35.
- P1 survives only inside r of about 1.

**(2) Dropping the push**

- **Round, isolated lumps.** The missing push sums to zero over a closed round surface. Its work depends only on the edge radius, so it can be absorbed into a changed energy. Two unequal lumps far apart therefore still fall correctly.
- **Touching or overlapping lumps.** The missing force is the integral of (edge pressure) dS over the joint edge.
 - It vanishes only if the pressure is uniform. At first contact it nearly is, because g = 0.185a at every P1 edge.
 - During overlap each lump changes the other's edge field by order one. Nothing then makes the sum vanish for unequal lumps, so the pair can push itself along.
 - As a scale, pressure times cross-section is g^2 r_t^2/8 = 0.15 a M_b. The mutual pull of two equal lumps at contact is 0.30 a M_b. This is a bound on size, not a computed net force.
 - Energy has no conserved total there either.
- So dropping the push breaks P6, and I do not propose it.

**Repair: remove G and keep m constant everywhere**

- Equation (2) becomes div[grad X/(1+|grad X|/a)] - m^2 X = K S h, and the G' term in (3) disappears. h0 disappears too. The constants are still v, m, c.
- There is no edge force, and momentum balances exactly.
- I had rejected constant m because it spoils P4 below the length 1/m. The gate S already cures that: S = 0 early makes X = 0 at every wavelength.

The cost is a compromise between P1 and P2. For P1, I solved the cold balance grad X = grad f with the mass term included. The outside field was matched approximately to a screened exponential.

| m (1/length) | edge radius | M_h/target at r = 1, 2, 3, 4, 5 |
|---|---|---|
| 0 | 5.90 | 0.99 1.00 1.00 1.00 1.00 |
| 0.02 | 5.78 | 0.99 1.00 1.00 1.01 1.02 |
| 0.05 | 5.36 | 1.00 1.02 1.04 1.06 1.10 |
| 0.1 | 4.66 | 1.02 1.07 1.14 1.23 (r = 5 is outside) |

These are static solutions. I have not run the approach to rest for this version.

For P2, treating the lumps as points, the acceleration divided by (total)/D^2 is 1 - (5.4/6.4)^2 (1+mD) exp(-mD):

| mD | 2.0 | 2.5 | 2.6 | 3 | 4 |
|---|---|---|---|---|---|
| ratio | 0.71 | 0.80 | 0.81 | 0.86 | 0.93 |

- P2 therefore needs D > about 2.6/m.
- Keeping P1 within 10 per cent for the largest lump needs m r_t below about 0.27. Together these require D > about 10 times the edge radius of the largest lump.
- Nearer than that, P2 fails, and the ratio falls towards 0.29.
- If "far apart" must include a few edge radii, the repaired system fails P2. This is the cut-off your page already mentions. The only new part is that S makes it compatible with P4.

**(3) The starting store e = N v^2 h**

I cannot derive it. It is an initial condition, put in because switching S on costs energy up to v^2 h.
- P4 survives only because I decreed that e has no pressure and no pull. "Cold" then describes the motion of h, not its energy content.
- Nothing in equations (1) to (4) produces e.
- Taking the energy from the motion instead was my one-action version, and that was ill-posed.
- So P6 is met only in bookkeeping. I count it as not honestly met.

**WHAT I WOULD GIVE UP: P6**

The best system I have is then (1) to (4) with G removed and m constant. Its standing is:
- P1: within 10 per cent if m r_t < 0.27, static balance only.
- P2: only for D > 2.6/m.
- P3: supported by test parcels, and dependent on the gate staying open.
- P4: exact while S = 0.
- P5: met.
- P6: momentum balances, but the energy for switching S is unexplained.
- P7: argued only.

I have not proved that P1 to P6 are jointly impossible.

RECOGNISED: yes, as before (galaxy dynamics, dark component mimicking a MOND-type law).
