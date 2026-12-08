# SFR1 addendum A5 RESULT: advective gain of form B's bounded lobe mode

**Word: GAIN > 10 E-FOLDS IN slow dwarf, 0.1 a0 (alt).** It reads 12.0 e-folds at 50 km/s, near the line and under the
upper-bound chord. Every other occupied case on both footings stays at or below 7.7 e-folds at the slow end of its
band. Most cases are O(1): cluster members get 0.2-0.6 e-folds; satellites at 1 a0 get 0.2-0.9.

Standing terms:
- Information only. No word of form B changes; this is a pointer for G8.
- Criteria: local a888d5061d, committed alone. No new fetch.
- kappa = 1/2, 5.41, L* and ell FITTED.

## Group velocity (`sfr1_a5.out`, sympy)

Inside the lobe the stiffness is off (G = 0), and H2N1's root becomes:

    Omega^2 = rho_tau (k^2 / chi - K),  chi = k^2 (k^.M^-1.k^)/K + mu^2/K.

- **KV:** at mu = 0, d Omega^2/dk = 0 exactly. Omega depends only on the direction of k.
- **Angular term:** (1/k) dOmega^2/da is proportional to (M1 - M2)/k, so the group velocity is v_g ~ Gamma/k.
- **mu correction:** dOmega^2/dk = 2 K M1^2 M2^2 mu^2 rho / (k^3 (...)^2), which is O(mu^2/k^3).

So a packet with k R >> 1 moves much less than R per growth time, and argument (1) holds. The control KP shows why it
matters: with the stiffness on (G > 0), (d Omega^2/dk)/k tends to 2 G rho. That is the k^2 term that would make the mode
propagate, and it is absent in the lobe.

## The khronon's frame (from the record)

- The khronon's background is cosmic time (H2N1 B2).
- Every static weak-field solution on record takes xi-dot = 0 for a body at rest in that frame (B3-B5, GMA1, TWA1).
- No khronon solution co-moving with a galaxy is on record.

So v is the galaxy's speed relative to the cosmic frame. The bands are used as given, and the record holds no per-case
speed. Arguments (2) and (3) are consistent with this, not proven by it.

## Gains

e = Gamma L / v, with L = 2 R_t, the longest chord and an upper bound:

| case | canonical, slow / fast end | alt, slow / fast end |
|---|---|---|
| cluster member (500-1500 km/s) | 0.56 / 0.19 | 0.58 / 0.19 |
| satellite of a 1e12 host, 0.1 a0 (100-400) | 3.9 / 1.0 | 6.0 / 1.5 |
| satellite of a 1e12 host, 1 a0 | 0.88 / 0.22 | 0.92 / 0.23 |
| field galaxy, 0.1 a0, dust bound | no band | no band |
| field galaxy, 0.1 a0, rho_d = 0 worst case (300-600) | 6.9 / 3.4 | 7.2 / 3.6 |
| slow dwarf, 0.1 a0 (50-100) | 7.7 / 3.9 | **12.0** / 6.0 |
| slow dwarf, 1 a0 | 1.8 / 0.9 | 1.9 / 0.9 |

**The canonical / alt difference for the slow dwarf at 0.1 a0 is an edge effect.** The dwarf's lobe point sits at
25.6 kpc, just outside the assumed R_3 of 25.4 kpc. On canonical the dust bound applies there and cuts rho_tau; on alt
(23.3 kpc) it does not. The single case over the line therefore hangs on the assumed R_3 scaling.

## Controls

| control | result |
|---|---|
| KV | PASS |
| KP (planted G > 0) | PASS |
| MUTATE (v / 10) | the word changes: eight cases exceed 10 e-folds |
| Lean | `SFR1_A5.lean` exit 0 (certifies that only the alt slow dwarf at 0.1 a0 exceeds 10); the mutant (one gain raised) exits 1 |

## Limits

- Gamma comes from A4, with its assumptions: linear lobe, form B's AQUAL charge equal to the QUMOND form up to O(1),
  R_3 scaling, the dust bound, M_L = 1/mu^2.
- L is the longest chord. A typical chord is about half of it, which would halve every gain and put all cases under 10.
- The khronon's frame is inferred: no solution of a moving body is on record.
- Linear growth only; no saturation.
