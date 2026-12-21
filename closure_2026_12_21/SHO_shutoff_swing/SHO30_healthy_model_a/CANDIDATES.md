# SHO30 CANDIDATES, round 1. Written before any number of this lane

Information only. No kappa is computed (0 trials to add to 344). Footings never pooled. Gate texts are those of `../SHO16_review_gates/CLAUSES.md`, unchanged.

## Read first, and what it already gives

- SHO25: model A (static), the lambda term, both quoted bounds. SFR1: the filtered lift is unstable without that term. C5_health: with the clock's own
  K(Q) charge every lambda > 0 has growing long waves.
- **DCS1 (closure_2026_12_10) has already graded the data side of "law + separate cold dust coupled to the metric":** G10a, G11a and G13a fail on both
  footings when the law also acts on the dust. The static law in galaxies is the same as model A's, so this lane carries those rows and does not hope for others.
- FMC2 / FCL1 (closure_2026_12_05): a clock without a charge falls freely on the linear web and the law never switches on. That was without a lambda term.
- WV1 and the wave-clock lanes: a wave carrier has a mass gap between "stays out of galaxies" and "grows structure".
- CFG124 / CFG152: mimetic dust with gamma (box phi)^2 is a ghost for every sign that is not a gradient instability.

## The common part (written before numbers)

    S = (1/16 pi G) Int sqrt(-g) { R - 2 Lambda - lambda K^2 + 2 |A - D chi|^2 + 2 W_Q(|D F chi|) } + S_matter[g] + S_cold[g, new field]
    A = acceleration of the clock's slices, K = trace of their bending, D = derivative along the slices
    W_Q(s) = a0^2 Q(s^2/a0^2) - s^2, Q' = nu (SFR1's convention; SHO25 writes nu - 1 for the difference),  F = exp( (1/2) D_i l^2(X) D^i ),  X = |D C chi|/a0,  C = exp( (1/2) L_c^2 D^2 )
    l^2(X) = l_lo^2 + (l_hi^2 - l_lo^2) exp( -(X/X_c)^2 )

The clock has NO K(Q) term and no cosmic charge. The cold field sees only the metric. So does matter.

## Carriers

| id | action of the cold component | field component, not a particle? | degrees of freedom | sound speed | known trouble | new numbers |
|---|---|---|---|---|---|---|
| S1 | constrained scalar: -(rho/2)(g^mn d_m theta d_n theta + 1), rho a multiplier (mimetic type, irrotational dust) | yes, one scalar and its multiplier | 1 | 0 | streams cross (caustics); energy sign is the sign of rho, set by initial data | the amount |
| S2 | second shift-symmetric scalar, P(X) = (M^4/2)(sqrt(2X) - 1)^2 near its minimum | yes | 1 | (Q-1)/Q, small | stiff early phase; caustics; zero sound speed at the minimum | amount, stiffness |
| S3 | massive scalar that oscillates, -(1/2)(d phi)^2 - m^2 phi^2 / 2 | a field; its quanta have a mass, so the naming rule needs a ruling | 1 (2 if complex) | k/(2 m a) | wave pressure on small scales; no caustics | amount, mass |
| S4 | perfect fluid with velocity potentials (Schutz-Brown), pressure 0 | a fluid; no field equation past the first crossing | 1 + frozen vorticity | 0 | caustics; vorticity has no restoring force | amount |
| S5 | S1 plus (gamma/2)(box theta)^2, to give it a sound speed | yes | 1 | gt/(2 - 3 gt) | ghost or gradient instability (CFG152) | amount, gamma |
| S0 (control) | the clock's own K(Q) charge, as form B | yes | 0 new | - | the case SHO25 found unstable; must come out unstable | amount, stiffness |

## Tests and expectations

1. Short waves: omega^2 = lambda(2 - alpha)k^2/(alpha(2 + 3 lambda)) again from the action. Expect SHO25's formula.
2. Expanding background: full quadratic action for (curvature, cold potential) with lapse and shift eliminated. Expect no ghost for lambda > 0, 0 < alpha < 2;
   the cold component grows at the ordinary rate with G raised by the law's factor 1 + W; the clock mode has positive squared speed at all k.
3. Static external field, cold component at rest and streaming at speed v. Expect trouble if v exceeds the clock's sound speed.
4. Static energy: SHO25 uses the factor 8 from Hardy's inequality. The sharp constant for a gradient field may be better.
5. Moving bodies: SHO25 gives the change of alpha, not of the extra pull. For W > 1 these differ.
6. The lambda term lets the clock relax to rest. That could switch the law on in the linear web. Expect trouble in growth (G14).
7. S0 must fail at long waves, S5 must fail as a ghost.
