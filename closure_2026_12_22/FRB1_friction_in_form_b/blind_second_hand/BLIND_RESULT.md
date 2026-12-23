# FRB1 blind second hand, stage 1: the extra pull does not follow a moving star cluster

2026-12-22. Plan: `PLAN.md` (e2e9f7d42d), alone and first. Programs 6f06e053b4. Written before FRB1's result, departures, programs or outputs were opened. **Not fully blind:** the lane's criteria and the order for this work told me the author's hand estimate and the headline "-0.1 to 0".
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle.

## In plain words

In form B's action the charge that makes the extra pull swings back slowly in a faint galaxy: one swing takes 1.4 to 3.2 times as long as one orbit of a cluster. So the charge cannot keep up. **Its in-step answer at the cluster is -0.03 to -0.10 of what the static law assumes** (1 = the law holds, 0 = no answer). The static law does not hold for the moving cluster.
What the charge does instead depends on the orbit. On a circle it is shaken but takes almost nothing after the first orbit. On an elongated orbit it makes a wake and brakes the cluster **1.7 to 4 times as hard** as an ordinary cold halo with random speeds.

## (a) Equations

q = 4 pi G times the change of charge, u = change of pull potential minus change of clock potential:
q = div(K grad xi), K along the pull 1/(1+x)^2, across it 1/(1+x), x = g/a0;
lap dphi = q + 4 pi G rho_cluster; q_tt = 4 pi G div(rho_e grad(dphi - xi)).
For one plane wave q = q_static / (1 - w^2/w0^2), **w0^2 = 4 pi G rho_e x (across) to 4 pi G rho_e x(2+x) (along the pull)**. In a faint galaxy this is close to the swing rate of the stars' own gravity, not of the halo's: that is why it is slow.

## (b) Swing rate of the charge over orbit rate, across / along the pull

| galaxy | r/Re | V km/s | x | canonical | alt |
|---|---|---|---|---|---|
| A 1.2e8, 1.9 kpc | 0.5 | 17.8 | 0.116 | 0.49 / 0.71 | 0.47 / 0.67 |
| | 1 | 26.8 | 0.131 | 0.48 / 0.70 | 0.46 / 0.67 |
| | 2 | 34.2 | 0.107 | 0.37 / 0.54 | 0.35 / 0.51 |
| C 1e7, 0.7 kpc | 0.5 | 10.2 | 0.104 | 0.45 / 0.65 | 0.43 / 0.62 |
| | 1 | 14.5 | 0.105 | 0.42 / 0.61 | 0.40 / 0.58 |
| | 2 | 18.0 | 0.080 | 0.32 / 0.47 | 0.31 / 0.44 |

(V and x are canonical.) The plan expected 0.2 to 0.6; the values along the pull go a little higher.

## (c) In-step answer over static answer, circular orbit, whole galaxy

| galaxy | r/Re | canonical: all, L = 16 | L = 4 | l = 1 alone | l = 2, m = 2 | alt: all, L = 16 |
|---|---|---|---|---|---|---|
| A | 0.5 | -0.096 | -0.24 | -0.53 | -0.09 | -0.084 |
| | 1 | -0.091 | -0.21 | -0.44 | -0.09 | -0.080 |
| | 2 | -0.048 | -0.12 | -0.23 | -0.05 | -0.043 |
| C | 0.5 | -0.076 | -0.18 | -0.40 | -0.08 | -0.067 |
| | 1 | -0.064 | -0.15 | -0.31 | -0.06 | -0.057 |
| | 2 | -0.035 | -0.08 | -0.17 | -0.04 | -0.032 |

- **The number depends on what is counted.** Near the cluster (many waves) it goes to 0. In the widest wave, l = 1, it is -0.15 to -0.5: clearly out of step. By the plan's words: no answer in step for the sum, out of step for l = 1.
- One wave of length r at one place: -0.12 to -0.31 across the pull, -0.28 to -1.0 along it (canonical).
- Straight line at one point, principal value: 0.000 to +0.007.
- The even ring part (m = 0, about 5 per cent of the static answer) has zero frequency and settles to the law after some swings, but it is the same all round the orbit and pulls the cluster neither forward nor back.
- mu_K 3.5 per Mpc instead of 0 changes nothing. For the denser galaxy B (1e8, 1.2 kpc): -0.20, -0.16, -0.07 and l = 1 down to -1.2 (canonical).

## (d) Friction from the charge over friction from a cold halo with random speeds

Same density, same inner cut. Straight line at the local density: 4 pi G^2 M^2 rho ln(Lambda)/V^2, the halo has the usual speed factor (0.11 to 0.46).

| galaxy | r/Re | straight line | circle, orbits 1 to 10 | circle, 2 to 10 | elongated 3 to 1, orbits 1 to 10 |
|---|---|---|---|---|---|
| A canonical | 0.5 | 9.3 | 0.39 | -0.27 | 4.0 |
| | 1 | 3.7 | 0.17 | -0.08 | 2.6 |
| | 2 | 2.2 | 0.14 | 0.03 | 2.1 |
| C canonical | 0.5 | 7.3 | 0.26 | -0.13 | 3.8 |
| | 1 | 3.5 | 0.14 | -0.03 | 2.2 |
| | 2 | 2.3 | 0.15 | 0.03 | 1.8 |
| A alt | 0.5 / 1 / 2 | 9.3 / 3.7 / 2.2 | 0.41 / 0.16 / 0.13 | -0.13 / -0.05 / 0.02 | 3.8 / 2.6 / 1.9 |
| C alt | 0.5 / 1 / 2 | 7.2 / 3.5 / 2.3 | 0.27 / 0.14 / 0.15 | -0.07 / -0.01 / 0.01 | 3.6 / 2.2 / 1.7 |

Friction time for 1e6 Msun in A at 1 Re: cold halo 7.9 Gyr; charge 47 Gyr on a circle, 2.7 Gyr on the elongated orbit (canonical, charge's part only, no stars).
Minus means the charge gives back what it took on the first orbit.

**Reading.** Not the law. On elongated or straight paths: a wake of its own, as matter at rest would make it, stronger than a halo with random speeds. On a perfect circle: almost none.

## Known answers

| check | result |
|---|---|
| S1 static limit = the law | plane waves exact (sympy); shells 1e-12 |
| S2 stars moved, charge moves along | 0.0003 |
| S3 no push from the clock: free cold matter under Newton | uniform ball: inside -1.0000 (exact -1), surface wave -0.3333, -0.4000, -0.4444 (exact -l/(2l+1)); stiff clock 1e9 per Mpc gives the same to 1e-6 |
| S4 cold matter at rest, straight line | exact by sympy; shells 0.90 of ln 2 per doubling (line 0.15) |
| S5 half the shells and steps | elongated 1 to 4 per cent; **circle 3 to 10 per cent, over the plan's 5** (small numbers that nearly cancel) |
| second version of the stepping program | same to all printed digits |
| planted error (K along = K across) | S1 25 per cent off, S2 29 per cent off: caught, exit 1 |

## Departures from the plan

1. The plan called the clock switched off "K = 0". That is wrong: K = 0 leaves no charge. The clock's push is off when Xi is held at zero, which is the stiff limit mu_K to infinity. S3 tests that.
2. S3's surface wave first missed by up to 7 per cent because a ball's edge sits half a shell off; two grids are now extrapolated. The programs for (c) and (d) have no such edge.
3. In the plan the table was for two galaxies; galaxy B of the lane's criteria was added.

## Limits

- First order in the cluster's mass. Charge that starts nearer than about sqrt(2 G M r)/V is thrown across the cluster's path within one crossing: 0.15 kpc for 1e6 Msun in A, 0.17 kpc (a quarter of the radius) in C. There flows cross and one single-valued clock has no solution; the numbers for 1e6 in C are rough.
- The stars are held; their own wake is not in these numbers.
- The cold halo is a formula, not a simulation.
- A sinking cluster is never on an exact circle and meets fresh charge, so the circle row is a lower end, not a forecast.
- mu_K is small here. At the adopted 1e9 per Mpc the charge is free cold matter and nothing in the action holds the halo up.
