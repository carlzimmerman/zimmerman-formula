# Blind check: two galaxies with clock charge

Scripts, all in this folder: core.py, m1b.py (method 1), m2.py and m2run.py (method 2), r0.py, n1.py, cross.py, sens.py, sens2.py.

## Task 1. The force

phi_2 = -G M2/r and Xi_2 = -G Q2 e^{-mu r}/r outside galaxy 2. Ordinary matter feels -grad phi, charge feels grad(Xi - phi), so by symmetry

F(d) = -(G/d^2) [ M1 M2 - Q1 Q2 (1 + mu d) e^{-mu d} ]   (minus = attraction)

- Potential energy: -G M1 M2/d + G Q1 Q2 e^{-mu d}/d. It is unchanged when 1 and 2 are swapped and depends on d alone, so action = reaction. Light alone attracts; clock charges repel each other.
- Light sees only M1 + M2.
- Relative acceleration: -G (M1+M2)/d^2 [ 1 - K (1+mu d) e^{-mu d} ], K = Q1 Q2/(M1 M2).
- mu = 0, equal Q/b = m: -G (b1+b2)/d^2 * (1+2m)/(1+m). Always below 2 G (b1+b2)/d^2 (reached as m -> infinity). Light would say (1+m) times G(b1+b2)/d^2.

K = 0.79719 (A), 0.93812 (B). M1+M2 = 1.68e12 (A), 5.78e12 (B) Msun.

## Task 2. Numbers

z = 0.5: lookback 5.2095 Gyr, t_on = 8.5905 Gyr. (These constants give an age of 13.793 Gyr, not 13.80; harmless.)

(i) radial speed today (km/s), 770 kpc, v_t = 82.4, no second closest approach since time 0. (ii) lambda, smallest root. (iii) R_0 (kpc).

| set | mu, z_on | (i) v_r | (ii) lambda | (iii) R_0 |
|---|---|---|---|---|
| A | no clock | +21.23 | 3.4615 | 950.3 |
| A | 0, always | no solution | 17.068 | 480.1 |
| A | 0, 0.5 | no solution | 9.563 | 718.7 (*) |
| A | 0.95, 0.5 | no solution | 6.703 | 772.1 |
| A | 3.5, 0.5 | +34.60 | 3.8666 | 919.6 |
| A | 2, always | no solution | 5.542 | 713.2 |
| B | no clock | -108.52 | 1.0061 | 1434.7 |
| B | 0, always | no solution | 16.258 | 544.8 |
| B | 0, 0.5 | none; +4.77 (**) | 4.434 | 1035.8 (*) |
| B | 0.95, 0.5 | -21.95 | 2.3641 | 1202.6 |
| B | 3.5, 0.5 | -91.69 | 1.1475 | 1422.2 |
| B | 2, always | -25.99 | 1.7973 | 1212.7 |

(*) The net force there points OUT today: the galaxy fell in, was stopped, and is about to be pushed out again. Not an ordinary turnaround.
(**) First closest approach at time 0, farthest 894 kpc at 7.0 Gyr, stopped at 769 kpc at 13.26 Gyr, now moving out again.

Other orbits with a second closest approach (not the natural branch), (i): B 0/0.5: +186.9; B 0.95/0.5: +79.3, +179.7; B 3.5/0.5: +5.8, +130.4. Next lambda root (one full extra orbit): 7.28, 35.90, 18.96, 12.77, 7.30, 13.50 (A); 2.12, 34.20, 10.90, 4.75, 2.16, 4.65 (B), in table order.

Methods: (1) step-by-step solver (DOP853) back from today, or forward from r = 0 for R_0; (2) integrals of energy conservation, no solver. Every number in the main table except the (**) one was done both ways: agreement to all digits shown. (**) was run backward and forward with a second solver (LSODA). The orbits in the last paragraph were not done by integrals.

Same with v_t = 0 and v_t = 57, (i), km/s:

| mu, z_on | A, 0 | A, 57 | B, 0 | B, 57 |
|---|---|---|---|---|
| no clock | -30.1 | -4.2 | -130.5 | -120.4 |
| 0, always | +29.4 | none | +28.3 | none |
| 0, 0.5 | +2.9 | +39.1 | -33.9 | -17.2 |
| 0.95, 0.5 | -3.1 | +31.7 | -56.5 | -41.3 |
| 3.5, 0.5 | -22.9 | +6.0 | -116.1 | -105.0 |
| 2, always | +2.7 | +23.8 | -67.8 | -47.9 |

## Task 3. What could break it, worst first

a0 = 1.2e-10 m/s^2 was ASSUMED here (not given). Task 2 does not use a0.

1. **Stars and charge need not move as one body.** Galaxy 2's clock field pushes galaxy 1's charge off its stars with G Q2/d^2. The stars hold charge only inside about d sqrt(b1/Q2), that is Q/b up to d/sqrt(G Q2/a0) (good to a factor of order one).

| lump | holds Q/b up to | set-up needs |
|---|---|---|
| A at 770 kpc, bodies 1 / 2 | 22.6 / 32.0 | 8.3 / 8.3 |
| B at 770 kpc, bodies 1 / 2 | 11.6 / 16.8 | 30.0 / 31.7 |
| light galaxy at 1000 kpc, A / B | 24.0 / 12.4 | 40 |

Settled edges: 74 + 104 kpc (A), 255 + 380 = 634 kpc (B) against d = 770. "Small radius" is false for B. A light galaxy with NO charge has R_0 of the no-clock row (950 / 1435); with m = 12, R_0 (0, always) is 532 (A), 678 (B).

2. **Charge outside the galaxies.** At mu = 0 it pulls the stars but not other charge. Smooth ball of radius d holding a fraction f of all charge:

| f | net pull / locked pull, A | B | lambda (0, 0.5), A | B |
|---|---|---|---|---|
| 0 | 1 | 1 | 9.56 | 4.43 |
| 0.5 | 1.38 | 1.46 | 8.04 | 3.93 |
| 0.9 | 2.93 | 4.35 | 5.02 | 2.39 |
| 1 | 4.93 | 16.3 | - | - |

3. **Settling after the switch.** Once the clock is on, charge no longer holds itself; only b does. Charge moving at 175 to 210 km/s beyond about 17 to 24 kpc is then unbound, so a halo that was hot before the switch flies apart instead of settling. This feeds items 1 and 2. If the clock term itself starts 1 / 2 / 3 Gyr later, lambda (0, 0.5) = 8.33 / 7.08 / 5.86 (A), 3.45 / 2.64 / 1.98 (B).

4. **Constant L with closest approach at time 0.** With v_t = 82.4 the distance at time 0 is 482 kpc (A, no clock), 517 (A, 3.5/0.5), about 89 (B, switched or no clock), 379 (B, 2 always). For A that is no start from together. v_t = 0 gives a solution in all 12 cases, and lambda falls by about a fifth:

| mu, z_on | A: v_t 82.4 -> 0 | B |
|---|---|---|
| no clock | 3.46 -> 2.82 | 1.006 -> 0.818 |
| 0, always | 17.1 -> 13.9 | 16.3 -> 13.2 |
| 0, 0.5 | 9.56 -> 7.81 | 4.43 -> 3.57 |

5. **Q1 Q2 with full charges: right, but near-cancellation magnifies small errors.** At mu = 0 the flux law fixes the outside field by the full charge whatever c does inside. An upper and a lower bound on the energy of two rigid settled balls give a repulsion above G Q1 Q2/d^2 by 0.7% (A) and 2.3% (B) at 770 kpc, 4.7% (A) at 300. For B the net pull (1 - K = 0.062) then falls by about 35%: lambda 16.3 -> 25.0 (0, always), 4.43 -> 4.93 (0, 0.5).

6. **Extended bodies early on: small.** Softening 100 / 200 kpc raises lambda by about 2% / 5 to 8%.

7. **Data inputs.** d = 750: lambda down 4 to 5%. v_r = -125: up 13 to 18%.

## Not checked

Whether the theory is stable (a scalar that makes like charges repel usually has negative energy); real responses of the clouds (balls were kept rigid); growth of b and Q with time; third bodies; the cosmic mean charge; the outside charge of a large cloud at mu > 0 (a shell at 380 kpc with mu = 3.5 acts as 1.3 times its charge); footing or value of a0. The scan for orbits with a second closest approach was coarse and could miss some. Nothing outside this folder was opened.
