# HOD2B: a second, blind program for calm charge that keeps its shape

2026-12-25. Written from BRIEF.md and the earlier blind program FDS1B only. The first jelly program, its runs and its results were not opened. Numbers and checks only; whether the two programs agree is for whoever holds both. kappa = 1/2 and 5.41 FITTED. Canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) are kept apart.

## The four runs: last 1 billion years (12.79 to 13.79)

60,000 bits, step 0.0005 billion years, shape grid 0.6 x 0.4 kpc, alpha 1.

| run | share s | strength a | s with a = 1 | chi-square | V 8.122 / 20 / 50 km/s |
|---|---|---|---|---|---|
| canonical, growth 1 | **0.949** | **0.996** | 0.943 | 0.6 | 201.7 / 185.8 / 174.5 |
| canonical, growth 0.5 | **0.708** | **1.016** | 0.727 | 6.4 | 202.5 / 185.7 / 172.7 |
| alt, growth 1 | **1.015** | **0.977** | 0.980 | 2.0 | 205.6 / 193.5 / 180.5 |
| alt, growth 0.5 | **0.665** | **1.019** | 0.687 | 4.0 | 208.3 / 191.0 / 180.9 |

Cold pulls, (km/s)^2/kpc: downward at 1.1 kpc up for R = 4.4, 4.9 ... 9.4 kpc, then inward in the plane at 8.122, 20, 50 kpc.

| run | 4.4 | 4.9 | 5.4 | 5.9 | 6.4 | 6.9 | 7.4 | 7.9 | 8.4 | 8.9 | 9.4 | 8.122 | 20 | 50 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| canonical, 1 | 1284.9 | 1165.1 | 1077.6 | 1017.9 | 918.1 | 906.6 | 805.5 | 770.5 | 689.7 | 650.8 | 633.5 | 1757.2 | 1086.1 | 507.7 |
| canonical, 0.5 | 1303.0 | 1105.1 | 1029.0 | 940.7 | 857.5 | 772.1 | 730.8 | 627.9 | 552.7 | 494.5 | 471.3 | 1796.8 | 1083.5 | 494.9 |
| flat reference, canonical | 1306.5 | 1215.1 | 1131.8 | 1054.6 | 982.5 | 914.8 | 851.4 | 792.2 | 737.1 | 685.9 | 638.6 | 1771.1 | 1085.1 | 502.7 |
| alt, 1 | 1512.1 | 1378.1 | 1283.4 | 1219.2 | 1148.2 | 1037.3 | 953.1 | 845.0 | 804.8 | 786.1 | 755.2 | 1953.5 | 1232.5 | 550.1 |
| alt, 0.5 | 1439.9 | 1260.0 | 1157.5 | 993.2 | 914.4 | 819.8 | 729.2 | 673.5 | 643.9 | 593.4 | 555.8 | 2094.0 | 1184.9 | 552.6 |
| flat reference, alt | 1517.8 | 1408.8 | 1309.7 | 1218.2 | 1132.8 | 1053.0 | 978.4 | 908.9 | 844.4 | 784.6 | 729.4 | 2033.0 | 1218.0 | 557.7 |

The share is settled early: canonical growth 0.5 reads 0.704 at 4 billion years and 0.708 at the end. The small scatter over the last billion years is therefore no measure of the error.

## How far the answer moves when the run is changed

| run | s | a | s with a = 1 |
|---|---|---|---|
| canonical, growth 1, as above | 0.949 | 0.996 | 0.943 |
| **20,000 bits, step 0.001, other random numbers** | **1.232** | **0.915** | 1.085 |
| 60,000 bits, step 0.001, shape grid 0.9 x 0.6 | 0.832 | 1.011 | 0.847 |
| 20,000 bits, step 0.001, volume shared among slow charge only | 0.913 | 0.993 | 0.903 |
| canonical, growth 0.5, as above, over 7 to 8 | 0.711 | 1.013 | 0.727 |
| other random numbers, over 7 to 8 | 0.662 | 1.034 | 0.702 |
| shape grid 0.9 x 0.6, over 7 to 8 | 0.649 | 1.011 | 0.661 |
| 120,000 bits, shape grid 0.45 x 0.3, over 7 to 8 | 0.680 | 1.010 | 0.692 |
| volume shared among slow charge only, over 7 to 8 | 0.622 | 1.060 | 0.689 |

Growth 0.5 moves by up to 0.09 in share and 0.05 in strength. Growth 1 moves by up to 0.28 in share and 0.08 in strength; the largest move is in a run with a third of the bits and twice the step. These moves are as large as, or larger than, the brief's lines (0.15 and 0.05), so agreement or disagreement on one run, above all on strength, may be chance. No such checks were run for alt.

## Known answers

| check | result | word |
|---|---|---|
| 1. alpha = 0, growing galaxy, slow bits still carried by the mean flow (20,000 bits, step 0.001) | s 1.015, a 0.993 | pass |
| 1. alpha = 0, charge set round at rest, then the disc grown (first version of the scheme) | s 1.000, a 1.000 | pass |
| 2. stress and turning of the push's direction against differences, 2,000 random shapes | worst relative error 5e-9 | pass |
| 2. work of all the forces against the change of the whole energy, four random motions of all bits | agree to 4e-8 | pass |
| 3. every touch sets afresh, set round at rest (20,000 bits) | s 0.978, a 1.004 | pass |
| 3. the same in the growing galaxy (20,000 bits, step 0.001) | s 1.001, a 1.005 | pass |
| 4. set round, disc grown over 2 billion years, no fresh setting, canonical (60,000 bits) | s 0.239, a 1.022 (asked 0.19, line 0.08) | pass, high by 0.05 |
| 4. the same, alt | s 0.222, a 1.025 (asked 0.18) | pass, high by 0.04 |
| 4. very stiff, alpha 30, canonical (20,000 bits, shape grid 0.9 x 0.6) | s 0.010, a 0.999 (asked 0.00) | pass |

**Known answer 4 failed at first**, with s 0.61 to 0.63 on a shape grid of 0.3 x 0.2 kpc and 20,000 bits. Two things were changed:

- The volume of a bit was mass over density at the bit, so gaps cost nothing and bits could save energy by bunching. Now the volumes of all bits add up to the volume of space. This alone did not cure it: s was 0.55 and rising at 1.5 to 2 billion years.
- The shape got its own, wider grid of 0.6 x 0.4 kpc. That cured it: 0.239 with 20,000 bits as well as with 60,000, and 0.219 at 0.9 x 0.6.

So the grid was chosen by known answer 4, before any of the four runs. On the fine grid with 60,000 bits s was 0.27 at 1.5 to 2 billion years, with stiff bits being set afresh, and the run was stopped there. Too few bits in a cell is the likely reason, but it was not proved that the fine-grid softening is only an error of the scheme.

## The scheme

[hod2b.c](hod2b.c) is FDS1B with the part "shape" added; [fit.py](fit.py) reads the pulls as before.

- **Carrying the shape.** Slow calm bits are material points. Their mean flow lives on the nodes of the shape grid (quadratic weights). Each slow bit moves with that flow and carries its own h, changed by the slope of the same flow. No bit can slide past the stiffness below the grid's spacing.
- **Forces.** All forces on slow bits, gravity and push included, go to the nodes and back with the same weights, so force and strain are exact partners. The forces from W, the direction n and the volume changing from place to place are included.
- **Shape is lost** above 30 km/s, and h = 1 is set when a bit slows below it. A touch above 30 km/s sets both afresh.
- **Steps.** The elastic part is stepped 1 to 6 times within each step. A bit too stiff even for that is set afresh and counted: 0, 14, 1 and 15 times in the four runs (canonical 1, 0.5, alt 1, 0.5), against 170,000 to 420,000 ordinary settings.

## What is unsure, or a choice of mine

1. The scatter above, first of all.
2. Where slow and fast charge share a place, the energy per volume is weighted by the slow share. The brief does not say. The other choice was tried twice (table).
3. A slow bit's own motion against the mean flow does not move it; meetings wear it down. The mean over all slow bits is 7 to 8 km/s at the end, mostly far out, but about 1 to 2 km/s near 8 kpc.
4. Beyond 300 kpc charge has no shape.
5. Neighbouring pulls at 1.1 kpc up are uneven by several per cent: the set shape freezes in the chance places of the bits. Growth 0.5 is also not well described by the two shapes: its pull falls faster outward than any mix.
6. Known answer 4 comes out high by 0.04 to 0.05 on both footings. The separate solution was not worked out again here.
7. Energy: in a harsh test (disc's pull switched on at once, fields held, no meetings, first version of the scheme) energy was lost, never gained: 5e13 against 1.4e14 of motion after 0.3 billion years, at least partly from stiff bits set afresh. It was not repeated with the final version. The energy's back-reaction on the push is left out, as allowed.
8. At the end only 29 to 32 per cent (growth 1) and 43 to 46 per cent (growth 0.5) of all the charge is slow enough to have a shape.
9. All of FDS1B's own approximations remain (rings, mirrored in the plane, supply used up by about 10 billion years).

## Blindness

None of the closed files was opened. The session's opening notes showed titles of recent commits, one of them saying only that the first program's runs were being graded, with no number. The working folder was once switched by the system to the first program's folder; nothing there was listed or read.

Data (not committed): _external_data/hod2b/. Build: clang -O3 -ffast-math -mcpu=native -o hod2b hod2b.c -framework Accelerate.

Termination line: HOD2B; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
