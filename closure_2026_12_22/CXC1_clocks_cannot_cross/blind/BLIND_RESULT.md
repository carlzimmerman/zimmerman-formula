# CXC1 and CXC2, blind second program: result

2026-12-22. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Method: three-dimensional particle fluid (SPH), pull on a mesh. Only n = 1 was made. All lines: `grade.txt`, `grade_scene.txt`; choices: `CHOICES.md`.

## CXC2, the Bullet's own scene (721 kpc, 2,700 km/s): **SHUT**, both footings, no check changes it

| case (R Mpc, b kpc) | galaxies | start / free fall | lag f | mass galaxy - gas, 1e9 Msun/kpc2 | chi2 mass + peaks | word |
|---|---|---|---|---|---|---|
| bodies 0.5, 300 | 0 | 1.47 | 0.21, 0.37 | +0.95, +0.54 | 0.0 + 4.7 | WINDOW |
| bodies 0.5, 0 | 0 | 1.52 | 0.22, 0.23 | +1.10, +0.72 | 0.0 + 2.7 | WINDOW |
| **clock 0.5, 300** | 1.5e12 | 2.70 | 1.18, 2.05 | -1.32, -1.23 | 130 + 147 | SHUT |
| **clock 0.5, 0** | 1.5e12 | 2.99 | 0.84, 1.14 | -2.16, -2.86 | 340 + 53 | SHUT |
| **clock 1.0, 300** | 1.5e12 | 0.75 | 1.15, 1.63 | -1.01, -1.70 | 143 + 105 | SHUT |
| **clock 1.0, 0** (kindest) | 1.5e12 | 0.65 | 0.91, 1.10 | -1.15, -2.06 | 181 + 53 | SHUT |
| bodies 1.0, 300 and 0 | 0 | 0.60, 0.59 | 0.66 to 1.42 | -0.43 to -1.04 | 125, 134 in all | SHUT |

The four clocks without galaxy mass: SHUT, chi2 241 to 392. Control good at R = 0.5 only. So "cannot pass" may be said for R = 0.5; at R = 1.0 the word is "too broad, passing or not". The R = 0.5 clocks start above 2 times free fall; without them SHUT rests on R = 1.0 alone. Kindest case tuned anew: G x 1.15 SHUT (220), G x 1.18 SHUT (219), heat kept SHUT (218), cells 1.5 times finer SHUT (235), galaxies 3e12 SHUT (227), gas share 0.12 SHUT (184) and 0.22 SHUT (259), lens masses 20 per cent lower SHUT (197); maps smoothed by 0 and 100 kpc, gas read at 209 and 194 kpc, and peak error 0.125: SHUT. At 4,740 km/s (b = 300): R = 0.5 SHUT (314), R = 1.0 SHUT (326). Sabotage: bodies graded as a clock read WINDOW, exit 1.

## CXC1, wide window of time

| n = 1 run (R, b) | galaxies | smallest / median f | smallest chi2 (mass) | share WINDOW, f / both | both at one moment |
|---|---|---|---|---|---|
| bodies 0.5, 300 | 0 | 0.296 / 0.99 | 0.0 | 0.13 / 0.12 | WINDOW |
| bodies 0.5, 0 | 0 | 0.026 / 1.11 | 0.0 | 0.19 / 0.18 | WINDOW |
| 0.5, 300 | 0 | 0.941 / 0.99 | 39.6 | 0 / 0 | SHUT |
| 0.5, 300 | 1.3e13 | 0.035 / 0.07 | 25.1 | 1.00 / 0 | CANNOT TELL |
| 0.5, 0 | 0 | 0.805 / 0.99 | 35.9 | 0 / 0 | SHUT |
| 0.5, 0 | 1.3e13 | 0.064 / 0.07 | 50.0 | 1.00 / 0 | SHUT |
| 0.5, 400 | 1.3e13 | 0.029 / 0.05 | 21.2 | 0.83 / 0 | CANNOT TELL |
| 1.0, 300 | 0 | 1.257 / 1.56 | 14.6 | 0 / 0 | SHUT |
| 1.0, 300 | 3e12 | 0.033 / 1.51 | 10.4 | 0.32 / 0.08 | WINDOW |
| 1.0, 300 | 1.3e13 | 0.010 / 0.08 | 4.5 | 1.00 / 0.14 | WINDOW |
| 1.0, 0 | 0 | 0.978 / 1.01 | 23.7 | 0 / 0 | SHUT |
| 1.0, 0 | 1.3e13 | 0.009 / 0.03 | 9.1 | 1.00 / 0.17 | WINDOW |
| 1.0, 400 | 1.3e13 | 0.011 / 0.10 | 3.0 | 1.00 / 0.29 | WINDOW |

**Words, n = 1: frozen (f alone, galaxies without mass) SHUT, kindest f 0.805; f alone with heavy galaxies WINDOW; both measures at one moment WINDOW**, the same on both footings (raising G only changes the unit of time). With 1.3e13 every WINDOW moment comes after the galaxies have fallen back and met a SECOND time (1.03 to 1.22 Gyr); on the first way out their chi2 is 58 or more. The R = 1.0, b = 300 run with cells 1.5 times finer shows the same (WINDOW moments after the second meeting). **Family:** NOT EVALUABLE, other shapes not made. Control: good by amendment A3; by the letter of A1 (f at most 0.25) the b = 300 twin fails with 0.296.

## Weak points

- Not blind to the f values quoted in A3, nor to the start speeds suggested for CXC2.
- One X-ray peak in the middle serves both galaxies in most scenes, unlike the Bullet's two.
- In the scene the R = 1.0 cases hold 5.1 and 3.2e14 Msun within 300 kpc of the galaxies, the R = 0.5 clocks 2.8 and 0.5 to 1.0e14, against 3.5 and 2.3e14.
- Galaxies are points softened by a 30 kpc mesh. Two halos of one clock may each have their own constant.
- Checks: a halo left alone keeps its central density within 4 per cent for 2.5 Gyr (R = 0.5 only). Shock tubes: clock 2.3 per cent mean density error, gas 4.1. Momentum kept to 0.8 per cent or better, mass exactly by construction. Pressure off: the clock falls into two tiny lumps by 0.2 Gyr; that run was stopped there.
- Not made: other shapes, MACS masses, R = 0.35 and 1.5, b = 150, wide passages. The smoothing-length search was mended at about 21:12 (`CHOICES.md`); three wide-window runs made before are kept.
