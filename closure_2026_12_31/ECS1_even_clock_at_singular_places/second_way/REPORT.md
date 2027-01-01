# Zero-mean-curvature slices through round dust collapses: second, independent program

Folder: this one. Units G = c = M = 1. Python 3.13 (conda) with numpy 1.26.4, scipy 1.14.1, mpmath 1.3.0; one small C core (clang). `run_all.sh` rebuilds the C core and reruns every script, one process at a time; each has its own `.out` file, all made after the last change to the C core.

p = first singular event (r = 0, t = ts(0)). "First ray" = first outgoing light ray from p. T is the absolute T of the question (t = 0 zero), unless "T - T_p" is written. Inside the scripts times are counted from ts(0).

## 0. What I had seen

I opened no file or folder with "ECS1" in its name, no git log, and nothing in the scratchpad outside my own folder. But the session's automatic context, which I did not ask for, showed me one recent-commit line that describes the ECS1 page (what the even clock does where a slice meets a singular place, hidden or visible, and whether a rule is missing there) and one memory-index line that says the even clock "has no rule at a visible singular point". I knew the theme, and that one conclusion in words; I saw no number and no method.

## 1. Equations (my derivation)

Metric in (t,R): ds^2 = -dt^2 + (dR + v dt)^2 + R^2 dOmega^2, v = sqrt(2m/R), m = m(r(t,R)).

Slice tangent boosted by chi against the dust, s = proper length: dt/ds = sinh chi, dR/ds = E = cosh chi - v sinh chi, n(R) = sinh chi - v cosh chi.

K = 0: dchi/ds = (dv/dR at fixed t) cosh chi - (2/R)(sinh chi - v cosh chi).

With P = R^2 n(R): E^2 = 1 - 2m/R + P^2/R^4, dP/ds = -4 pi R^3 rho sinh chi cosh chi. Outside P = -C.

Vacuum: T = t_surface + Phi(R_b,C), dPhi/dC = -int dR/(R^2 E^3). T runs to infinity exactly when the slice meets the surface on the separatrix C = C_max = 3 sqrt3/4, E_b = (3/2 - R_b) sqrt(R_b^2 + R_b + 3/4)/R_b^2.

Zero K is the same as: the volume int 4 pi R^2 ds is stationary. Moving the inner end contributes P times the displacement, so a free inner end demands P = 0 there.

## 2. Two ways of mine, and their tests

* **Arc way** (`arc.c`, `arc.py`): slice followed by arc length in the (t,R) plane; the shell label is solved algebraically from (t,R) at each point and never integrated; 5th-order steps with error control. It is still a first-order system, but in other variables than (t, boost) against r.
* **Volume way** (`volmax.py`): no differential equation in r at all. The slice is a polygon t_i on a mesh of shells; the discretised volume is made stationary by Newton's method with T given; the mesh is halved twice and the result extrapolated. Observed order 2.00 for C and T (1.86 for the centre's time of the even ball).

Tests first (`test_known.py`), all passed: bare hole by the volume way, order 2.00 for C = 1, 1.3005, -2; T(C) of the bare hole against 30-digit quadrature, worst 2.4e-11; throat against the root of R^4 - 2R^3 + C^2, worst 2e-11; dT/dln(C - C_max) = -1.8371171 (known -3 sqrt6/4 = -1.8371173); flat space, slices hung on a point, T - T_p = Gamma(1/4)^2/(4 sqrt pi) sqrt(P) = 1.854074677 sqrt(P), reproduced to 2e-5 or better in nearly flat clouds.

Regular-centre slices, volume way against arc way (`vol_check_regular.py`, six clouds): C agrees to 6e-9 or better (n=1 b=10: 1.8e-8), T to 1e-8 (b=1000: 7e-8), centre's lapse to 1e-8.

## 3. Results

### Q1. Even ball, b = 10 (`q1_even_ball.py`, `q1_table.py`)

ts(0) = 14.907119850. **The singular moment is not reached.**

| quantity | limit as T -> infinity | moves by |
|---|---|---|
| centre's time t_c | 13.244074102 = 0.88843949971 ts(0), i.e. 1.663046 before the singular moment | nothing in 11 digits, rtol 1e-10..1e-13, two starts |
| C | 3 sqrt3/4 = 1.299038106, from above | C - C_max followed down to 7e-10 |
| vacuum part | lingers at R = 3/2; the surface itself, the smallest vacuum radius, stops at R_b = 1.458245525 | as above |
| centre's lapse | -> 0, e-fold in T 1.8371173 (exact 3 sqrt6/4 = 1.8371173) | successive values 1.8371334, 1.8371194, 1.8371176, 1.8371173 |

| t_c/ts(0) | T | C | R_b | centre's lapse |
|---|---|---|---|---|
| 0.0001 | -4.69661292 | 2.6682828652 | 9.03014863 | 0.830846794 |
| 0.25 | -0.10930022 | 2.4225815860 | 7.29233857 | 0.790126203 |
| 0.5 | 4.82113568 | 2.1144148861 | 5.34920071 | 0.713387906 |
| 0.7 | 9.40659659 | 1.7830006719 | 3.55206686 | 0.569371652 |
| 0.8 | 12.45246240 | 1.5604893535 | 2.51369392 | 0.397452506 |
| 0.85 | 14.82786058 | 1.4230127152 | 1.93770075 | 0.229679986 |
| 0.88 | 18.13503542 | 1.3279013331 | 1.56674272 | 0.0632876376 |
| 0.888 | 23.71003338 | 1.3005659252 | 1.46394452 | 0.00354987764 |
| 0.8884 | 28.14415282 | 1.2991755300 | 1.45875794 | 3.20375731e-4 |

Other start and tolerance move T by 1e-8 or less and C by 1e-9 or less here. Volume way at T - ts(0) = 0, 5, 10, 20, 30: C the same to 10 digits, 1 - t_c/ts(0) to 3.8e-8, centre's lapse to 2e-6 relative (4e-4 at 30).

### Q2. Who reaches p, and when (`q2_table.py`, `q2_limits.py`)

| n, b | ts(0) | T at the meeting | C there | centre's lapse just before | R_b there |
|---|---|---|---|---|---|
| 1, 10 | 7.45355992 | 9.647738684 | 1.4837523625 | 0.18092861 | 3.5181971 |
| 1, 30 | 38.72983346 | 34.907224455 | 2.7445949060 | 0.74978573 | 16.7261986 |
| 1, 100 | 235.70226040 | 225.828173557 | 5.1026853041 | 0.92851530 | 60.9199561 |
| 1, 1000 | 7453.55992500 | 7419.149773078 | 16.2436466723 | 0.99299731 | 627.9154877 |
| 2, 10 | 9.42809042 | **not reached**: t_c -> 0.9530572932 ts(0) = 8.98551033 (1 - 4.69427068e-2) | -> C_max | -> 0 | 1.493853 |
| 2, 30 | 48.98979486 | 47.367556689 | 2.2274887011 | 0.415315 (+-2e-6) | 12.7529060 |
| 2, 100 | 298.14239700 | 290.992618193 | 4.2273972883 | 0.816003 (+-1e-6) | 48.9324297 |
| 2, 1000 | 9428.09041582 | 9401.307089045 | 13.5343655103 | 0.9814723 (+-2e-7) | 510.7979596 |
| 3, 10 | 10.54092553 | **not reached**: t_c -> 0.9204808553 ts(0) = 9.70272015 (1 - 7.95191447e-2) | -> C_max | -> 0 | 1.492341 |
| 3, 30 | 54.77225575 | **not reached**, by a hair: t_c -> 54.77224917 (1 - 1.20147326e-7) | -> C_max | -> 0 | 1.499822 |
| 3, 100 | 333.33333333 | 328.138928773 | 3.6287903702 | no limit but 0: as (1 - t_c/ts(0))^0.06640; 0.4611 at 1e-6, 0.1843 at 1e-12 | 41.4621482 |
| 3, 1000 | 10540.92553389 | 10519.106107010 | 11.7112384830 | no limit but 0: as ( )^0.00517; 0.9394 at 1e-6, 0.8747 at 1e-12 | 438.5283898 |

Movement with tolerance, start radius and last centre time: T 6e-10 at most; C 1e-8 at most for b <= 100, 8e-7 at most for b = 1000; the "not reached" limits 2e-11 relative. For n = 1, 2 the centre's lapse has a finite limit, n = 3 none (exponent 1 - mu with mu = 0.93360489 and 0.99483071 from the local analysis at p, and the same from the slices).

Volume way at T - ts(0) = 25 for clouds that never get there (`vol_check_q3.py`): 1 - t_c/ts(0) = 0.0469428726 (n=2), 0.0795192812 (n=3), 0.1115605686 (even ball), against 0.0469428673, 0.0795192761, 0.1115605658 by the arc way at the same T.

### Q3. Thresholds (`q3a_bcrit.py`, `q3b_root.py`, `q3b_rays.py`, `n3_threshold_T.py`, `local_n3.py`)

| | n = 1 | n = 2 | n = 3 |
|---|---|---|---|
| (a) p is met at finite T for b above | 8.2155935345 | 14.3009059373 | 31.326439649 |
| (b) the first ray leaves the cloud with the surface outside R = 2 for b above | 15.1631761149 | 25.9378318818 | 55.712812921 |

* (a) n = 1, 2: at the threshold T_p runs to infinity as -1.837 ln(b/b_crit - 1), the centre's lapse goes to 0, C to C_max. Moves 4e-10 when the last centre time goes from 1e-12 to 1e-14 of ts(0). Volume way (`vol_check_q3b.py`): the b at which the slice with 1 - t_c/ts(0) = 1e-5 has T - ts(0) = 11 and 14 is 8.2316412, 8.2185262 (n=1) and 14.3183916, 14.3015822 (n=2), and the arc way gives the same in all these digits; the last step to t_c = ts(0) was done by the arc way only.
* (a) n = 3 is a **local** threshold, closed form: with u = (ts(r) - t)/(ts(r) - ts(0)) on the slice near p and beta = sqrt(b)/32^(1/3), a zero-K cone at p needs beta^2 = (3/4)(1+u)/(u^(2/3)(1-u)); its smallest beta is at u = (sqrt13 - 3)/2, which is xi = F3/F0^(5/2) = -b^(3/2)/16 = -10.958385530. The meeting does not run off to infinity there: T_p comes down to a finite 59.956 (+-0.001) at the threshold (shallow minimum 59.928 near b = 31.34), and below it p is never met. T_p jumps.
* (b) n = 1, 2: three ways (rays from the centre just before p, rays from p, rays backwards from the surface at R = 2) agree to 3e-10. n = 3: **local** again, xi_c = -(26 + 15 sqrt3)/2 = -25.990381057. At that b the ray gets out while the surface is still at R = 14.717, so the outer condition never bites.
* Radius of the surface when the first ray comes out. n=1, b = 20, 30, 50, 100, 1000: 5.95302447, 11.58673383, 22.63550270, 51.00136999, 593.86535073. n=2, b = 30, 50, 100, 1000: 7.22565727, 16.91392841, 39.97217500, 480.17685250. n=3, b = 56, 60, 100, 1000: 14.93809582, 16.81058914, 33.03409700, 410.20661965. (n=1 b=10, n=2 b=20, n=3 b=40, 55: does not get out.)

### Q4. All zero-K slices from infinity after the meeting (`q4_main.py`, `q4_final.py`, `planeTC.py`, `scan_wide.py`, `labels.py`, `crossing.py`, `lateB.py`)

**For each T > T_p there are infinitely many, one for every C between two edges C_A < C_B.** At each T, every C has exactly one slice coming in from infinity; where it ends:

| C | inner end |
|---|---|
| C < C_A | a cone point (flux not 0) on the centre line before p: not zero-K there |
| C = C_A | p, on the earlier side of the first ray: family A |
| C_A < C < C_B | p, along one later light ray from p each: the continuum |
| C = C_B | p, out along the cylinder R = 1.5 m(r), later than all rays: family B |
| C > C_B | the singular line R = 0 of a shell r > 0 (misses m(r)), or R = 0 in the vacuum |

Checked at T - T_p = 1, 10, 100, 1000 for both clouds, 41 values of C inside and C out to 1e5 times C_B - C_A on both sides: no other window.

n = 2, b = 100 (T_p = 290.992618193, C_p = 4.2273972883):

| T - T_p | C_A | R^2 n(R) of A at p (read at r/b = 1e-7; first two rows 1e-6) | C_B | B leaves the cylinder near r (m there) |
|---|---|---|---|---|
| 0.01 | 4.22712409 | 2.0212e-5 | 4.22714053 | 0.952 |
| 0.1 | 4.22312646 | 0.0021058 | 4.22482722 | 2.989 |
| 1 | 4.02000280 | 0.228713 | 4.20144118 | 9.239 (0.00196) |
| 10 | -16.71880701 | 27.0518 | 3.94208343 | 27.305 (0.0486) |
| 100 | -2566.91957103 | 3447.17 | 1.61789330 | 76.94 (0.734) |
| 1000 | -284646.363613 | 382223 | C_max + 4e-199 | in the vacuum |

n = 3, b = 100 (T_p = 328.138928773, C_p = 3.6287903702):

| T - T_p | C_A | R^2 n(R) of A at r = 1e-6 b (grows as R^(-2/15)) | C_B | B leaves the cylinder near r (m there) |
|---|---|---|---|---|
| 0.01 | 3.62842038 | 4.72e-4 | 3.62842398 | 3.085 |
| 0.1 | 3.62452893 | 0.0910 | 3.62511733 | 7.022 |
| 1 | 3.49456763 | 17.561 | 3.59140519 | 16.005 (0.0082) |
| 10 | -12.99923722 | 3338.6 | 3.23158084 | 36.95 (0.099) |
| 100 | -2485.03869174 | 5.298e5 | 1.36269292 | 86.51 (0.885) |
| 1000 | -283759.427383 | 6.049e7 | C_max + 8e-208 | in the vacuum |

Movement: C_A 5e-9 at most; C_B 5e-9 at T - T_p <= 10, 2e-8 at 100 (1.6e-6 with a start too close to where B leaves the cylinder); R^2 n(R) 2e-5 relative. Volume way, T - T_p = 1, 10, 100, both clouds: B with its inner end left FREE and A with its inner end HELD give the same C to every digit in the tables (at 100: to 2e-8 and 4e-8). C_B - C_max at T - T_p = 1000 is extrapolated with the e-fold, not computed.

Family A
* Earlier side of the first ray, all the way from p to infinity; near p it hugs that ray. R^2 n(R) tends to a positive constant for n = 2 (and 1); for n = 3, b = 100 it grows as R^(-2/15) (b = 1000: R^(-0.0063)).
* Exists for all later T. Meets the surface 41.27, 33.08, 1.077, 9.8e-5 (n=2) and 35.40, 27.26, 0.454, 3.7e-5 (n=3) of the surface's own time before the first ray does, at T - T_p = 1, 10, 100, 1000. So A never passes the first ray; the surface is frozen at the radius where the ray comes out (39.97 and 33.03, far outside the hole).
* It is **not born at T_p**. Before T_p the same family hangs on p along p's past light cone with flux of the other sign (T - T_p = -10: C = 26.63837108 for n = 2, 23.46569408 for n = 3) and passes through zero flux at T_p. C is continuous there.

Family B
* Near p later than every ray from p; it comes out along the slowly widening cylinder R = 1.5 m(r), boost cosh chi = 2, R^2 n(R) = -(3 sqrt3/4) m^2 -> 0. For n = 3, b = 100 the ratio at p is R/m = 1.568167 instead of 1.5. Farther out it crosses the first ray once: at r = 19.94, 55.28 and, at T - T_p = 100, outside at R = 93.9 (n=2); r = 29.29, 65.63, R = 92.4 (n=3).
* Starts at T_p, without a jump: C leaves C_p with the slope the regular slices had before T_p (dC/dT = -0.025674 for n = 2, -0.036628 for n = 3; A leaves with the same slope).
* Exists for all later T; C -> C_max from above with e-fold 1.837117; C_B - C_max = 1.05e-3, 8.40e-6, 8.76e-9 at T - T_p = 169.49, 182.18, 194.87 (n=2) and 1.17e-3, 8.38e-6, 8.67e-9 at 132.71, 145.40, 158.09 (n=3). The surface stops at R_b = 1.499995527 (n=2), 1.499994604 (n=3).

Continuum
* Each hugs one later ray from p (R -> 2m(r) for n = 2; 2m/R = 0.891149 for n = 3, b = 100). R^2 n(R) -> +infinity: faster than any power for n = 2 (1e6579 to 1e7845 already at r/b = 1e-3), as R^(-7.9577) for n = 3.
* The ray it ends on runs monotonically from the first one (C -> C_A) to rays that never leave the hole (C -> C_B). n = 2, T - T_p = 100: the rays of f = (C - C_A)/(C_B - C_A) = 0.1, 0.5, 0.9, 0.99 come out at R = 39.11, 34.95, 27.69, 23.03; for 0.9999 the ray falls in.
* C_B - C_A grows from T_p about as (T - T_p)^2.
* n = 1 was not asked; one look at b = 100, T - T_p = 1 shows the same pattern (C_A = 4.85125797, C_B = 5.08571550, slices between them turning to later rays).

Why: when light leaves p, p is not one point but a light-like edge, one end point for each ray. Zero K and T leave one slice per end point.

### Q5. Shells and rest mass (`q4_final.py`, `q5_check.py`)

A, B and every slice of the continuum cross every shell 0 < r < b. The flux form of the rest mass, int rho cosh(chi) dV, is 1.000000000 on all of them. The question's own words, int rho dV with the slice's own volume, give less, and not the same for A and B:

| T - T_p | A, n=2 | B, n=2 | A, n=3 | B, n=3 |
|---|---|---|---|---|
| 0.01 | 0.971515 | 0.971534 | 0.955612 | 0.955766 |
| 0.1 | 0.971022 | 0.971436 | 0.952902 | 0.954705 |
| 1 | 0.961138 | 0.969667 | 0.923784 | 0.944487 |
| 10 | 0.791824 | 0.930806 | 0.661528 | 0.85532 |
| 100 | 0.073988 | 0.56143 | 0.039270 | 0.52318 |
| 1000 | 0.000684 | 0.505779 | 0.000348 | 0.508763 |

B moves by 5e-6 at most with start, tolerance and grid.

### Q6. 2m/R at p on the meeting slice (`q2_table.py`, `local_n3.py`)

* n = 1: 0, as r^(4/3). n = 2: 0, as r^(2/3). (Flat cone at p.)
* n = 3: not 0. 2m/R = (4/3)(1-u)/(1+u), u the larger root of the equation in Q3(a): b = 100: 0.112867422; b = 1000: 0.010182528; b = 40: 0.367437764. The followed slices give the same in all digits from r/b = 1e-10 to 1e-4.

### Q7. Lapse where shells cross (`q7_lapse_at_crossing.py`)

Not harmed. N'' contains 4 pi rho N; rho ~ |x|^(-1/2) can be integrated across the sheet, so N and N' are continuous (N' - N'_0 ~ |x|^(1/2)) and only N'' is unbounded. The slope jumps only if a finite mass per area sits on the sheet itself. At the very first crossing rho ~ |x|^(-2/3) can still be integrated. Check on a plain grid that knows nothing of the sheet: change of slope across the sheet 4.04e-2, 2.79e-2, 1.60e-2, 8.55e-3, 4.41e-3 as h falls by 4 each time (so as sqrt h, to 0), largest N'' grows as 1/sqrt h, N at the sheet 0.68212893 against 0.68212877 exactly. Round shells only.

## 4. Where the question as put is ill-posed

1. "All zero-K slices for each T" after the meeting is not a finite list. One more condition at p is needed. Zero flux through p (the same as: volume stationary also against moving the inner end) leaves exactly one, B. "R^2 n(R) finite at p" leaves two for n = 1, 2 (A and B) and one for n = 3 (B).
2. "Starts at T_p" does not fit A, which was there before T_p.
3. "Reaches p" needs "slice with a regular centre": a slice hung on p exists before T_p too: exactly one at T - T_p = -1, -10, -100, beside the regular one, and no continuum (`scan_before.py`).
4. "Rest mass on the slice" has two readings (Q5). Only the one with cosh(chi) is conserved.
5. For n = 3 the centre's lapse at the meeting has no value other than 0.
6. For n = 3 both thresholds in Q3 are properties of p alone (xi), not of the surface.

## 5. Found, not asked

1. **B is singled out in four separate ways.** (i) Volume: V_B - V_A = 4 pi x 0.05978250, 67.246446 (n=2, T - T_p = 1, 10) and 50.307861 (n=3, 10), rising all the way from A to B; equal to 4 pi int (C_B - C_A) dT to 7, 7 and 6 digits (`volumes.py`). (ii) The second variation of the volume at B has no positive direction, inner end free, six cases, 3001 unknowns (`second_variation.py`). (iii) Smooth the centre: replace the innermost shells by an even ball of the same mass, so that no light leaves a singular point and the regular slices go on for ever. At the same T these slices have C = C_B to 1.4e-10, 5e-9, 5e-8 at T - T_p = 1, 10, 100 for cores 2 and 6 e-folds inside the place where B leaves its cylinder, and to 1.2e-10, 6e-10, 1.6e-8 for cores 10 to 20 e-folds inside (`smoothed_centre.py`, `smoothed_missedT.py`). (iv) n = 3: clouds just below b = 31.3264 never reach p; their C at fixed T, continued in b past the threshold, lands on C_B (to 3e-6 and 9e-7 at b = 31.4, T = 62 and 66, 4th order, still closing in with rising order) (`neighbours_fit.py`).
2. **What decides is whether light leaves p at all, not whether it gets out of the hole.** n = 3, b = 40 (p met at T_p = 83.49027885, no light ray from p): exactly one slice after the meeting, B (C_B = 2.11356563 at +1, 1.61716388 at +10). n = 2, b = 20 (p met at 27.30540374, its light stays in the hole): A, B and the continuum all exist.
3. **If p is hidden in the hole the choice stops mattering outside** (one cloud tried): n = 2, b = 20: C_B - C_A = 1.2e-3, 8.0e-4, 4.0e-5, 1.7e-7 at T - T_p = 1, 5, 10, 20. If p is seen from outside it matters more and more (0.18, 20.7, 2568 at 1, 10, 100 for n = 2, b = 100).
4. Order of events as b grows, n = 3: below 31.326 p is never met; 31.326 to 55.713 met but dark; above, met and seen from infinity at once.

## 6. Not done, not converged, surprises

* Volume way not done for A at T - T_p = 1000, nor for the continuum slices (arc way only there).
* Close to the thresholds the volume way with only two meshes misses T by 5e-5 to 1e-2 and C by 4e-7 to 9e-6 (`vol_check_q3.py`); solving for b at fixed T with three meshes removes this (`vol_check_q3b.py`).
* C_B at T - T_p = 1000 is an extrapolation (true difference from C_max near 1e-199).
* T_p at the n = 3 threshold converges like 1/ln; 59.956 is from a fit (two fits: 59.9558, 59.9557).
* Smoothing tried with one kind of core only, and dust only. For the smallest cores double precision misses the wanted T (by 6e-8 to 0.7); there I compared with C_B at the T actually hit.
* A mistake of mine, found by the tolerance test and mended before any number here was made: the solver for the shell label returned a bracket middle in rare cases (noise up to 1e-4 in C).
* Surprise: the continuum. I had first looked for a few families.

## 7. Scripts

`ltb.py` clouds and vacuum integrals; `arc.c`, `arc.py` arc way; `volmax.py` volume way; `test_known.py`, `test_volmax.py`, `vol_check_regular.py`, `vol_check_AB.py`, `vol_check_q3.py`, `vol_check_q3b.py` tests; `q1_even_ball.py`, `q1_table.py` Q1; `q2_table.py` (`q2_scan.py`, `q2_limits.py`) Q2, Q6; `q3a_bcrit.py`, `q3b_rays.py`, `q3b_root.py`, `n3_threshold_T.py`, `local_n3.py` Q3, Q6; `families.py`, `famB.py`, `slowman.py` the families; `q4_main.py`, `q4_final.py`, `planeTC.py`, `scan_wide.py`, `labels.py`, `crossing.py`, `lateB.py` Q4; `scan_before.py` before T_p; `n1_after.py`, `n1_look.py` n = 1; `q5_check.py` Q5; `q7_lapse_at_crossing.py` Q7; `volumes.py`, `second_variation.py`, `smoothed_centre.py`, `smoothed_missedT.py`, `neighbours.py`, `neighbours_fit.py`, `scan_hidden.py`, `extras1.py`, `extras2.py` section 5; `check_report.py` compares the numbers in this page with the `.out` files.
