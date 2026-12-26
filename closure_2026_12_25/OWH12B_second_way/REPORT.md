Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.

# OWH12B: the action for many halos, worked out a second way
Way: the full field equations were written out in 3+1 form with the clock as time, then a ripple was put on them (`fieldeq.py`). No second-order action was formed. Clock as time removes no motion; the clock's own equation follows from the others.
Tests: no push gives two gravity waves at w^2 = k^2 and dust at w^2 = -4 pi G rho. The written equations agree with the change of the summed action at full size, field by field, to 3e-10 (`t4`). The ripple matrix is exactly self-adjoint. Counts use exact fractions; frequencies use 260 digits. A second choice of coordinates moves Q2 only in the 8th digit. (A third choice, tied to the ordinary dust, gave nonsense, because the held background is no solution; not used.)

**Q1. Motions beyond 2 gravity waves + 3 per dust** (`t1`, `t5`)
| ripple | form A, lam 0.001 | form B, lam 0.001 | form A, lam 0 | form B, lam 0 |
|---|---|---|---|---|
| along the flux | 0 | 0 | 0 * | 0 * |
| between | 0 | 1 | 0 * | 1 ** |
| across | 0 | 1 | 0 * | 1 ** |

Same in the wall at lam 0.001. * At lam = 0 the highest coefficient is made only of the background held by hand (size 2 x 4 pi G rho/k^2, 1.2e-8 on patch i), so this count is not safe. ** By hand its w^2 is 0 there; the program's value (-7.7e7 k^2 on i, +5.3e4 on iii) is again only the held background.

**Q2. Form A, w^2 / (4 pi G rho_total)** (`t2`); plus is a swing, minus grows
| patch | first | second |
|---|---|---|
| i | -0.4733459 | +0.5895051 |
| ii | -0.3034111 | +3.2605061 |
| iii (wall) | -0.7439121 | -7.7804564 |

By hand, in slow motion: calm charge feels its own density times (1 - Q), Q = cos^2 E'(D) + sin^2 E/D. Form B has 1/(cos^2/E' + sin^2 D/E) instead: i -0.4773573, +0.5746933; ii -0.3166671, +2.5624835; iii -0.7167139, -4.1493802.

**Q3. Form B, the extra motion** (`t3`): patch i w^2/k^2 = +6.311e12 (ii: +3.348e11); patch iii -1.343e12. Its energy of motion is positive on all (same sign as a gravity wave; negative if lam < 0). On i it swings with positive energy; in the wall the spring is negative and it grows by e in 1.6 days at 10 kpc, and faster as 1/wavelength^2. By hand: w^2/k^2 = lam/(2+3 lam) [4 k^2/m - 1], m = 4 a^2 E D sin^2/(cos^2 + sin^2 D E'/E).

**Q4. Static round halo** (`t8`): both forms give the same push, y' = W' (form A solved from the centre out: 4e-9). Law: g_N = g [ g/(a0+g) - 0.003 ]. It holds only where calm charge can rest: g > 0.0797 a0, g_N > 0.00565 a0 (a round 1e10 Msun lump: out to 51 kpc). Not round: the pushes differ, by 4, 10, 39 per cent in three lumpy boxes, and form A's push is then only the gradient part of W' n.

**Q5. Lapse** (`t6`): form A: chi follows from the charge without N, and what is left, -N sqrt(h) W, is linear in N. N stays a multiplier. Form B: P leans on N, the action is curved in N (second derivative not zero unless all lies along the flux), so N is fixed by its own equation, one condition is lost, and there is one extra motion at any size.
Form A at any size is NOT simply "no extra motion". The lapse equations at two places must also agree in time. Their bracket is rho v . (M grad Y_N - N grad Y_M), Y_N the gradient part of the push with lapse N. It is zero for matter at rest, for uniform matter, and when all lies along one line. For lumpy calm charge that moves it is not zero (48 of 49 test waves, all but N itself). Then my count is 2 + 3 per dust + one HALF motion (one frequency, not a pair). This is a count by the bracket, not a solved ripple. The program does show such an odd power of w in a case where the bracket is not zero for another reason (momentum not balanced, `t7`), and none when it is balanced.
Why: the push takes power from the charge in one place and stores W in another, with no current between. The clock's expansion must make up for it, as 1/lam. Rough size at 10 kpc, lam 0.001: 2e-13 of the pull. It matters only for lam near 1e-16, but lam = 0 is not allowed.

**Q6. Two kinds in one place** (`t5`): kind 1 D = 0.334833 (E = 0.5), 2e6 Msun/kpc^3, 30 deg from the ripple, azimuth 0; kind 2 in the wall, D = 0.06, 5e5, 60 deg, azimuth 90; ordinary 1e6; 10 kpc. Form A: extra motions 0; w^2/(4 pi G rho_total) = -2.5022428, -0.4014931, +0.7682649. Form B: extra motions 1 (not 2), w^2/k^2 = +1.136e12; matter -11.5747982, -0.4393644, +0.7289557.

**What I find wrong or ill**
1. Form B: the extra motion has no top speed (2.5e6 c on patch i, growing with k) and in the wall it grows at once. In the upper half of the wall there is an angle (37.9 deg at D = 0.06) where the flux equation has no answer and matter's w^2 runs to plus or minus infinity (`t9`). Below D0/2 the flux is not fixed at all (determinant zero).
2. Form A: in the wall calm charge falls together faster than gravity would make it, Q down to -328 (18 times the free-fall rate of its own density) just above D0/2. The rate is the same at every wavelength, so nothing sets a smallest lump.
3. Form A: the half motion above; and the limit lam to 0 is singular.
4. The law needs exactly ONE kind in a place. With K kinds resting around the same centre g_N = g - K a0 D(g/a0). For two kinds nothing rests below g = 1.01 a0; for three, below 2.03 a0.
5. Outside the wall one motion still grows on every patch (ordinary and calm together); this is common infall. Without ordinary matter calm charge is steady there (Q > 1).
6. At strong pulls the law keeps g - g_N = a0 + 0.003 g, if calm charge rests there.

**Not done**: a solved ripple on lumpy moving matter; a true (not held) background; the steep step at D0; the size of the half motion's frequency; anything on data.
**Blindness**: no OWH12, OWH10, OWH11 file, git log or notes folder was opened. The start-up text of the session did show the notes index and the last commit titles, among them the title of OWH12's criteria (the question, no outcome), and one-line outcomes of EWG1, CCT1 and RSG1 on an older action (one extra motion that grows).
