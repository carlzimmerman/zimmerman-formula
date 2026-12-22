# BLW1 candidates: windows, members, sums and rules, written before any disc number of this lane

Criteria: `../FROZEN_CRITERIA.md` (0bf01b267b). Known when this was written: the coordinator's rough ball run (section 2 there), and nothing on a disc from this lane.
kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt never pooled; information only; adopts nothing; moves no gate word.

## Windows

Mass in a window: M(z,R) = Int rho(x) w(|x-z|/R) d3x. Energy: U = -Int dR Int d3z W(M,R), W_M = C G M/R^5 H(u), u = G M/(a0 R^2). C is fixed by Newton (H = 1),
H by asking that a lone point mass obeys g^2/(a0+g) = g_N at every distance. Each window therefore has one H and no free number.
Pull at x: a = Int dR Int d3z W_M(M(z,R),R) (-w'(|x-z|/R)/R) n, n from x to z.

| | w(s) | C | why this one | H |
|---|---|---|---|---|
| **P-ball** | 1 for s < 1, else 0 | 1/pi | the frozen form; sharpest edge | 1/2 + q/(2s) - 4/(s q) - 16/(s q^3), s = sqrt u, q = sqrt(u+16); deep 0.7500/sqrt u |
| **S-gauss** | exp(-s^2/2) | 1/pi^2 | heat kernel; smoothest | inverse Mellin integral, `windows.py`; deep 1.1512/sqrt u |
| **S-poisson** | (1+s^2)^-2 | 16/pi^3 | Poisson kernel of one extra flat dimension; longest tail | u <= 1: 1/2 + pi/(4 sqrt u) + pi sqrt(u)/24 exactly; u > 1: 1 + (ln u + 11/3 + 2 ln 2)/(12u) + a fast series |

How H is found: with H = u^-p a point mass pulls g_N y^-p k(p), y = g_N/a0. k(p) = 4^-p 2/((1-p)(2-p)) (ball), 4^p (1-p)(1-4p^2)/cos(pi p) (poisson),
C (2pi/(2-p))^(3/2) (b/2)(b/2)^(p-3/2) Gamma(3/2-p), b = (1-p)/(2-p) (gauss). H - 1 is the inverse Mellin transform of (transform of nu-1)/k. In all three u H(u) rises everywhere (`windows.out`).
The three were chosen to span edge sharpness and tail length. No fourth window will be added after a number; if one is, it is counted and called post hoc.

**L** = the same with H = 1 for R < L* = 24 pc, run for the ball, and for the other two as information (their R is a scale, not an edge).
Members: P-ball, L-ball, S-gauss, S-poisson (L-gauss, L-poisson beside them).

## Mass models and sums

- SPARC as in QX8: stars exp(-|z|/z_d) with z_d = 0.196 R_d^0.633, SB profile log-linear and continued to 6 R_d; bulge spherical from Vbul with 1.4 U; gas in flat annuli, sech^2(z/0.15 kpc), masses by
  non-negative fit to Vgas^2. The Newton basis is this lane's own direct sum, not QX8's grid. T = log10(g_window/(nu g_N)) at QX8's five U nodes goes to SPD1's `grade_set`.
- Only the extra part (H - 1) is summed over windows; Newton is added directly. **Control N:** H = 1 through the same nodes against the direct Newton pull: within 2 per cent at 95 per cent of radii.
- **Control P:** a point mass and a Plummer sphere: point mass within 0.002 dex of the law. **Control Q:** all node counts and tables refined about 1.5 times on every 15th galaxy: |change of T| <= 0.005 dex at 95 per cent of the points.
- **Control A:** SPD1's grader on QX8's AQUAL parts returns 0.0560 / +0.170 (canonical), 0.0558 / +0.090 (alt).
- If N, P, Q or A fails there is no word for that member.
- **MUTATE:** H - 1 multiplied by 2/3 (deep constant 3/4 changed to 1/2): control P must fail or a word change; exit 1.

## Words

G10a: rms <= 0.0660 and median U 0.50 to 0.80. G10b: |tilt| <= 0.15. DISCS FIT (both) / G10a ONLY / DISCS FAIL (everything else, G10b alone included), per member and footing. RESOLVED if the bootstrap sd of the tilt is below 0.075.
The lane's word is P-ball's. A disc shape S passing where P fails is reported as such, not as the lane's word.

**Sun (G16 as PSR1):** the window field at the Sun and at PSR1's pulsars on its census rows; its grader's rule, |D| >= 4 on every row and mass; K_z printed beside AQUAL and the predicted halo. **G12:** the window curve in the plane on CFG553's sealed
baryons (McMillan, stars x 0.895 to 1.105, gas held) put where form B's RM-v curve stands in MGR1's `g12_rule.py`, published measurements only; votes per row. Both are information: G16 and G12 are gates of form B.

Expected: P-ball G10a ONLY 0.65; S-gauss further from the tilt line than the ball 0.5; no window DISCS FIT on canonical 0.75; pulsars read HALO PREFERRED 0.8.
