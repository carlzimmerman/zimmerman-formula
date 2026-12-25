# EWG1B: small ripples of the whole action on a patch where the push is on (blind second worker)

Order to run: `quad.py A`, `quad.py B`, `checks.py`, `check_drift.py`, `table.py` (python3, one thread).

## Way of working
Clock gauge tau = t. The full action is expanded by machine to second order in all fields (lapse, shift, metric, y, P,
both dusts). Two ways of fixing the space labels: A (metric = scalar + tensor part, both dusts move) and B (all six
space-metric parts free, calm dust labels the points). A flat patch with dust cannot stay at rest, so the background
is given a constant Lam that balances the lapse equation, and its slow start of falling (metric 1 + q t^2) is kept.

## Q1. Count
Degree in w of the determinant: 18 with the push on, 16 with it off (and 16 with the push on if k is exactly across P).
- both: 2 gravity waves + 3 motions for each of the 2 dusts = 8 pairs
- push on: ONE pair more, a scalar motion of space and clock, for every lam, lam = 0 included.
By constraints: 12 metric data per point; the three space constraints take 6. The lapse N stands linearly in the action.
Push off: H = 0 is a condition on the data and brings a second one, 12-6-2 = 4 data = 2 waves. Push on: H = 0 contains
D y and fixes y; D_i(N P^i) = N (f rho - nu) contains D N and fixes N. Neither limits the data: 12-6 = 6 = 3 pairs.

## Q2. The extra motion
Taking out y and P leaves in the action  -(P.D phi)^2-type terms, i.e. a term alpha (D ln N)^2/(16 pi G) with
alpha = - 2 (a0/c^2)^2 D^2 cos^2(th) / (g k^2),   g = cos^2(th) dD/dE + sin^2(th) D/E      (NEGATIVE, about 1e-14 or less)
w^2 = lam k^2 c^2 (2 - alpha)/(alpha (2 + 3 lam))  ->  - lam g k^4 c^2 / (2 (a0/c^2)^2 D^2 cos^2 th)   (small lam)
For lam > 0 it GROWS, rate proportional to root(lam) k^2: faster without limit for shorter waves, and near 90 degrees.
Densities drop out unless lam <~ 1e-14 (10 kpc): there lam -> about lam + 2 (4 pi G rho_calm/(k c)^2) y0/c^2.
lam = 0: this rate vanishes; the pair is still there. What is left (|w^2| 1e-23 to 1e-18 s^-2) hangs on the local value of
y, its slope, and the patch's own falling, so the patch as given does not fix it. See part B of table.out.

## Q3. Energy
Lam > 0: kinetic term positive, 2(2+3 lam)/lam zeta'^2/(16 pi G), same sign as gravity waves and dust; it is the
restoring (gradient) term that has the wrong sign. All 9 kinetic signs + at lam = 1e-3. lam -> 0: the kinetic term in
the momentum (proportional to lam) goes to zero; no definite sign (8 +, 1 - in the frozen form).

## Q4. With + c_a (D ln N)^2/(16 pi G)
alpha -> c_a + (the negative number above). Push off: w^2 = lam k^2 (2-c_a)/(c_a (2+3 lam)), the known scalar, reproduced.
Push on: still one extra pair, now stable with positive energy if c_a > 4.7e-14 (L/100 kpc)^2 at angle 0. Below that it grows.
With lam = 0 and c_a > 0 the push-off scalar has no speed either.

## Trap
A frozen patch (no falling) gives for lam = 1e-9 at 10 kpc w^2 = +2.0e-15 s^-2, even of the other sign. That is false:
it comes from a background that does not solve its equations (compare checks.py, frozen, with check_drift.py). With the
falling kept, A and B agree and w^2 is proportional to lam. For lam = 1e-3 frozen and full agree to all digits shown.

## Not sure of / left out
Random motions of the dust, background gradients (size 1/(k r)), and curvature of the real slice were not computed. The
background value of y was set to 0 (tested at +-1e-6). Terms t^2 in the background were dropped; they touch lam = 0 only.
As written the push drives calm dust apart (like charges): the calm-dust motion has w^2 > 0. That follows from W > 0.
Nonlinear fate, and whether the patch description holds at such rates, were not studied.
