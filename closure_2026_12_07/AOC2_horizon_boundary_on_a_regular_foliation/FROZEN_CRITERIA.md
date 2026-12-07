# AOC2 frozen criteria: can a horizon / boundary ingredient make a0 come out of a calculation?

Frozen and committed before any candidate number is computed. Owner: OWNER_DECISION_2026-12-07e_AOC2_OPEN.md.
Conventions, footings, BAND [0.227, 0.607], the words (OUTPUT IN BAND, NO TUNED NUMBER / DECOY / TUNED / NO EQUATION /
DUPLICATE / EXCLUDED) and the lane words (FOUND / NONE / ONE CANDIDATE NEEDS A HEAVIER LANE) are AOC1's
(closure_2026_12_07/AOC1_a0_out_of_a_calculation/FROZEN_CRITERIA.md sections 0-2), unchanged.
h = c H_Lambda / a0; kappa_can = sqrt(8 pi/3)/h, kappa_alt = sqrt(8 pi Omega_Lambda/3)/h (Omega_Lambda = 0.685).

**Not blind.** Two pasted texts proposed: a "8 pi bulk obstruction" (I answered it: not a theorem, T1's kappa is continuous
in beta and reaches the band only at |beta| ~ 1e29), and horizon numbers h = 2 pi, 6, 3 sqrt 3, 8 pi / x_Wien
(Wien peak vs proper radius, 5.062). My hand expectations: on any regular (nowhere degenerate) foliation of de Sitter the
law's sector is off and no a0 enters (NO EQUATION); every LIKE-FOR-LIKE horizon matching gives h = 1 or pi/2 (DECOY); the
in-band numbers all come from MIXED matchings (a 2 pi on one side only, or a quantity evaluated where it is not defined).

## Added word (frozen here, for horizon matchings only)
- **MIXED**: the relation equates different kinds of quantity across the two horizons (a period with a radius, a
  circumference with a radius, a wavelength of one temperature with a length of the other horizon, a quantity evaluated
  at a radius where the space-time it belongs to has no static observer). A MIXED relation gets no grading word; its
  number is information. Like-for-like = the same quantity on both sides: temperature-temperature, Euclidean
  period-period, horizon distance-horizon distance (coordinate or proper, the same on both), thermal wavelength of
  T_U - thermal wavelength of T_dS (same definition), Newtonian acceleration at the horizon it belongs to.

## Candidates
**U1 BOUNDARY / Lambda-STATIONARITY ON A REGULAR FOLIATION.** The khronon must have a nowhere-vanishing gradient.
(a) Lorentzian de Sitter in flat, closed and open slicings with the comoving clock: compute the clock's acceleration
A_mu = u^nu nabla_nu u_mu (sympy). If A = 0, the law's sector J(A^2/a0^2) and any boundary term built from A vanish, the
Gibbons-Hawking-York term and the Euclidean action carry no a0: word NO EQUATION. H2 is automatic (no bulk change); printed.
(b) Euclidean de Sitter (S^4, compact): a smooth khronon on S^4 has critical points (extreme value theorem), so no
regular foliation exists; the static-patch foliation degenerates on the horizon 2-sphere (unit normal's acceleration
A = H^2 r / sqrt(1 - H^2 r^2) -> infinity, sympy). What remains is AOC1 T5: DUPLICATE (T5, NO EQUATION).
**U2 RINDLER - DE SITTER HORIZON MATCHINGS.** Like-for-like pairings, each solved for h: Unruh vs Gibbons-Hawking
temperature; Euclidean periods 2 pi c/a vs 2 pi/H; horizon distances c^2/a vs c/H; Wien-peak wavelengths of T_U and of
T_dS; proper distances to horizon (Rindler c^2/a; de Sitter static patch (pi/2) c/H). Expected DECOY each. MIXED list
(information): reduced Unruh wavelength 2 pi c^2/a vs c/H (2 pi); Wien peak of T_U vs c/H (7.951); Wien peak of T_U vs
(pi/2) c/H (5.062); mean-photon wavelength vs diameter (7.308).
**U3 NARIAI.** Schwarzschild-de Sitter f = 1 - 2GM/r - H^2 r^2 (c = 1): the Nariai mass (degenerate root) and radius
(sympy). Like-for-like: Newtonian acceleration G M_N / r_N^2 at its own horizon; static observer's proper acceleration
at r_N; surface gravity in the Nariai limit. MIXED (information): G M_N H^2 (at r = 1/H) with the sign of f(1/H) printed.
**U4 VERLINDE a0 = c H0 / 6.** No field equation of Form B produces it: NO EQUATION (in Form B); kappa printed as
information (h = 6 sqrt(Omega_Lambda) on H_Lambda).

## Controls (all must pass)
- KB1: the acceleration code gives the known static-observer values: Schwarzschild GM/(r^2 sqrt(1 - 2GM/r)) and de Sitter
  H^2 r / sqrt(1 - H^2 r^2).
- KB2: AOC1 KA4: h at kappa_can = 1/2 is sqrt(32 pi/3) = 5.7888.
- KB3: Nariai: M_N = 1/(3 sqrt 3 G H), r_N = 1/(sqrt 3 H) (Ginsparg-Perry 1983).
## Mutation
MUTATE=1 drops the 2 pi from the Rindler side only (period 1/a instead of 2 pi/a, temperature a instead of a/2 pi): the
U2 period and temperature pairings must move to h = 2 pi (IN BAND), showing the in-band 2 pi is a one-sided 2 pi.
## Lean
decide on integers: each like-for-like h (1, sqrt 3, pi/2) gives kappa_can^2 > 0.607^2 (with pi in (3.1415, 3.1416));
MUTATE file claims kappa_can(h = 1) <= 0.607 and must fail.
## Not covered
Non-local actions (Deser-Woodard, Maggiore-Mancarella), holographic screens with their own dynamics, anything with hbar
left over. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
