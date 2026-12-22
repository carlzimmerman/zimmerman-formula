# NWT6 CANDIDATES: three-potential gravity (written before any NWT6 number)

Lane NWT6 of `../FROZEN_CRITERIA_NWT6.md`, which outranks this file. Information only; adopts nothing; changes no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings (canonical a0 9.3603e-11, alt 1.1312e-10) never pooled.

## Not blind (read before this file)

ARA3 LOCK_ESCAPES and family A's RESULT and scripts, HSX5 and SHO31 RESULT and scripts, the band solver, KT37's README, NWT's two
criteria files. No NWT6 number has been computed.

**Citation error in the criteria.** `../FROZEN_CRITERIA_NWT6.md` cites arXiv:2305.01589 for the three-potential theories. That paper
is Milgrom's generalised QUMOND (KT37's subject). The three-potential paper is arXiv:2305.19986 (as LOCK_ESCAPES has it). The class
meant is clear from the text; this lane uses 2305.19986 (page reading only, PROVISIONAL).

## The class

Potentials: phi (moves matter), psi (Newtonian), chi (auxiliary). a = grad psi, b = grad chi, in units of a0.

    L = -(1/8 pi G) [ 2 grad phi . grad psi - a0^2 F(a.a, b.b, 2 a.b) ] - rho phi
    lap psi = 4 pi G rho ;  div(dF/db) = 0 ;  lap phi = div V,  V = (1/2) dF/da

## To prove first (hand derivations, to be checked by computer algebra and by Lean)

- **P1, the ends are fixed.** Around a uniform field (a_e, b_e) the response of phi to a density wave with angle theta to the field is
  a function T(s), s = cos^2 theta. For every member T(0) = nu and T(1) = d(nu y)/dy, both fixed by the isolated law. So no member is
  isotropic, and the class does not contain ARA3's family A. For quadratic-order expansions T(s) - nu = s (p + q s)/(1 + rho s), with
  p + q fixed and p, rho free: the middle angles are NOT fixed by the isolated law. The L0 argument of LOCK_ESCAPES section 3 thus
  fixes the ends only.
- **P2, planets.** For an isolated body the extra pull of every member is (nu - 1) g_N. The criteria's law gives a0 at large g_N, about
  1e4 times the Saturn line (6.9e-15 m/s^2). A theory of the class has no length to remove it. Expected consequence: G3 fails for every
  member with this law unless the Galactic field changes the monopole at Saturn; that is computed for the best member, not assumed.
- **P3, G8.** The gradient matrix of (phi, psi, chi) has a zero phi-phi entry and a non-zero phi-psi entry: indefinite for every member.

## Members to be computed (the subclass where everything is linear Poisson solves)

    F = Q(a) + sigma |b - beta(a) a|^2 ,  sigma = +1 or -1, beta(a) one free function of |a|

- chi solves lap chi = div(beta a) (elliptic, unique solution). With u = b - beta a and J = d(beta a)/da:  V = nu a - sigma J u.
- For any round isolated body u = 0, so the law is exact for EVERY beta. beta = 0 is QUMOND.
- T(s) = nu (1 + L s) - sigma beta^2 n^2 s (1 - s), n = dln beta/dln a. Q2 and the boost are quadratic in beta:
  X = X_QUMOND + sigma <beta, M_X beta>. This is the lane's version of the suggested linear programme: a quadratic one. Step A finds
  M for a basis of beta in ln a and asks whether Q2 can be brought under its line with the band kept. Step B takes a smooth beta with
  few numbers.
- Smooth family for step B: beta a = C a^p / (1 + (a/a1)^m). At most 4 numbers (C, a1, p, m) and one sign.
- If this subclass fails: add weights C_par(a), C_perp(a) in front of the two parts of u (general quadratic form in b). If that fails
  too, the word can only be NO MEMBER with this class stated, or NOT EVALUABLE.
- AQUAL (F = 2 a.b - G(b)) is a member of the class and is computed as a control.

**Conditions on beta (all required):** p >= 3/4 (deep-MOND scaling: the new term is at most a^(3/2)); V -> a at large a; T(s) > 0 at
every field strength and angle (the response to any density wave stays attractive); |dln beta/dln a| <= 4 (no step function); radial boost
positive everywhere on the grid.

## Laws

- **Graded:** g^2/(a0 + g) = g_N, as the criteria say, nu = 1/2 + sqrt(1/4 + 1/y).
- **Information only:** the record's Route A kernel nu = 1/(1 - exp(-sqrt y)), with which the band and ARA2/ARA3's Q2 were computed.
  Used for the known answers. If a member passes step 2 with it, that is reported, but it changes no word (it is not the criteria's law).

## Grading

- Field: the actual field at the Sun, 1.778, 1.90, 2.32e-10; y_e from the law itself. One field for Q2 and binaries.
- Q2 = 3 C2 a0/r_M (ARA3's convention), line 5.2e-27 s^-2, at the origin and at Saturn's distance, larger one graded.
- gamma_v: Amendment 10's estimator (frozen wide_binary_pipeline; population, compositions, seeds and bias control of the band solver),
  with the full angle table B(y, theta) of the member. Bands at each field from HSX5's runs, base-seed construction: canonical
  1.1614-1.1814, 1.1439-1.1589, 1.1089-1.1189; alt 1.1917-1.2267, 1.1792-1.2067, 1.1292-1.1567.
- **Meets the band** = total-mass composition inside the band both at the base seed and as the 6-seed centre. The benchmark-corrected
  composition and HSX5's pipeline (S4, EXT, bins chi2 line 14.067) are printed beside for the best member; they are not in the criteria's step 2.
- The member is aimed at the middle of the registered band and at Q2 with margin, never at the DR4 central value (which is not used).
- A pass must survive a doubled grid (Q2 to 5 per cent, gamma_v to 0.005).

## Controls (known answers)

- K1 QUMOND, Route A, canonical, 1.778: |Q2| 2.4645e-26 (3 per cent). AQUAL: 3.189e-26 / 3.58e-26 (3 per cent).
- K2 the isotropic response (ARA3 A-iii-Q, not in the class): Q2 near 0; gamma_v 1.2576 / 1.3025 total-mass (0.006).
- K3 AQUAL Route A through this lane's estimator copy returns the band floors (0.005) at each field.
- K4 isolated round body: |V - nu a| <= 1e-6 for the member with beta on, from the field solve, not from the formula.
- K5 the far-field boost of the member equals the one from T(s) (1 per cent).
- K6 angular test after KT37: a spherical source gives no polar force; a second, independent evaluation of Q2 by direct volume integral.
- MUTATE: beta switched off (QUMOND) with everything else the same: the word must change; exit 1.

## Step 3 (only for members that pass step 2)

G3 first (Saturn 6.9e-15, Mars 1.40e-15 m/s^2, monopole and all multipoles that are not free fall). If G3 fails the word is PASSES STEP 2
ONLY (G3) and the other gates are commented on, not graded.

## Expected, written down now

A member passes step 2 (0.6); G3 then fails (0.97 given that). So PASSES STEP 2 ONLY 0.58, NO MEMBER 0.25, NOT EVALUABLE 0.15,
SURVIVES 0.02. If the band is met by choosing beta, BAND IS AN INPUT.
