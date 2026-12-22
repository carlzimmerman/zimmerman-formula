# HSX2 CANDIDATES: a stabiliser other than a constant -lambda K^2 for model A. Written before any number of this lane

Information only. Adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED; model A's l_lo, l_hi, X_c FITTED or
CHOSEN as SHO31 counts them. Footings (canonical 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled. No particle. Binding file:
`../FROZEN_CRITERIA.md`. SHO lanes are read only. Not blind: SHO25, SHO30, SHO31, SFR1 (with A2-A5), C5_health, FMC2, HSX1's
headline are read. Numbers below marked "expect" are orders of magnitude read off the record, not computed here.

## 1. The working model (premises, stated)

Per Fourier mode on a frozen background, c = 1, units of SHO30 (M = 1):

    L = A(k) zdot^2 + (1/2) a(k) phidot... written L = A z'^2 + (a/2) pi'^2 + 2 k^2 pi' z + k^2 z^2 - (b/2) pi^2,  A = (2 + 3 lam)/lam

- z: curvature on the clock's slices; pi: the clock's displacement; this is SHO30's reduced action at H = 0 (premise P1, derived
  there with sympy from the covariant action), extended by the tilt term -(b/2) pi^2 of the clock's charge (premise P2, GMA1 /
  SFR1: b = Pi k^2, Pi the filtered phantom density, negative in the equatorial band of B2).
- The law plus the unfiltered mixing reduce to an acceleration coefficient a = alpha_F k^2, alpha_F = 2 w F^2/(1 + w F^2)
  (to be derived here with sympy by eliminating chi from k^2 (phi - chi)^2 + w k^2 F^2 chi^2).
- Clock-borne K(Q) charge: a -> a + 2 mu^2 (SHO30's substitution alpha -> 2 + 2 mu^2/k^2, checked there against C5 to 1-2 %;
  premise P3). Used for the infrared dispersion only: the frozen model does not reproduce form B's static limit with K(Q), so
  static and moving-body numbers of clock-borne variants are not taken from it.
- Static limit of the same model: G_eff(k)/G = 2/(2 - alpha(k)) with alpha(k) = a(k)/k^2 (to be checked against SHO30's
  moving-source solution at v = 0).
- Expected exact dispersion: a A W^2 + (a k^2 - b A - 2 k^4) W - b k^2 = 0, W = omega^2 (sympy). Controls inside it:
  lam -> 0 gives W = b/a (SFR1's pencil); b = 0 gives SHO25's W = lam(2 - alpha)k^2/(alpha(2 + 3 lam)); clock-borne,
  alpha = 2 gives SHO30's W = -lam mu^2 k^2/((2 + 3 lam)(k^2 + mu^2)).

Rates are printed in units of the record's unfiltered class: rate_0^2 = |Pi|/alpha_unf (SFR1: about 1.0 Myr at the Sun's
band, GA canonical). Grading (frozen section 3): a rate unbounded in k = UNSTABLE. A bounded rate in a bound system passes if
it is no faster than the unfiltered theory's charge mode (the record's class) for that mode, and no faster than ordinary
clumping there for any NEW mode that the stabiliser itself brings (this split is my reading of the frozen line and is printed
with both readings where they differ). FRW: no faster than max(H, clumping with G(1 + W)).

## 2. Candidates and what I expect

| id | stabiliser | carrier | expectation before numbers |
|---|---|---|---|
| C0 | constant -lam K^2 (control) | clock-borne | must come out UNSTABLE at long waves, rate mu sqrt(lam/(2+3 lam)) |
| C1 | none (control, SFR1) | either | UNSTABLE, rate^2 = |b|/a unbounded as F -> 0 |
| C2 | constant -lam K^2 (SHO30's cure, reference) | separate dust | bounded: the large-k root tends to Pi/2 |
| S-a1 | sigma l_s^2 (D_i A^i)^2, lam = 0 | clock-borne | adds 2 sigma l_s^2 k^4 to a only. At lam = 0 the identity rate^2 = |Pi|(1 + W(k))/(2 W(k)) (W(k) the static extra pull at that k) should hold for ANY addition to a: a screen (W -> 0 at Solar-System k) forces a large rate. Expect NO-GO through G9 (alpha1 = -4 alpha <= 1e-4) or G3 (Saturn). sigma > 0 also puts a static pole where alpha(k) = 2; sigma < 0 is a ghost |
| S-a2 | "positive gradient term on the clock's charge" | clock-borne | to be shown: in foliation-invariant terms without K the khronon enters only as pi' (through N, A, Q), so nothing at lam = 0 adds to b; the only lowest-order sources of +k^4 pi^2 are K^2 (lam) and K_ij K^ij (beta). beta changes the tensor speed (c_T^2 = 1/(1 - beta), BPS), G4 caps it near 1e-15; expect it below what B2 needs and, clock-borne, the same infrared sign as lam |
| S-a3 | filter floor: F -> f_inf > 0 (law not fully off at short waves) | either | inside S-a's identity: expect G1/G3 to force f_inf^2 below about 1e-4 and the rate about 100 times the class |
| S-b1 | scale-dependent lam(k) = lam_g (k/k_g)^(2n): n = 1 is lam_g l^2 (D_i K)^2, n >= 1 K(-l^2 Delta)^n K; also any positive function of k | clock-borne | expect NO-GO for every function of k alone: at the same k the B2 cure needs lam(k)(ck)^2 >~ |Pi_B2| and FRW needs lam(k)(ck)^2 <~ 2 H0^2; |Pi_B2|/H0^2 expect about 1e7-1e8 |
| S-b2 | as S-b1, lam keyed also on the smoothed field X (zero on the web, on at B2) | clock-borne | the mode mu itself then grows in B2 at rate^2 >= about |Pi|/2 (k below mu): expect faster than local clumping by about 25 (strict reading) though inside the unfiltered class; depends on mu_K (form B's adopted 1e9 per Mpc; the floor 8.89e6 printed) |
| S-b3 | as S-b1 | separate dust (SHO30's S1) | Minkowski health as SHO30 with lam -> lam(k); static limit unchanged (model A's numbers carried). Expect the web growth (G14) can be kept standard with lam small at k <= 0.2/Mpc while galaxies (k ~ 10/Mpc) get lam >= 9.2e-4 / 8.1e-3; the double count (G10, G11, G13) stays, it does not depend on lam. Risk: (D K)^2 is physical, lam grows as (1+z)^2 at fixed comoving k, so the law may switch on early (CMB) |
| S-c1 | filter on the clock's charge too | either | carried from SFR1 A2 (CHARGE FILTER CHANGES THE LAW); plus S-a's identity at lam = 0 |
| S-c2 | polynomial filter (P_p) plus a stabiliser of high order | either | with lam: as C2 (filter shape does not matter once lam cures); with lam = 0 and an a-term of order k^(2+4p): inside S-a, static W(k) grows at short waves, G3 fails |
| S-x | literature: projectable Horava / mimetic cures (Mukohyama; Ramazanov et al.; Langlois-Mancarella-Noui-Vernizzi on mimetic DHOST) | clock-borne | read on the web; expect the known statement that mimetic/projectable dust with a (box phi)^2 or K^2 term carries a ghost or gradient instability, no IR cure beyond tuning |

Backgrounds for each: uniform field; B2 (1 Msun in 2.32e-10 and 1.9e-10, Pi from SFR1's table); FRW with the web's field
(0.010 / 0.008 a0); a moving source (Sun 370 km/s; 600 km/s in 0.01 a0; 3000 km/s in 0.1 a0). k from 1/l to 100/l in B2.
A background not computed is listed.

## 3. Computations

- `hsx2.py` (sympy + numpy): the reduced elimination of chi; the dispersion; the static G_eff; the lam = 0 identity; the
  moving-source response with lam(k); the operator list for S-a2 (khronon content of N, A_i, K, K_ij for t -> t + pi(t, x) in a
  weak-field metric, to second order, sympy); S-a1 and S-a3 numbers against G9 and G3; S-b1 ratio and S-b2 bound, both
  footings, both B2 fields, mu at 1e9 and 8.89e6 per Mpc; S-b3: Minkowski health scan k in [1/l, 100/l] and galaxy k, moving
  bodies, and growth on FRW with SHO30's machinery (copied) at lam(k, a) (approximation: SHO30's constant-lam reduction with the
  instantaneous lam and a standard background; if a sympy reduction with the (D K)^2 term is obtained it replaces this).
- MUTATE=1: the stabiliser of the best candidate dropped (lam_g = 0); the word must change and the script exit non-zero.
- Lean `HSX2.lean`: the lam = 0 identity; the no-common-window inequality of S-b1; the sign of the static pole for S-a1; the
  G4/beta comparison; arithmetic on the deciding numbers. `HSX2_MUTATE.lean`: each statement altered so it fails.

Words per candidate: HEALTHY / NO-GO (class) / CONDITIONAL (one premise) / NOT EVALUABLE (what is missing). Lane word: the
best candidate's word with the class of what was closed.
