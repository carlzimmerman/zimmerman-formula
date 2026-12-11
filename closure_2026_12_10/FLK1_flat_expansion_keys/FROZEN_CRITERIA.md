# FLK1 frozen criteria: expansion keys that are flat at rest

2026-12-10. Committed alone before any script, Lean file or graded number. Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; not theory closed.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Cold dark energy.

## 0. Question

TKS1 closed (under its addendum) the smooth expansion-keyed stiffness m(theta_e) with m'(0) = 0 and m''(0) > 0, and
left outside: keys flat to second order at rest (m''(0) = 0), such as theta_e^4, and keys that are constant on a
plateau around rest. For such a key the linear theorem about an exactly static zone says nothing: the key is inert
there. This lane asks what happens as soon as the clock in a zone where the law is on has any expansion at all,
and whether any twice-differentiable key can avoid it.

## 1. Object and the lead's derivation (to be checked independently; say so plainly if any part is wrong)

The Lagrangian of TKS1 (1+1): cold term K rho^2 / (2 m(theta_xx)); TKS1's Lean equations hold for any smooth m.
- Integrating out rho (the lock) the cold term is m(theta_e) S^2 / (2K). Its second variation in the clock's
  expansion at fixed S is (l_2 / 2)(delta theta_e)^2 with l_2 = m''(theta_e) S^2 / (2K): a gradient energy of the
  wrong sign wherever m'' > 0. The cross term m'(theta_e) S delta S delta theta_e / K is a total derivative at frozen
  coefficients.
- Linearising the full equations about any smooth solution (moving or not), with perturbations exp(i k x + sigma t)
  and frozen coefficients, sigma = -i k v + s k: the leading coefficient in k of the determinant vanishes exactly when
  s^2 = (W''(P) - K) m''(theta_e) S^2 / (2K) = D l_2, with no m' and no background gradient in it. So where the law is
  on (D > 0), S != 0 and m''(theta_e) > 0 the system is of elliptic type: growth at sqrt(D l_2) k, unbounded in k.
  This is local: it needs the value of theta_e at the event, not a static background.
- Any key that is softer on the z 2 mean than at rest has such values: if m'(a) = 0 at the rest point a and
  m(theta_1) > m(a) for some theta_1 > a, then m''(theta_c) > 0 for some theta_c in (a, theta_1) (two uses of the
  mean value theorem), and on a whole interval if m'' is continuous. Call the set {m'' > 0} the band.
- A clock that is now at rest in a held zone had theta_e = 3 H(t) > theta_1 early on, and theta_e is continuous along
  its flow line, so it took every value in between: it crossed the band, for a time interval of positive length.
- For the power keys m_0 + c theta_e^(2n+2), n >= 1, the band is every theta_e != 0.

## 2. Lean targets (file FLK1.lean, namespace FLK1; imports TKS1)

- F1 `convex_point`: m, m1, m2 real functions with m' = m1 and m1' = m2 everywhere; m1 a = 0; a < theta_1;
  m a < m theta_1. Then there is theta_c with a < theta_c < theta_1 and 0 < m2 theta_c.
- F1b `convex_band`: if moreover m2 is continuous, there are p < q with a < p, q < theta_1 and 0 < m2 on (p, q).
- F2 `band_rate_unbounded`: K > 0, D > 0, Nb > 0, S != 0, 0 < m2 theta_c: for every M there is k with
  M < sqrt(D ((m2 theta_c * S^2 / (2K)) k^2 - Nb)) (from TKS1's `layout_rate_unbounded`), and F2b `band_mode_grows`:
  TKS1's growing pair with l_2 = m2 theta_c * S^2 / (2K).
- F3 `power_key`: for n : Nat and c > 0 the key m(x) = m_0 + c x^(2n+2) has first derivative c (2n+2) x^(2n+1), second
  derivative c (2n+2)(2n+1) x^(2n), m'(0) = 0, m''(0) = 0 when n >= 1, and 0 < m''(x) for every x != 0.
- F4 `held_zone_crossed_band`: the hypotheses of F1; theta_e continuous on [t_1, t_2], t_1 < t_2, theta_1 <= theta_e t_1,
  theta_e t_2 <= a. Then there is t with t_1 < t < t_2 and 0 < m2 (theta_e t).
- F4b `held_zone_time_in_band`: with m2 continuous as well, there are t and delta > 0 with t_1 < t < t_2 and
  0 < m2 (theta_e s) for every s in [t_1, t_2] with |s - t| < delta.
- F5 `plateau_inert`: if m2 theta_c = 0 the mode system is TKS1's `layout_stable_without_key` (stated with
  l_2 = m2 theta_c * S^2 / (2K)): on a plateau the key does nothing, good or bad.
- Twins, each must fail (exit 1) on the planted claim only: M1 F1 without the hypothesis m a < m theta_1; M2 F3
  claiming 0 < m''(0) for n >= 1; M3 F2 replaced by a bound on the rate; M4 F4 concluding 0 < m2 (theta_e t) for
  every t in [t_1, t_2].
- If F4b cannot be closed, say so plainly; F1 to F4 and F5 still stand. No silent weakening.
- Rules: standard axioms only, 0 sorryAx, no quantity defined as its target, never import ChainCert or bare Mathlib,
  lakefile.toml untouched, lean binary called directly, LEAN_NUM_THREADS=2, the chain FPC1_A6, DJN1, DJN1_A1, TKS1
  rebuilt from source into the temp dir as TKS1's build script does. Outputs `flk1_axioms.out`, `flk1_twins.out`.

## 3. Numbers

- N1 (sympy; method fixed): from the 1+1 Euler-Lagrange equations with general smooth m and W (as in
  `tks1_sympy.py`), linearise about an arbitrary smooth solution, substitute plane waves with frozen coefficients
  (background values and background derivatives are independent constant symbols), eliminate delta rho with the
  lock, take the determinant of the 3 x 3 system in (delta theta, delta P, delta Phi), set sigma = -i k v + s k and
  read the leading coefficient in k. Also: the second variation of m(theta_e) S^2 / (2K) stated in section 1; the
  next-to-leading coefficient, printed; the three-dimensional leading coefficient if it follows the same way
  (otherwise written "not done").
- N2 key families, each with m(0) = mu_f^2 (1.00 canonical, 0.765 alt per Mpc) and m(theta_z) = (17.02 per Mpc)^2,
  theta_z = 3 H(z 2) on TKS1's background: Q4, Q6, Q8: m_0 + c theta^p, p = 4, 6, 8. PL1, PL3: m_0 for theta <= theta_p,
  m_0 + c (theta - theta_p)^3 above, theta_p = 1 H0 and 3 H0. SS: m_0 up to 3 H0, the quintic smooth step
  6 t^5 - 15 t^4 + 10 t^3 from 3 H0 to 6 H0, constant above. For each: the band (end points), the largest m'',
  J = integral over (0, theta_z) of sqrt(max(m'', 0)).
- N3 finite wavelengths: the full determinant of N1 (every subleading term kept), background from TKS1's N3 layout
  at the point (Sbar, Nbar, W'' = D + K, P from u, S_x = W'(P), N_x = dNbar/dr, rho = -m Sbar/K, v = 0), with the
  clock's expansion set to theta_c: the root sigma with the largest real part at wavelengths 1, 0.5, 0.25 kpc.
  Rows: key Q4, 6e10 Msun, r = 10 and 30 kpc, theta_c = 0.01, 0.1, 1 H0, both footings. Beside each: sqrt(D (l_2 k^2 -
  Nbar)).
- N4 information, no gate (a rate that grows with k has no natural wavelength, so no line is drawn): for Q4, Q6,
  Q8, three masses, r = 10 and 30 kpc, both footings: the expansion theta_tol at which l_2 k^2 = Nbar at wavelengths
  0.1, 1, 10 kpc, in units of H0, and eps_tol = theta_tol / (3 Omega), Omega^2 = D Nbar (the relative displacement
  amplitude of the layout's own oscillation that reaches it). For PL1, PL3, SS: the largest sqrt(D l_2) k in the
  band at 1 kpc wavelength with the held zone's D and Sbar (6e10 Msun, r = 10 kpc), labelled as a scale; and
  E = k sqrt(D Sbar^2 / (2K)) J tau / theta_z with tau = 1 Gyr at 1 kpc wavelength for every family, labelled
  illustrative (a clock slowing uniformly from the z 2 mean to rest in 1 Gyr with the end state's D and Sbar).
- Known answers (all must pass before a gate is read; methods and precisions fixed here):
  KA1 N1's leading coefficient is zero exactly when s^2 = (W'' - K) m'' S^2 / (2K): the symbolic difference
      simplifies to 0, and the leading coefficient contains neither m' nor any background-derivative symbol.
  KA2 static limit: with the quadratic key of TKS1 and theta_c = 0 the rate formula sqrt(D (l_2 k^2 - Nbar))
      reproduces the 36 e-fold numbers of `tks1.json` (N4) to 1e-9 relative, reading Nbar, W2, Sbar, m2 from it.
  KA3 the Q4 key reproduces TKS1's beside row (ii) (`tks1.json`, theta_c in s^-1, four values) to 1e-6 relative.
  KA4 each family: m(0) = m_0 and m(theta_z) = (17.02 per Mpc)^2 to 1e-12 relative; m'(0) = m''(0) = 0 exactly; for
      PL1, PL3, SS the one-sided values of m, m', m'' agree at every join (symbolic, exactly).
- MUTATE (outputs `flk1_num_MUTATE.out`, `.json`; never the name of a Lean output): (a) the constant key in N3: at
  every row the largest real part at 0.25 kpc is below 1 % of the Q4 key's at the same row; (b) the flux term
  dropped from the theta equation in N1 makes the leading coefficient independent of m''; (c) Q4 with c reversed:
  at every row the largest real part at 0.25 kpc is below 1 % of the Q4 key's at the same row.
- One thread, nice -n 15; deterministic; wall time printed to the screen only.

## 4. Gates and words

- G-FIN (per footing): at every N3 row there is a root with positive real part at each of the three wavelengths,
  and the largest real part grows by a factor 1.6 to 2.4 at each halving of the wavelength.
- **ELLIPTIC BAND: SYMBOL EXACT** if KA1 holds. **GROWTH AT GALAXY WAVELENGTHS** (per footing) if G-FIN passes.
- Lean: **FLAT KEY THEOREMS PROVED** if F1 to F5 build on standard axioms, 0 sorryAx, twins fail as planted
  (**PROVED EXCEPT F4b** if only F4b is missing).
- Lane word: **CLASS CLOSED (twice-differentiable expansion-keyed stiffness, stiffer at rest; flat and plateau keys
  included)** if F1 to F4 are proved, the symbol is exact, and G-FIN passes on both footings. **OPEN (flat keys)** if
  N1 finds a different leading coefficient on a moving background (the type is not elliptic in the band) or G-FIN
  finds no growth. **NOT EVALUABLE** if a known answer fails.

## 5. Limits fixed in advance

- A local, frozen-coefficient, classical statement in the Newtonian weak field: where the system is elliptic the
  initial-value problem is ill-posed (rates unbounded in k). How much grows in a finite crossing depends on the
  small-scale content of the state and on any cutoff outside this action; N4 gives scales, not predictions.
- What CLASS CLOSED would mean: every twice-differentiable key that is softer on the z 2 mean than at rest has a
  band of expansions in which zones where the law is on are of elliptic type, and every clock now at rest crossed
  it. It would not say that a zone resting on a plateau is unstable (F5: the key is inert there).
- Outside: keys that are not twice differentiable; events where the law is off (the clock's acceleration is exactly
  zero) or S = 0; a covariant version; any regulator. The Lean mode theorems are algebra on the mode system; the
  mode system on a moving background rests on N1. F1, F3, F4 are statements about real functions.
- G11a stays FAILS; rule 6 stays an input; the card is unchanged.

## 6. Disclosed before freezing

- The lead's scratch runs, seen before freezing: a sympy determinant with the background's expansion, one
  background gradient (N_x) and m' kept gave the leading coefficient 2K s^2 = S^2 m'' (W'' - K) and next coefficient
  -2 s theta_e; its roots for Q4, 6e10 Msun canonical, at the N3 rows: 106.8 / 218.7 / 439.9 per Gyr (r 10 kpc,
  theta_c 0.01 H0, wavelengths 1 / 0.5 / 0.25 kpc), 1.10e4 / 2.20e4 / 4.41e4 (theta_c 1 H0), 40.8 / 82.1 / 164.3 (r 30 kpc,
  0.01 H0), each equal to the formula to four digits; with a constant key the largest real part was 0.53 per Gyr or
  less and fell with k. The lead expects CLASS CLOSED.
- TKS1's beside row (ii) (2.5e-3 to 2.7e-3 H0) was known. The lead's hand estimate: for the dwarf at 30 kpc the Q4
  key needs about 0.01 H0 before 1 kpc waves grow; higher powers tolerate more at a fixed wavelength.
- Read before freezing: TKS1's Lean file, result files and `tks1.json`; the record was searched for earlier flat or
  plateau expansion-key work (none found).
