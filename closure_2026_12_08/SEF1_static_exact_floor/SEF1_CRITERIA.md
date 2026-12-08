# SEF1 frozen criteria: a floor for the filtered khronon that keeps SFA1's static law exact

Written 2026-12-08, before any SEF1 script or number. Committed alone. Opened on Carl's words "Yes, freeze it", in reply
to JPK1's closing offer of a lane that looks for a covariant placement of the floor that keeps SFA1's law exact, or a
speed-giver other than delta_alpha.

Information only: adopts nothing and changes no gate word (G8 stays as recorded). kappa = 1/2, 5.41 and ell FITTED.
Footings never pooled. No particle is used. **No new fetch without Carl's typed GO.** The papers JPK1 fetched (BPS 2011,
Blas-Sanctuary 2011, Jacobson 2014) are already on the record through JPK1's FETCH_AND_DEPARTURES.md and may be used.

**Not blind.** Read before writing:
- JPK1's RESULT (origin f5370bb11e). On the frozen reading, delta_alpha |A|^2 bends the law to
  Phi = phi_N (1 + F m F) / (1 - delta_alpha (1 + F m F)), and delta_alpha = 0 has infinite speed. On the post hoc
  reading, a window carried by lambda_s K^2 with any delta_alpha > 0.
- JPK1's frozen-Fourier system: fields Phi, chi and a = xi-dot, with A = grad(Phi - xi-dot). Statics use the phantom
  response m and dynamics use the second variation w.
- FSY1's D1 and JPK1's MUTATE: a floor filtered like W gives back the 1/F growth.

## 1. Question

Is there a term, built from the theory's own covariant objects, that does both of these?
- **(K)** It puts an unfiltered floor under the clock's kinetic symbol: lim_{F -> 0} K_kin / k^2 > 0, so the speed
  is finite.
- **(S)** It leaves SFA1's static law exact up to a constant G rescale, for every m and F.

## 2. The family (frozen)

Frozen-Fourier, one k, units 4 pi G = 1, added to SFR1's filtered C5 at mu_K = 0. Let:
- P = Phi - a, the potential of A;
- E = Phi - a - chi - w F^2 chi, the linearised residual of chi's field equation. Its static, nonlinear form vanishes
  identically on the background, so E is a covariant object of the theory: the chi equation itself.

The candidate term is delta k^2 q(P, chi, E) times (k ell_*)^(2n), with n in {0, 1, 2}. Here q is a general real
quadratic form in (P, chi, E), with six coefficients. Each coefficient is c0 + c1 F^2: a constant plus a part filtered
like W.

The n >= 1 powers are higher spatial derivatives at a new length ell_*, of the M_*^-2 a_i Delta a^i kind in BPS's
(2.6). They are the "speed-giver other than delta_alpha". Because (S) and (K) must hold at every k, each power is
tested separately.

Not in the family, and stated as such:
- new degrees of freedom (a second clock or field);
- non-covariant pieces, such as a bare |grad xi-dot|^2;
- BPS's model III lapse kinetic term lambda_1 N-dot^2. BPS find it pathological; it is information only.

## 3. Stage A, sympy (no fetch)

For the general member, the script derives:
- **(S)** the static solution (a = 0) and the condition on the coefficients under which Phi / (phi_N (1 + F m F)) is
  independent of m and F, identically as a rational function;
- **(K)** the kinetic coefficient K_kin after eliminating Phi and chi exactly (as GMA1 and JPK1 do), and its limit
  F -> 0;
- **(H)** no ghost, K_kin > 0 for every F in (0, 1];
- the solution set of (S), (K) and (H) together, as a statement about the coefficients.

The script also checks the by-hand argument of section 7 symbolically, member by member:
- the E^2 member alone (S holds, K fails);
- P^2 alone, which is JPK1's member (K holds, S fails);
- (P - c chi)^2 for symbolic c.

**Controls.** A failed control makes the word NOT EVALUABLE.
- **KS1:** with delta = 0, SFR1's law, K_kin = k^2 w F^2 and omega^2 = rho~ / (w F^2).
- **KS2:** the P^2 member reproduces JPK1's A1 and A3 exactly.
- **KS3:** the E^2 member's static solution equals SFA1's law exactly. This is the positive control for (S).
- **KS4:** on 200 random numeric draws of the coefficients, the general symbolic K_kin matches a direct numerical
  elimination (linear solve) to 1e-10 relative.

## 4. Stage B and C, only if a member passes (S), (K) and (H)

JPK1's rows run on that member, unchanged, with lambda_s K^2 beside it as in JPK1 and the same grid and band:
- H1, H2 and H3;
- S1, now strict and expected to pass by construction;
- L1;
- P1, P2 and C1, with the fetched beta = 0 formulas. They apply only if the member's static and slow-motion sector
  maps onto the khronometric (alpha, lambda') at Solar System wavenumbers, where F = 0. The script states the map. If
  no map exists, P1 and P2 read NOT GRADED.

## 5. Words

| word | condition |
|---|---|
| **A STATIC-EXACT FLOOR EXISTS** | some member passes (S), (K) and (H) for some n. Beside it, the JPK1 rows' word on that member: A JOINT WINDOW EXISTS or NO JOINT WINDOW IN THIS FAMILY, per footing |
| **NO STATIC-EXACT FLOOR IN THIS FAMILY** | no member passes (S), (K) and (H) for any n |
| **NOT EVALUABLE** | a stage A control fails |

The word is per footing for stages B and C. Stage A is footing-free: w, m and F stay symbolic.

## 6. MUTATE and Lean

- **MUTATE:** drop (S). The search must then find a floor: JPK1's P^2 member must pass (K) and (H). The word must read
  A STATIC-EXACT FLOOR EXISTS in the mutant, which proves that the search can return a yes.
- **Lean:** `SEF1.lean` re-derives the word from integer flags: the count of members passing (S), (K) and (H) for
  each n. It must exit 0. `SEF1_MUTATE.lean` claims the other word and must exit 1.

## 7. By hand, before any number

- **(S) forces the static block to vanish.** On a static solution, the term's first variation must vanish for every
  m and F. Up to the allowed constant rescale, that needs its static part to be built from the chi equation's residual
  E alone. Any P or chi piece has static part Phi - c chi, which is nonzero on Phi = (1 + F m F) chi unless c tracks m.
- **E^2 floors nothing.** At F -> 0, E = P - chi. Chi enters only through P - chi, so it absorbs both the C5 mixing
  and E^2. K_kin then goes to 0 as w F^2 times a constant.
- **Cross terms bend the law.** E P and E chi have nonzero first variation on the static background, through P and
  chi.
- **Higher powers change nothing.** Each n repeats the same algebra at a different power of k.
- **Guess:** NO STATIC-EXACT FLOOR IN THIS FAMILY. The trade JPK1 met would then be structural: in this family, a
  covariant floor that keeps the clock's speed finite must bend the static law, at the size delta x m F^2.
- **Risk:** the allowed constant rescale. A tuned P^2 + P chi + chi^2 combination could give a constant rescale
  identically. Stage A tests exactly that.

## 8. What SEF1 does not do

- It builds no nonlinear action beyond the statement that E is the chi equation's residual.
- It does not test new fields, and it does not refit DR4.
- If the word is NO STATIC-EXACT FLOOR, the follow-up is a decision for Carl. He could accept a bent law of size
  delta x m (JPK1's post hoc window has it at 1e-3 or less at y = 1e-4), or open a lane on a new degree of freedom.
  Neither is adopted here.
