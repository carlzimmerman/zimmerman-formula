# FLK1 verdict: expansion keys that are flat at rest

2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; not theory closed. Cold dark energy. Footings canonical / alt never pooled.
Criteria `FROZEN_CRITERIA.md` (committed alone before any script or Lean file). No addendum: every known answer
passed as frozen on the first graded run.

## Words

| word | value |
|---|---|
| Lean | **FLAT KEY THEOREMS PROVED** (F1 to F5 with F4b, 11 declarations, standard axioms, 0 sorryAx, four twins fail as planted) |
| symbol | **ELLIPTIC BAND: SYMBOL EXACT** |
| finite wavelengths | **GROWTH AT GALAXY WAVELENGTHS** on both footings |
| lane | **CLASS CLOSED (twice-differentiable expansion-keyed stiffness, stiffer at rest; flat and plateau keys included)** |

## Findings

1. **The type is local (sympy, 22 of 22).** Linearising the full 1+1 equations about an arbitrary smooth solution
   (velocity, expansion and time dependence kept, every background derivative its own symbol), the determinant's
   leading coefficient in k is -2K m^5 [ s^2 - (W'' - K) m''(theta_e) S^2 / (2K) ], with no m' and no background
   derivative in it; a second route (the weighted principal part) gives the same coefficient. So where the law is
   on (W'' > K), S != 0 and m''(theta_e) > 0, the system is of elliptic type: growth at sqrt(D l_2) k,
   l_2 = m'' S^2/(2K), unbounded in k, whatever the background is doing. To next order the rate is s k - theta_e.
2. **No key avoids it (Lean F1, F1b).** If m' = 0 at the rest point and m is larger anywhere above it (the z 2 mean
   must be softer than a held zone), then m'' > 0 at some expansion in between, and on a whole interval when m'' is
   continuous. For the power keys m_0 + c theta^(2n+2) the band is every theta != 0 (F3).
3. **Every held zone crossed it (Lean F4, F4b).** A clock whose expansion falls continuously from the mean's value
   to rest is inside the band at some time, and for a time interval of positive length.
4. **Growth shows at galaxy wavelengths (gate G-FIN, both footings).** Full determinant, quartic key, 6e10 Msun,
   largest real part per Gyr at 1 / 0.5 / 0.25 kpc (canonical):

   | r | expansion 0.01 H0 | 0.1 H0 | 1 H0 |
   |---|---|---|---|
   | 10 kpc | 106.8 / 218.7 / 439.9 | 1101 / 2203 / 4407 | 1.10e4 / 2.20e4 / 4.41e4 |
   | 30 kpc | 40.8 / 82.1 / 164.3 | 411 / 822 / 1644 | 4110 / 8220 / 1.64e4 |

   alt: 107.1 / 219.0 / 440.3 and 41.9 / 84.3 / 168.7 at 0.01 H0, the rest in proportion. Every row equals
   sqrt(D (l_2 k^2 - Nbar)) to four digits; the rate grows by 2.000 to 2.047 per halving of the wavelength (line 1.6
   to 2.4). So a hundredth of the Hubble rate of expansion in a zone where the law is on is already enough.
5. **Three dimensions (sympy).** The leading coefficient has the same form with W'' replaced by the longitudinal
   stiffness 1 / (khat . H^-1 . khat), H the Hessian of W. Lead's remark, scratch only: for the law's W the Hessian
   has K/(1-u)^2 along P and K/(1-u) across it, both above K when the clock is accelerated at all (u > 0), so every
   direction is elliptic, with (stiffness - K)/K between u/(1-u) and u(2-u)/(1-u)^2.
6. **Key families (all matched to CTS1's window at rest and the forest floor on the z 2 mean, theta_z = 9.33 H0).**
   Band of expansions with m'' > 0: Q4, Q6, Q8: every theta != 0; plateau-cubic keys: above the plateau edge (1 H0,
   3 H0); smooth step: 3 to 4.5 H0. A zone with the end state's D and Sbar (6e10 Msun, 10 kpc) sitting in a plateau
   key's band would have rates up to 8.1e4 (PL1), 1.07e5 (PL3), 2.2e5 (SS) per Gyr at 1 kpc: a scale, not a prediction.
7. **Information, no line drawn (a rate that grows with k has no natural wavelength).** The expansion at which 1 kpc
   waves start to grow, canonical: Q4 2.4e-3 H0 (6e10 Msun, 10 kpc), 6.7e-3 H0 (1e9 Msun, 30 kpc), 7.4e-4 H0 (2e11 Msun,
   30 kpc); Q6 0.12 H0 and Q8 0.46 H0 (6e10 Msun, 10 kpc). As a relative displacement of the layout's own oscillation
   (expansion 3 eps Omega): 2.0e-6 (Q4), 9.9e-5 (Q6), 3.8e-4 (Q8) for 6e10 Msun at 10 kpc. Ten times shorter waves need
   ten times less (Q4). Higher powers tolerate more at a fixed wavelength, and none at all as k grows. SHL1 found the
   layout's oscillations never damp.

## Corrections to the lead's criteria text (none changes a gate)

- Section 1 called the cross term m' S dS dtheta_e / K a total derivative at frozen coefficients. That holds for the
  clock's part of dS only; the potential's part is not a total derivative, but it carries two derivatives against
  four and is subleading. The leading coefficient is as stated.
- Section 6 quoted the scratch's next coefficient as -2 s theta_e. That was unnormalised; with the leading coefficient
  written as s^2 - D l_2 it is +2 s theta_e (plus an imaginary term from background gradients the scratch did not
  carry), and the rate shifts by -theta_e.
- In three dimensions the coefficient is not literally the 1+1 one: finding 5.

## Flag, not interpreted

With the quartic key's sign reversed (m'' < 0, hyperbolic at leading order) one root still has a positive real part
of 0.125 to 80 per Gyr. It does not change with k and scales as sqrt(|m''|); it comes from an order-k^0 term in the
frozen background gradient, of the size a frozen-coefficient analysis does not control. The lane makes no claim
about concave stretches of a key. With a constant key the largest real part is -0.06 to 0.09 per Gyr.

## Independent checks by the lead

Lean rebuilt from source (exit 0; twins exit 1; outputs identical to the agent's). `flk1_sympy.py`, `flk1.py`,
`flk1.py --mutate` re-run: every output byte-identical. The lead's scratch determinant (written before freezing,
fewer background terms) gave the same leading coefficient and the same finding-4 numbers to four digits; the
lead's hand values for finding 7 (2.44e-3, 0.120, 0.462 H0; 2.0e-6) agree.

## What this says about the one-stiffness problem

With TKS1 this closes the expansion key for every twice-differentiable key, at the level of whether the equations
can be evolved at all: the key must be softer on the mean than at rest, so it is convex somewhere in between, and
every zone that came to rest passed through that stretch while the law was on. Stiffness keys graded so far:
cold density (OSP1), local density (OSP2), clock time (CTS1, SHL1), expansion (TKS1, FLK1), the dynamic join (DJN1).

## Limits

A local, frozen-coefficient, classical statement in the Newtonian weak field. Where the system is elliptic the
initial-value problem is ill-posed; how much grows in a finite crossing depends on the small-scale content of the
state and on any cutoff outside this action, and finding 7 and the scales in finding 6 are not predictions. A zone
resting exactly on a plateau is not called unstable (F5: the key is inert there). Outside: keys that are not twice
differentiable; events where the clock's acceleration is exactly zero or S = 0; a covariant version; any regulator;
anything nonlinear. The Lean mode theorems are algebra on the mode system; the mode system on a moving background
rests on the sympy symbol; the Lean equations are 1+1. G11a stays FAILS; rule 6 stays an input; the card is unchanged.

## Departures

Listed in `NUM_RESULT.md` (the background choices at the finite-wavelength point: static layout with the expansion
set by hand, as the criteria freeze it; the three-dimensional W written through its Hessian; the symbolic part of
KA4 run in the sympy script; two bug fixes before the graded run, no tolerance, row or gate changed) and
`LEAN_RESULT.md` (form only: the key's functions as explicit arguments; F3 split into four theorems).

## Files

`FLK1.lean`, `mutate/`, `build_flk1.sh`, `flk1_axioms.out`, `flk1_twins.out`, `LEAN_RESULT.md`; `flk1_sympy.py`,
`flk1_sympy.out`, `flk1.py`, `flk1.out`, `flk1.json`, `flk1_num_MUTATE.out`, `flk1_num_MUTATE.json`, `run_flk1.txt`,
`NUM_RESULT.md`.
