PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA6 seed 4: infrared operators built from the Weyl tensor (audit by hand and sympy)

Criteria `CRITERIA.md` (bd21dc5c99), departure D1 (291a81610b) for the chi_W operator. Scripts `weyl_audit.py`
(-> `weyl_audit.out` / `.json`) and `weyl_chi.py` (-> `weyl_chi.out` / `.json`); twins `--twin` (`*_TWIN.out`). POST HOC,
information only. kappa = 1/2 and 5.41 FITTED; form B, rule 6 and P9 stay adopted. Adopts nothing.

## Verdict in plain words

1. **A Weyl operator in the action, C f(box) C.** It leaves the FLRW background alone (the Weyl tensor of flat FLRW is
   0 in all 256 components). But it does act around every mass, because a point mass has a nonzero Weyl tensor. At the
   order of a static weak field it only reshapes the spin-2 part of gravity, and that gives no acceleration scale:
   the pull stays proportional to M at every radius. A version with no ghost can only **weaken** gravity at large
   distance, never strengthen it. So it cannot give flat rotation curves. A version that strengthens gravity carries a
   negative-residue (ghost) spin-2 mode, and it breaks gamma = 1 and lensing-equals-dynamics wherever it acts. Seed 4 in
   this form **fails Tier 0 (ghost) or does nothing useful for galaxies (healthy)**.
2. **The pasted chi_W operator** (box chi_W = sqrt(C^2 + eps^2) - eps, feeding a0). It is a key on **potential depth**
   written covariantly: |chi_W| = 4 sqrt(3) (1 + ln(r / r_s)) |Phi| / c^2. The source falls as 1 / r^3, so the
   logarithm depends on where the source starts (r_s), which the operator does not fix. It adds four constants, and it
   still needs the law sector whose a0 it scales. FLRW is untouched. With eps > 0 it is silent at linear order, and with
   eps = 0 linear perturbation theory does not exist. It adds nothing that the record's depth-type rules (rule 6's
   dividing speed) do not already key on, plus a log of a size the operator leaves free.

## (i) FLRW background and linear perturbations

- sympy, flat FLRW in conformal time, full Riemann: **0 of 256 Weyl components are nonzero**, while R = 6 a''/a^3 is
  nonzero, so the check is not empty (`weyl_audit.out` line 3). The field-equation term of C f(box) C is linear in C,
  so the background equations are unchanged.
- Linear perturbations are **not** automatically harmless. The scalar-sector Weyl tensor carries Phi + Psi, and tensor
  modes carry h_ij. So the operator changes the spin-2 propagator on sub-horizon scales. In the two-pole family below,
  for k << 1/l: growth G_eff/G = (4A - 1)/3, lensing (Phi + Psi)/2 = A x GR, and slip Psi/Phi = (2A + 1)/(4A - 1).
  For example A 0.8 gives 0.733 / 0.800 / 1.182, and A 2 gives 2.333 / 2.000 / 0.714 (`weyl_audit.out`, last lines).
  These are harmless only at A = 1, which means no modification.

## (ii) Static weak field: point mass and disc

- Spin projectors (Stelle's decomposition), in units of GM/r: Phi = (4/3) H2 - (1/3) H0 and Psi = (2/3) H2 + (1/3) H0.
  The Weyl operator changes H2 only. Known answer: GR gives Phi = Psi = 1, and the Fourier transforms come out as
  1/(4 pi r) and e^(-mu r)/(4 pi r): PASS. Twin (spin-0 sign flipped): Phi = 5/3, Psi = 1/3, KA FAILS, so the twin bites.
  With f constant, the Stelle check recovers the known massive spin-2 ghost (residue -1).
- **Positivity.** If the spin-2 propagator is a sum of poles with positive weight, then
  r^2 g(r) / GM = int rho(s) e^(-sqrt(s) r) (1 + sqrt(s) r) ds, and d/dx [e^(-x)(1 + x)] = -x e^(-x) <= 0. So with
  rho >= 0 the quantity r^2 g / GM never increases with r: a healthy member can only weaken the pull at large r.
  Any long-range boost needs negative spectral weight somewhere, which is a ghost.
- Two-pole family, H2 = A + (1 - A) e^(-r/l), which is GR at short range. It is healthy only if A <= 1. Far-field
  values:

  | A | branch | G_dyn/G | gamma | M_lens/M_dyn |
  |---|---|---|---|---|
  | 0.5 | healthy | 0.333 | 2.000 | 1.500 |
  | 0.8 | healthy | 0.733 | 1.182 | 1.091 |
  | 1.25 | ghost | 1.333 | 0.875 | 0.938 |
  | 2 | ghost | 2.333 | 0.714 | 0.857 |
  | 5 | ghost | 6.333 | 0.579 | 0.789 |

- **No acceleration scale.** The theory is linear in GM at this order, so g is proportional to M at every r. A flat
  curve would need a log potential, which gives v^2 = GM / l, a slope of 2. The law's v^4 = G M a0 has slope 4, and
  would need l = sqrt(GM / a0): 0.39 kpc at 1e8 Msun and 9.45 kpc at 6e10 (alt 0.35 / 8.60), a factor of 24.5 apart.
  One constant l cannot serve both. A disc is a superposition of point masses, so the same holds for discs. The
  constants are A and l (two).
- An acceleration scale could only enter through terms nonlinear in C. The Weyl tensor of a mass is tidal (GM / r^3),
  so such a key would act on tidal strength, not on acceleration. The record killed a Weyl / tidal switch key as an
  enclosed-density key (`closure_2026_11_07/FA2_local_action_search/IDEAS.md`:98-99).

## (iii) Solar System and gravitational waves (healthy members, l >= 1 kpc)

- |delta g| at Mars and Saturn is at most 4.7e-20 m/s^2, against lines of 1.4e-15 and 7.0e-15. |gamma - 1| at 1 AU is
  at most 1.6e-9, against 2.3e-5. The massive mode's speed deficit at 100 Hz is at most 1.2e-28, against a window of
  3e-15. All pass, by margins of 1e5 or more: the Solar System does not constrain these members. They fail because
  they cannot boost galaxies, not because of local tests.

## The chi_W operator (D1)

- **The paste's identity HOLDS** (sympy, static weak field with Psi = Phi, to O(Phi^2)):
  C^2 = (16/3)(Phi'' - Phi'/r)^2, and a point mass gives 48 G^2 M^2 / (c^4 r^6). Twin (Psi = -Phi, conformally flat at
  linear order): C^2 = 0, so the identity fails and the twin bites.
- **Spherical solution** with |C| >> eps outside r_s: chi'(r) = 4 sqrt(3) GM ln(r / r_s) / (c^2 r^2), and
  chi(r) = -4 sqrt(3) (GM / c^2 r)(1 + ln(r / r_s)). So **chi / Phi = 4 sqrt(3)(1 + ln(r / r_s))**: potential depth
  times a log of a size. Stated settings:

  | system | |Phi|/c^2 | |chi| | ratio | ratio with r_s x 0.1 | radius where |C| = Lambda |
  |---|---|---|---|---|---|
  | dwarf (1e8 Msun, 1 kpc, r_s 0.3) | 4.8e-9 | 7.3e-8 | 15.3 | 31.2 | 68 kpc |
  | Milky-Way-like (6e10, 30 kpc, r_s 3) | 9.6e-8 | 2.2e-6 | 22.9 | 38.8 | 574 kpc |
  | cluster (1e14, 1 Mpc, r_s 50) | 4.8e-6 | 1.3e-4 | 27.7 | 43.6 | 6.8 Mpc |

  The paste's factor of 6 to 14 corresponds to r_s close to r. A factor of 10 in r_s moves the ratio by 2.3 x 4 sqrt(3)
  = 16. The operator leaves r_s free, so a forward prediction needs each object's inner source profile.
- **Compared with the record.** Rule 6's dividing speed v* = 668.5 / 807.9 km/s
  (`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`:40) is already a depth-type key
  (v^2 ~ |Phi|). PA3's oracle floor for its sorting family, X-COP rms 0.113 / 0.119 against 0.10, was for phase rules
  (rho > C sigma^n, g_N < g_c), not for an a0 boost. It is quoted for context and is not transferable as a number.
  chi_W adds a log of source size and four constants (beta, chi_0, q, eps). It needs the law sector it scales, so it
  inherits that sector's G0 standing (form B: G0 FAILS by the record).
- **Analyticity.** On FLRW the source is 0, so the background is untouched. At linear order with eps > 0 the source is
  delta C^2 / (2 eps), second order, so chi is not sourced at linear order. With eps = 0 the source is |delta C|: first
  order and not differentiable at 0, so linear perturbation theory does not exist.
- **A local action.** One exists in form: L = M_chi^2 [-(1/2)(d chi)^2 - chi J(C^2)] with J = sqrt(C^2 + eps^2) - eps,
  a right-sign kinetic term and a fifth constant M_chi. But the metric equations then gain fourth-derivative terms of
  the form grad grad (chi J'(C^2) C), and their size is set by M_chi. These terms were not computed, so the operator's
  G0, ghost and PPN cells read **NOT EVALUABLE** in this lane. A retarded box^-1 version does not come from an action.
- The architecture citation in the paste is "Deffayet & Woodard, arXiv:2512.10513": named in the paste, not checked.

## Words carried into the cascade

- W(A, l), healthy branch: Tier 0 PASSES (ghost, speeds, c_T, PPN). Tier 1 T1.cold FAILS (no cold component; FLRW
  unchanged). Tier 2: the pull is weaker than Newtonian beyond l, so galaxies are scored as at most Newtonian.
- W(A, l), ghost branch: Tier 0 FAILS (T0.ghost, by computation).
- chi_W: a key on the law sector; Tier 0 NOT EVALUABLE (metric back-reaction not computed). Reported, not searched:
  its constants (r_s per object) break the rule of zero per-object parameters unless r_s is fixed by a further rule.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
