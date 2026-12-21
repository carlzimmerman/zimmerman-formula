# NO-SELECTION

One way out passes every health test made here, and it leaves Delta free: an attractive scalar plus a repulsive vector
(M5f, M5g). Every other version fails, or lands on a fixed value outside the window. Nothing found fixes Delta. kappa = 1/2 stays
FITTED.

"Passes" means: static equations, short waves, the point-mass pull in the Solar System, equal fall of all bodies, and a rough
cosmology estimate. It does not mean a complete theory (see Limits). It also needs one equality put in by hand. Information
only. Adopts nothing.

## Every version

28 counted: 17 actions and 11 readings of M7.

| id | what was tried | healthy | Delta | fixed or free | verdict |
|---|---|---|---|---|---|
| M3a | many-valued W from one algebraic extra field | no: clock stiffness 2p' < 0 on the falling branch | any | free | fails health |
| M3b | W ends sharply at X | no: pull drops, same reason | gap(X) | free (X) | fails health |
| M3c | the extra field is an ordinary moving field | yes, but its pull never falls | infinite | - | MISS (kappa = 0) |
| M4a | L* term, smooth end or power tail | no, for any L* | finite | free | fails health |
| M4b | L* term, corner in the slope | only if the end is steep, or L* far above its window | finite | free (x1, w) | fails unless steep |
| M4c | L* term, sharp end | yes, with the end's place held fixed, up to about 1e12 solar masses | gap(X) | free (X) | incomplete: the place is not set by the equations |
| M4d | M4c with the place free to respond | no: wall unbalanced and unstable | gap(X) | free (X) | fails health |
| M5a | one separate elliptic carrier | yes | infinite | - | MISS (kappa = 0) |
| M5b | any number of scalar carriers | yes | infinite | - | MISS (kappa = 0) |
| M5c | source coupling depends on the field | not needed | undefined | - | fails Solar System; no single mu(x) |
| M5d | scalar + massless vector on baryon number | short waves yes | 2(1/c - 1) | free (c) | fails equivalence principle and cosmology |
| M5e | the vector gets a constant mass | short waves yes | same | free (c) | fails cosmology |
| **M5f** | quartic term instead of mass, coupled through the metric | **yes, at the level tested** | 2(1/c - 1) | **free (c)** | **NO-SELECTION** |
| **M5g** | M5f with a RAR-like scalar | **yes, at the level tested** | -0.4525 + 0.8388/c | **free (c)** | **NO-SELECTION** |
| M6a | mu > 1, clock form | no: stiffness across the field 2p/x < 0 | any | free | fails health |
| M6b | mu > 1, single static potential | static part only; its clock form is M6a | any | free | fails health |
| M6c | mu > 1 from two carriers | as M5f | 2(1/c - 1) | free (c) | NO-SELECTION |
| M7 | zero of energy at 10 other points, and c = 1 | not needed | see section 5 | fixed | MISS, all |

## 1. The health condition used, and its derivation

Clock action: (1/16 pi G)[K_ij K^ij - lambda K^2 + R + law(|a|)]. Take N = 1 + f, N_i = d_i B, spatial metric e^(2z).

1. The quadratic part for a plane wave is 3z'^2 + 2z'k^2B + k^4B^2 - lambda(3z' + k^2B)^2 + k^2(4fz + a f^2 + 2z^2).
2. Removing B and f leaves 2(3 lambda - 1)/(lambda - 1) z'^2 - 2k^2 z^2 (2 - a)/a (sympy).
3. For lambda > 1 there is no ghost, and the mode is stable exactly for 0 < a < 2.
4. The law's second derivatives are a = 2p' along the field and a = 2p/x across it.

So the clock needs p' >= 0 and p >= 0. This agrees with SHO2 section A2; I derived it again. It is a short-wave result with no
mixing into the background field.

## 2. M3: a many-valued W

**Yes, it comes from a legitimate action.** Take L = P.A - s|P| + G(s) with G' = p, and s an algebraic scalar.

1. Varying P gives s = |A|. Varying s gives |P| = p(s). Any p works, falling or not (`auxiliary_scalar_gives_any_law`).
2. Putting these back gives G(|A|): the J form again. Delta = 2G(infinity) is whatever was written in.
3. **The falling branch is unstable**, since there a = 2p' < 0.
4. Premise that kills it: s has no dynamics. If s is an ordinary field at rest at an energy minimum (M3c), then for each
   field strength it picks the largest L. The pull then never falls (`class_clock_driven_no_kappa`). With a coupling quadratic in
   the acceleration even the low-field law is lost, because mu can never rise (`class_dielectric_no_kappa`).

## 3. M4: can L* carry the stability?

With L*, one wave has 2/a = 1/p' + L*^2 k^2/2. On the falling branch health is exactly

    L*^2 k^2 / 2 > 1 + 1/|p'|      (`falling_branch_health`).

Only short waves are protected, and the protection is weakest where the slope is small.

**Smooth ends and tails (M4a).** The slope goes to zero at the edge, so the needed L* has no limit there. For a power tail near
a point mass this is certified: whatever L* is, close enough in, waves as short as any chosen fraction of the radius are
unhealthy (`tail_never_protected`).

**How large must L* be (M4b)?** Point-mass galaxy, kappa = 1/2, canonical footing, law kept to x1, then a cubic end of width w:

| x1 (a0) | w (a0) | L*, 1e9 Msun | L*, 1e10 | L*, 1e11 | L*, 1e12 |
|---|---|---|---|---|---|
| 5 | 98 | 1.1 kpc | 3.5 kpc | 11 kpc | 35 kpc |
| 28 | 53 | 0.32 kpc | 1.0 kpc | 3.2 kpc | 10 kpc |
| 45 | 19 | 57 pc | 0.18 kpc | 0.57 kpc | 1.8 kpc |
| 53 | 2.6 | 4.3 pc | 14 pc | 43 pc | 136 pc |

- The allowed window is 21.7 to 27.0 pc (canonical), 22.9 to 24.6 pc (alt). A gradual end misses it by a factor of about
  100 at 1e11 solar masses.
- The window protects only ends steeper than about 1.1 to 1.4 a0 at 1e11 solar masses, on either footing.

**Sharp end (M4c).** For X = 54.28 and L* = 21.7 pc a static profile exists. For 1e11 solar masses the pull goes to zero over
29 pc at 1.66 kpc. With the place where s jumps held fixed it is stable up to about 1e12 solar masses.

**What kills it (M4d).** Nothing in the equations holds that place.
- At every shared value of P the ended state has the lower energy (`no_balanced_wall`), so there is no balanced wall.
- Letting the place respond gives a negative mode for every mass tried. Its sign is secure; its size is not (coarse grid).
- Under P1 + P2 the law state at zero field lies above the ended state by gap(X)/2 = 50.3.

X was free throughout.

## 4. M5 and M6: other carriers

### The general theorem

Let the static state minimise E - y q, where y = gN is the source flux and q the pull. Compare the states at y1 < y2, using
each as a trial for the other, and add: (y2 - y1)(q2 - q1) >= 0. **The pull cannot fall.** This holds for any number of fields
and any non-linearity (`min_state_pull_rises`, `class_carrier_no_kappa`). It covers one elliptic scalar, the static scalar of
the Skordis-Zlosnik theory (its static equation is quoted from memory, not re-derived), and many scalars.

**M5c.** If the source term is B(phi), the pull depends on phi and not on x alone, so no mu(x) exists. The depth of phi goes
like sqrt(G M a0). The Galaxy's is 2.4e5 times the Sun's, so the Galaxy sets phi at the Sun. The Sun then keeps an extra pull
near a0, which planets exclude (SHO5).

### The one premise that lets the pull fall

A vector's static potential enters the action with the opposite sign and like charges repel, although its energy is
positive. So the difference of two rising pulls may fall.

    L = -|grad Phi|^2 - F_s(|grad phi|) + F_v(|grad V|) - source.(Phi + phi + V)
    p_s = [y^(3/2)/(1 + y^(3/2))]^(1/3)          scalar: sqrt(gN) at low field, level at a0
    p_v = c y / sqrt(1 + c^2 y^2)                 Born-Infeld vector of strength c, level at a0
    p = p_s - p_v,   x = y + p

1. Both pulls rise with gN, so both static equations are elliptic (`ps_strictMono`, `pv_strictMono`). x rises with gN for
   c < 1 (`total_strictMono`).
2. The vector's electric and magnetic coefficients are positive (sympy).
3. The sector Lagrangian obeys dL = 2p dx (`Lam_is_running_delta`) and runs from 0 to **Delta = 2(1/c - 1)** (`Lam_limit`).
4. Hence kappa^2 = 4 pi c/(1 - c). **Every kappa > 0 has its c** (`two_carriers_every_kappa`). kappa = 0.47, 0.50, 0.71 need
   c = 0.0173, 0.0195, 0.0386.

**Put in by hand:** the scalar and the vector must level off at the same value. If they differ, p tends to a constant and
Delta is infinite. I know no symmetry that forces this here.

**Tests**

| test | outcome |
|---|---|
| left-over pull at Saturn | 2.0e-19 / 3.7e-19 m/s^2 (canonical / alt): safe |
| equal fall, vector coupled to baryon number (M5d) | 1.1e-14 / 1.3e-14 for Ti-Pt, against an error of about 2.7e-15 (MICROSCOPE, quoted from memory): excluded |
| same, coupled through the metric (M5f) | all bodies alike: passes |
| massless vector (M5d) | no uniform cosmology with a net charge |
| constant mass (M5e) | energy grows as a^-6; the range must be under about 4 pc: fails |
| quartic term (M5f) | energy falls like radiation, 9e-6 of it for a 10 Mpc range: passes |
| galaxies | M5d/M5f scalar: up to 15 % from the RAR kernel at fixed a0. M5g scalar: up to 1.2 % for gN = 0.01 to 10 |

**M6.** In the clock form mu > 1 makes the stiffness across the field negative (`clock_health_no_kappa`). In the two-carrier
form mu > 1 appears by itself far out in gN (from 1.4e7 a0 at c = 0.02, at a size of 7e-13 a0) and does no harm. Nothing fixes
its size.

## 5. M7: zero of energy at a point the law singles out

| point | X | Delta | kappa |
|---|---|---|---|
| x = 0 | 0 | 0 | undefined, no dark energy |
| x = infinity; the peak of p (the adopted p peaks only there) | infinite | infinite | 0 |
| p = gN, x = 1 | 1 | 0.614 | 6.40 |
| gN = 1 | 1.618 | 1.311 | 4.38 |
| sector energy = static energy | 1.624 | 1.318 | 4.37 |
| stored energy = gap; field energy = vacuum energy | no solution | - | - |
| clock stiffness 1 | 0.414 | 0.135 | 13.6 |
| peak of the RAR kernel's pull, gN = 2.540 | - | 3.256 | 2.78 |
| c = 1 in M5d (`equal_strength_no_vacuum`) | - | 0 | undefined |

All miss. For the adopted law any zero point at or below 24.9 a0 gives kappa > 0.71 (`zero_point_kappa_floor`). The law's own
points are all of order 1.

**Trials: 11 readings, 0 hits in the window.** With 11 random closed forms, at least one hit would come by luck 82 % of the
time. No value needed the DERIVED test.

## 6. The class theorem (Lean)

If the extra pull is positive anywhere, **no kappa > 0 satisfies P1 and P2** when any one of these premises holds:

| theorem | premise about the carrier |
|---|---|
| `class_carrier_no_kappa` | the static state minimises E(state) - gN q(state), and the extra pull is q (any fields, linear source) |
| `elliptic_carrier_no_kappa` | flux law w(p) = gN with w strictly increasing, and mu <= 1 |
| `class_clock_driven_no_kappa` | the state maximises x q - W |
| `class_dielectric_no_kappa` | the state maximises chi x^2/2 - U with 1 - mu = chi, and mu <= 1 |
| `clock_health_no_kappa` | p differentiable, p' >= 0 and p/x >= 0 |

It does **not** say that every healthy theory forbids P1. M5f lies outside it, because a repulsive vector is not a minimum
of this kind.

## 7. Findings on earlier lanes

- **SHO2, about 19 pc.** The figure is not in its script; it corresponds to a slope of 0.039, about the steepest slope of the end (law kept to 28 a0). SHO2's family has a smooth end, where the slope goes
  to zero, so near the edge much shorter waves are unstable too. The formula also omits a factor 1/sqrt(1 + |p'|). SHO2's verdict
  stands and is strengthened.
- **SHO2, "let W be many-valued".** Listed there as a separate way out. It is the J form again (section 2).
- **A3's fallback sentence** ("a healthy carrier has a pull that never falls") is too strong as worded. It holds for carriers
  that settle at a minimum, not for a repulsive vector.

## Limits

- **M5f and M5g are not complete theories.** Not done: the covariant metric coupling in full, light bending, the Cassini
  quadrupole (the scalar may keep the known tension), globular clusters, growth of structure, the full mode problem.
- The quartic term is unbounded below for large space-like vector fields and has no quadratic term at zero field. It was
  checked only around a clock-like background.
- P1 is read as "the sector Lagrangian vanishes where gravity is Newtonian", as in SHO1 and KAV1. The vector's local energy
  density does not vanish there.
- M4 numbers use point masses, radial modes and thin layers. M4b ignores the change L* makes to the static profile.
- Lean certifies that conclusions follow from premises, not the premises. Not in Lean: section 1, the numbers of section 3,
  the tests of section 4, and M5g.

## Files

- `SHO10.lean`, `compile.txt`: exit 0, 27 theorems and lemmas, axioms propext, Classical.choice, Quot.sound only.
- `SHO10_MUTATE.lean`, `compile_MUTATE.txt`: exit 1. The true theorems are kept and 16 wrong twins added; all 16 fail, each on
  its own.
- `sho10.py`, `sho10.out`: 30 of 30, exit 0. `sho10_MUTATE.out`: 3 checks fail, exit 1.
- `CANDIDATES.md`, `DEPARTURES.md`.
