# FROZEN_CRITERIA — QW7D_EFE_BINARY

Lane QW7D_EFE_BINARY, qwen_4_push wave 2026-12-12. Frozen BEFORE any script, number, .out or result
JSON exists in this folder. Committed alone. Nothing here is revised after a number is seen; a revision
would be a new dated file. **Adopts nothing; changes no gate word.**

## 1. The frozen question

The record (CLOSURE_SHEET G2) reads wide binaries as **Newtonian**: `gamma_v - 1 = 8.1e-6` at 20 kAU
on both footings, and G2 reads **FAILS / FAILS** against Arm A's band
`gamma_v = 1.1614-1.1814` (canonical) / `1.1917-1.2267` (alt). CQ2 sealed the same reading
(`SEALED_PREDICTION.md`: screened, Newtonian, `gamma_r - 1 <= 4.45e-05` over 1-30 kAU, `1.985e-05` at
20 kAU) for its own completion v3s, which carries an `L*`-scale stiffness screen.

The question this lane settles with numbers: **for a 2.5 Msun pair at separations 1-30 kAU in the
Galactic phantom background, what does the record's FULL FIELD give for `gamma_r - 1`** — the sealed
null, Arm A's band, or neither at different separations? The answer is a measurement of the record's
own field equation, not a re-reading of either prediction.

`gamma_r(s) - 1 = a_rel(s) / (G M_tot / s^2) - 1`, where `a_rel(s)` is the **radial (along-separation)
component** of the relative acceleration of the two bodies, with each body's own singular self-field
removed (the standard two-body definition; the external field cancels in the difference).

## 2. What "the record's full field" means here, and what is excluded

- **The full field** = the record's own law as a nonlinear field equation, solved in 3D:

      div[ mu(|grad Phi| / a0) grad Phi ] = 4 pi G rho ,      mu(x) = x / (1 + x) .

  This is the record's exact-field convention verbatim: `closure_2026_11_06/QX4_udg/aqual.py`
  (`mu(x) = x/(1+x)`, "the action's exact static field"), used by
  `closure_2026_11_06/QX8_sparc_exact_field/qx8.py`. On the record's constants the kernel and the law
  are the same theory: `y = x^2/(1+x)` and `nu(y) = 0.5 + sqrt(0.25 + 1/y) = (1+x)/x = 1/mu(x)`, so
  `mu = x/(1+x)` is exactly `g^2 - g_bar^2 = a0 g_bar` written as a field equation.
- **The algebraic law** (excluded as the answer, computed as a comparison column only) = evaluating
  `nu(y)` on the spherical Newtonian field. It is exact only in spherical symmetry; it cannot carry the
  external field's anisotropy, which is the whole content of the EFE.
- **No new field, no new constant, no screen, no fit.** kappa = 1/2, 5.41 and L* are FITTED and enter
  this lane only as the record's constants; nothing is adjusted to move a number.
- **CQ2's sealed null is a different completion's number** (v3s: an `L*`-scale stiffness switch that
  keeps `D.P > 0`). It is reproduced here by CQ2's own kernel copy as a CONTROL (§7 V6), and it is the
  reference the full field is compared against — not an ingredient of the full field.

## 3. Constants (the record's; never pooled)

| symbol | canonical | alt | source |
|---|---|---|---|
| `a0` | 9.360324825027975e-11 m s^-2 | 1.1312035414413022e-10 m s^-2 | the record's two footings |
| `G` | 6.674e-11 | same | CODATA-class, as used in QX4/`cq2.py` |
| `Msun` | 1.98892e30 kg | same | `cq2.py` |
| `AU` | 1.495978707e11 m | same | `cq2.py` |
| `g_ext` (banked solar-neighbourhood field) | 1.9 x `a0_canonical` = 1.7784617e-10 m s^-2 | same physical value | `wide_binary_pipeline.py` `GEXT_PHYS = 1.9*A0_CAN`; `aqual_efe_full_solve_2026.py` `X_EXT` |
| `x_e = g_ext/a0` (true external field / a0) | **1.900000** | **1.572197** | computed from the two rows above |

The pair: **M_tot = 2.5 Msun, q = 1** (M1 = M2 = 1.25 Msun). A q = 0.5 case is reported as a
sensitivity and is not pooled with it.

### 3.1 Why this is "the Galactic phantom background"

Form B's cold component is cold dark energy at **5.41x the baryons** — 84.4 % of the Galactic mass at
the Sun — so the Galactic field at the Sun is the phantom's field; the record's own banked value is the
one in §3. The phantom's near-Sun density (`X3_switched_stiffness` D2 `galactic.at_sun`, read-only) is

    rho_ph = 0.044745394676 Msun/pc^3  (canonical)   0.051362460557 (alt) .

Two checks are printed, not assumed: (i) the phantom's enclosed mass inside a 30 kAU orbit
(rho_ph x (4/3) pi (30 kAU)^3) is < 1e-12 Msun, i.e. the phantom enters only as a uniform external
field plus a tidal gradient; (ii) that tidal gradient (4 pi G rho_ph/3) x 30 kAU is < 1e-17 m s^-2,
seven orders below the internal field it would have to compete with. A sensitivity bracket on `x_e`
(1.5-2.5) is printed for the asymptote only; it is not a second word.

## 4. Grid (frozen, the same separations as CQ2's seal)

    s = 1, 2, 3, 5, 7, 10, 15, 20, 30  kAU

plus the deep asymptote at `s -> infinity` (numerically `s = 1e5` and `1e6` AU, where `y_int < 2e-2`),
which is the quantity Arm A's `gamma_v` measures ("deep-regime velocity-boost asymptote").

## 5. The frozen word rule (decidable, mutually exclusive, per footing)

Let `R(s) = gamma_r(s) - 1`, `N(s) = CQ2's sealed value at the same s`
(`SEALED_PREDICTION.md` table: 4.998e-08, 1.998e-07, 4.495e-07, 1.248e-06, 2.443e-06, 4.981e-06,
1.119e-05, 1.985e-05, 4.450e-05 canonical; the alt row for the alt footing).

The band in `gamma_r` units: `gamma_v = sqrt(gamma_r)` at fixed orbit (the frozen pipeline's own declared
convention, `aqual_efe_full_solve_2026.py` §"velocity scaling at fixed orbit"). So

    B_r band = [ gamma_v_lo^2 - 1 , gamma_v_hi^2 - 1 ]
    canonical : [ 0.34884996 , 0.39570436 ]        alt : [ 0.42014989 , 0.50479089 ]

- **NULL-at-s**: `0.5 <= R(s)/N(s) <= 2`  (agrees with the sealed null within a factor 2).
- **BOOST-at-s**: `R(s)` inside the footing's `B_r` band.
- **EXACT-NULL**: NULL-at-s for **every** s on the grid, and `sqrt(1 + R_inf) <= 1.001`.
- **EXACT-BOOST**: BOOST-at-s for **every** s on the grid, and `sqrt(1 + R_inf)` inside the band.
- **MIXED**: neither. The report must then print, separation by separation, which s read null, which
  read boost, and which read neither, with the ratio `R(s)/N(s)` and `R(s)/band`.

`R_inf` is the orientation-averaged deep asymptote. Orientation average (frozen, 3-point
Gauss-Legendre in `cos psi`, symmetry `psi -> pi - psi`): **`(4/9) R(psi=90 deg) + (5/9) R(psi=39.23 deg)`**
with `psi` the angle between the separation and the external field. `psi = 0` and `psi = 90` are also
printed separately.

## 6. Solver specification (frozen before coding)

Decomposition: `Phi = Phi_ext + Phi_1 + Phi_2 + delta`, where `Phi_ext` is the uniform external field,
`Phi_i` is the **exact isolated spherical AQUAL solution** of body i
(`g_i(r) = nu(G M_i/(a0 r^2)) G M_i/r^2`, exact because spherical symmetry makes the algebraic law
exact), and `delta` is the smooth remainder. Then

    lap(delta) = div[ (1 - mu_tot) grad Phi_tot ] - sum_i div[ (1 - mu_i) grad Phi_i ] ,

solved by Picard iteration on `delta` with the uniform background subtracted analytically (the
`(1-mu_e) x_e a0 zhat` term has zero divergence and is removed before differencing, the record's own
fix for the far-field cancellation). Poisson solved per real spherical harmonic `(l,m)` with the
decaying radial Green's function
`Phi_lm = -( r^-(l+1) Int_0^r S_lm r'^(l+2) dr' + r^l Int_r^inf S_lm r'^(1-l) dr' ) / (2l+1)`.
Radial grid log-spaced; angular grid Gauss-Legendre in `theta`, uniform in `phi`.

Frozen resolution: `NR = 640` from `r_min = 0.01 s` to `r_max = 3e4 s`, `Ntheta = 96`, `Nphi = 32`,
`LMAX = 48`, `MMAX = 8`; convergence `max|delta_new - delta| / max|delta| < 1e-8` or 400 iterations,
relaxation 0.5. Ladder: `(320, 48, 16, 24, 4)`.

**A number is only reported if all of §7 passes. If any gate fails, the lane word is
NOT EVALUATED and the gate that failed is named.** No number is quoted from a failed run.

## 7. Controls (each must pass; a control that fails voids the number it guards)

| id | control | bar |
|---|---|---|
| V1 | Newtonian limit `mu = 1`: `delta == 0` identically and `gamma_r = 1` | `|gamma_r - 1| <= 1e-10` |
| V2 | isolated spherical exactness: one body, `x_e = 1e-6`, at 10 radii `3e-2..3e2` in `r_M`; `gamma_r` vs `nu(y)` | max rel `<= 3e-3` |
| V3 | EFE-saturated linear-response tensor, record kernel: `B_par = nu_e`, `B_perp = nu_e/sqrt(1+L0)`, `L0 = 1/(1+x_e)` | `|B_par/nu_e - 1| <= 0.02`, `|B_perp/(nu_e/sqrt(1+L0)) - 1| <= 0.03` |
| V4 | grid doubling `(640,96,32,48,8)` -> `(320,48,16,24,4)` on `R(20 kAU)` | rel `<= 0.01` |
| V5 | QUMOND fork (the record's other formulation) at `s = 30 kAU`: `gamma_r` agreement | rel `<= 0.05` |
| V6 | CQ2 reproduction: `routeF_radial` copied from `cq2.py` (with `chi_c6`), the sealed table recomputed | rel `<= 1e-4` at all 9 separations, both footings |
| V7 | Newtonian two-body control: with `mu = 1` the solver returns the exact `G M_tot/s^2` for the pair at every s | rel `<= 1e-8` |
| V8 | the phantom-enters-only-as-uniform-field check of §3.1 | enclosed mass `< 1e-12 Msun`; tide `< 1e-17 m/s^2` |

## 8. Twins (each must FAIL on content; the run exits 1 for that twin)

| id | twin assertion | why it must fail |
|---|---|---|
| T1 | "the full field reproduces the sealed null: `R(s) <= 2 N(s)` at every s" | the null is the screen's number; at 1 kAU the isolated law already gives ~6e-3, four orders above `2N` |
| T2 | "the response is isotropic: `B_par = B_perp` at saturation" | the record's own AQUAL operator has `L0 = 1/(1+x_e) != 0`; the tensor's two axes differ by `sqrt(1+L0)` |
| T3 | "the algebraic law (no external field, per-star) reproduces the full field at 20 kAU to 10 %" | the EFE is the difference between `nu(y_int)` and the saturated response; the ratio is far above 1.1 |
| T4 | "the external field can be dropped: `x_e = 0` gives the same `R(s)`" | with `x_e = 0` the deep asymptote is the isolated `nu(y)`, unbounded as `s` grows |

## 9. Words

Lane word: **EXACT-NULL** / **EXACT-BOOST** / **MIXED** / **NOT EVALUATED**, per §5 per footing, both
footings printed and never pooled. Supporting words exactly: PROVED (scope) / PROVED MODULO <named
step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE.

## 10. Failure rules

1. No fabricated number. A missing number is written MISSING with the reason.
2. Every printed number carries its source file and the hypothesis set it depends on.
3. A twin that passes means the criteria were wrong: say so in DEPARTURES.md and do not use the word.
4. No absolute repo path in any committed output.
5. Nothing outside this folder is written. Record files are read-only.
6. `_scratch/` stays untracked and is not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
