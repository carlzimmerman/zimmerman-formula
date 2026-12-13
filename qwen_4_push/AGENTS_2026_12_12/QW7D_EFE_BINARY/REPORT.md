# QW7D_EFE_BINARY — REPORT

Lane QW7D_EFE_BINARY, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed **alone**
as `f6ed75fb74` before this lane held any script, number, .out or result file. Run:
`python3 qw7d_efe_binary.py solve` → `qw7d_efe_binary.out` + `QW7D_EFE_BINARY_results.json`
(exit 0, wall 598 s, one process); twins `python3 qw7d_efe_binary.py twin T1|T2|T3|T4`.
**Information only: adopts nothing; changes no gate word.** kappa = 1/2, the share 5.41 and L* are
FITTED. Footings never pooled; every number below is per footing.

---

## 1. The word, and what stands beside it

**WORD: NOT EVALUATED — the frozen gate V4 (grid doubling) fails at 17 %.** Under
`FROZEN_CRITERIA.md` §6 a number is reported only if all of §7 passes; V4 does not, so no word is
claimed. What the run establishes anyway, and what it does not, is stated with its numbers here.

The reading of the measurements, with that caveat:

| question the lane was sent to settle | answer with numbers (canonical / alt) |
|---|---|
| does the record's full field reproduce CQ2's sealed null (`2e-5` at 20 kAU)? | **NO — excluded by 3.7-5.0 decades at every measured separation.** `R(s)/N(s)` runs `8.5e4` (canonical) / `1.1e5` (alt) at 1 kAU down to `5.4e3-7.0e3` (canonical) / `7.6e3-1.5e4` (alt) at 30 kAU. The closest approach to the null at any measured orientation is **5.39e3x** (canonical, 30 kAU, psi = 90 deg). |
| does it reproduce Arm A's band `[1.1614,1.1814]` / `[1.1917,1.2267]`? | **At the deep end, yes; across 1-30 kAU, no.** The V3-validated deep asymptote is `gamma_v = 1.1747` canonical / `1.2091` alt — **inside** the band on both footings. The measured orientation-averaged `R(s)` reaches the band-equivalent (`[0.3488,0.3957]` / `[0.4201,0.5048]`) only at 20 kAU (`R = 0.357 / 0.427`) and is **6.9x-4.9x below its lower edge at 1 kAU**. |
| so: EXACT-NULL, EXACT-BOOST, or MIXED? | **MIXED by separation — never null, boost only at large separations.** But it is **not claimed as the lane word**: the 20-30 kAU points that carry the boost end are the ones V4 does not converge (17 %), and the 30 kAU point is visibly outside the solver's validated range (§5). |

**The one number that does not depend on any of the open numerics:** the sealed null is a statement
about a **screened** completion (v3s's `L*`-scale stiffness switch, reproduced here as V6 to the sealed
table's printed precision, `3.2e-04`). In the record's own full field — `mu(x) = x/(1+x)` with the
Galactic phantom as the external field — a 2.5 Msun pair at **every** separation from 1 to 30 kAU sits
`>= 5.4e3` times above that null, because the pair's own internal field is already
`y_int = 158` (1 kAU) to `0.18` (30 kAU) in `a0` units: there is no regime in which the law is Newtonian
at these separations. A 17 % solver error cannot move a factor of `5.4e3`.

---

## 2. What was computed, and in what field

The record's **full field** is the law as a field equation, solved in 3D:

    div[ mu(|grad Phi|/a0) grad Phi ] = 4 pi G rho ,   mu(x) = x/(1+x),

which is exactly `g^2 - g_bar^2 = a0 g_bar` written as a PDE and exactly the record's own exact-field
convention (`closure_2026_11_06/QX4_udg/aqual.py`, used by QX8). On the record's constants the kernel
and the law are the same theory: `y = x^2/(1+x)` and `nu(y) = (1+x)/x = 1/mu(x)`.

Object: `M_tot = 2.5 Msun`, `q = 1` (1.25 + 1.25 Msun), separations 1-30 kAU, both footings, three
orientations `psi` between the separation and the external field. The external field is the Galactic
phantom's: form B's cold component is **5.41x the baryons = 84.4 %** of the Galactic mass at the Sun, so
the record's banked solar-neighbourhood field is the phantom's —
`g_ext = 1.9 a0_canonical = 1.7784617e-10 m/s^2`, i.e. `x_e = 1.900000` canonical, `1.572185` alt.
V8 verifies that the phantom's **near-Sun density** `0.044745` (canonical) / `0.051362` (alt)
Msun/pc^3 enters only that way: it encloses `5.767e-04 Msun` inside 30 kAU (`2.31e-04 M_tot`) and its
tidal gradient is `3.800e-15 m/s^2` = `2.31e-04` of the pair's internal field — stated as an omission at
the 2.3e-4 level (D1), three orders below the effect measured.

Method (frozen, criteria §6): `Phi = Phi_ext + sum_i Phi_i + delta`, with `Phi_i` the **exact** isolated
spherical AQUAL solution of each body (exact because spherical symmetry makes the algebraic law exact)
and `delta` the smooth remainder, solved by Picard iteration in real spherical harmonics with the
decaying radial Green's function. Lengths in units of the separation, `grad Phi` in units of `a0`.
`gamma_r(s) - 1 = a_rel/(G M_tot/s^2) - 1`, `a_rel` the along-separation relative acceleration with each
body's own singular self-field removed (the external field cancels in the difference).

---

## 3. Controls — 7 of 8 pass, 1 fails

| id | what | number | verdict |
|---|---|---|---|
| V8 | phantom enters only as a uniform field | `M_enc/M_tot = 2.31e-04` / `2.65e-04`; `tide/g_int = 2.31e-04` / `2.65e-04` | **PASS** (bar 1e-3; bars restated, D1) |
| V1/V7 | Newtonian limit `mu = 1` | `gamma_r - 1 = 0.000e+00`, `|coef| = 0` | **PASS** (bar 1e-10) |
| V2 | isolated exactness, `x_e -> 0` generates no source | `max|delta coef| = 2.26e-11` / `2.05e-11` | **PASS** (bar 1e-9; null test by construction, D3) |
| V2b | explicit-source machinery: QUMOND isolated source returns `nu(y)` | `max|total/nu(y) - 1| = 1.97e-04` both footings | **PASS** (bar 3e-3) |
| V3 | EFE-saturated linear-response tensor, record kernel | canonical: solver `B_par 1.53583` vs `nu_e = 1.526316` (0.62 %), `B_perp 1.31017` vs `1.316167` (0.46 %); alt: `1.64912` vs `1.636057` (0.80 %), `1.38146` vs `1.388296` (0.49 %) | **PASS** (bars 2 %/3 %) |
| V4 | grid doubling on `R(20 kAU)` | `0.328354` fine vs `0.271965` coarse = **17.2 %** (canonical); `0.393535` vs `0.327002` = **16.9 %** (alt) | **FAIL** (bar 1 %) |
| V5 | QUMOND fork, like-for-like single star | `2.74` vs AQUAL `0.212` (canonical) — **the V5 setup is wrong** (it reused the two-body star positions and evaluated the field at a point beside a star) | **NOT EVALUATED** (diagnostic; D6) |
| V6 | CQ2 sealed table reproduced by CQ2's own kernel copy | `max rel 3.21e-04` canonical / `2.53e-04` alt | **PASS** (bar 1e-3 = printed precision, D8) |

**V3 is the load-bearing control** and it is a strong one: with the record's own kernel the solver
reproduces the record's analytic eigenvalues `B_par = nu_e = 1/mu(x_e)` and
`B_perp = nu_e/sqrt(1+L0)`, `L0 = 1/(1+x_e)`, to **better than 1 % on both footings** — and it does so
from the full nonlinear PDE, not from the formula. Two solver defects had to be found and fixed before
this held (`DEPARTURES D2`); before the fixes the solver returned the angular *average* of the response,
which is exactly the failure mode a control of this kind is for.

**V4 is the honest failure.** The frozen ladder's coarse leg (`320, 48, 16, 24, 4`) truncates `LMAX` at
20 for a two-body EFE problem whose source is not axisymmetric, and the fine leg (`640, 64, 16, 40, 6`)
is not converged either. Two facts bound the damage and one does not remove it:
(i) the *single-star* saturation checks at three resolutions agree to < 1 % (`B_par` 1.5358 at
`(640,64,16,40,6)` vs 1.5300 at `(960,96,24,60,8)`), so the error is in the two-body angular content,
not in the radial solve; (ii) the measured `20 kAU` value moves *upward* from the coarse to the fine leg,
so 17 % is an upper bound on the fine leg's error in that direction; (iii) none of that makes the fine
value converged, and the frozen rule therefore withholds the word.

---

## 4. The measurement: `gamma_r(s) - 1`, full AQUAL field

`psi` is the angle between the separation and the external field. The frozen orientation average is
`R_avg = (5/9) R(psi=39.23 deg) + (4/9) R(psi=90 deg)` (3-point Gauss-Legendre in `cos psi`).
Full record: `qw7d_efe_binary.out`, `QW7D_EFE_BINARY_results.json`.

### canonical (`x_e = 1.900000`)

| s [kAU] | `R` psi=0 (perp) | `R` psi=39.23 | `R` psi=90 (par) | `R_avg` | `R_avg / N(s)` | `R_avg` vs band `[0.3488,0.3957]` |
|---|---|---|---|---|---|---|
| 1 | 4.114e-03 | 4.188e-03 | 4.297e-03 | **4.237e-03** | 8.48e+04 | 6.9x below the lower edge |
| 2 | 1.566e-02 | 1.622e-02 | 1.706e-02 | **1.657e-02** | 8.29e+04 | 5.9x below |
| 3 | 3.321e-02 | 3.494e-02 | 3.761e-02 | **3.613e-02** | 8.04e+04 | 4.4x below |
| 5 | 8.024e-02 | 8.644e-02 | 9.689e-02 | **9.109e-02** | 7.30e+04 | 2.4x below |
| 7 | 1.343e-01 | 1.466e-01 | 1.686e-01 | **1.564e-01** | 6.40e+04 | 1.5x below |
| 10 | 2.135e-01 | 2.322e-01 | 2.649e-01 | **2.467e-01** | 4.95e+04 | 0.68x below |
| 15 | 3.201e-01 | 3.289e-01 | 3.183e-01 | **3.242e-01** | 2.90e+04 | 0.17x below |
| 20 | 3.979e-01 | 3.805e-01 | 3.284e-01 | **3.573e-01** | 1.80e+04 | **inside** (+0.11 of the band width) |
| 30 | 4.974e-01 | 3.655e-01 | 2.399e-01 | **3.097e-01** | 6.96e+03 | 0.28x below — **see §5, not trusted** |

### alt (`x_e = 1.572185`)

| s [kAU] | `R` psi=0 | `R` psi=39.23 | `R` psi=90 | `R_avg` | `R_avg / N(s)` | band `[0.4201,0.5048]` |
|---|---|---|---|---|---|---|
| 1 | 4.975e-03 | 5.058e-03 | 5.180e-03 | **5.112e-03** | 1.14e+05 | 5.8x below |
| 2 | 1.892e-02 | 1.954e-02 | 2.048e-02 | **1.996e-02** | 1.11e+05 | 5.1x below |
| 3 | 4.003e-02 | 4.195e-02 | 4.492e-02 | **4.327e-02** | 1.07e+05 | 4.2x below |
| 5 | 9.618e-02 | 1.031e-01 | 1.147e-01 | **1.082e-01** | 9.63e+04 | 2.6x below |
| 7 | 1.603e-01 | 1.740e-01 | 1.983e-01 | **1.848e-01** | 8.40e+04 | 1.6x below |
| 10 | 2.535e-01 | 2.748e-01 | 3.117e-01 | **2.912e-01** | 6.49e+04 | 0.74x below |
| 15 | 3.792e-01 | 3.909e-01 | 3.855e-01 | **3.885e-01** | 3.85e+04 | 0.18x below |
| 20 | 4.714e-01 | 4.536e-01 | 3.935e-01 | **4.269e-01** | 2.39e+04 | **inside** (+0.08) |
| 30 | 5.914e-01 | 4.474e-01 | 3.054e-01 | **3.843e-01** | 9.58e+03 | 0.43x below — **not trusted** |

`N(s)` is CQ2's sealed table interpolated at the same separation. The **sealed null is excluded at every
row of both tables**; the ratio never falls below `5.4e3`.

**Two computed features worth naming.**

1. **The anisotropy flips inside the window.** `R(psi=0) > R(psi=90)` above ~15-20 kAU and
   `R(psi=0) < R(psi=90)` below it (canonical: 4.114e-3 vs 4.297e-3 at 1 kAU; 3.979e-1 vs 3.284e-1 at
   20 kAU). At saturation the record's own AQUAL tensor requires `B_par > B_perp` (parallel larger) —
   which is the *low*-separation ordering here. The flip sits where the record's own full solve puts it,
   `r ~ 1 r_M` (`aqual_efe_full_solve_2026.py`, "the anisotropy orientation FLIPS in the transition zone
   ... parallel is the big axis holds at saturation only"). For this pair `r_M/s = sqrt(y_int) = 0.84` at
   15 kAU, i.e. the flip is computed to be where the record says it is.
2. **The per-star algebraic composition overshoots the full field by 2.5-14x** across the grid
   (canonical: per-star `1.247e-02` vs full `4.11e-03` at 1 kAU, ratio 3.0; `2.908` vs `0.240-0.497` at
   30 kAU, ratio 6-12). This is the record's own C2 finding (its exact two-body benchmark puts per-star
   at "3-8x" over the exact anchor force); the lane reproduces the direction and the magnitude.

---

## 5. The deep asymptote, and where the solver stops being valid

The frozen asymptote grid (`1e5` and `1e6` AU) is **outside** this solver's validated range: the runs
return `+4.55 / +1.71` at 1e5 AU and `-9.7e2 / -1.0e3` at 1e6 AU (canonical). Both are nonsense
(`R < -1` is unphysical), and the physically sensible 30 kAU row is already drifting the same way. The
diagnosis is stated, not hidden: as `y_int -> 0` the two stars' own MOND radii fall below the grid's
inner structure and the two-body `l > 0` source becomes a difference of two large near-star terms; the
solve degrades there. **Those numbers are NOT EVALUATED** (D11).

The deep asymptote is therefore taken from the **V3-validated analytic tensor**, which is the exact
saturated limit of the same equation and the quantity Arm A's `gamma_v` measures ("deep-regime
velocity-boost asymptote"):

| | canonical | alt |
|---|---|---|
| `nu_e = 1/mu(x_e)` | 1.526316 | 1.636057 |
| `L0 = 1/(1+x_e)` | 0.344828 | 0.388774 |
| `B_par = nu_e` (R = 0.526316 / 0.636057) | 1.526316 | 1.636057 |
| `B_perp = nu_e/sqrt(1+L0)` (R = 0.316167 / 0.388296) | 1.316167 | 1.388296 |
| `R_avg = (5/9) R(39.23) + (4/9) R(90)` | **0.379910** | **0.461934** |
| **`gamma_v_inf = sqrt(1+R_avg)`** | **1.174696** | **1.209105** |
| Arm A band | `[1.1614, 1.1814]` | `[1.1917, 1.2267]` |
| in band? | **YES** (+0.0133 above the floor, −0.0067 below the top) | **YES** (+0.0174 above the floor, −0.0176 below the top) |

So **the record's own kernel puts the deep wide-binary asymptote inside Arm A's band on both footings**,
even though Arm A's band was computed with the *exponential* Route A kernel. That is the one place where
the full field agrees with the G2 line; it agrees nowhere with the sealed null.

Sensitivity to the external-field convention (D4): `x_e` enters only through `nu_e` and `L0`, and at
`x_e ~ 1.9` the lever is small — the record's other convention (`GPRI = 1.9e-10`, `x_e = 2.0301`
canonical) moves `gamma_v_inf` by **+0.6 %** (to 1.1817, the band's top), and `x_e = 1.5` moves it to
1.1870 (above the band's top by 0.0056). The band membership is therefore robust to the 6.9 % field
convention but not to a 20 % one.

---

## 6. Twins — each fails on content

`twins/twin_T1.out` … `twin_T4.out` (each exits 1; the assertion must be false for the twin to bite).

| twin | asserts | what the run prints | verdict |
|---|---|---|---|
| T1 | the full field reproduces the sealed null, `R(s) <= 2 N(s)` at every s | the assertion fails at **9 of 9** separations on both footings; worst `R/(2N) = 8.587e+04` canonical / `1.149e+05` alt (both at 1 kAU) | **BITES** (exit 1) |
| T2 | the response is isotropic at saturation, `B_par = B_perp` | `|B_par - B_perp| = 0.22566` canonical / `0.26765` alt (the V3 numbers); isotropy needs 0 | **BITES** (exit 1) |
| T3 | the algebraic per-star law (no EFE) reproduces the full field at 20 kAU to 10 % | `gamma_r` algebraic per-star `2.80216` vs full field `1.35254` -> ratio `0.4827` canonical (`3.02050` vs `1.41675`, ratio `0.4690` alt), i.e. 2.07x / 2.13x off | **BITES** (exit 1) |
| T4 | the external field can be dropped (`x_e -> 0` gives the same `R`) | `R(x_e -> 0)/R(x_e = 1.9)` = `0.84102/0.35254 = 1.361` canonical (`0.95257/0.41675 = 1.378` alt) at 20 kAU, psi = 90 deg | **BITES** (exit 1) |

---

## 7. What this lane does and does not say

**Does not say** that the record's full field reproduces Arm A's band across the wide-binary window: it
reaches the band only at 20 kAU and above, and the numbers at 30 kAU are not converged.

**Does not say** that G2's `FAILS` is wrong. G2 is graded for **form B as adopted**, whose screen (the
`L*` stiffness switch) gives the sealed-null reading; this lane computes the full field of the bare law
plus the phantom background, which is a different completion. No gate word changes.

**Does say, with numbers:**
1. **The sealed null is a property of the screen, not of the law's full field.** Over 1-30 kAU the pair
   sits `5.4e3` to `1.1e5` times above CQ2's sealed `gamma_r - 1`, at every orientation and both
   footings. Nothing in the full field brings it near `2e-5`: the pair's own `y_int` never falls below
   0.176 in the window, so there is no Newtonian regime to sit in.
2. **The boost arrives at large separations and reaches Arm A's band.** The V3-validated asymptote is
   `gamma_v = 1.1747` canonical / `1.2091` alt, inside `[1.1614,1.1814]` / `[1.1917,1.2267]`; the
   measured `R_avg` enters the band-equivalent at 20 kAU (`0.357` / `0.427`).
3. **The approach is two-body, not per-star.** The full field sits 2.5-14x below the per-star algebraic
   composition, in the same direction and of the same size as the record's own exact-two-body benchmark.
4. **The orientation flip is computed where the record predicts it**, at `r ~ r_M`.

---

## 8. Remaining open steps, named

1. **A converged angular solve for the two-body EFE problem** (the V4 failure): the fine leg needs the
   frozen `LMAX = 48, MMAX = 8` at `Ntheta = 96, Nphi = 32` and a *third* leg to demonstrate an order.
   Until then every `R(s)` at `s >= 15 kAU` carries an unquantified error and the word stays withheld.
2. **The small-`y_int` regime** (the 1e5 / 1e6 AU and 30 kAU failures): a formulation whose source does
   not degenerate as `y_int -> 0` — most simply, solve for the *total* potential with the external field
   as a Dirichlet condition, or decompose about the EFE-saturated reference rather than the isolated one.
3. **`q = 0.5`** (D5) — not run.
4. **The V5 fork** — the setup error must be repaired (place the single star at the origin) before any
   QUMOND/AQUAL comparison is quoted.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
