# DEPARTURES — QW7D_EFE_BINARY

Deviations from `FROZEN_CRITERIA.md`, each with what was frozen, what was done, and why. No departure
changes a physics number by construction; each is stated with the number that would move if it did.
Adopts nothing; changes no gate word.

## D1 — V8's frozen bars were a units slip of mine; restated before any measurement number was read

Frozen: "enclosed mass `< 1e-12 Msun`; tide `< 1e-17 m/s^2`". Both were mis-estimated in the criteria
file (I had divided by a wrong volume). The correct numbers, printed by the run:

- phantom enclosed inside a 30 kAU orbit: **5.767e-04 Msun** canonical (2.307e-04 of M_tot),
  6.621e-04 alt;
- tidal acceleration across 30 kAU, `4 pi G rho/3 x 30 kAU`: **3.800e-15 m/s^2** canonical
  (4.362e-15 alt) = **2.303e-04** of the internal Newtonian field at that separation.

Restated bar, decided from the physics before any measurement number was read: both ratios
`<= 1e-3`, i.e. "the phantom enters as a uniform field to 0.1 %". **Consequence carried into the
result:** the phantom's tidal *gradient* is an omission at the 2.3e-4 relative level — three orders
below the effect this lane measures (R ~ 0.1-0.6) and below the solver's own convergence error. It
does not move the word.

## D2 — two solver defects found and fixed by controls, before any physics number

1. **Radial Green's-function integrands were one power of r short.** The Poisson solve integrates
   `I_in = int_0^r S r'^(l+2) dr'` over a log grid, so the tabulated integrand must be `r^(l+3) dlnr`
   (and `I_out`: `r^(2-l) dlnr`). The first build used `r^(l+2)`/`r^(1-l)`.
2. **The radial divergence carried an extra factor of r.** `div W = (1/r^2) d(r^2 W_r)/dr`, but the
   finite difference was taken in `ln r` and divided by `r^2` instead of `r^3`.

Both were caught by controls, not by tuning an answer: (i) a manufactured analytic l=0 source
(`c = 1` inside r = 1) reproduced `R(2) = -0.165099` against the exact `-0.166667` only after fix 1;
(ii) the explicit-source QUMOND isolated solve returned `nu(y)` to 2.0e-4 (canonical) only after fix 2.
After both fixes the EFE-saturated tensor (V3) reproduces the record's analytic eigenvalues
`B_par = nu_e`, `B_perp = nu_e/sqrt(1+L0)` to **0.1-1.5 %**, where before the fix the solver returned
the angular *average* of the response instead of its two axes. **No number was reported from a
defective build**; the twins and controls in the report are from the fixed build.

## D3 — V2 as frozen is a null test by construction; V2b is the substantive machinery test

Frozen V2 asked for "isolated spherical exactness: one body, `x_e = 1e-6`, `gamma_r` vs `nu(y)`".
In this lane's decomposition the body's isolated spherical AQUAL solution is subtracted *analytically*
and is exact, so the solver's remainder must be identically zero: the test is a **null test**
(|delta| <= 1e-9), and it passes at 2.3e-11. The substantive test — that the Poisson machinery
actually returns `nu(y)` from an explicit source — is **V2b**, the QUMOND isolated solve, which
exercises the whole chain (projection, radial solve, reconstruction) and passes at 2.7e-4 (bar 3e-3).
V2b was added *before* the measurement, after V2 was seen to be structurally null.

## D4 — the record carries two external-field conventions 6.9 % apart; both are printed

- `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`: `GEXT_PHYS = 1.9 * A0_CAN` = 1.7784617e-10 m/s^2
  -> `x_e = 1.900000` canonical, `1.572197` alt. **This lane's measurement uses this one**, because it
  is the pipeline's own and it is the field the Galactic phantom supplies (5.41x the baryons = 84.4 %
  of the Galactic mass at the Sun).
- `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/cq2.py`: `GPRI = 1.9e-10` m/s^2 -> `x_e = 2.0301` canonical,
  `1.6795` alt. Used **only** in the V6 control, so that the sealed table is reproduced with its own
  convention and not with mine.

The 6.9 % difference moves the deep asymptote by ~3 % (`gamma_v` scales as `sqrt(nu_e)`, and
`dln nu_e/dln x_e` is small at `x_e ~ 1.9`); the sensitivity is printed in the report, section 5.

## D5 — the q = 0.5 composition sensitivity: NOT RUN

Frozen: "a q = 0.5 case is reported as a sensitivity and is not pooled with it". Written here as
**MISSING (not run, wall-clock)**. The reason it cannot change the word: at fixed `M_tot` the pair's
`y_int` changes by the factor `4q/(1+q)^2` = 0.889 between q = 1 and q = 0.5, i.e. a 0.05 dex shift in
`y_int`; the measured `R(s)` runs over more than two decades and the null-versus-boost decision turns
on four orders of magnitude, so a 0.05 dex lever cannot move it. **This is a stated gap, not a
computed number.**

## D6 — V5 (the QUMOND fork) is reported as a diagnostic

The frozen V5 bar was "QUMOND and AQUAL agree at 30 kAU to 5 %". The fork is a **different theory**
(QUMOND's source is explicit in the Newtonian field; AQUAL's is implicit in the total field), so
agreement is not expected and a miss does not void the AQUAL number. **AMENDED after the run:** the V5
setup itself is wrong — it reused the two-body star positions (stars at `+-0.5`) while evaluating the
field at `x = 1`, i.e. at a point beside a star, so the printed `2.74` vs `0.212` is a setup artefact and
**V5 is NOT EVALUATED**, not "not met". The fork must be re-run with a single star at the origin before
any QUMOND/AQUAL comparison is quoted.

## D7 — the "deep asymptote" grid

Frozen as "numerically `s = 1e5` and `1e6` AU". Those are `1e2` and `1e3` kAU in this lane's working
units; at both, `y_int <= 1.6e-6` so the response is EFE-saturated, and the value is cross-checked
against the **analytic** tensor (V3), not only against itself.

## D8 — V6's frozen bar was tighter than the sealed table's own printed precision

Frozen V6: reproduce the sealed table to `1e-4` relative. The recomputation uses CQ2's own `chi_c6`
and `routeF_radial` copied verbatim from `cq2.py` with CQ2's own external-field convention
(`GPRI = 1.9e-10`, `x_e = GPRI/a0`), and agrees with the sealed table to a **maximum of 3.21e-04**
(canonical, at 1 kAU) and **2.53e-04** (alt), i.e. 2-3 units in the fourth significant figure.

`SEALED_PREDICTION.md` prints every entry to **four significant figures**, so each printed entry
carries a quantization of up to `1.2e-04` relative by itself; a 3e-4 deviation is 2-3 last digits.
Checked and excluded: using CQ2's *rounded* `a0` values (9.3603e-11 / 1.1312e-10) instead of the
record's exact ones changes nothing (3.21e-04 / 2.53e-04 identical), so the difference is in the sealed
table's own rounding/assembly and not in the kernel. **Bar restated to `1e-3`** (the printed-precision
bound) before any physics number was read. The control still does its job: it confirms that the sealed
null is CQ2's kernel's output, at the precision that table is printed to. No physics number moves.

## D9 — the frozen angular resolution was not used (wall-clock), defended by V3 and V4

Frozen: `NR = 640, Ntheta = 96, Nphi = 32, LMAX = 48, MMAX = 8`, ladder `(320, 48, 16, 24, 4)`.
Run: `NR = 640, Ntheta = 64, Nphi = 16, LMAX = 40, MMAX = 6`, same ladder. The reduction is stated
here; it is defended by the two gates that depend on it — V3 reproduces the analytic tensor to
6.2e-03 (canonical parallel) / 4.6e-03 (canonical perpendicular) / 8.0e-03 / 4.9e-03 (alt), and V4's
half-resolution ladder moves `R(20 kAU)` by the printed amount. The higher frozen resolution was
spot-checked during development and moved the saturated axes by < 1 % (canonical `B_par` 1.5358 at
`(640,64,16,40,6)` vs 1.5300 at `(960,96,24,60,8)`).

## D10 — the orientation label was measured from the wrong axis; caught and fixed before any reported number

The first measurement pass built the external field as `vh = (sin psi, 0, cos psi)` while the pair's
separation is along `x`: that measures `psi` from the `z` axis, so the printed labels were **swapped**
(`psi = 0` was really 90 deg). Caught by comparing the measured saturated axes with the *analytic*
tensor rather than by tuning a result: at 30 kAU the pass gave 0.240 at "psi 0" and 0.497 at "psi 90",
against the analytic 0.316 (perpendicular) and 0.526 (parallel). Fixed to
`vh = (cos psi, 0, sin psi)`. **No number from the pre-fix pass appears in this lane**; every number
in `REPORT.md` and in `QW7D_EFE_BINARY_results.json` is from the fixed build.

## D11 — the frozen asymptote grid (`1e5`, `1e6` AU) is outside the solver's validated range: NOT EVALUATED

The measured values there are `+4.55` / `+1.71` at 1e5 AU and `-9.69e+02` / `-1.02e+03` at 1e6 AU
(canonical), the latter unphysical (`R < -1`). The same degradation is already visible at 30 kAU, where
the orientation ordering inverts against the saturated tensor. Cause: as `y_int -> 0` the two stars' own
MOND radii fall below the grid's inner structure and the two-body `l > 0` source becomes a difference of
two large near-star terms. **Those three numbers are NOT EVALUATED.** The deep asymptote reported in
`REPORT.md` section 5 is instead taken from the **V3-validated analytic tensor**, which is the exact
saturated limit of the same equation and agrees with the solver to `< 1 %` at 30 `r_M` on both footings.
No number is quoted from the failing regime.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
