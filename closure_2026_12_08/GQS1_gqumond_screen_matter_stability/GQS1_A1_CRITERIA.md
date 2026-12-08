# GQS1 addendum A1 frozen criteria: is M1's sheet held by the support real molecular gas has (magnetic, turbulent), and does a trace-free key escape?

Written 2026-12-08 at about 05:55 UTC (clock read first: 05:52), committed alone, before any script or number of this
addendum. Written after GQS1's graded run (origin 647990e3f1), so it is not blind to it. The coordinator first asked for
a trace-free key re-grade, then redirected: the trace-free key becomes one control row, and the main question is the
support GQS1 left out. kappa = 1/2 and 5.41 FITTED. Footings never pooled. **Information only. Changes no gate word.
Adopts nothing.**

## 1. Control row TF: does the trace-free key escape? (one row, no re-grade)

The key is T = sqrt((2/3) H^TF:H^TF) + T_host, with H^TF = H - (tr H / 3) I. sympy computes the second variation of the
key along delta H = nn on the sheet jet H = h nn. **The row reads "trace-free key does not escape"** if both of these
hold:
- d^2 T / d eps^2 = 0 there (the key is linear, (2/3) h, along the sheet normal);
- the sheet's c*^2 = 4 pi G rho0 N is > 0 at every row.

The sheet's c* under this key is printed. As information only, sympy also prints the filament, and the sphere-centre
limit (H^TF -> 0 with axisymmetric shape), under the trace-free key. This is not graded.

## 2. Support rows for the M1 sheet (graded), on each footing and T* row

The jet is GQS1's M1 sheet, unchanged: rho0 = T*/(4 pi G) (n_H2 about 7,600-10,700 cm^-3), GQS1's key, and g0 = 2.32e-10.
L = 0.1 pc, k = 10/L, and the time line is t_ff, all as in GQS1. c*^2(phi) is GQS1's closed form along a direction at
angle phi from the sheet normal (q = cos^4 phi). c_s is 0.188 km/s (10 K, mu 2.33).

- **(a) Magnetic.** B is 10 and 30 microgauss (the coordinator's range). As information, B = 100 microgauss is read
  beside them: roughly the upper envelope of Crutcher 2012's B-n relation at 1e4 cm^-3, quoted **from memory, not
  re-checked**. Alfven speed: v_A = B / sqrt(mu0 rho0).
  - *Ideal-MHD frozen symbol with the screen term.* The screen enters as an isotropic negative pressure, so
    a^2 = c_s^2 + sigma_NT^2 - c*^2(phi). The two compressive branches are
    omega^2 = (k^2/2)[a^2 + v_A^2 +- sqrt((a^2 + v_A^2)^2 - 4 a^2 v_A^2 cos^2 theta_B)],
    with theta_B the angle between k and B.
  - Orientations graded:
    - **(B-par)** B along the sheet normal: k parallel to B. The growing branch is unaffected by B.
    - **(B-perp-exact)** B in the sheet plane, k exactly along the normal: omega^2 = k^2 (a^2 + v_A^2).
    - **(B-in-plane)** B in the sheet plane, k tilted by phi toward B (cos theta_B = sin phi): the largest growth over
      phi in [0, 90 deg] on a 901-point grid.
- **(b) Turbulent.** sigma_NT is 0.1 km/s (a coherent, near-thermal dense core: sigma_NT below c_s), 0.2 and 0.5 km/s.
  These are the coordinator's 0.1-0.5 range. "Coherent cores near-thermal" is quoted from memory (Goodman et al. 1998;
  Pineda et al. 2010), not re-checked. Turbulence is treated as an effective isotropic pressure added to c_s^2. **Caveat
  stated now:** turbulence is not a true restoring pressure at the scales that grow; this reading is generous to
  stability.
- **(c) Combined margin.** For each (sigma_NT, B, orientation), the margin is c*^2_max against c_s^2 + sigma_NT^2
  (+ v_A^2 only where it acts). A subcase is **unstable** if growth exists and t_g at k = 10/L is < t_ff.

## 3. Words, per footing

- **M1 STABILISED BY OBSERVED SUPPORT:** no subcase with sigma_NT in {0.1, 0.2, 0.5} and B in {10, 30} microgauss, at
  any orientation, is unstable.
- **M1 UNSTABLE IN <subcase>:** the subcases that are unstable, named by sigma_NT and orientation.
- **NOT EVALUABLE:** any control of section 4 fails.

## 4. Controls

- **TF:** section 1 (it is a reported control row; its reading does not change the word).
- **K0:** with B = 0 and sigma_NT = 0, the sheet's c* and t_g reproduce gqs1.json to 1e-10.
- **KM:** the MHD branch formula against a direct 2x2 eigen-solve of the linearised ideal-MHD + screen system: k along
  z, B in the x-z plane, compressive velocity components (vx, vz), at 5 random points, to 1e-10.
- **MUTATE:** v_A applied for k parallel to B (magnetic support where it physically cannot act). This must change at
  least one subcase verdict per footing.
- **Lean:** a certificate over the integer-rounded subcase rows; a one-verdict-flipped mutant must fail (exit 1).

## 5. By-hand expectation (may be wrong)

**TF.** The sheet key is linear along the normal under either key, so the trace-free key does not escape. Its sheet c*
is about 0.30-0.35 km/s. By hand it is also *worse* elsewhere: the filament and a regular core centre lose GQS1's
convexity stiffening (q' = 2/3, the T'' term vanishes), and c*^2 = 4 pi G rho (4/9) W/T*^2 then grows with density.

**Magnetic.**
- v_A at about 1e4 cm^-3 is about 0.14 km/s at 10 microgauss and about 0.4 km/s at 30 microgauss.
- The slow branch is negative whenever a^2 < 0 and cos theta_B is nonzero, so B protects only k exactly perpendicular
  to B.
- B-par is unprotected.
- B-in-plane still grows at small tilt, at a reduced rate.

**Turbulent.**
- c*^2 for the sheet is about 0.070-0.113 (km/s)^2, against c_s^2 = 0.035.
- sigma_NT = 0.1: unstable on every row.
- sigma_NT = 0.2: canonical 3.65e-26 and both alt rows unstable; canonical 4.22e-26 stable.
- sigma_NT = 0.5: stable.

**Guess:** M1 UNSTABLE IN coherent near-thermal cores (sigma_NT about 0.1-0.2 km/s), for B along the normal and for
B in the plane with tilted k, on both footings. B-perp-exact is stabilised at 30 microgauss.

## 6. Limits

Linear, frozen-coefficient, leading order in k, ideal MHD. Turbulence is treated as pressure. Field strengths and line
widths are representative values quoted from memory, not a fit or a survey read. Not blind.
