# GQS1 addendum A1 result: support held only for the turbulent sheet. Near-thermal sheets are left exposed, and the trace-free key does not escape

Written 2026-12-08 at about 06:05 UTC. Criteria `GQS1_A1_CRITERIA.md` were committed alone first (local 7afa181332).
They were written after GQS1's result, so the addendum is not blind. `gqs1_a1.py` was run as main, `--mutate` and
`--grade`; then the Lean certificate and mutant were checked. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
**Information only. Changes no gate word. Adopts nothing.**

## First line

| footing | word |
|---|---|
| canonical | **M1 UNSTABLE IN** sigma_NT 0.1 km/s: B along the normal (10, 30 uG), B in plane with k exactly normal (10 uG), B in plane with tilted k (10, 30 uG) \| sigma_NT 0.2 km/s: B along the normal (10, 30 uG) |
| alt | **M1 UNSTABLE IN** sigma_NT 0.1 and 0.2 km/s: B along the normal (10, 30 uG), B in plane with k exactly normal (10 uG), B in plane with tilted k (10, 30 uG) |

**Every subcase with sigma_NT = 0.5 km/s is stabilised**, on both footings. The word is the union over the two T* rows.

**Control row TF: the trace-free key does not escape.** With T = sqrt(2/3 H^TF:H^TF) + T_host, sympy gives the key on
the sheet line as T_F = (2/3)(lam + eps), so d^2T/deps^2 = 0. This confirms the coordinator's by-hand reading.

The trace-free key is also *worse* than GQS1's key elsewhere. It loses GQS1's stiffening of the filament and of a
regular core centre: the direction with q' = 2/3 has no T'' term, and c*^2 = 4 pi G rho (4/9) W_Q / (T*^2 (1+tau)^3)
then grows with density. The values below are information, not graded, in km/s:

| key and geometry | canonical 3.65e-26 | canonical 4.22e-26 | alt 2.98e-26 | alt 3.16e-26 |
|---|---|---|---|---|
| trace-free, sheet | 0.263 | 0.245 | 0.312 | 0.303 |
| trace-free, filament (k along the axis) | 0.368 | 0.342 | 0.437 | 0.424 |
| trace-free, core-centre limit | 0.567 | 0.527 | 0.672 | 0.653 |
| GQS1's key, sheet | 0.284 | 0.264 | 0.336 | 0.327 |
| GQS1's key, filament | stiffened | stiffened | stiffened | stiffened |
| GQS1's key, sphere | stiffened | stiffened | stiffened | stiffened |

## Support for the M1 sheet

The jet is GQS1's sheet: rho0 = T*/(4 pi G), which is n_H2 9,300 / 10,700 (canonical) and 7,600 / 8,000 (alt) cm^-3.
c_s = 0.188 km/s; k = 10/(0.1 pc); the line is t_ff.

**Magnetic (ideal MHD, with the screen as an isotropic negative pressure a^2 = c_s^2 + sigma_NT^2 - c*^2).** One
compressive branch is (k^2/2)[a^2 + v_A^2 - sqrt(...)]. It is negative whenever a^2 < 0 and k has any component along
B. So:
- **B along the sheet normal (k parallel to B).** This is the common case for sheets built by flow along B. **There is
  no protection at all**; the growth equals GQS1's for any B.
- **B in the sheet plane, k exactly along the normal.** The fast branch has omega^2 = k^2 (a^2 + v_A^2). This is
  stabilised once v_A^2 > c*^2 - c_s^2 - sigma_NT^2. It holds at 30 uG on every row. At 10 uG it holds only where
  sigma_NT is large enough.
- **B in the sheet plane, k tilted by phi toward B.** The slow branch still grows, with a peak at phi of 11-15 deg. At
  30 uG the growth speed is 0.024-0.054 km/s, which is slower but not zero. Its growth time sits close to t_ff:

  | row | sigma_NT 0.1 km/s | sigma_NT 0.2 km/s |
  |---|---|---|
  | canonical 3.65e-26 | 3.05e5 yr vs t_ff 3.19e5 (unstable) | |
  | alt 2.98e-26 | 1.8e5 yr (unstable) | 3.39e5 yr vs 3.53e5 (unstable) |
  | canonical 4.22e-26 | 4.2e5 yr (stable) | |
  | alt 3.16e-26 | | 3.99e5 yr (stable) |

  Several of these verdicts are marginal.
- **Field strengths.** v_A is 0.13-0.15 km/s at 10 uG and 0.38-0.45 km/s at 30 uG. As information, B = 100 uG
  (roughly the upper envelope of Crutcher 2012's B-n relation, **from memory**) leaves the B-parallel case exactly as
  unstable. At that field, the in-plane tilted mode at sigma_NT 0.1 has t_g 3.2e5 yr, at the line.

**Turbulent (effective pressure; generous to stability, because turbulence is not a true restoring force at the
scales that grow).** The margin below is c_s^2 + sigma_NT^2 - c*^2_max, in (km/s)^2:

| row | sigma_NT 0.1 | sigma_NT 0.2 | sigma_NT 0.5 |
|---|---|---|---|
| canonical 3.65e-26 | -0.035 | -0.005 | +0.205 |
| canonical 4.22e-26 | -0.024 | +0.006 | +0.216 |
| alt 2.98e-26 | -0.068 | -0.038 | +0.172 |
| alt 3.16e-26 | -0.061 | -0.031 | +0.179 |

Coherent, near-thermal dense cores (sigma_NT about 0.1 km/s or less; Goodman et al. 1998, Pineda et al. 2010, **from
memory**) are therefore not held up.

**Growth, with B along the normal:**

| row | sigma_NT 0.1 | sigma_NT 0.2 |
|---|---|---|
| canonical 3.65e-26 | 0.187 km/s, t_g 5.2e4 yr | 0.070 km/s, t_g 1.4e5 yr |
| canonical 4.22e-26 | 0.155 km/s, t_g 6.3e4 yr | stable |
| alt 2.98e-26 | 0.260 km/s, t_g 3.8e4 yr | 0.194 km/s, t_g 5.0e4 yr |
| alt 3.16e-26 | 0.248 km/s, t_g 4.0e4 yr | 0.177 km/s, t_g 5.5e4 yr |

The free-fall time t_ff is 3.0-3.5e5 yr.

## Controls

| control | result |
|---|---|
| TF | trace-free key does not escape (above) |
| K0 | B = 0, sigma_NT = 0 reproduces gqs1.json's sheet c* and t_g to 2e-16 |
| KM | branch formula vs the 2x2 MHD eigen-solve agree to 4e-16 |
| MUTATE | applying v_A to k parallel to B changes verdicts on both footings (`gqs1_a1_MUTATE.json`) |
| Lean | `GQS1_A1.lean` proves both words over the 36 + 36 graded rows: exit 0. `GQS1_A1_MUTATE.lean`: exit 1 |

**A departure, stated.** A first run of the information-only TF print had a typo: the sphere-centre jet's H_33 was set
to 0. It was also evaluated at 15 digits. Together these printed a wrong (negative) sphere-centre value. The typo was
fixed and the evaluation raised to 60 digits before grading. A separate 60-digit finite-difference check confirms the
positive limit, (4/9)/(1+tau_h)^3 per W_Q/T*^2. No graded row was affected.

## By-hand against result

The guess was "UNSTABLE IN coherent near-thermal cores for k with a component along B; B-perp-exact stabilised at
30 uG". It held, with these refinements:
- alt also fails at sigma_NT 0.2;
- canonical 4.22e-26 is held at sigma_NT 0.2;
- the in-plane tilted mode at 30 uG sits at the t_ff line.

## Reading (information)

Observed support saves the sheet only in turbulent gas (sigma_NT of about 0.5 km/s). Coherent, near-thermal, sheet-like
gas at about 1e4 cm^-3 stays unstable on both footings in this screen. That holds when the field runs along the sheet's
normal, and in-plane fields do not reliably protect it either. Neither key choice (Frobenius or trace-free) removes
this.

## Limits

Linear, leading order in k, ideal MHD. Turbulence is treated as pressure. B and line widths are representative values
quoted from memory. The trace-free key was only control-rowed; it was not re-graded on M2-M4.
