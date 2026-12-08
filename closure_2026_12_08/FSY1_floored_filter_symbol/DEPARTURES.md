# FSY1 departures (written 2026-12-08, before any FSY1 script exists and before any FSY1 number; committed alone)

Both were found while reading the sources the frozen criteria name, before any code was written.

## D1. The D1 check, restated so it tests what it means

Criteria section 2 says: compute the pencil ratio Pi / kinetic with A2's `analyse` on the law-keeping branch, and show
it carries 1/F^2.

That is not right as written. A2's Fourier Pi = -2 F^2 m rho is the filtered background charge itself (rho~ = F m F
rho in SFR1's notation, written in Fourier form). In the linear mode problem the charge is the **background** field
rho~(x). It does not depend on the perturbation's wavenumber. Only the kinetic symbol does. SFR1 D4 has this form:
omega^2 = rho~ / (w F(k)^2). A literal Pi / kinetic from A2's toy cancels F, and D1 would fail for a bookkeeping
reason.

**Change.** D1 checks with sympy, from A2's `analyse` (text-sliced and executed after a sha256 check of
`sfr1_a2.py`, writing nothing), that on every law-keeping solution kinetic / (k^2 w) = F^2 exactly, and that at
F = 1 it equals the unfiltered k^2 w (A2's KI). With the background charge fixed, the pencil ratio is then
rho~ / (w F(k)^2), which is the 1/F^2 the criteria state. **D1 PASS** if both identities hold.

## D2. K2's reference, which the record does not hold

Criteria section 5 says K2 compares eta = 1 with "the unscreened law's values on the record". No record file gives
the unfiltered law's **monopole** planetary anomaly in SFA1's convention. ARA6's 1.27e4 is the screened hedgehog at
L*; MVS1 and MSC1 are moving cores; the CLOSING_STATEMENT figures are tides.

**Change.** K2's reference is the analytic value the unfiltered law must give at the planets. There g_N >> a0 and
g_N >> the external field 2.32e-10 m/s^2, so the anomalous radial acceleration is a0 y (nu(y) - 1), with
y = G M_sun / (r^2 a0) and nu = 1/2 + sqrt(1/4 + 1/y). That is a0 to better than 1e-6. K2 passes if the eta = 1 sum
lies within 5 % of it at Earth, Mars and Saturn on both footings.

Nothing else changes.
