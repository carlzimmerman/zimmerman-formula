# FBR1 departures (dated)

## D1, 2026-12-03 about 12:55 UTC, before any graded number

- **What happened.** Criteria section 1 said KRR1's harness is executed "up to its 'graded runs' line". That line comes
  just before the definitions of `corner_set`, `run` and `show`, which the harness needs to build its corners. The
  first run stopped at KA-R0 with `KeyError: 'corner_set'`.
- **The change.** The cut now comes just before KRR1's first graded call (`for f in FOOTS: ... run("B", f, k)`). All of
  KRR1's definitions are executed, and none of its graded runs.
- **What had been seen.** The layout's known answers KA-R1 to KA-R4 had printed and passed. No chi^2 or graded number
  had been computed.

## D2, 2026-12-03 about 13:45 UTC, after AMENDMENT A1's run started, before any of its spectrum numbers were read

- **A1's premise was wrong.** A1 said the Solar-System background "does not depend on the stiffness point". The
  background profile does not, since its dust is 0. The spectrum does.
  - The generated script's own uniform-background check (W4c-b0, which PASSES) verifies the dispersion
    omega^2 = rho_0 (k^2 / chi - K), with chi = k^2 / (K M_theta + gamma_L k^2) + mu_K^2 / K.
  - V3X, and therefore A1's run, set mu_K = 0. That is v3s's point: mu_K < 0.1 per Mpc, negligible below 1,000 AU.
  - **So A1's run grades the superseded P0 / v3s point, not the adopted P9.** Its words are reported as such.
- **At P9 (mu_K = 1e9 per Mpc, so 1 / mu_K = 206 AU), the same closed form gives, on both footings:**
  - **Infrared:** omega^2 < 0 for every k below k_c (k_c r_M = 38.6 canonical, 35.1 alt). That is every wavelength
    above about 1,300 AU, inside V3X's domain (out to 0.1 L*).
  - The limit is omega^2 -> -rho_0 K: an e-fold of about 57 / 53 Myr at the minimum rho-bar_tau (3.98e-6 / 3.36e-6
    a0 / (K r_M)), and faster where rho-bar_tau is larger. This is the Jeans branch of the cold component: the
    clustering P9 was adopted to give.
  - **Ultraviolet:** omega^2 / k^2 -> a positive constant (6.7e-4 / 8.1e-4 in these units). mu_K adds no gradient
    instability.
  - Computed in a one-line evaluation of the verified closed form (gamma_L 1.934e5 and M 3.20-10.24 from V3X). The
    wavelength is set by mu_K alone, because gamma_L k^2 dominates.
- **What this means for G8b at P9:**
  - V3X's test (every omega^2 > 0) cannot pass at P9 for the action alone. The long-wavelength modes are
    Jeans-unstable inside the Solar System.
  - Read strictly as a gradient (UV) instability, H2 is not failed by mu_K.
  - The word therefore stays **NOT DECIDED**, now with this obstruction named. The background rho-bar_tau itself also
    gains a -mu_K^2 (phi + C) / K term at P9, which was not evaluated.
  - Inside R_3, rule 6 keeps the cold component out by rule. That is G0's FAIL (rules not built from the action), seen
    from the health side. It matches STF1: without rule 6, the action alone at 1e7 puts 1,590x the ephemeris bound
    inside Saturn's orbit.

## D3, 2026-12-03 about 14:20 UTC, before any number of AMENDMENT A2

- **A2's check 1 line was wrong.** A2 asked for a uniform sheet to give ESD "within 1e-6 of zero" in KRR1's
  projection. `esd_from_M2` takes dM2/dlnR by central differences on a log grid of step 0.0402. For M2 proportional to
  R^2, that leaves a relative error of (2 x 0.0402)^2 / 6 = 1.1e-3 by construction. The 1e-6 line was below the
  harness's own precision.
- **The new line is |ESD / Sigma| <= 2e-3.** The check's substance is unchanged: a1 uses excess counts (real minus
  background), so the mean density is subtracted by construction.

## D4, 2026-12-03, before any row-12 number of AMENDMENT A4

- **What happened.** The launch chain started the row-12 runs only if the KO2 cache rebuild exited 0. The copied
  rebuild ends with `sys.exit(0 if kas_ok else 1)`, and KO2's KA-3b fails by design: that failure is why row 12's
  frozen label is NO VERDICT. So the rebuild exited 1 and row 12 did not start.
- **The check that it is the same rebuild.** `fbr1_ko2_cache.json` equals RGK1's committed `rgk1_ko2_rerun.json` with
  0 differences (every value to 1e-9, runtime fields excluded). The cache is the one RGK1 used.
- **The row-12 runs were started by hand**, with the same three settings A4 names (fix off, fix on, null twin).
