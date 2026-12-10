# ELV1 — departures from the brief and from FROZEN_CRITERIA.md

- **D1 (build flag).** lake 4.34 has no `-j`. Builds ran with LEAN_NUM_THREADS=2, as DRV1 D1 did. Peak RSS was
  measured: 2.81 GB, under the 6 GB cap.
- **D2 (normalisation of L).** The brief writes the kinetic term as r^2 F(phi'^2)/(8 pi G). ELV1 uses DRV1's own
  normalisation, r^2 a0^2/(8 pi G) F(phi'^2/a0^2), whose g-derivative is DRV1's `flux_from_F`. F's argument is then
  dimensionless. The two differ only by the a0 scaling that DRV1's F already assumes.
- **D3 (regularity, stated as hypotheses).**
  - Test functions are C^1 on all of R and vanish at a and b. This class is larger than C_c^infinity, so
    "stationary" is a stronger hypothesis. The fundamental lemma uses only smooth bumps, so the iff is unaffected.
  - phi is C^2 on the closed interval in the sense of a two-sided derivative at every point of [a, b], the second
    one continuous on [a, b]. This means phi is defined and differentiable just outside a and b. It is harmless
    because E2c uses every [a, b] inside (0, inf).
  - rho is continuous on [a, b].
  - g = phi' > 0 on [a, b]. This is DRV1's `StaticSphere.g_pos`. It makes the flux differentiable through
    Q(p) = p^2/(4 pi G (a0 + p)). L' is not shown to be differentiable at p = 0, and nothing needs that.
- **D4 (local form of the action principle).** The action on all of (0, inf) can diverge. Stationarity is required
  on every compact [a, b] inside (0, inf). This is the standard local Euler-Lagrange formulation.
- **D5 (scope of S2b).** The non-spherical 3-D variation was not attempted. S2b's word is PROVED (spherical), and
  the disc field equation remains DRV1's gap (ii).
- **D6 (FRW regularity).** E3a-E3d need a > 0 and a differentiable, and rho differentiable. The pressure p needs no
  regularity, because the time component involves p only algebraically. The stretch (Ricci, Einstein, Bianchi)
  needs a twice differentiable (a' and a'' named).
- **D7 (conventions in the stretch).** The sign convention is
  R_mn = d_l Gamma^l_mn - d_n Gamma^l_ml + Gamma^l_ls Gamma^s_mn - Gamma^l_ns Gamma^s_ml, which gives
  R_00 = -3 a''/a. Einstein's equation is taken as G^{mu nu} = k T^{mu nu} for any k != 0 (k = 8 pi G / c^4 in
  physical units). Lambda enters T as the perfect fluid p = -rho_Lambda, the same as a Lambda g^{mu nu} term.
- **D8 (what replaces P8).** DRV1's P8 says rho_Lambda has zero time derivative. On flat FRW it now follows from
  either of two sets of premises. The first: the Lambda component is conserved on its own
  (`lambda_rho_const`). The second: Einstein's equation for the total fluid holds and the non-Lambda sector is
  conserved on its own (`lambda_const_of_einstein`). Both carry one physics premise: Lambda exchanges no energy with
  anything else. ELV1 names that premise and does not prove it.
- **D9 (stretch scored).** The criteria scored the FRW Einstein-tensor Bianchi identity only if it was proved. It
  was proved, and it appears in RESULT.md as such. The general-spacetime identity is still not claimed.
- **D10 (mutant generation).** The mutant twins copy the library theorem block verbatim and change only the
  statement. Each mutant fails with type mismatch or no-progress errors where the unchanged proof script meets the
  false statement. The matching control copies compile.

## Addendum A1 (3-D variation)

- **D11 (region).** The region is a box. Mathlib's divergence theorem is stated on boxes, and general domains were
  not attempted. This is residual R1 in RESULT_A1.md.
- **D12 (test class and fundamental lemma).** The test functions are C^1 with compact support inside the open box.
  The fundamental lemma is Mathlib's `IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero`, which tests against
  smooth compactly supported functions, all of which are in this class. ELV1 upgrades its a.e. conclusion to every
  point using continuity and positivity of the measure of open sets. The equation is proved at interior points;
  the converse direction does not need the boundary.
- **D13 (extension of F).** DRV1's F is not differentiable at 0 as a function on R. A1 uses F(|s|), which agrees
  with F wherever the functional evaluates it (s = |grad psi|^2 >= 0) and is C^1 on R. The literal functional and
  the extended one are proved equal (`action_lit_eq`, `stationary_lit_iff`), so the theorem is stated for the
  literal one.
- **D14 (regularity).**
  - phi is C^2 on all of R^(n+1) and rho is continuous on the closed box.
  - Form B's instance assumes grad phi != 0 on the closed box (R2). Its flux is then C^1 on the open set where
    grad phi != 0, which contains the box.
  - The spherical consistency check needs Phi' = g > 0 on (0, inf) and q = mu(g/a0) g differentiable at r.
  - Factor convention: mu = F', not the brief's 2F' (RESULT_A1.md).
