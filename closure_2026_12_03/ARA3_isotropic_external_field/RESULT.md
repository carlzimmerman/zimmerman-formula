**Family A (isotropic external-field response): DEAD at G2.** An isotropic response passes the Solar System (G1, G3), but it puts Arm A's largest boost, nu(y_eN), in every direction. Through the frozen estimator that gives gamma_v = 1.23–1.33, above Arm A's band top on both footings for every variant. The smallest miss is +0.050 (A-iv, alt) and the main model misses by +0.076 to +0.105 (A-iii).

> The Gaia DR4 wide-binary fit had no registered label when this was written: 1.1375 +- 0.0475 (canonical) and 1.1575 +- 0.0487 (alt), statistical error only. Distances to it are printed in units of its error and are not support for anything. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

Criteria: `FROZEN_CRITERIA.md` (66d7bdf9e0). Departures D1–D5: `DEPARTURES.md`.

## The models

- **A-i (by hand).** The internal kernel argument is the rms sum sqrt(y_i^2 + y_eN^2).
- **A-iii (split field, with a Lagrangian).** A-i follows from a Lagrangian. A smoothing operator S of length ell splits the Newtonian field into a local part g_r = (1-S) g_N and an environment part g_s = S g_N. The kernel argument is Y = |g_r|^2 + |g_s|^2. The Newtonian term is kept whole and only the MOND excess is split (D3):
  `lap Phi = 4 pi G rho + (1-S) div[(nu~-1) g_r] + S div[(nu~-1) g_s]`
  - QUMOND form: A-iii-Q. AQUAL form: A-iii-A.
  - The discrete variational identity is checked to 1.5e-8 (`ara3a_var.out`). Twin T3, which drops S from the environment term, fails at 0.19.
- **A-iv (D1).** The linear-sum argument y_i + y_eN.
- **A-ii.** A rescaled constant a0_eff = f a0.

## Gate table (A-iii, the model with a Lagrangian; parent order)

| gate | word | number / source |
|---|---|---|
| G0 covariant local action | **NOT EVALUATED** | Proposed action: ARA2's khronon action with J(Y) changed to J(Y_r + Y_s). Here Y_s is built from a leaf scalar psi with the elliptic leaf constraint (1 - ell^2 D_i D^i)^n psi = ln N, imposed by a Lagrange multiplier. Its static limit is A-iii-A. That limit was obtained by reduction from ARA2's sympy result plus the discrete identity. It was not re-derived from the curvature, and c_T and Phi = Psi were not re-derived. |
| G1 (S3) Q2 | **PASSES** (ell >= 0.3 pc, both footings, kernels n = 1 and 2) | See "Key numbers" below. Calculation in `ara3a_q2.out`. |
| G2 wide binaries | **FAILS** | 6-seed centres from the frozen estimator with Amendment 10's population and grades (`ara3a_wb.out`); see "Key numbers" below. |
| G3 (S1/S2) | S2 **PASSES**; S1 not computed | Planetary tail at ell = 0.3 pc, worst case n = 1: Mars 7.2e-17 (alt 9.0e-17) against the 1.4e-15 bound; Saturn 4.6e-16 (alt 5.8e-16) against 7.0e-15. In the ell -> infinity limit the tail is 10^-2272 (Mars) and 10^-365 (Saturn) m/s^2 (`ara3a_verify_si.out`). S1 was not computed for this action; ARA2's derivation suggests the change does not affect PPN gamma and beta. |
| G4–G15 | **NOT EVALUATED** | The family is already dead at G2. As in ARA2, C (clusters) and B (CMB) would FAIL for the bare law, and H3 (instantaneous constraint) also fails. |

Other model classes:

- **A-ii (rescaled a0) is DEAD.**
  - Q2 = 0, but to land in the band it needs f(1.9) ≈ 0.07 (base-seed scan: f = 0.05 gives 1.116, f = 0.1 gives 1.236 canonical).
  - The environment of a wide binary at the Sun is the Milky Way's own field there, and the Milky Way obeys the RAR at that same y ≈ 1.3. That forces f = 1, which gives gamma >= 1.50 (the grid ceiling; D2).
- **A-i (by hand)** has no Lagrangian.
  - With a per-body argument, the two-body forces m1 nu~(y_2) G m2/r^2 and m2 nu~(y_1) G m1/r^2 are unequal when m1 != m2, so momentum is not conserved.
  - The total-mass argument conserves it only for two bodies.
  - A-iii conserves total momentum because its Lagrangian is translation-invariant (S is a convolution).

## Key numbers

**Q2 (A-iii-Q):**

- At ell = 0.3 pc: 4.4e-30 s^-2 canonical and 5.1e-30 alt with n = 1, which is 8.5e-4 and 9.9e-4 of the Park bound. With n = 2: 5.5e-31 and 6.5e-31.
- Q2 falls as ell^-3.
- Check K3: in the ell -> 0 limit the code recovers plain QUMOND, 2.4645e-26. ARA2 got the same value independently: 3.189e-26 / 1.294.
- The ell scan crosses the bound between 0.01 pc (2.1x the bound) and 0.03 pc (0.12x).
- The Saturn tail exceeds its bound for ell <= 0.01 pc. Wide binaries need ell >> 0.15 pc anyway.

**Wide-binary gamma_v (6-seed centres, rms 0.004–0.009):**

The band is 1.1614–1.1814 (canonical) and 1.1917–1.2267 (alt). "vs fit" is (centre − fit) / sigma_fit.

| model | canonical (vs fit) | alt (vs fit) |
|---|---|---|
| A-iii-Q, total-mass grade | 1.2576 (+2.53) | 1.3025 (+2.98) |
| A-iii-Q, benchmark-corrected grade (f_tm recomputed for nu~) | 1.2814 (+3.03) | 1.3313 (+3.57) |
| A-iii-A, total-mass grade | 1.2551 | 1.3004 |
| A-iii-A, corrected grade | 1.2797 | 1.3284 |
| A-iv, total-mass grade | 1.2326 (+2.00) | 1.2763 (+2.44) |
| A-iv, corrected grade | 1.2510 | 1.2979 |
| Per-star grade (diagnostic only) | 1.196–1.203 | 1.231–1.239 |

- Every variant is above the band top. The deep-EFE boost alone is sqrt(nu(y_eN)) = 1.2139 / 1.2592, which is the superseded Amendment 9 point and already above both tops.
- Controls: the Newton injection gives 1.0022 / 1.0030. Twin T2 (no external argument) moves gamma by +0.24 / +0.19.

**Boost against separation** (A-iii-Q, alt, M_tot = 2 Msun, from `ara3a_wb.out`):

| separation (kAU) | 2 | 5 | 10 | 30 |
|---|---|---|---|---|
| sqrt(B) | 1.003 | 1.069 | 1.196 | 1.258 |

## Galaxies, dwarfs, literature

- **Isolated galaxies.** With ell much smaller than the galaxy, g_r ≈ 0 and the law reduces to the registered nu, with O(ell^2/R^2) corrections. This was derived, not scored against data.
- **Dwarfs in an external field.** In the deep-EFE limit A-iii's boost is nu(y_eN), which is the strength used by the usual 1-D external-field estimates. So the Crater II type predictions are unchanged in strength. Not computed against data.
- **Literature (PROVISIONAL: from memory, no source text read tonight).** Milgrom's QUMOND, generalised QUMOND and tripotential theories, and the Zhao–Famaey variants, all have local gradient-dependent field equations, so their external-field effect is anisotropic and Q2 is not zero. The Chae et al. detections fit the strength of the external-field effect with spherically averaged formulas, so they do not obviously require the anisotropy.

## Not verified

- G0's covariant derivation: c_T, Phi = Psi and S1 were not re-derived for the new terms.
- G1's second route shares its source construction with the first; only the smoothing step is independent. Check K4 fails at ell = 0.3 pc with n = 2 (10 % / 6 %; D5).
- Twin T1 bites under the frozen wording (2.9e-27 against the clean 1.5e-35) but not under the script's stricter line (D4).
- The wide-binary composition uses Amendment 10's isolated-quadrature f_tm convention.
- The literature look-ups above.
