# SEF1 departures

Written 2026-12-08, after stage A's symbolic exploration and before any stage B or C number. Committed alone. Information
only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and ell FITTED.

- **D1, stage B's member.** Exploratory sympy on the F = 0 slice (`sef1.py` reproduces it) finds a branch of the
  family that keeps the law exact. It has u_CC = 0, u_CE = (u_PC u_PE + u_PP) / (u_PE + 2 u_PP),
  u_EE = u_PE^2 / u_PP and v = 0. Its kinetic symbol reduces to K_kin / k^2 = K0 + (1 + K0) w F^2 and its static
  rescale to s0 = 1 + K0, with K0 = (2 u_PC - r) / (1 - 2 u_PC) and r = u_PP^2 / (u_PE + u_PP)^2. Every member of
  the branch therefore acts on stages B and C through the single number K0. At F = 0, after chi is eliminated, the
  member is JPK1's khronometric form with kappa = K0 / (1 + K0) and alpha = 2 kappa.
  Stage B runs on this one-parameter reduction. Kappa takes JPK1's delta_alpha grid ({0} plus 1e-12 to 1e-1, 4 per
  decade) and lambda_s takes JPK1's grid, on the same band and with the same rows. S1 is strict, and the script checks
  it symbolically. This fixes how "that member" in criteria section 4 is chosen. The choice is derived, not tuned.
- **D2, powers n >= 1.** A factor (k ell_*)^(2n) multiplies every coefficient by s(k) > 0, which varies with k. (S)
  and (K) must hold at every k, so the F = 0 slice's conditions must hold identically in s as well, with s0
  independent of s. The script solves that system. Because (K) depends only on the F = 0 slice (the u's), a NONE
  there is NONE for that n, whatever the v's are.
- **D3, the MUTATE word.** The main word may also read A STATIC-EXACT FLOOR EXISTS. Then the frozen mutant (drop (S))
  shows only that the search can return a yes. It does not discriminate, and the result says so.
