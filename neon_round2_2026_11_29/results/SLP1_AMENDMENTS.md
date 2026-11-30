# SLP1 AMENDMENTS (criteria sha256 581a66a1efedb09fb4de7f897cfe5dbfd3ba560648ca95bb8f2bbd6100b1aeb1)

## A0 (implementation, before any graded number was read)

- A0a. `slp1_derive.py`: sympy's `series` failed on the square root; the second-order expansion is taken by direct
  differentiation at zero perturbation (same quantity). The hyperbolic functions of the background rapidities are
  written through E = exp(eta) so every entry is rational; the generic 3+1 vorticity checks are evaluated at their
  test point before the projection sums (same quantity, no simplification of the full expressions).
- A0b. KA1 and KA2 first printed FAIL because omega and k were complex symbols (conjugates in the residuals) and
  Q0 - 1 had no sign; declaring omega, k real and Q0 = 1 + q with q > 0 makes both residuals 0. No physics changed.
- A0c. After the frozen run, `slp1_numbers.py` gained the flags `--mt1`, `--mt2` (frozen twins) and `--A1` (below).
  Without a flag the script computes what the frozen run computed; the frozen outputs `slp1_numbers.out/.json` were
  written before the edit.
- A0d. The drag ratio's denominator is rho_law a R_k (a pressure), not rho_law a (a force density) as the criteria
  wrote; the tadpole of the Lagrangian is a pressure. Reported only, never graded.

## A1 (POST HOC, after the frozen T2 numbers were read)

The frozen T2 sets the transit dust density to AEK1's background value (rho_bg / rho_law = 3e-4 to 2e-3). Gemini's
Neon, in a reply pasted by the owner after the frozen run, derived the same Hessian analytically (Theorem 2) and
estimated growth for rho_d / rho_law ~ 0.2. A1 reruns T2 unchanged except rho_d = 0.345 / 0.215 rho_law, the
amount line itself (the largest cold part the keep-out is allowed to leave). Output `slp1_numbers_A1_posthoc.*`. Kept
apart from the frozen word; it changes no frozen word.

Also recorded here (POST HOC, from `scratchpad` check, numbers in RESULT.md section 4): the k -> 0 heavy branch is
tachyonic in the K1(n=1) cells checked, as Neon's Theorem 2 says, but only for wavelengths of order 10^5 kpc; the
frame's own gradient term c123 k^2 stabilizes it for every k >= 2 pi / R_k (the frozen range).
