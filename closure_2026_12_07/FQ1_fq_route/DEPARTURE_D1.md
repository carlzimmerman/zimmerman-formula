# FQ1 departure D1 (written after run 1 stopped in item 1; before any item 2-5 number)

Run 1 printed K0 and item 1a only, then stopped on a code defect (brentq rtol 4e-16 below scipy's floor 8.9e-16).
No number of items 1b-5 was printed.

**What K0 showed.** In FPP2's convention (Q's sign fixed by the GR control of the static sector, f = Q gives
lap Phi = 4 pi G rho), the full nonlinear Q is:
- static weak field, Phi = Psi: Q = -2 |grad Phi|^2 (as frozen: PASS);
- flat FRW, Cartesian comoving, lapse N: **Q = -6 H^2/N^2**, not the frozen +6 H^2/N^2. The +6 H^2 line was taken from the
  literature convention (Beltran Jimenez et al.), whose overall sign of Q is opposite. The relative sign of the FRW and
  static pieces is convention-independent: both are negative here. (Check by hand: the conformal mode a and the Newtonian
  potential both enter the Einstein-Hilbert Lagrangian with a negative quadratic sign: -3 a adot^2/(8 pi G N) and
  -|grad Phi|^2/(8 pi G).)
- embedded (comoving, a(t), Phi(x)): every leftover beyond -2 |grad_x Phi|^2/a^2 carries H. With the corrected sign,
  **Q_tot = -(6 H^2/c^2 + 2 g^2/c^4) (1 + O(Phi))**: the two pieces add.
- K0 Friedmann line: a substitution defect (the Subs object was not replaced) printed False. Not a physics result.

**Changes (no line or threshold moved):**
1. K0 FRW control now reads: Q = -6 H^2/N^2 in this convention, and the physical check is that the same action sign that
   gives Newton statically, (c^4/16 pi G) int sqrt(-g) Q, gives GR's Friedmann 3 H^2 = kappa rho from the minisuperspace
   (dL/dN at N = 1). Friedmann for general f: 12 H^2 f'(Q) + f(Q) = 2 kappa rho at Q = -6 H^2 (derived in sympy,
   chain rule written out to avoid the Subs defect).
2. Since Q < 0 on FRW and in the embedding, the law's f (defined on Q < 0) applies with no extension: **E1 and E2 are
   moot**. Items 4, 5a, 5b are graded with the single f. Omega_f = -(12 H^2 F' + F)/(6 H^2), F = f - Q.
3. Item 5b: u_tot = l sqrt(|Q_tot|/2) = sqrt(u_F^2 + x^2), u_F = sqrt(3) l H0/c, x = g/a0; solve x mu(u_tot) = y.
   Kill line unchanged: LAW LOST IN COSMOLOGY if |log10(nu_eff/nu)| > 0.1 dex at y = 0.1.
4. MUTATE M3 (drop Q.Qtilde) cannot bite on FRW (Qtilde_t = 0 there); it reads on the static K0 line instead (FPP2's own
   mutant): it must stop giving -2 |grad Phi|^2.
5. brentq rtol 4e-16 -> 1e-15 (defect).

By-hand expectation, revised before any number: 5b still LAW LOST, now more simply: f' = mu(sqrt(u_F^2 + x^2)) ~
mu(u_F ~ 12) ~ 0.92 through the MOND regime, nu_eff ~ 1.08 vs nu(0.1) = 3.70 (~ -0.53 dex). 5a: Omega_f =
2 [ln(1+u_F) - u_F/(1+u_F)]/u_F^2 ~ +0.02 (SANE). Item 4: f' = mu(u_F) > 0, c_T = 1.
