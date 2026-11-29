# PAY1 stage B: the blind twin's report (verbatim, paths scrubbed)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

The twin's `sim.py` (a failed first attempt, by its own account) is not kept. `calc.py` prints `+inf` in its own
quadrature column (its integrand is evaluated at the end point m = 0); `quadchk.py` redoes that quadrature in
u = sqrt(m) and agrees with the closed forms to 16 digits. `calc.out`, `quadchk.out` and `sim2.out` here are the
lead's re-run of the three scripts.

BLIND CHECK, PAY1-type ledger. I derived everything from your statement. Scripts are in (the session's scratch folder)/pay1_blind/ (calc.py, quadchk.py, sim2.py; sim.py is a failed first attempt). I used mpmath at 40 digits. Every closed form below matches tanh-sinh quadrature to 16+ digits.

**1. Equilibrium.** Balance per unit mass is 1/x² + g − g/(1−g) = 0, which gives g²/(1−g) = 1/x². With g = M/x² this becomes M² + M − x² = 0, so M = (√(1+4x²)−1)/2. Then x_t = √(X_s(X_s+1)). The residual at five radii (x_t/10, x_t/4, x_t/2, 0.8x_t, x_t) for X_s = 5 is at most 4e-40.

**2. Energy functional.** Label each shell by its enclosed held mass m. The force on a shell depends only on its own r and m, so each shell has its own conserved energy. Total:
E = ∫₀^{X_s} dm [ ṙ²/2 + U(r; m) ]
U(r; m) = −(1+m)/r + √m·artanh(√m/r), valid for r > √m, with U → 0 at infinity.
The term −∫ m dm/r is the Newtonian self-energy. −∫ dm/r is the coupling to the baryons. The support term is ∫ √m·artanh(√m/r) dm, because ∫_r^∞ m/(s²−m) ds = √m·artanh(√m/r).
At equilibrium (r² = m² + m), artanh(1/√(1+m)) = asinh(1/√m).

**3. Formulas** (X = X_s, energies in G M_b²/r_M):
- Newtonian potential energy of the profile: W_N = −∫(1+m)/r dm = −[√(X(1+X)) + asinh√X]
- Support term: S = (2/3)X^{3/2}·asinh(1/√X) + (1/3)[√(X(1+X)) − asinh√X]
- (a) E_H = W_N + S = (2/3)X^{3/2}·asinh(1/√X) − (2/3)√(X(1+X)) − (4/3)asinh√X
- (b) E_F = W_N/2. This uses the virial theorem 2K + W = 0 with the point mass fixed. The baryon self-energy is left out of both (a) and (b), so it cancels in the differences.
- (c) D_vir = S + W_N/2
- (d) D_fix = S

| X_s | E_H | E_F | D_vir | D_fix | x_t |
|---|---|---|---|---|---|
| 0.5 | −1.185156537314 | −0.7622521761234 | −0.4229043611905 | 0.3393478149329 | 0.866025403784 |
| 1 | −1.530391432928 | −1.147793574696 | −0.3825978582321 | 0.7651957164642 | 1.41421356237 |
| 2 | −1.919641128959 | −1.797852788782 | −0.1217883401774 | 1.676064448604 | 2.44948974278 |
| 3 | −2.162492637532 | −2.390529756031 | 0.2280371184991 | 2.618566874530 | 3.46410161514 |
| 5.41 | −2.529411427777 | −3.734692207601 | 1.205280779824 | 4.939972987425 | 5.88881142507 |
| 20.96 | −3.406473752919 | −11.84017454898 | 8.433700796060 | 20.27387534504 | 21.4541744190 |
| 59.5 | −4.095971214904 | −31.36911370569 | 27.27314249079 | 58.64225619648 | 59.9979166305 |
| 100 | −4.440748808398 | −51.74848958075 | 47.30774077236 | 99.05623035311 | 100.498756211 |

**4. Root of D_vir.** There is one root in (0, 100): X_s = 2.3667676 (2.36676755158).

**5. mu_H.** Closed form: mu_H = dE_H/dX_s = −√((1+X)/X) + √X·asinh(1/√X), which is just the integrand at m = X_s. It matches a numerical derivative to 12 digits; for example, mu_H(1) = −0.532839975354.
The circular-orbit energy per unit mass at x_t is −(1+X_s)/(2x_t) = −½√((1+X)/X).
- The two are equal at X_s = 0.57670410 (0.576704100174), the only root in (0, 100).
- Below that, mu_H is lower than the orbit energy; above it, mu_H is higher.

**6. Ratios** D_vir / ((16π/3)x_t³):
- At X_s = 59.5: 7.5366451943e-6
- At X_s = 20.96: 5.09722926221e-5

**7. Behaviour.**
- For large X_s, D_vir = X/2 − (5/6)·asinh√X − 7/36 + o(1), so the leading coefficient is 1/2. This was checked numerically to X = 1e7, where the residual is −0.194444 = −7/36. Also D_fix ≈ X + 1/18 − (1/3)·asinh√X, and E_H grows only logarithmically: E_H ≈ −4/9 − (4/3)·asinh√X.
- For small X_s, D_vir ≈ −√X < 0. The held state has lower energy, so converting virialised ordinary matter into it releases energy.
- For X_s above 2.36676755, D_vir > 0, so the conversion absorbs energy.

**Task 2 drifts.** I used 100 equal shells at X_s = 5 with midpoint labels, released from rest at 1.2 × r_eq. Integration was DOP853 at rtol = atol = 1e-12 out to t = 258 (5 × the longest linear period, 51.6; the shortest is 0.044).
- With my functional, the maximum relative drift is 4.1e-11 (E0 = −2.16083296576).
- With the ordinary Newtonian self-energy instead, the drift is 0.174 (E0 = −5.73899).

**Surprises and ambiguities, and how I resolved them:**
1. **A thin shell's own mass.** I gave each shell the midpoint label (inner mass plus half its own). With the "strictly inner" label, the innermost shell has no support and cannot be in equilibrium.
2. **The shells do cross.** Released at 1.2 × r_eq, shells with very different periods break their radial order by t ≈ 0.5, and order stays violated at 99.8% of samples. I enforced your "do not cross" rule by keeping each shell's label fixed. The functional is exactly conserved only under that rule. If shells were relabelled when they cross, the support term would not be continuous across a crossing, because U is nonlinear in m. That case is not a conservative system.
3. **Inner shells come extremely close to the g = 1 wall.** The barrier there is only logarithmic, √m·artanh. For shell 1, the inner turning point sits at (r − √m)/√m ≈ 1e-7; with 200 shells it reaches about 1e-13. A plain r-coordinate integrator fails ("step size less than spacing"). I integrated in q = ln(r − √m) instead.
4. **Virial reading of E_F.** I took 2K + W = 0 with the central mass fixed, where W includes the coupling to the point mass and the self-energy. This gives E_F = W_N/2. The baryon self-energy is excluded throughout.
5. **D_vir in task 6.** D_vir in the ratio is the same total-energy difference as in task 3(c).

Nothing was written outside the scratchpad, and I ran no git commands.
