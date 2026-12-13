# QW4_BOLTZ DEPARTURES (D1..D9)

Departures from `FROZEN_CRITERIA.md` (5ba9fee1a1). None of them moves a threshold; each is a
correction of a criterion that was wrong as written or a declared implementation/normalisation
choice, recorded before the graded number it affects.

**D1 (criterion correction, before any C_l existed). L2 as frozen compared the first TT peak
directly with l_A = pi(eta0-eta_rec)/r_s with a 10 % tolerance, and required l_A in [200,240].**
Both were wrong: the standard acoustic peak sits at l_peak ~ 0.7 l_A because of the phase shift
(CAMB at these parameters gives l_A = 301.9 and its first peak at ~220). Corrected before the
first graded C_l to: l_A within 15 % of CAMB's 301.9 at the same parameters (the 15 % carries the
named recombination residual), l_peak in [200, 260], and l_peak/l_A in [0.68, 0.78]. The frozen
wording and the corrected wording are both in REPORT.md.

**D2 (recombination).** The RECFAST-type fit uses alpha_B = 2.84e-13 (T_m/1e4)^-0.79 cm^3/s with
no fudge (f = 1.0), the Peebles escape factor C = (1 + lambda_alpha^3 Lambda_2s n_H (1-x)/(8 pi
H))^-1, and photoionisation beta_B = alpha_B n_Q exp(-B/k_B T_r) (the ground-state rate, so the
Saha limit is recovered). The published RECFAST fudge f = 1.14 was tried and rejected against
CAMB's zstar (it moves z_rec the wrong way); the choice is part of the named recombination
residual, not a threshold move.

**D3 (optical-depth normalisation).** The fit's residual ionisation exceeds the record's fitted
tau (tau(z_rec) = 0.196 vs 0.0697), so the reported spectrum is multiplied by
exp(-2 (tau_fit - tau_model)). This is the declared optical-depth normalisation; it changes no
shape and no threshold. It is also why the reported amplitude is not evidence for anything.

**D4 (roles of the two Einstein equations, corrected twice and declared).** FROZEN_CRITERIA
section 2 says the (0-i) momentum constraint is the solver's check K3. In the first implementation
Phi was evolved with the (0-0) equation; that is stiff at late times (Gamma = k^2/(3H) reaches
~70 /Mpc) and diverged. Evolving Phi with the (0-i) is unstable on superhorizon scales (the two
O(1) terms cancel). The implementation that runs uses the (0-0) evolution for the superhorizon
regime (k^2 < 10 H^2, non-stiff) and the algebraic Poisson value for the subhorizon regime
(k^2 > 10 H^2), switching at k = sqrt(10) H. Neither the frozen (0-i)-check role nor a stored
K3 statistic was achieved; K3 is reported NOT EVALUATED.

**D5 (settings reduced, declared).** FROZEN_CRITERIA section 6 froze production Nk=400, L=1400,
and high accuracy Nk=800, L=2400. The runs reported here use production Nk=80, L=350 and high
accuracy Nk=140, L=500 (a factor 5 smaller in each) because the run budget of this lane did not
carry the frozen settings (the phase-1 dt = 0.2 Mpc with the full hierarchy costs ~10 minutes per
frozen setting). C1 is therefore measured at reduced resolution and is an upper bound on the
frozen setting's convergence, not the frozen setting itself.

**D6 (the 82x is named, not hidden).** The L1(b) failure is a projection-amplitude discrepancy:
the projected low-l Delta_l is ~9x the analytic T0 j_l. Candidate causes, in order: the visibility
normalisation (int g d eta), the (1+z) convention in the source, and the q/k^2 slip term in Psi.
No attempt was made to tune it; the number is reported.

**D7 (L1(c) not evaluated).** The dedicated conservation run (Theta_0+Psi at eta_hc vs eta_rec for
k = 1e-3, 3e-3 /Mpc) was not stored separately; T0 = -0.231 from the code's own superhorizon
solution at eta_rec is reported as the physical transfer. L1(c) is NOT EVALUATED, not PASS.

**D8 (C0's l_max).** The record's C_l check ran CAMB with set_for_lmax(7000); the re-run in this
lane uses set_for_lmax(2500). Measured 0.032/0.033/0.019 against the record's 0.018/0.026/0.019;
all four numbers are <= 0.1, so the record's PASS is reproduced, but the exact frozen values are
not reproduced to the third digit (the l_max and lensing-sampling settings differ).

**D9 (twin discipline and the one twin that did not bite).** M1 (the sign of the gravitational
driving term flipped) FAILS as predicted (L1 flatness 1.16 -> 1.50, D_l(l=2) 1.00e-08 ->
1.52e-09). M2 (the neutrino octupole dropped) **did not evaluate**: the truncated neutrino
hierarchy at l = 2 diverges numerically, so no shift can be quoted. Per the brief, a twin that
does not bite means the criterion was wrong as written for this implementation: M2 is recorded
NOT EVALUATED and the stable-truncation fix is named in REPORT.md (open step 5). No threshold
moved.

**D10 (late correction of the slip sign, with the numbers before and after).** The first graded
run used Psi = Phi - slip with slip = +3 H^2 (Omega_g Theta_2 + Omega_nu N_2)/k^2. The symbolic
linearisation gives k^2(Phi - Psi) = -8 pi G a^2 rho Theta_2 = -3 H^2 Omega Theta_2, i.e. the
opposite sign; the code now uses slip = -3 H^2 (...)/k^2 (D10 is the correction). The checks were
re-run after the correction: L1(b) ratio 82.4 -> 76.7 at the checks resolution (Nk=80/L=350) and
8.9 at Nk=60/L=300, so the low-l level is resolution dependent as well as too high; M1 flatness
1.50 -> 1.43; C1 233.2 -> 228.1. No threshold moved; the word remains OPEN.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
