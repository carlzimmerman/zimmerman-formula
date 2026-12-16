# GWF1: does form B change how gravitational waves are damped across the universe? (theory only; frozen before any script or number)

**Question.** In a modified-gravity theory the GW amplitude obeys
h'' + (2 + alpha_M) aH h' + (c_T^2 k^2 + a^2 m^2) h = 0, and the GW luminosity distance is
d_L^GW / d_L^EM = Xi(z) = exp( (1/2) integral_0^z alpha_M dz' / (1 + z') ).
- alpha_M = d ln M_*^2 / d ln a, where M_*^2 is the coefficient of h'^2 in the quadratic tensor action.
- AC9 (29eb0c2bf9) showed c_T = c and tensor masses about 1e-57 m^-2. alpha_M was never computed.
- GWTC standard sirens test Xi at the level of about 0.1-1. This lane computes form B's alpha_M.

**Action.** v3s/AC2q as stated in V3W: GR + Lambda + K(Q) + P.A - W - (gamma_L/2)(D.P)^2, plus AC2q's T_on = -2 gamma X D.P and T_off = +2 gamma X^2.
- Matter couples to g (V3W W1: PPN gamma = 1, no slip at O(GM)).
- Every term that is not Einstein-Hilbert depends on the metric only through sqrt(-g), g^{mu nu} contractions without derivatives, or the divergence D.P = (1/sqrt(-g)) d_mu(sqrt(-g) P^mu).

**Method (sympy).**
- Background: flat FRW in conformal time, g = a(eta)^2 (-d eta^2 + (delta_ij + h_ij) dx^i dx^j).
- Tensor mode: h_+(eta, z) in the xx/yy components only. Background timelike field P^mu = (P0(eta), 0, 0, 0).
- Expand each non-Einstein-Hilbert term to O(h^2). Extract the coefficients of (d_eta h)^2, (d_z h)^2 and h d h.

**Gates.**
- **T1.** No term outside Einstein-Hilbert gives a (d_eta h)^2 or (d_z h)^2 coefficient. Any h d h term must be a total derivative or zero.
  - Then M_*^2 = M_P^2 (constant), alpha_M = 0, and Xi = 1 at all z, exactly at this order.
- **T2 (twin, must bite).** Add an Einstein-aether term c1 (nabla_mu P_nu)(nabla^mu P^nu). T1's extraction must find a nonzero (d_eta h)^2 or (d_z h)^2 coefficient proportional to c1 P0^2. If it does not, the method is blind and the word is VOID.
- **T3 (known answer).** The same extraction applied to sqrt(-g) R / 2 must return the standard (a^2/8)((h')^2 - (d_z h)^2) up to total derivatives. If not, the word is VOID.

**Words.**
- **XI = 1:** T1 holds, and T2 and T3 pass.
- **XI ≠ 1:** T1 fails. The coefficient is then printed, and alpha_M(z) is computed on both footings.

**Printed.** The size of the residual effect of AC9's tensor mass on the phase (not the amplitude) over 1 Gpc at 20-100 Hz.

**Not done.** No data. GWTC-6 is not downloaded. Nonlinear and screened-region effects are not computed.

Termination line: kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
