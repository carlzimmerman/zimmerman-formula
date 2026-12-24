# QGRAV-073, Inertia of an almost frozen vacuum: DEAD
Opening the light cone gives inertia to what moves, not to the vacuum energy; and the sum rule then fixes a frequency, not a0.

**The chain, written out**
1. Carroll symmetry forbids energy flow, T^i_0 = 0. For a flowing perfect fluid T^i_0 = -(rho + p) v^i, so rho + p = 0 (de Boer and others, [2110.02319](https://arxiv.org/abs/2110.02319), abstract looked up; the one-line proof is from memory). Holds.
2. The row: with a cone of opening eps, rho + p = eps^2 rho_DE. **This is where it breaks.**
3. eps = v_b/c = 0.0030.
4. Sum rule: the response of the charge, static value R(0) = 1/(1 + E), obeys (2/pi) Int w Im R dw = S with S = 4 pi G rho_c^2/rho_inertia. The row solves this for a0. **This fails too.**

**Why step 2 is false.** Take the simplest medium with a cone of opening eps: L = phi_dot^2/(2 eps^2) - (grad phi)^2/2 - V. Its state has
rho = phi_dot^2/(2 eps^2) + V, p = phi_dot^2/(2 eps^2) - V, so rho + p = phi_dot^2/eps^2 = eps^2 pi^2, with pi the field's momentum.
The first correction is there and goes as eps^2, just as the row hopes. But its size is pi^2, what moves. V, the vacuum energy, drops out. In the ground state pi = 0 and the inertia is exactly zero for every opening. The reason is general: with any opening the ground state looks the same from every frame of that cone, and then rho + p = 0 to all orders. The two terms belong to one expansion, but with two separate coefficients.

**Why step 4 is false.** The static value is (2/pi) Int Im R/w dw, the sum rule is (2/pi) Int w Im R dw. They weigh the frequencies differently. For one mode S = R(0) w0^2. Three modes with the same static answer 0.5 have sums 0.125, 0.5 and 4.5 (program). So inertia plus static answer give w0. To get a0 one must know w0 as well.

**Other tests**
- *An added constant.* V -> V + const changes rho_DE and nothing else. Not forbidden.
- *Does the vacuum push?* No, only calm charge does; and calm charge already has inertia of its own, unrelated to rho_DE and thinning out with expansion.
- *Quickest kill.* Confirmed below: v_b is far below c.

**Repair, once.** Put rho_inertia = eps^2 rho_DE in by hand and close the sum rule with a wave speed v: v^2 = a0^2/(4 pi G)/(eps^2 rho_DE), weak flux.
- v = v_b: s = 1/eps^4, kappa = sqrt(4 pi) eps^2 = **3.2e-5 / 2.6e-5**.
- v = c: s = 1/eps^2, kappa = sqrt(4 pi) eps = **0.0106 / 0.0088**.

Both are far below the window, and there are two of them. kappa = 1/2 would need eps = 0.376 or 0.141 where the breaking speed gives 0.0030. This is not a repair with nothing chosen: both the inertia and the speed are put in.

**The large number.** 1/eps^2 = 1.1e5 (or its square) comes in from a speed set by hand, and is far too large.

**What carries the row.** The assumption that the first correction to rho + p is measured by the vacuum energy itself.

Numbers: QGRAV-073.py, QGRAV-073.out.
