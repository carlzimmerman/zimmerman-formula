# PART-067, Boost modes give the vacuum its inertia: DEAD
The sum rule that should tie the inertia of the boost modes to the energy of empty space reads "zero" for exactly the state the row uses, so the inertia stays free.

**The chain, written out** (c = 1 where not shown)
1. A framid is a medium whose rest frame A_m (length -1) points along time and is the only thing that breaks a symmetry. Its stress is <T_mn> = -Lambda g_mn, so rho + p = 0. Holds.
2. Small tilts eta_i have the action S = 1/2 Int [ M1^2 eta_dot^2 - M2^2 (d_i eta_j)^2 - M3^2 (d_i eta_i)^2 ] (Alberte and Nicolis, [2001.06024](https://arxiv.org/abs/2001.06024), eq. 4.1; looked up). M1^2 is the "kinetic constant". The paper calls the M's arbitrary. Holds.
3. Wave speed equals breaking speed: M2/M1 = v_b/c. An assumption. It fixes only a ratio of two constants.
4. The boost-current sum rule: <[K_i, T^0j]> = -i (rho + p) delta_ij (same paper, eqs. 3.19, 3.20; looked up). **This is where it breaks.**

**Why step 4 is false.** For a framid rho + p = 0, so the rule says 0 = 0. The paper itself says that the stress is "not a good order parameter" only for such states. The rule that does work uses the frame as its witness: 2 <0|T00|p><p|A_i|0>/p = 1. In it T00 carries one factor M1 and A_i carries 1/M1, so M1 cancels. The program puts in M1 = 1, 30 and 1000: the frame sum is 1 each time, and the stress sum goes to 0 each time.

The very property that makes the medium look like a vacuum removes the link between its inertia and rho_DE.

**Other tests**
- *An added constant.* L -> L - const changes Lambda and leaves M1, M2, M3 alone. It is not forbidden.
- *Units.* M1^2 multiplies the square of a tilt rate; the push's stiffness a0^2/(4 pi G) multiplies no gradient. Setting the two against each other needs a length that the row does not supply.
- *Quickest kill (heavy modes).* Not needed. The rule fails already with the light modes alone.
- *Does the vacuum source the push?* No. A tilt of the frame is not calm charge.

**Repair, once.** Drop the framid and take OWN-042 as it stands: inertia per volume = rho_DE, put in by hand. Then
v_b^2 = [a0^2/(4 pi G)] W''(x)/rho_DE, with W'' = (1 + E)^2 in units of x = D. So s = (1 + E)^2 (c/v_b)^2 and
kappa = sqrt(4 pi) (v_b/c)/(1 + E).
With v_b = 900 km/s and a weak ambient flux: **0.0106 canonical / 0.0088 alt**; any ambient flux makes it smaller (0.0053 / 0.0044 at E = 1). The window begins 27 times higher. kappa = 1/2 would ask for a breaking speed of 42,285 km/s; clusters could then break no calm. This version is not a derivation either: a true vacuum has rho + p = 0 and no inertia. Also, the 900 km/s was chosen in development runs (page of the theory, section 10), not measured.

**Second reading.** Which stiffness counts (along the flux (1 + E)^2, across it 1 + E) and which ambient flux are both open. None reaches the window, since all lower the number.

**The large number.** (c/v_b)^2 = 1.1e5 comes in, as a square of a speed put in by hand. It is 2,200 times too large.

**What carries the row.** The assumption that a sum rule ties the kinetic constant of the boost modes to rho_DE. It does not.

Numbers: PART-067.py, PART-067.out.
