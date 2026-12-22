# E2: laws that depend on second derivatives (2026-12-21)
**Verdict: MISS. No scored member beats the round relation in any sample; with a term added, every one loses at least 17 in -2 ln L.** Forms strong enough to matter are unstable or reverse the disc's vertical pull; single healthy forms move ln V by at most 0.018 from one disc length on.
This is a search result plus a limited proof, not a no-go for every such law. Information only; set A only; kappa = 1/2 FITTED; not in Lean.

## Equation
psi = Newton's potential, g = grad psi, t = grad grad psi. L = -(1/8 pi G)[2 grad phi.grad psi - a0^2 Q(g^2/a0^2) - F(g,t)] - rho phi gives
Lap phi = div(nu g) + d_i(F_{g_i})/2 - d_i d_j(F_{t_ij})/2. Linear in phi and in F. F = c a0^2 H(g/a0) f, c a pure number, FITTED.
f is built from three numbers that vanish in every spherical field, each over tr t^2: m = misalignment; D = (difference of the tides across g)^2; B = J2 - 6 J3^2/J2^2 of the trace-free tide (the "outside matter" invariant made valid inside).
H with y = g/a0: deep y^1.5; cut y^1.5/(1+y)^1.5; mid y^2/(1+y^2); low y^1.5/(1+100 y^2)^0.75 (the 100 was picked by hand). 27 f times 4 H = 108 forms.
Milgrom arXiv:2305.01589 (opened): same class, phi from two linear Poisson solves; it says Kuzmin discs behave as in QUMOND outside matter, that a0 can stay the only dimensioned constant, and that consistency still has to be checked. It proves no stability.

## Checks (e2_test.py, e2_ripple.py, e2_extra.py)
- Sphere: 0.0000. Grid twice as fine: changes up to 0.002 per unit strength for m, D, B; up to about 0.7 for the sharp "sat.003" forms, which are not converged. Source = variation of the discrete action to 3e-5.
- Near-Kuzmin disc, half-thickness 0.1 to 0.00625 Rd: shift at 4 Rd per unit strength falls from 0.0060 to 0.0015 (m), at 1 Rd from 0.050 to 0.015 (D).
- Ripple solved in full against the contact formula below: 4.66 against 4.15 (D), -16.4 against -18.1 (B) at 2 pi h/lambda = 4.2; poor for wavelengths near the thickness or longer.

## Thin layer (Gauss)
Integrate the source through the layer: [J_z] + (1/R) d_R(R int J_R dz), J_i = F_{g_i}/2 - d_j F_{t_ij}/2. J_z is set by the field just outside: zero for a Kuzmin disc.
In the layer t_zz ~ 1/h. If F ~ |t|^p at large t, the rest and the local potential -F_{t_zz}/2 scale as h^(1-p). Pure numbers (p = 0) die like h; p = 1 needs a length or tide and leaves a finite contact term; p > 1 diverges.
So "only inside the layer" holds for Kuzmin discs. An exponential disc keeps a vacuum part: m at 4 Rd is still 0.021 per unit strength at h = 0.025 Rd.

## Health
A short ripple along n adds the potential -2 pi G rho1 F_nn, F_nn = n_i n_j n_k n_l d2F/dt_ij dt_kl: attraction with c*^2 = 2 pi G rho F_nn. It grows at rate k c* unless random motion exceeds c*.
**Proved (by hand).** Let F be smooth and bounded in t at fixed g and vanish with its first derivative on spherical states. If F_nn <= 0 whenever rho >= 0, then F = 0 on every state (spherical, rho >= 0) + s nn, s >= 0: a concave function with F = F' = 0 at s = 0 that is anywhere negative falls at least linearly.
This covers the midplane of a disc with t_zz > t_phiphi. So a bounded term that acts there attracts short ripples in some state; only random motion can save it. Not covered: other states, and terms acting in vacuum only.
Unbounded concave F (a length or tide; not solved or scored) escapes, but leaves a contact potential in dense lopsided matter that does not fade. Estimate: at the size discs need, about 10^3 (km/s)^2, against 62 (km/s)^2 for the Earth's own potential.
**Searched (e2_lp.py).** Limit c* <= 10 km/s in sampled cells of nine discs (Rd = 3 kpc, V 41 to 143 km/s). "Clouds" adds sheets, filaments and balls, n_H 1 to 1e4, random speed 8 to 0.2 km/s.
| goal, y0 = GM/(Rd^2 a0) = 0.3 | asked | smooth | with clouds |
|---|---|---|---|
| one form, largest shift from 1 Rd on (low m^2, c = -1.55) | 0.086, 0.055, 0.034 at 1, 1.5, 2 Rd | 0.018 | 0.018 |
| D alone / m alone (deep) | same | 0.003 / 0.003 | 0.0006 / 0.002 |
| all 108 coefficients free: share of the way to the round relation | 1 | 0.31 | 0.13 |
| all 108 free: extra fall of ln V, 2 to 5 Rd | 0.042 to round, 0.08 to size -0.9 | 0.054 | 0.032 |
For Rd = 10 kpc at the same y0 c*^2 is 3.3 times larger, so smooth limits fall by 3.3 (one form 0.005). The 0.054 combination is no equation (108 constants) and changes the vertical pull by -1.0 and -4.0 times itself at 2.5 and 4 Rd (z = h/2).
"Largest shift at one radius" with 108 free did not converge; those lines are void, so the overall healthy maximum is not known: at least 0.03 (the 0.054 case, at 5 Rd). e2_lp_first_VOID.out broke its limit 8 to 15 times.

## Set A: gain over round / over the action (negative = worse); T left over
| member | clean | clean inside | beyond | all | T left, clean / beyond |
|---|---|---|---|---|---|
| quasi-linear, no term | -66 / -5 | -7 / 0 | -56 / -5 | -44 / -11 | -1.17 / -1.96 |
| **low m^2, c = -1.5 (best healthy form by shift)** | -76 / -13 | -18 / -10 | -42 / +9 | -54 / -20 | -1.25+-.29 / -1.81+-.27 |
| low m^2, c = -0.5 (healthy for Rd = 10 kpc, nearly) | -67 / -4 | | -50 / +1 | | -1.21 / -1.91 |
| low m, c = -0.4 | -85 / -23 | | -49 / +2 | | -1.31 / -1.77 |
| 108-term healthy combination, x1 / x0.5 | -168 / -84 over round | | -96 / -52 | | -1.29 / -1.49 (x1) |
| D, c = 1 (right shape on an ideal disc, unhealthy) | -218 / -157 | -39 / -32 | -151 / -100 | -230 / -197 | -0.91 / -1.72 |
| D, c = 2, 4, .25, -.5 (clean, over round) | -360, -700, -120, -131 | | | | |
| m, c = .5, 1, -1 | -181, -326, -209 | | | | |
| B, c = .5, -.5 | -486, -393 | | | | |
| D^2 c = 2, -2; "m k" -1; D vacuum 2; cut D 2; D 2 + m 1 | -230, -304; -196; -463; -287; -424 | | | | |
The remaining tries, 19 with the extra pull from surface densities smoothed over 0.25 Rd, change no word (best: low m^2 c = -1.5, clean -71 / -9; m c = -.5, beyond -45 / +6). All rows: parts/trials_E2.tsv. D had six strengths, one over the five allowed.
Why real discs punish it: per unit D the median shift is 0.01 to 0.02 between 0.5 and 3 Rd, but the scatter from bumps in the matter is 0.1 to 0.2 (e2_look.out).

## Other places
- Vertical pull: D at c = 2 reverses it (-6 times itself at 2.5 Rd, z = h/2). low m^2 at -1.55 changes it by -20 to +25 per cent.
- Solar System, estimates: "deep" terms give a contact potential near 60c m^2/s^2 in rock, metre-scale pulls of order g: excluded unless |c| is tiny. "cut" is about 1e-15 and "low" smaller: safe.
- Light: assumed to feel phi. The invariants fall as (Rd/r)^4 or faster, so the round law holds far out. No relativistic version was made.

## Does any member count under ADDENDUM_A12?
Action, static weak field, exact law outside a point mass: yes, all. One new constant: single forms yes (c), but "low" also carries the hand-picked 100. Well posed: not shown for any; low m^2 passes the sampled test up to |c| = 1.55 (0.47 for Rd = 10 kpc), and only thanks to random motion.
So at best low m^2 with |c| <= 0.47 could count, and it loses to the round relation by about 67. No finalist.

## Assumptions, limits, what would change this
Axisymmetric discs, thickness 0.05 to 0.2 Rd; all matter at 10 km/s; the listed forms only; random sampling, not a proof of health. Terms with a length, tide or density were treated by argument only. A bounded form outside the 108 that is healthy, keeps the vertical pull and gives 0.05 would reopen it.
Shared tools: gas in the shared mass model is in rings of constant density, so second derivatives spike at the edges. s39_fit.py was edited at 21:11 during these runs: "action over round" (clean) went from -61.1 to -62.4, so rows before and after differ by about 1.
Rerun: python3 e2_test.py; e2_scan.py; e2_ripple.py; e2_extra.py; e2_lp.py smooth|clouds; e2_basis.py 0 1 [rough|smooth] [lp]; e2_score.py [smooth|rest|rough lp|smooth lp]; e2_best.py; e2_vert.py; e2_look.py.
