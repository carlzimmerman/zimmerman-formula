# SHO39 lane E1: more potentials, first derivatives only (2026-12-21)
**Verdict: the theorem holds for a razor-thin Kuzmin disc and only there; the class is NOT closed for real discs.** Members with a positive short-wave response reach the round relation in ideal exponential discs and go past it.
**No member tried fits set A better than the round relation** (best beyond two lengths +2.3, 9 needed; every one loses inside). Information only; kappa = 1/2 stays FITTED; canonical a0 9.3603e-11 in ideal discs, a0 free in the fits; set B unopened.

## 1. Theorem
Class: potentials phi_1..phi_n, equations div J_a(grad phi_1,..,grad phi_n) = c_a rho, constants c_a (zero allowed). AQUAL, QUMOND, Newton plus scalar and TRIMOND (arXiv:2305.19986, eqs 7 to 9) are members.
Claim: outside a razor-thin Kuzmin disc (M, b) every potential above the plane is that of a point mass M at depth b below it, and the mirror image below the plane.
1. Point mass: all gradients are radial. A flux that commutes with rotations is then radial too (use the half turn about the radius), so Gauss gives J_a = c_a M/(4 pi r^2). A strictly monotone J leaves one set of gradients per flux: no free constant.
2. Shifted to depth b, this solves the source-free equations above the plane. The shift and its image are translations of one solution, so no mirror symmetry of the law is needed.
3. On the plane all potentials are continuous. Flux up minus flux down = 2 c_a M/(4 pi D^2) b/D = c_a M b/(2 pi D^3) = c_a Sigma, for EVERY equation, also those with c_a = 0. Fluxes along the plane are bounded, so a layer of zero thickness carries none of them.
4. So the glued field is a weak solution; uniqueness makes it the solution.

| assumption | if dropped |
|---|---|
| razor-thin layer | fluxes along the plane inside the layer enter, in proportion to its thickness (seen: `e1_thin.out`). Small for ordinary members, large when the law is strongly direction dependent |
| Kuzmin profile | no image point; members differ (section 3) |
| unique solution | others may exist; needs elliptic equations and fields that vanish far away |
| source c_a rho with constant c_a | with c_a(phi, grad phi) the jump is no longer c_a Sigma; the law also depends on the inner structure of bodies |
| only gradients of the potentials | a mass term breaks step 1: the image field then belongs to another density, a different one for each equation |
| no external field | the point-mass flux is not radial; the jump no longer matches |
| rotation symmetry | step 1 fails. Mirror symmetry is not needed |
| first derivatives only | Second derivatives: the image still solves the equations above the plane, but the mirrored field has a kink, its second derivative is infinite in the layer and carries a finite flux along it. The source changes: effects tied to the layer (lane E2). Free constants can also appear outside a point mass |
| scalars | vector or tensor fields with derivative terms of their own: a mirrored radial vector jumps on the plane; not covered |

## 2. Corollaries (razor-thin Kuzmin disc)
In the plane g_R = nu(|g_N|/a0) g_N,R with the full Newtonian pull, below the round relation at every radius. Low acceleration: -1/8 ln(1 + b^2/R^2) in ln V. Mass-weighted V^2 = b int R^3/(R^2+b^2)^(5/2) dR = **2/3** sqrt(G M a0) exactly, Milgrom's virial value (arXiv:1311.2579, eq. 18). The round relation gives B(7/4,1/2)/2 = 0.719.

## 3. Real profiles: the members built
F = Q(a) + sig u.C.u, u = grad chi - beta a, a = grad psi/a0, C = 1 + c n n (n along a), beta = sqrt(K) a^(-1/4) (1+a)^(-q). chi solves div(C u) = 0, phi a Poisson equation. u = 0 for round bodies, so mu = x/(1+x) is exact for all K and c.
Short-wave response at q = 0, low acceleration, over nu: 1 - s/2 + (sig K/16) s(1-s)(1+c)/(1+c s), s = cos^2 of the angle to the field. c = 0: positive down to sig K = -16(3/2 + sqrt 2) = -46.6. Any c >= 0: positive down to -16. Checks: the potential is the mass derivative of the energy (ratio 0.995 to 1.022 on the fine grid); virial of the extra term about 0 (1e-5 per unit K); round body 4e-9; c = 0 grids agree to 0.01 of 1e-3.

ln(V/V_round), exponential disc, GM/(Rd^2 a0) = 0.03, height 0.2 Rd (`e1_reach.out`, `e1_aniso.out`, `e1_aniso2_sizes.out`):
| member | 0.25 | 0.5 | 1 | 1.5 | 2 | 3 | 5 Rd | lowest response |
|---|---|---|---|---|---|---|---|---|
| action | -.196 | -.130 | -.075 | -.047 | -.030 | -.010 | +.005 | |
| c 0, sig K -43.4 | -.596 | -.211 | -.061 | -.023 | -.012 | -.010 | -.009 | 0.07 |
| c 30, sig K -8 | -.148 | -.043 | **-.005** | -.000 | -.002 | -.005 | -.004 | 0.61 |
| c 30, sig K -16 | -.143 | +.022 | +.058 | +.046 | +.028 | -.000 | -.015 | 0.21 |
| c 100, sig K -16 | +.900 | +.572 | +.281 | +.148 | +.077 | +.009 | -.022 | 0.13 |

- **Size 0 is reached:** c 30, sig K -8 stays within 0.015 of the round relation from 0.75 to 8 Rd at height 0.2 (0.007 at 0.3; at 0.1 only from 1.5 Rd out). Sig K -12 and -16 go past it. The shared numbers "within 0.003" and "always below round" hold for the beta family and the thin Kuzmin disc, not for the class.
- **Largest change found beyond one length:** about +0.36 in ln V at 1 Rd against the quasi-linear member (c 100). I found no upper limit as c grows; the equation for chi then stops being elliptic.
- c = 0 only: the best one-constant member misses round by 0.059 at worst between 1 and 5 Rd; 14 free weights (`e1_reach.py`) give 0.058. Direction dependence, not more functions of |a|, does the work.
- Price: the change comes from inside the layer, so within one length it depends on thickness, and in thin discs the pull near the centre can turn outward (radii floored at 2 per cent of round in the scores).

## 4. Set A (all scored tries; -2 ln L gained over round / over the action; `parts/trials_E1.tsv`)
| member | clean | clean inside | beyond | leftover T beyond |
|---|---|---|---|---|
| quasi-linear | -65.9 / -4.8 | -7.4 / -0.0 | -55.8 / -5.0 | -1.96 +- 0.26 |
| c 0, q 0, sig K -20 | -52.8 / +8.3 | -14.0 / -6.6 | -36.2 / +14.6 | -1.73 +- 0.26 |
| same, no mass-to-light gradient | -63.4 / +5.3 | -22.0 / -9.0 | -34.4 / +14.5 | -1.72 +- 0.27 |
| c 0, q 0, sig K -43.4 | -73.4 / -12.3 | -50.0 / -42.6 | -20.0 / +30.8 | -1.49 +- 0.27 |
| c 0, q 3/4, sig K -20 | -54.6 / +6.5 | -22.0 / -14.6 | -29.9 / +20.9 | -1.67 +- 0.26 |
| c 0, q 3/4, sig K -32 | -85.2 / -24.2 | -62.4 / -55.0 | -19.3 / +31.5 | -1.53 +- 0.27 |
| c 0, q 3/4, sig K +20 | -125.7 / -64.6 | -29.3 / -22.0 | -89.9 / -39.1 | -2.29 +- 0.29 |
| c 8, sig K -16 | -93.1 / -32.0 | -75.7 / -68.3 | -10.3 / +40.5 | -1.27 +- 0.26 |
| c 30, sig K -8 | -88.2 / -27.1 | -65.5 / -58.1 | -12.7 / +38.1 | -1.23 +- 0.27 |
| c 30, sig K -12 | -124.0 / -63.0 | -101.8 / -94.4 | -1.8 / +49.0 | -0.88 +- 0.29 |
| c 30, sig K -16 | -161.4 / -100.3 | -132.0 / -124.6 | **+2.3 / +53.1** | -0.55 +- 0.30 |

Beyond two lengths c 30, sig K -16 equals the round relation and beats the action by 53; without its three best galaxies it is -2.2 against round. Inside it fails badly. The one large plus in the full sample (c 0, q 3/4, sig K -20: +29.1) is absent in the clean sample; it comes with the discs above 65 degrees. K and c are two constants, set by hand to aim at the round relation in ideal discs, so c > 0 members also break the one-constant rule. Mass-model test, 7 galaxies (`e1_model_sens.out`): beyond two lengths c 30 is stable to 0.003 against thickness and gas rings (0.022 for a finer grid in one). Inside, stars 1.5 times thicker change ln V by as much as the effect itself. The inside loss at c 30 is therefore a statement about this mass model; the missing gain beyond is not.

## 5. Other predictions
- Light: not derived. If it follows phi, isolated lenses keep the round law: the change is 0.007 or less in ln V at 10 Rd and 0.002 at 20 to 40 Rd.
- Solar System: isolated Sun unchanged. In the Galaxy's field the quadrupole is linear in sig K. From NWT6's c = 0 windows (its beta falls off near 20 a0) I estimate, for sig K = -20, about 65 times its Cassini line 5.2e-27 s^-2; the quasi-linear member is 5 times over. The sign wanted here is opposite to the one NWT6 needs. c > 0 not computed.
- Vertical pull at 0.3 Rd against quasi-linear: 0.89 to 0.98 for c 0; 0.87 to 0.96 (c 30, sig K -8); 0.74 to 0.92 (sig K -16).
- Health: only the sign of the short-wave response was tested. The gradient matrix of every three-potential member is indefinite (NWT6, P3), so "no ghost" is open.

## 6. Lean
`SHO39_E1.lean` compiles (exit 0, no sorry, standard axioms only). Proved: step 1's half-turn argument for any number of potentials, one field per flux, the jump for every charge, section 2 (the 0.719 excepted), both response limits, the form of the direction-dependent response. Premises: Gauss for the point mass, Newton's image field, rotation symmetry, monotone fluxes. Not certified: existence and uniqueness for the equations, the thin-layer limit, all disc numbers. In the wrong twin seven altered statements all fail.
## 7. What would change the verdict
A member whose direction dependence acts only outside about one disc length while keeping one constant, or measured thicknesses that remove the inside loss. Even then these members only equal the round relation beyond two lengths.

## 8. Shared files, for the lead
- BRIEF section 3 and A12's expectation for E1 ("nothing") are too strong: true for thin Kuzmin discs, false for exponential ones.
- `s39_try.load` fills radii where the pull points outward with the action's T, which hides such failures; I used a floor instead.
- NWT6 `CANDIDATES.md` writes the response with -sigma; its algebra, its library and my derivation give +sigma.

Rerun: `python3 e1_ideal.py`, `e1_check.py`, `e1_conv.py`, `e1_thin.py`, `e1_reach.py`, `e1_aniso.py`, `e1_aniso2.py check|sizes`, `e1_vert.py`, `e1_model_sens.py`; set A: `e1_tab.py Q|p75q0|p75q75`, `e1_score.py FORM sK [gam0]`, `e1_antab.py C`, `e1_anscore.py C sK`; `./compile.sh`.
