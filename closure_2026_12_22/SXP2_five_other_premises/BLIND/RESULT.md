# Does the theory fix s? Independent answer

**After review (BREAKER2, `../BREAKER/BLIND.md`): UPHELD WITH CORRECTIONS.** Added by the lead; where this page differs, the review holds. 26.57 is not a floor, the 5 per cent premise allows 6.6; the area rule leaves out a constant the symmetry allows (s = area + c), so it is s in other words; it does not forbid a separate vacuum constant; a fading pull is a ghost along the pull for short waves; form B's extra pull near the Sun is already hidden by L*, so the planets do not make the area finite. Not blind, so not the second reader the criteria ask for; the short proof that s is free was found again by the reviewer and stands.

**Not fully blind.** The session context shown to me before the task named a wanted value, 16 pi (with "kappa = 1/2"). It is not used below. No file was opened. All work is by hand; no program was run.

**Answer: no. Nothing inside the theory fixes s.** Ordinary energy conditions and an expanding empty space ask only for s > 0. Every number found below needs a choice.

## 0. Checks of the given facts
- Vary P: g = a0 x/(1-x), so x = g/(a0+g) and the extra pull is KP = a0 x. Vary the potential: g - KP = g_N, so g^2/(a0+g) = g_N. Correct.
- A d_mu F^mu contains no metric, so it carries no stress. At P = 0: rho = s a0^2/K, pressure = -rho. Correct.
- Empty space: 3H^2 = 2K rho, so **H^2 = (2/3) s a0^2**. This is the only thing s does there.
- Vary A: d_mu F^mu = sqrt(-g) (A/K) [2s + 2w - x w'].

## 1. Scaling
At fixed coordinates: g_mn -> t^2 g_mn, A -> A/t, P^i -> P^i/t^2, F -> t^3 F, a_i unchanged. Then sqrt(-g) -> t^4, while R, P^i a_i and A^2 -> t^-2, and x is unchanged. Every term, A dF included, goes as t^2. A separate constant would go as t^4 and break this. The action is multiplied by t^2, so this is a symmetry of the equations, not of the action: no conserved charge, and quantum effects break it. Masses of bodies must scale as t too, so real particles with fixed masses also break it. It makes s a pure number, and it moves a0, never s.

## 2. Inside the theory
| Test | Result | Why |
|---|---|---|
| Empty or dusty expanding space | says nothing; s > 0 if it is to expand forever | P = 0 with a freely falling clock is an exact solution for every s. s = 0 is flat, s < 0 is anti de Sitter |
| Horizon | says nothing | A clock at rest has a pull that diverges at the horizon, and the P stress grows as a0 g/K, so that slicing is singular there. This holds for every s > 0. Freely falling slices are regular for every s > 0 |
| Static body | says nothing | For sizes well below 1/H, s drops out. Further out it sets where the vacuum's push wins; that place moves smoothly with s (argued, not solved in full) |
| Small waves, tensor | says nothing | Speed 1 at P = 0 |
| Small waves, scalar | needs s > 0 on flat slices, no value | w = x^2/2 gives the term a^2/(2K), exactly the marginal strength. On de Sitter the quadratic action is (scale factor) (grad zeta_dot)^2/(2 K H^2): no ghost, speed zero. s only sets its size, through H^2. The next order, y - ln(1+y) with y = g/a0, is convex, so it adds no ghost |
| Energy conditions | bound: s >= 0 | The null condition is just met for every s |
| Conservation laws, horizon first law | says nothing | They hold for each s and use H^2, that is s a0^2, only |
| Exchange of A with its flux q | says nothing | See below |
| Quantized flux | says nothing | It gives a0 = n e with a new unit e; the ratio s is untouched. Quantizing the action on the Euclidean sphere, 12 pi^2/(s K a0^2) = 2 pi n hbar, fixes only s a0^2 |
| One loop | says nothing; spoils s | A cutoff M gives M^2 A^2 (shifts s by an arbitrary amount) and M^4 (a separate constant, which is assumed absent). Finite parts are of size hbar K a0^2. The scalar wave is strongly coupled (speed zero, vertices in 1/A), so one loop is not reliable. Estimate only |

**Exchange of A and q.** Eliminating A at P = 0 turns -s A^2/K into +K q^2/(4s). Matching sizes with A <-> c K q gives s = 1/(2c): 1/2 for c = 1, 1/4 for c = 2. But this is no duality of the full theory. The original function is s A^2/K + K P^2/2 + ..., the exchanged one is K q^2/(4s) - K P^2/2 + .... A self-map would need s^2 = -1/(4c^2), which has no real solution for any c.

**One global exception, not a number.** If spacetime were closed with no edge in space and time, and F were single valued, the integral of [2s + 2w - x w'] would have to vanish. Since 2w - x w' = -x^3/3 - ... < 0, s would then be a spacetime average over the matter present. That depends on the contents, so it is not a constant of nature. Ordinary spacetimes with a beginning and an end do not obey it, because F can carry the difference off.

**Matching scales by hand** (choices, not derivations): a0 = H gives s = 3/2; a0^2 = 3H^2 gives 1/2; a0 = H/(2 pi) gives 6 pi^2 = 59.2; a0 = 2 pi H gives 3/(8 pi^2) = 0.038.

## 3. Changing w at large argument
Only f = w + s enters. The pull law gives f' = w' for x up to x_c = 30/31, and s is the constant of integration. So one condition at large x can tie s to the changed part, but the changed part is itself free. Equally natural conditions disagree, even in sign:
- **The A term is spent at strong pull** (Legendre function y - ln(1+y) - s goes to 0). Then **s = integral of x dy over all pulls**, the area under the curve of extra pull. The known part is 30 - ln 31 = 26.57, so s > 26.57 if the extra pull never turns negative. The value depends on the tail: a sudden end gives 26.57, a fall as 1/y^2 gives 55.6, as 1/y^3 gives 41.1. Any larger number can be reached, so landing on a wanted one there is no evidence. The extra pull must also fall again, which makes w many valued in P.
- **A drops out at large P** (f = c x^2, joined smoothly at y_c). s = y_c - ln(1+y_c) - y_c^2/(2(1+y_c)) = 12.05 at y_c = 30; it moves with y_c.
- **f vanishes at the largest P.** w rises, so s < -2.47.
- **Stability** (w convex; g_N rising with g) limits f' and f'' only, never the constant.

## 4. Shortest proof that s is free
1. F appears only in A dF, so A is a constant a0.
2. s appears only as -s A^2 sqrt(-g)/K. For constant A, the equations of metric, clock and P are therefore those of the theory with a0 held fixed plus a cosmological constant rho_v = s a0^2/K.
3. The one remaining equation, dF = given density, can always be solved for F unless spacetime is closed without edge.
4. In that fixed theory a0 and rho_v are two independent inputs. For every pair with rho_v > 0 the expanding space (empty or with dust) is an exact regular solution, with waves free of ghosts.

So every s > 0 has healthy solutions and no equation ties s down. Two theories with s and s' even share the same empty space, with a0' = a0 sqrt(s/s'): emptiness cannot measure s. Quantum effects add arbitrary parts to s. QED, classically, for the tests listed.

**Weakest step:** premise 4 checks expanding spaces and small waves about them. A full nonlinear solution of a body joined to expanding space, with the clock crossing the horizon, was argued to vary smoothly with s, not computed. The quantum statement is an estimate.

**Most natural new ingredient:** a rule for what happens to the extra pull at strong pull, with the vacuum energy being exactly what is used up there. It turns s into the area rule s = integral of (g - g_N) dg / a0^2. Its further prediction: the extra pull must fade above some pull beyond 30 a0 instead of staying at a0, and the measured area must equal K rho_vacuum/a0^2. It still gives no number until the fading curve is derived from something deeper.
