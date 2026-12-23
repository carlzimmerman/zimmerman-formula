# CONFORMAL: **NO SELECTION on canonical, NO SELECTION on alt.** The two symmetries are the same group but not the same map; an action can carry both, and then the cube and the vacuum energy are two separate terms with two free sizes

**After review (BREAKER2, `../BREAKER/CONFORMAL.md`): UPHELD WITH CORRECTIONS.** Added by the lead; where this page differs, the review holds. With a field that lets scales in, the group allows any law at all, not only any s; one natural value was left out, s = 3/8 (kappa 5.79 / 4.79, a MISS); the argument against fusing pull and expansion covers energies, not forces; "s = 0" for the strict group should read "s has no meaning".

2026-12-22. Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Not blind: window and record were known, and some values were estimated on paper while the plan was written. Plan: `../board/CONFORMAL.md`.

## 1. Premises
C1. The deep law's energy is g^3/(3 K a0), K = 4 pi G. C2. Empty expanding space has the conformal group of three-space as its symmetry. C3. The whole action respects the group in one common form. C4. No other vacuum energy. Then rho_DE c^2 = s a0^2/K and s = (3/2)(c H/a0)^2, H the rate of the empty space.

## 2. Is it the same action of the group?
**As a map, no.** With ds^2 = (-dn^2 + dx^2)/(H n)^2 (c = 1):

| | the law | empty space |
|---|---|---|
| stretch | a system of size r becomes one of size m r, same mass, same speeds | x and n stretch together: every physical length stays **the same** |
| special maps | act on one slice of constant time | tilt the slices; no slice of constant time is kept |
| clock | fixed | **no clock is kept by the whole group**: at a point the group contains all boosts, and no time direction survives them |

So the empty space's symmetry does not turn a small galaxy into a large one. General covariance carries it already, for any law.

**At the far boundary, yes.** There the slices stop tilting and the group acts on them by conformal maps. The potential's weight fits: round a mass at a fixed comoving place the deep potential sqrt(G M a0) ln x does not fade (weight 0), while Newton's fades as 1/scale factor (weight 1). This is a real match, for a quasi-static potential. It is not special: every massless field has weight 0 there too.

**P.** The cube that is unchanged is the cube of the potential's slope. In the adopted action neither P^2 nor P^3 is unchanged (P has another weight; its invariant is |P|^(3/2)). The deep law appears only after P is removed: P's square cancels Einstein's square one to one, and y^3/3 is left. The symmetry of form B's deep limit is a result of that cancellation, not a symmetry of its terms.

## 3. The general action, and the count
**Strict group, no scale allowed:** the cube with any coefficient. A vacuum term and Newton's square are both forbidden (Lean `strict`). So s = 0: no dark energy and no Newton. VOID.

**With a breaker chi** (a field or constant of weight one, so that scales may appear), on slices with volume sqrt(h) and lapse N, J = slope of ln N:

N sqrt(h) [ la chi^3 + al chi J^2 + ga J^3 + ... ], and in fact chi^3 F(J/chi) for **every** function F.

Each term is unchanged by itself (Lean `each_alone`, `any_function`), so already these three have three free coefficients. Rescaling chi removes one and the units of action another. What is left is one pure number,

I = la ga^2/al^3 = 8 s/9.

**It is s itself.** Hold vacuum and Newton and scale the cube alone: the action stays symmetric and s takes every positive value (Lean `every_s`). That is the proof of NO SELECTION. Written covariantly it is the same: volume, curvature and |acceleration|^3 are three separate invariants. The breaker also lets a leftover square through at weak pull, so the group then does not even protect the law (K775, K777).

## 4. Stronger demands, each a premise of its own

| demand | outcome | s |
|---|---|---|
| T1. The cube is the finite part of empty space's action at the far boundary | VOID. That part goes as k^3 times the **square** of the ripple. The law's action grows as a **logarithm**, (1/(3 K a0 H)) times the cube; its finite part moves with the cut. Gravity alone has no logarithm there. The vacuum's volume term is what the boundary recipe throws away | none |
| T2. Pull and expansion only through g^2 + (c H)^2 | VOID. The first term above rest is then a square, 4.5 times Newton's own: no deep law below c H = 4.5 a0 (Lean `fused`) | 30.4 |
| T3. The cube at the pull c H is the vacuum energy | MISS; uses the cube where form B no longer has it (with form B's full energy there is no solution, OFFSET) | 30.4 |
| T3b. The same, mean over the ball of radius c/H | MISS | 121.5 |
| T3c. The same with the exact static pull | diverges | none |
| T4. The two boundary coefficients equal: 1/(3 a0) = 1/(2 c H) | MISS; one multiplies a cube and one a square, so equality depends on the unit of the potential | 3.38 |
| T4b. without factors | MISS | 1.5 |
| T4c. the law's against the whole action pi/(G H^2) | MISS | 21040 |
| T4d, T4e. per thermal turn, against either | MISS | 0.085, 533 |
| T5. Newton, cube and vacuum from (g^2 + q^2)^(3/2) or (g + q)^3 | VOID: Newton would rule at weak pull and the cube at strong pull | 1/3, 1/24 |

kappa for these (canonical / alt): 30.4: 0.643 / 0.532 (+3.5 / +3.5 errors); 121.5: 0.322 / 0.266 (-2.5 / -2.5); 3.38: 1.93 / 1.60; 1.5: 2.89 / 2.40; 21040: 0.024 / 0.020; 0.085: 12.1 / 10.0; 533: 0.154 / 0.127; 1/3: 6.14 / 5.08; 1/24: 17.4 / 14.4.

**Count: nine values per footing, none in the window.** A tenth, from the literature, is a0 = c H/(2 pi): s = 59.2, kappa 0.461 / 0.381, inside. The 2 pi comes from heat, not from the group (rows K074, K361), so it is no result of this lane. T4 is a menu; its spread over five powers of ten shows that the demand has no content.

**Why the fusion fails in general.** The cube has a corner at zero pull. Any smooth function of g^2 + (c H)^2 starts with a square, unless its slope is set to zero there by hand. So a law with the cube cannot see pull and expansion as one length.

## 5. Strong pull and matter
- Newton's square breaks the group. With one breaker, the change to Newton goes as chi and the vacuum as chi^3, so the vacuum energy is a pure number times a0^2/G. This is the same as counting units. It gives the form, not the number.
- The deep law alone knows only the product G a0. It cannot know s, which needs a0 and G apart.
- A resting mass fits (its coupling to the potential has the right weight). A moving one does not: m v^2/2 allows the stretch if time stretches too, but not the special maps. Ordinary matter breaks the group.
- Milgrom (2009) conjectured that in exactly empty expanding space the law is exactly deep. That is the strict case: a0 without limit at fixed G a0, hence s = 0. Form B, with a constant a0, does not do this.

## 6. Literature
Milgrom, arXiv:gr-qc/9705003 (the conformal equation) and arXiv:0810.4065 (equal groups, a boundary link as a conjecture, no number; it also says that time is lost in the static theory and must be put back). Singh, arXiv:2601.04290, writes a0 = c^2/(xi l) and leaves xi to a matching that is not done; its static function is form B's. No later paper with a computed number was found in two searches; the search was short.

## 7. Walls
1: no number claimed; s is kappa in other words. 2: premises and demands on the board before the program; ten values listed. 3 to 5: not reached. 6: form B untouched; T2 and T5 fail it.

## 8. Not shown
- **Weakest step:** the common form of section 3 is one choice (lapse of weight 0, a breaker of weight one). I did not list every invariant; more terms can only add freedom. A theory in which strong quantum effects fix all coefficients of the group is not excluded (MADE's question).
- Section 2's weights hold for a quasi-static potential on an even background; the clock's own reply is left out.
- T1 is shown for gravity's ripples at second order; that gravity in four dimensions has no logarithm at the boundary is textbook, not proved here.

## 9. Checks and near rows
`conformal.py`: `conformal.out`, exit 0. Control, a fourth power for the cube: `conformal_MUTATE.out`, exit 1, six checks fail. In the first two runs (`conformal_first_run.out`, `conformal_second_run.out`) the check of T3c failed: the algebra program gives minus infinity for a positive integrand. It is now tested through the antiderivative and its growth near the horizon; no value changed. `CONFORMAL.lean`: 9 statements, exit 0, standard axioms only, no sorry (`lean.out`). Lean covers the weights, I = 8 s/9, every s, the strict group, the bound for T2 and the root of T3; not the maps of section 2 nor the boundary.
Nearest: **K775** (weights, breaker, leftover square: the core of section 3 is there), K086 (group closes, symmetry blind to the number), K724, K777, K609, K638, K372, OFFSET, NOGO theorem 1. New here, as far as searched: same group but not same map, the fading weights, P's weights, the logarithm, I = 8 s/9 with every s reached, and that the fused reading kills the cube.

Termination line: SXP2 CONFORMAL; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
