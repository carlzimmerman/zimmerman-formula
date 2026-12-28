# SPS4 RESULT: calm cold dark energy can be made to ignore a host's stirred halo. FOUND AT A PRICE. The price is forced, not chosen: the stirred halo then ignores the calm part too, and the dark sector no longer falls alike

2026-12-27, on Carl's request. Theory lane, symbolic only. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), committed alone first (0dc6cd9307). Checks: `sps4_derive.py`, 50 of 50 pass ([sps4_derive.out](sps4_derive.out)). Mutation run: calm charge put back equal to ordinary charge (SPS1's coupling); 8 checks fail, among them "calm ignores stirred" and the outskirts check ([sps4_mutation_run.out](sps4_mutation_run.out)). Numbers by hand: `sps4_outskirts.py` ([sps4_outskirts.out](sps4_outskirts.out)). Lean: 14 statements PROVED, 6 altered statements refused (`build.sh`, [compile.txt](compile.txt), [compile_MUTATE.txt](compile_MUTATE.txt)). No second reader.

**Information only. Adopts nothing. Nothing joins the record; adoption is Carl's call. No gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold dark energy, never a particle. Nothing here is tested against shear; that needs its own lane.**

*(Added in the evening of 27 December.)* **What came after.** Shear has been asked since: raw cosmic shear and cluster lensing rule out both actions, a1 and a3, on both footings, and a blind second program agrees ([SPS5](../SPS5_calm_ignores_host_against_shear/RESULT.md), EXCLUDED). The price of section 5 has been put to real satellites ([SPS6](../SPS6_satellite_price_against_data/RESULT.md), all FRAGILE). SPS1's own rule that calm density stays positive (D8) lets a satellite be stirred only inside its own zone of pull. So the 85 to 97 per cent of section 5 is for a configuration that this rule forbids, and most real satellites cannot be stirred at all. Where some can, a1 is EXCLUDED on the Milky Way's satellites if the Milky Way is calm; for a3 the price mostly does not bite.

## Verdict, in plain words

Yes, the action can be reworked so that calm cold dark energy reads only ordinary matter (and itself), never the stirred halo. A lone galaxy still gets the law, a halo core is still plain Newton, the edge is still safe for gas. In a host's outskirts the pull becomes the law of the host's ordinary matter plus Newton's pull of its stirred halo. The double counting of SPS1 is gone: at large radius the pull falls to the law of ordinary matter alone, against 2.53 times that in SPS1.

The price comes from one theorem, not from a choice. In any action, pulls are mutual. If calm ignores stirred, stirred ignores calm. So stirred cold dark energy no longer feels the law's extra pull, while stars and gas beside it do. And if ordinary and stirred matter pull each other exactly alike, no healthy action can do it at all. One must either take a field of the wrong sign (as in QUMOND, a ghost in any relativistic form) or add a new long-range pull inside the dark sector: stirred attracts stirred a little more than Newton, (1 + eps), and calm attracts calm much more, at least (1 + 1/eps). eps is a new number by hand.

## Candidates

| | what it is | word |
|---|---|---|
| a1 | QUMOND type: Pi answers Psi, Newton's potential of ordinary matter only | **WORKS AT A PRICE**: field metric indefinite (ghost risk); stirred ignores calm |
| a2 | AQUAL type: Pi answers ordinary plus calm, not stirred | no better than a1: needs an indefinite field metric too (G7); not written out further |
| a3 | second long-range potential; calm and stirred carry opposite charges that cancel gravity between them | **WORKS AT A PRICE**: healthy, but stirred self-pull (1 + eps) G and calm self-pull (1 + 1/eps) G; stirred ignores calm |
| b | Pi answers the total potential, screened by a local factor (S, Q, local densities) | **FAILS** (R4): outside the edge a local quantity cannot tell ordinary from stirred mass |
| c | field equations without an action: calm ignores stirred, stirred feels calm | **FAILS** (R1, R10): no action; momentum not kept |

## 1. The general result (G)

Take any static action in which every kind of matter couples linearly to a set of potentials with a fixed field metric K. Ordinary matter has charge b, stirred s, calm c (calm enters as -Pi . grad(c . phi)). Then the pull between kinds i and j is G times <q_i, q_j>, with the inner product given by K^-1. A healthy K (positive) is a true inner product. This holds exactly, not only for small fields, because Pi enters the potentials linearly; the push W is algebraic in Pi.

- **Reciprocity.** <s, c> = <c, s>. Calm ignores stirred if and only if stirred ignores calm.
- **The price inequality.** With u = b - s, Cauchy-Schwarz gives (G_bc - G_sc)^2 <= (G_bb - 2 G_bs + G_ss) G_cc.
- So if ordinary and stirred matter pull alike (G_bb = G_bs = G_ss) and calm ignores stirred (G_sc = 0), then G_bc = 0: calm cannot feel ordinary matter either. **No law.**
- Keeping ordinary matter universal (it feels ordinary, stirred and calm matter all with G) and writing G_ss = 1 + eps, G_cc = gamma: healthy **if and only if eps > 0 and gamma >= 1 + 1/eps** (SymPy, and proved in Lean).
- SPS1 is eps = 0, gamma = 1, G_sc = 1. a1 is gamma = 0, a2 is gamma = 1: neither is healthy for any eps.

## 2. The actions

Notation as SPS1: Pi the calm polarisation, calm mass rho_k = -div Pi, S = S(Q) with Q = rho_c / sigma^3 of the cold fluid only. h(y) = (sqrt(y^2 + 4 a0 y) - y)/2, the law's extra pull at Newtonian pull y (simple mu), so that y + h(y) is the law.

**a1 (QUMOND type).** Potentials chi, Phi_ph, Psi:
L = -|grad chi|^2/(8 pi G) - (rho_b + rho_s) chi - grad Phi_ph . grad Psi/(4 pi G) - rho_b Phi_ph - Pi . grad Psi - S W_Q(|Pi|/S).
Field equations (SymPy): del^2 chi = 4 pi G (rho_b + rho_s); del^2 Psi = 4 pi G rho_b; del^2 Phi_ph = 4 pi G rho_k; -grad Psi = W_Q'(|Pi|/S) Pi/|Pi|. Ordinary matter feels chi + Phi_ph, stirred feels chi, calm answers Psi.
W_Q(P) = W_SPS1(P) - 2 pi G P^2, convex, with W_Q'(h(y)/(4 pi G)) = y.

**a3 (two healthy potentials).** Potentials phi1, phi2, both of the ordinary sign:
L = -(|grad phi1|^2 + |grad phi2|^2)/(8 pi G) - rho_b phi1 - rho_s (phi1 + sqrt(eps) phi2) - Pi . grad(phi1 - phi2/sqrt(eps)) - S W_gamma(|Pi|/S),
W_gamma(P) = W_SPS1(P) + 2 pi G (gamma - 1) P^2, gamma = 1 + 1/eps.
- Ordinary matter and light read phi1: Newton of ordinary + stirred + calm. Unchanged.
- Stirred reads phi1 + sqrt(eps) phi2: Newton of ordinary + (1 + eps) stirred. No calm.
- Calm reads phi1 - phi2/sqrt(eps): Newton of ordinary + (1 + 1/eps) calm. No stirred.
- In words: phi2 is a long-range pull that only the dark sector feels. Stirred and calm carry charges of opposite sign. Between them it pushes apart exactly as hard as gravity pulls together.
- SPS1's push is the case gamma = 1 of the same family.

## 3. Items

| item | a1 | a3 |
|---|---|---|
| R1 action, Euler-Lagrange | PASS | PASS |
| R2 lone galaxy, v^4 = G M_b a0 | PASS | PASS (one solution only: the gamma terms cancel) |
| R3 core S = 0, plain Newton | PASS | PASS |
| R4 outskirts: pull = law(M_b) + G M_s/r^2 | **PASS** | **PASS** |
| R5 edge on gas | EDGE OK | EDGE OK |
| R6 switch force / gravity on the cold fluid, edge of width w | 2r/(3w) | r/(2w), as SPS1 |
| R7 calm density positive | S may fall no faster than 1/r, as SPS1 | same |
| R8 field metric | **PROBLEM** (indefinite, both signs) | OK (positive) |
| R8 calm ripples | omega_L^2 = rho_c W_Q'' > 0; no restoring force at zero pull (W_Q starts at P^3) | omega_L^2 = rho_c (W_Q'' + 4 pi G gamma (1 - S)) > 0 |
| R8 mean universe | marginal, as SPS1 | marginal, as SPS1 |
| R8 strong coupling as S -> 0 | PROBLEM, mild, as SPS1 | PROBLEM, mild, as SPS1 |
| R9 equivalence principle | **BROKEN** | **BROKEN** |
| R10 third law, momentum | PASS | PASS |
| R11 local | PASS | PASS |
| R12 G2 outside field | ordinary matter only (see 6) | ordinary + calm, never stirred (see 6) |
| R13 satellite wall | **REOPENS** (see 5) | **REOPENS** (see 5) |

Who pulls whom, with strength in units of G (rows: who is pulled):

| | by ordinary | by stirred | by calm |
|---|---|---|---|
| ordinary (and light) | 1 | 1 | 1 |
| stirred, a1 / a3 | 1 / 1 | 1 / 1 + eps | **0 / 0** |
| calm, a1 / a3 | 1 / 1 | **0 / 0** | 0 / 1 + 1/eps |
| SPS1, all | 1 | 1 | 1 |

## 4. The outskirts (what is bought)

Round host, ordinary share 1/6.41, splashback radius by hand (SPS1's values). Pull over the law of ordinary matter alone:

| host, Msun | at | SPS1 | SPS4 | SPS1 / SPS4 |
|---|---|---|---|---|
| 1e15 | r_sp = 2.0 Mpc | 2.97 | 2.04 | 1.46 |
| 1e15 | 5 Mpc | 2.70 | 1.44 | 1.87 |
| 1e14 | r_sp = 1.2 Mpc | 2.76 | 1.57 | 1.75 |
| 1e14 | 5 Mpc | 2.58 | 1.14 | 2.26 |
| 1e13 | 5 Mpc | 2.55 | 1.05 | 2.44 |
| 1e12 | 5 Mpc | 2.54 | 1.01 | 2.50 |
| any | very far | 2.53 | 1 | 2.53 |

Near the edge SPS4 is above the law of ordinary matter alone, because the stirred halo still pulls as Newton. That is ordinary gravity, not double counting. Whether shear allows it is not tested here.

## 5. The price in plain words

1. **Stirred cold dark energy ignores the calm part.** It follows from reciprocity, for any action. Stars and gas feel the law's extra pull; a stirred clump beside them does not.
   - Where this matters: stirred clumps sitting in a calm field. Backsplash galaxies (stirred inside a host, now outside its splashback), and any stirred satellite of a calm galaxy.
   - Size (by hand): the stirred halo of a galaxy just outside a host's splashback misses 40 to 77 per cent of the pull its stars feel (1e15 to 1e12 Msun hosts), and 58 to 98 per cent further out. Round a calm galaxy of 6e10 Msun ordinary mass, a stirred satellite at 50 to 250 kpc misses 85 to 97 per cent.
   - So stars and stirred halo are pulled apart. **The satellite wall reopens in a new form.** HPS1's own mechanism (a host's push on a calm satellite) is unchanged from SPS1. Whether satellites of calm galaxies are stirred at all is open (SPS1, open item 5). FRAGILE.
2. **No healthy action keeps ordinary and stirred matter alike.** Either a field of the wrong sign (a1, a2; ghost expected in any relativistic form), or a new long-range pull in the dark sector (a3).
3. **a3's new pull.** Stirred attracts stirred (1 + eps) times Newton. Calm attracts calm at least (1 + 1/eps) times. eps > 0 is a new number by hand. Limits on an extra pull between dark halos from tidal streams (Kesden and Kamionkowski 2006, astro-ph/0606566) are of order ten per cent; not reread here, so no word on eps. With eps = 0.1, calm attracts calm 11 times as strongly as Newton. The push absorbs it in the static law; elsewhere it is not worked.
4. **The equivalence principle breaks in the dark sector**, in every working candidate: calm does not fall toward stirred halos, stirred does not fall toward calm mass, and in a3 the dark sector's self-pulls differ from G. Ordinary matter and light still fall alike in every field.
5. **What is kept.** Newton's third law and momentum (pulls are mutual), locality, the lone galaxy's law, Newton in cores, the edge on gas.

## 6. G2 (read, not run)

The law for wide pairs near the Sun reads the calm potential: ordinary matter (+ calm in a3), never stirred.
- Milky Way with no stirred halo: the same outside field as SPS1.
- Milky Way whose pull at the Sun partly comes from a stirred halo (MWF1's route): the outside field drops toward the ordinary pull alone, 1.262 to 1.541e-10 m/s^2 in the record's five models. That is where TTG1 (D8) found G2 fails (one model in the band on canonical, none on alt). SPS1 would read the total there.
- Sun inside a stirred region (S = 0): no law for wide pairs at all, as in SPS1.

## 7. Open

1. Shear around groups and clusters for law(M_b) + G M_s/r^2 (a data lane, as SPS3 does for SPS1).
2. Whether stirred clumps sit in calm fields, and how many: backsplash galaxies, satellites of lone galaxies. Their star-halo offsets in a run.
3. eps against tidal streams and cluster mergers; calm self-pull outside the static round case; growth of calm ripples in a3.
4. A relativistic form of a3 (phi2 as a massless scalar with opposite-sign charges is the natural reading; not written).
5. Non-round systems: a3 is AQUAL-like in the calm potential, a1 QUMOND-like; their non-round predictions differ, not worked.
6. Everything SPS1 left open (energy-keeping conversion, Q's scale, cosmology, slip).

## Statements for Lean (all PROVED in SPS4_Main.lean)

E is any real inner product space (a healthy field metric). h(y) = (sqrt(y^2 + 4 a0 y) - y)/2, law(y) = y + h(y). q(eps, gamma; x) = x1^2 + (1 + eps) x2^2 + gamma x3^2 + 2 x1 x2 + 2 x1 x3.

| name | statement |
|---|---|
| price | for b, s, c in E: (<b,c> - <s,c>)^2 <= (<b,b> - 2 <b,s> + <s,s>) <c,c> |
| noLaw | <b,b> = <b,s>, <s,s> = <b,s>, <s,c> = 0 imply <b,c> = 0 |
| recip | <s,c> = 0 implies <c,s> = 0 |
| health | (q >= 0 for all x) iff (eps > 0 and gamma >= 1 + 1/eps) |
| charges | eps > 0: with s = (1, sqrt eps), c = (1, -1/sqrt eps): s.c = 0, s.s = 1 + eps, c.c = 1 + 1/eps |
| zero | with G_cs = 0 the calm potential G_cb N_b + G_cs N_s + G_cc N_k does not depend on N_s, and is 0 for a purely stirred source |
| lone | a0, y > 0: 0 < h < a0, h^2/(a0 - h) = y, law^2 = y (law + a0) (that is, mu(g/a0) g = y) |
| unique | 0 <= g < a0: g^2/(a0 - g) = y iff g = h(y) |
| outskirts | g^2/(a0 - g) + gamma g = y_b + 0 y_s + gamma g iff g = h(y_b), for every y_s; and (y_b + y_s + h(y_b)) - law(y_b) = y_s |
| core | S = 0: calm mass 0 and pull y_b + y_s |
| large | sqrt(a0 y) <= law(y), so y_s / law(y_b) <= y_s / sqrt(a0 y_b), which falls as 1/r |
| noScreen | for no F: F(u + v) = law(u) + v for all u > 0, v >= 0 (a response that sees only the total cannot give it) |
| osc | W'' > 0, gamma >= 0, S <= 1 imply W'' + 4 pi G gamma (1 - S) > 0 |
| momentum | calm ignores stirred but stirred feels calm: net force -G m_s m_k/d^2 is not 0 |

`#print axioms`: all 21 theorems (14 above, their conjunction, six proofs that the altered statements are false) on propext, Classical.choice, Quot.sound only; no sorry. Altered statements, each refused when given the finished proof: M1 gamma >= 1/eps in place of 1 + 1/eps; M2 G_cs = 1 (SPS1's coupling) and still independent of stirred; M3 eps = 0 with gamma = 100 healthy; M4 calm charge of the wrong sign still cancels; M5 a constant extra pull in place of h (then a total-only response does work); M6 momentum kept without reciprocity.

What Lean certifies: the algebra and inequalities above, under their hypotheses. Not the actions themselves, not the field equations (those are SymPy), not the data.

## Files

`FROZEN_CRITERIA.md`; `sps4_derive.py` -> `sps4_derive.out` (50/50), `--mutate` -> `sps4_mutation_run.out` (42/50; C1, C3, R1b, R1c, R2a, R2b, R4a, R4b fail); `sps4_outskirts.py` -> `sps4_outskirts.out`; `SPS4_Main.lean`, `SPS4_MUTATE_1.lean` to `_6.lean`, `build.sh` -> `compile.txt`, `compile_MUTATE.txt`.

Termination line: SPS4; information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
