# FEX6 RESULT: PROVED in Lean, with no cited theorem. Any isolated body, with edges and jumps or not, round or not, has exactly one continuous field under the law; far away its rotation curve is flat with V^4 = G M a0; it neither pushes nor turns itself; and its virial is never less than (2/3) M sqrt(G M a0)

2026-12-22. Information only: adopts nothing, moves no gate word, edits no word of the derivation spine. kappa = 1/2, 5.41 and L* are FITTED. The statements hold for every G > 0 and a0 > 0, so for both footings alike.
Statements, paper proof and pass criteria were committed alone before any proof (6fab3c8c61). `DEPARTURES.md` lists what changed after that.
"Body" on this page always means: a density of matter that is measurable, bounded, nowhere negative, and zero outside some ball. It may jump and may have sharp edges. "Isolated" means: the field differs from a round lump's field of the same mass by a finite energy; nothing else pulls from far away.

## 1. In plain words

The lane before this one (FEX5) needed a density without jumps, and said nothing about the field far away from a body that is not round. Both gaps are closed here.

1. **Edges and jumps are allowed.** Every weak solution on all of space with a potential has a potential with one continuous derivative (`FEX6.edges_all`).
2. **One body, one field.** An isolated body has exactly one continuous field, at every point the gradient of such a potential (`FEX6.oneFieldEveryBody_all`).
3. **A flat rotation curve, whatever the shape.** Far away, r times the pull tends to sqrt(G M a0) and points straight at the body: V^4 = G M a0. The curve knows the mass and nothing else about the body (`FEX6.flatFarAway_all`, `FEX6.tullyFisher`).
4. **No body pushes itself** (`FEX6.noSelfForce_all`), so if two bodies make up one isolated system, the total forces on them are equal and opposite (`FEX6.actionReaction`).
5. **No body turns itself** (`FEX6.noSelfTorque_all`).
6. **The mass sets a floor for the virial** (`FEX6.virial_all`, `FEX6.virialFloor`): the integral of density times distance from the origin times the part of the pull that points at the origin (by 4, the choice of origin does not matter) is (2/3) M sqrt(G M a0) plus a term that is never negative, and is positive as soon as the body has mass (`FEX6.Rev.floor_not_reached`). If the body is in a steady state held up by motions alone, that integral is M times the mean square speed, so this mean square speed is at least (2/3) sqrt(G M a0). That last step is standard mechanics and is not part of the Lean proof.

## 2. Why it works

- FEX5's argument never needed a continuous density, only a bounded one. Its constant is the same for all laws, bodies and places, and the law keeps its form when lengths are rescaled. So one estimate holds on balls of every size.
- Far from the body, on a ball around the point in question whose radius is half its distance, that estimate turns "finite energy" into a statement at every point: the flux there is Newton's, M x/(4 pi |x|^3), and nothing else at that order. The flat curve follows by reading the field back from the flux.
- Force, torque and virial come from one balance of forces, tested with a function that is one on a large ball and dies outside. The far field says what is left at the edge.

## 3. The theorems

| theorem | says | word |
|---|---|---|
| `edges_all` | edges and jumps allowed: C^1 potential | PROVED |
| `oneFieldEveryBody_all` | exactly one continuous field | PROVED |
| `flatFarAway_all`, `tullyFisher` | r g -> sqrt(G M a0) outward; V^4 -> G M a0 | PROVED |
| `noSelfForce_all`, `actionReaction` | total force on itself is zero | PROVED |
| `noSelfTorque_all` | total torque on itself is zero | PROVED |
| `virial_all`, `virialFloor` | virial = (2/3) M sqrt(G M a0) + something >= 0 | PROVED |
| `physical` | 2 to 6 in one statement, G and a0 written out | PROVED |

Lean accepts all of them with its three standard axioms (propext, Classical.choice, Quot.sound), no `sorry`, no hypothesis beyond those in the statements. `build.sh` compiles the whole chain again from source (`compile.txt`).
A ball with a sharp edge is shown to be such a body and to have a density that is not continuous (`Tw.ball_body`, `Tw.ball_not_continuous`), so 1 and 2 do say more than FEX5.
Four altered statements are refused by Lean (`compile_MUTATE.txt`). A refusal alone shows only that the statement is a different one, so all four are also proved false in Lean: twice the mass in the flat curve (`Tw.wrong_mass_false`), one in place of two thirds in the virial (`Tw.wrong_virial_false`), the far flux with |x|^3 (`Rev.altered4_false`), and no self-force without "isolated" (`Rev.altered2_false`: a body in a steady pull a0 from far away is pulled with the force M a0).

A reader who wrote none of the proofs reviewed them (`FEX6_Review.lean`): restated the targets from scratch with G and a0 written out and derived them (`Rev.restated`, `Rev.restated_edges`), and derived consequences that would fail if a statement were empty, among them: far from a body with mass the field vanishes nowhere; far from a ball with a sharp edge the speed is (G M a0)^(1/4); 16 times the mass gives twice the speed, whatever the two shapes. The reader read parts C and H only at their final statements and relies on Lean for the steps.

Before the proofs, the far field and the self-force of two unequal lumps and the virial of round balls and hollow shells were checked with numbers (PROOF.md, section 6).

## 4. What was there before

- **On paper the physics is known.** The field equation, its conserved momentum and the flat curve with V^4 = G M a0: Bekenstein and Milgrom 1984 (ApJ 286, 7; from memory, not re-read). The virial relation for isolated systems of point masses in weak fields: Milgrom 2014 (Phys. Rev. D 89, 024016, arXiv:1311.2579), whose abstract says it was known before in two such theories. We have seen the abstract, not the proofs.
- Existence and uniqueness of weak solutions: Nunez 2013 (J. Math. Phys. 54, 082502), seen as abstract only; by a search summary it works on a bounded region. Smoothness for equations of this kind is classical (Lieberman 1991 and others, see FEX5). **No new physics or mathematics is claimed.**
- We know of no earlier proof, on paper or by machine, that carries existence, smoothness, the far field and these balances for this equation all the way without assuming how the field falls off. We did not make a survey.

## 5. What it does not show

- That the law is right. It shows that the law's equation is a sound one for such bodies.
- Any gate, kappa, a0, L*, 5.41, light, growth of structure, moving bodies, orbits, rule 6's edge, the cold component.
- Point masses, infinitely thin discs, and matter without an end (such as an exponential disc that is never cut off).
- Bodies in the pull of others that are not in the same density: "isolated" excludes them from 2 to 6; only 1 reaches such solutions. Several bodies are covered if all of them are in the one density.
- Orbits: V is defined by V^2 = r times the inward pull. That stars can move on circles around a body that is not round is not shown.
- How fast the curve becomes flat: 3 is a limit, with no rate.
- The equation at every point: it holds against test functions.

## 6. What it means for the derivation chain

Row S2b of the spine asked for existence, uniqueness and smoothness. FEX5 gave these for continuous densities; this lane gives them for every bounded body, and adds a fall-off, which FEX5 lacked. Whether the row's word changes is DRV1's grading. S12d, S14b and S18 are untouched, so **the spine as a whole is not closed.**
