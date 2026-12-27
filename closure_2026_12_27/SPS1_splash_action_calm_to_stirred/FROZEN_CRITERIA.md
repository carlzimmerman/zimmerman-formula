# SPS1 frozen criteria: an action for splashy cold dark energy (calm to stirred)

2026-12-27. Written and committed alone, before any calculation of this lane. Theory lane, symbolic only. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold dark energy, never a particle.

## The idea to be written down

Cold dark energy (w about 0) is one fluid whose state is set by its history.
Calm: single stream, never mixed with a larger host's flow (lone galaxies). There it gives the galaxy law, a0 = kappa c sqrt(G rho_DE), kappa = 1/2 FITTED.
Stirred: mixed by a host (inside the host's splashback radius). There it is an ordinary cold halo and no law acts.
The change across the splashback edge must be soft. Optional: anisotropic stress sigma, which splits the two potentials.

## What will be derived

D1. A local action (static weak field, nonrelativistic; a covariant form is not promised) with: the law's push acting on calm cold dark energy only; a switch S in [0,1] that is a smooth function of a quantity of the cold fluid itself; total cold density conserved between calm and stirred. Its field equations, checked by SymPy (Euler-Lagrange computed, compared with the equations written by hand).
  PASS: the two agree identically. FAIL: they differ, or no such local action can be written (then say so and give the closest field equations).
D2. Conservation: calm density + stirred density = total cold density, total obeys plain continuity, the transfer runs one way (calm to stirred). PASS if SymPy confirms the sum identity.
D3. Lone galaxy (S = 1, no stirred matter), round, at rest: the law. PASS if SymPy gives mu(g/a0) g = g_N and, at weak pull, v^4 = G M_b a0 with M_b ordinary matter only.
D4. Halo core (S = 0): plain Newton, del^2 Phi = 4 pi G (rho_b + rho_stirred), no law on top. PASS if SymPy confirms.
D5. The field equation stays elliptic for every S in [0,1] (no gradient instability of the static problem). PASS if both coefficients are shown positive for the interpolating function used.
D6. The edge, on ordinary matter. (a) Is there any force on ordinary matter other than -grad Phi? (b) In a round system, is Phi monotone, so that gas can see no trough? (c) The largest surface density of the calm layer at the edge.
  The record's travelling-zone lane (kappa_1000/.../zones/travel, commit c2f3bffe17) failed because its switch read the matter (pull and tide), so the switch's energy pushed back on gas: a trough 3.7 to 4.7 times the gas heat.
  Word EDGE OK (on gas) if (a) no other force AND (b) Phi monotone are both shown. Word PUSHES TOO HARD if a direct force on ordinary matter exists whose trough is 3 or more times the heat of the gas by the travel lane's measure. Otherwise CANNOT TELL.
D7. The edge, on cold dark energy: the extra force on the cold fluid from the switch's gradient, its ratio to gravity at a soft edge of width w (by hand, deep-law isothermal outskirts). Reported, no vote; the width needed for the ratio to stay at or below 1 is stated.
D8. Positivity of the calm density where S falls outward: the condition on S. Derived, no vote.
D9. Conversion of calm to stirred: the push's stored energy per unit mass against what a halo of the same size needs. Two cases: energy kept (push energy goes into the cold fluid's spread of speeds) and energy not kept (cold collapse). SymPy, deep-law singular isothermal halo truncated at R. Reported as the size after conversion.
D10. Anisotropic stress, linear theory: Phi - Psi from sigma, the change of E_G against general relativity in a matter-dominated universe, exact in the growth exponent and to first order. SymPy. No vote; the size of sigma that data allow is not set here.
D11. Health of the calm sector: small oscillations of the calm field about a uniform pull (frequencies, sign), kinetic sign (ghost), gradient terms, and how the cubic self-coupling of the canonically normalised calm mode scales as S goes to 0 (strong coupling). SymPy. Word per item: OK / PROBLEM / OPEN.
D12. Double counting (TTG1). Is the law ever added on top of a full halo? Where, and a by-hand size for a cluster of 1e15 Msun. Word: NEVER / ONLY IN A NAMED PLACE (with size) / EVERYWHERE.

## Walls (read, not run)

For each of HPS1 (satellites), MWF1 (Milky Way), DHC1 (cluster galaxies) from CLR1 addendum 6, SUR1 (a0 flat in density, expansion and depth over 4 Mpc/h), TTG1 (raw shear and double counting): one word, CAN IN PRINCIPLE / CANNOT / OPEN, with the reason. Never "clears" or "passes": nothing is run against data here.

## Overall verdict line (fixed now)

- ACTION WRITTEN if D1 to D5 PASS. NO LOCAL ACTION FOUND if D1 fails.
- Edge word from D6.
- FRAGILE where a word rests on a choice made by hand (named), or on the deep-law limit only.

## Checks

All derivations in SymPy scripts in this folder, outputs saved. A mutation run: one input altered (stated in the script), at least one check must then fail. Mutation outputs go to separate files whose names differ from the main outputs even ignoring case.

## Not done

No run against data, no simulation, no cosmology beyond linear slip. No number is fitted. Nothing joins the record; adoption is Carl's call. A Lean lane (SPS2) may formalise the statements listed in RESULT.md.
