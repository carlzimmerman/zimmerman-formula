# SPS2 RESULT: the splash switch of cold dark energy, in Lean

**Verdict: PROVED, as frozen in FROZEN_CRITERIA.md.** All ten targets (A1, A2, A3, B1, B2, C1, C2, C3, D1, D2) compile from source in Lean 4 with Mathlib (the pin of fable_independent_2026/lean_2026, Lean v4.34.0-rc2). No sorry, no new axiom, no native_decide. `#print axioms` for all 17 main theorems shows only `[propext, Classical.choice, Quot.sound]` (compile.txt). All six altered statements are refused (compile_MUTATE.txt, six errors), and SPS2_Main.lean also proves each of them false. The file has 38 declarations: 20 definitions (the blend, the law, the halo, the ten statements, the six altered statements) and 18 theorems. No target was changed after the freeze.

**What this is, and what it is not.** These are mathematical consequences of the hypotheses written into each statement. They show that a soft switch between the law and a cold halo is well behaved as mathematics. They are not evidence that nature works this way, and they do not say that S exists.

## Each statement in plain words

- **A1, no overshoot.** If S stays between 0 and 1, the blended pull at every radius lies between the law's pull and the halo's pull. A soft edge cannot make a spike above both, or a dip below both.
- **A2, smoothness carries over.** If S, the law's pull and the halo's pull are continuous, so is the blend. The same for differentiable, and for every order of smoothness n (any n, so the analytic case too).
- **A3, slope bound.** The slope of the blend is S' (g_law - g_halo) + S g_law' + (1 - S) g_halo'. Its size is at most |S'| |g_law - g_halo| + max(|g_law'|, |g_halo'|). So a steep switch only matters where the two pulls differ.
- **B1, the density adds up.** Calm part S rho_c plus stirred part (1 - S) rho_c is rho_c at every point. Both parts are not negative when rho_c is not negative. For an integrable rho_c (with S rho_c integrable), the two totals add to the total cold mass.
- **B2, no double counting.** With pull g_N + S e_law + (1 - S) e_halo, the pull never exceeds g_N plus the larger of the two extras. If both extras are positive, it is strictly below g_N + e_law + e_halo. The law is never laid on top of a full halo.
- **C1, the limits.** With the law written as nu(g_N/a0) g_N, nu any function: S = 1 everywhere gives exactly the law; S = 0 everywhere gives exactly the Newtonian pull of baryons plus halo.
- **C2, never weaker than Newton.** If nu(y) >= 1 for y >= 0, a0 > 0, and g_N, g_dm >= 0, the blend is never below g_N.
- **C3, deep in a zone.** If S goes to 1 (for example deep inside the calm zone) and the gap between the two pulls stays bounded, the blend goes to the law.
- **D1, slip.** Taking k^2 (Phi - Psi) = 12 pi G a^2 (rho + p) sigma as given (linear scalar perturbations, Newtonian gauge), and k, a, G, rho + p not zero: Phi = Psi exactly when sigma = 0.
- **D2, lensing over dynamics.** Under the same equation and Psi not zero: (Phi + Psi)/(2 Psi) = 1 + 6 pi G a^2 (rho + p) sigma / (k^2 Psi). Which potential is called Phi and which Psi follows the hypothesis as written; with the other naming (Phi and Psi swapped) the formula must be rewritten to match.

## Altered statements (all refused, all proved false)

M1: S allowed up to 2 (false: S = 2 overshoots). M2: sigma term with the other sign (false at one point). M3: plain sum S g_law + g_halo (false: it can exceed both). M4: D1 without rho + p nonzero (false: rho + p = 0, sigma = 1, Phi = Psi). M5: the slope bound without the |S'| term (false: S = r, g_law = 1, g_halo = 0). M6: limits swapped (false).

## Not covered

- The action. No Lagrangian for S is written or checked here (sister lane SPS1 works on that; its folder had no RESULT.md when this lane finished).
- Whether S is physical, what sets it, or where the splashback edge sits.
- The slip equation itself is taken as a hypothesis, not derived from an action for the cold dark energy.
- Any data. No gate word moves.

## Files

- SPS2_Main.lean: definitions, the ten statements, their proofs, the six altered statements and proofs that they are false, `#print axioms`.
- SPS2_MUTATE.lean: the finished proofs offered to the six altered statements; must give exactly six errors.
- build.sh: compiles both from source into an empty folder in TMPDIR, writes compile.txt and compile_MUTATE.txt, removes the folder, prints ACCEPTED or FAILED.

Information only; adopts nothing; adoption is Carl's call.
