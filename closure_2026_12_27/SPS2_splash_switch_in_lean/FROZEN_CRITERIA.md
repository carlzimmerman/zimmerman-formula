# SPS2: the splash switch of cold dark energy, in Lean (frozen before any Lean is written)

**The idea under test (Carl's "splashy cold dark energy").** Cold dark energy (w about 0) has a state S in [0, 1]: calm (S = 1, the galaxy law) or stirred (S = 0, an ordinary cold halo). S changes softly across a host's splashback edge. An optional anisotropic stress sigma splits the two potentials. This lane proves only what follows from these assumptions, written as hypotheses. It is not evidence that nature works this way.

**Targets** (all in SPS2_Main.lean; real numbers and real functions of one variable r):

- **A1 (no overshoot).** If 0 <= S(r) <= 1, then g_eff(r) = S(r) g_law(r) + (1 - S(r)) g_halo(r) lies between min and max of g_law(r), g_halo(r), at every r.
- **A2 (smoothness carries over).** If S, g_law, g_halo are continuous, so is g_eff; the same for differentiable, and for ContDiff of every order n (any n, so it also holds for the analytic case; note that in this Mathlib `ContDiff ℝ ⊤` means analytic, smooth is `∞`).
- **A3 (slope bound).** With derivatives S', g_law', g_halo' at r and 0 <= S(r) <= 1: g_eff has derivative S'(g_law - g_halo) + S g_law' + (1 - S) g_halo' at r, and |g_eff'(r)| <= |S'(r)| |g_law(r) - g_halo(r)| + max(|g_law'(r)|, |g_halo'(r)|).
- **B1 (density split).** rho_calm = S rho_c, rho_stirred = (1 - S) rho_c add to rho_c at every point; both are >= 0 when rho_c >= 0 and 0 <= S <= 1; and for an integrable rho_c with S rho_c integrable, the integrals add to the integral of rho_c.
- **B2 (no double counting).** With pull g = g_N + S e_law + (1 - S) e_halo (e_law, e_halo the extra pulls of the two pure cases): g <= g_N + max(e_law, e_halo); and if e_law > 0 and e_halo > 0 then g < g_N + e_law + e_halo, so the law is never added on top of a full halo.
- **C1 (limits).** g_law = nu(g_N/a0) g_N for a function nu given as a hypothesis, g_halo = g_N + g_dm. S = 1 everywhere gives exactly g_law; S = 0 everywhere gives exactly g_halo.
- **C2 (never weaker than Newton).** If nu(y) >= 1 for y >= 0, a0 > 0, g_N >= 0, g_dm >= 0 and 0 <= S <= 1, then g_eff >= g_N.
- **C3 (deep in a zone).** If S tends to 1 along a filter and |g_halo - g_law| stays below a bound M eventually, then g_eff - g_law tends to 0 along it.
- **D1 (slip).** From k^2 (Phi - Psi) = 12 pi G a^2 (rho + p) sigma as a hypothesis, with k, a, G, rho + p nonzero: Phi = Psi if and only if sigma = 0.
- **D2 (lensing over dynamics).** Under the same hypothesis and Psi nonzero: (Phi + Psi)/(2 Psi) = 1 + 6 pi G a^2 (rho + p) sigma / (k^2 Psi).

**Altered statements** (each must be refused when the finished proof is offered to it, in SPS2_MUTATE.lean; and for each the lane also tries to prove in Lean that the altered statement is false):
- M1: S allowed up to 2 in A1.
- M2: the sign of the sigma term flipped in D2.
- M3: a plain sum (S g_law + g_halo) in place of the convex blend in A1.
- M4: D1's direction "Phi = Psi implies sigma = 0" without rho + p nonzero.
- M5: A3's bound without the |S'| |g_law - g_halo| term.
- M6: C1 with the limits swapped (S = 1 gives the halo).

**Words.**
- PROVED: all targets compile from source with no sorry, no new axiom, no native_decide; `#print axioms` of every main theorem shows only propext, Classical.choice, Quot.sound (or a subset); all six altered statements are refused.
- PARTLY PROVED: some targets proved as above; the missing ones are named.
- A target may be weakened only if it is found false; the change and the counterexample go into RESULT.md.

**What this lane does not cover.** The action that would produce S; whether S is physical; any data. Adopts nothing; adoption is Carl's call.
