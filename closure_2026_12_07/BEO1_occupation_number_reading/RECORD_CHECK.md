# BEO1 record check (path-limited)

Searches run (path-limited, no repo-wide grep):

- `git grep -l -i -E "fugacity|occupation number|bose-einstein|bose einstein|coth" -- 'closure_2026_1*' 'rebuild_2026_10_22' 'campaign_fresh_gravity/CFG122*' 'campaign_fresh_gravity/CFG38*'`
- the same words inside `real_research/reviews/toe_law/*.md` (one hit file appeared in a KT41 inventory list).
- `git grep` for the kernel text `1 - exp(-sqrt` and for `0.5 + sqrt(0.25 + 1` in `closure_2026_1*` and `*.py`.

## What the record holds

1. No lane writes the law's boost nu as an occupation number, and no lane uses a fugacity family. The text hits are
   binary files (npz / zip), inventory lists, `rebuild_2026_10_22/X1_seedfree_abundance` (a Bose-Einstein state of the
   carrier field in a cosmological abundance calculation, unrelated to nu), and the `toe_law` mechanism reviews
   (`agentOO_routeLoop.md`, `agentOO_routeSpectral.md`, `agentOO_selfenergy_fold.md`), which put a de Sitter horizon
   bath with occupation 1/(e^{w/T} - 1) under the clock field's self-energy. None of them reads nu itself as an
   occupation number. So C1, C2 and C3 have not been run in substance.

2. **Premise check: which nu is the record's law.** The lane brief states the law as nu(y) = 1 / (1 - exp(-sqrt y)).
   The code paths the brief asks this lane to reuse do NOT use that function:
   - `closure_2026_11_06/QX8_sparc_exact_field/qx8.py` line 34: `nu(y) = 0.5 + sqrt(0.25 + 1/y)`;
   - `closure_2026_12_05/LCT1_tests_that_split_the_law_from_lcdm/lct1_rar_residuals.py` line 42 (bare law A0):
     `g = g/2 + sqrt(g^2/4 + a0 g)`, the same function;
   - `closure_2026_11_19/UDP1_udg_population_host_field/udp1.py` lines 38-41 and 61-63 (and so CDT1): the same function;
   - `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md` line 31 writes the law
     as g^2 / (a0 + g) = g_Newton, which solves to the same function.
   The exponential nu = 1 / (1 - e^{-sqrt y}) appears in `STANDING.md` (line 399 and section near line 444, the
   "Route A exponential" kernel of an earlier period) and in many `ai_slop/` scripts; it is the literature's
   radial-acceleration-relation fitting function, and `STANDING.md` section 8 rule 1 says "never use McGaugh's nu".
   So on the current record, the exponential nu is NOT the law that form B, LCT1 and CDT1 grade.

3. **What this does to the idea (found while checking, before any data number).** For ANY nu > 1 one can write
   nu = 1 + n(x) with x = ln(nu / (nu - 1)); the occupation form by itself is empty. The content is in what x is.
   - For the exponential nu, x = sqrt(y) exactly (the brief's I1).
   - For the record's law, x = 2 arsinh(sqrt(y) / 2) exactly: e^x = (u + sqrt(1 + u^2))^2 with u = sqrt(y)/2, and
     1/2 + sqrt(1/4 + 1/y) = 1 + 1/(e^x - 1) (checked to 40 digits at y = 1e-4, 1, 100 while writing this note;
     Part A checks it on the full grid and Lean certifies it). Here x -> sqrt(y) at small y and x -> ln y at large y,
     so nu - 1 -> 1/y (a power law), not exp(-sqrt y).
   - Both readings give the same fugacity family shape: nu_z = 1 + 1/(e^x / z - 1), z = 1 the base law, z = 0 Newton,
     saturating at 1/(1 - z) at low y. On the record's law, z = 1 reproduces form B's bare law exactly, so the brief's
     known answers (K0 against LCT1, z = 1 / z = 0 against CDT1) can hold. On the exponential nu they cannot hold at
     z = 1, because LCT1 and CDT1 grade a different function; the brief says to stop if K0 fails.
   The criteria (FROZEN_CRITERIA.md) therefore grade the family built on the record's own law (L-family) as primary,
   and run the brief's literal exponential family (E-family) beside it with the same graders, labelled SECONDARY.

4. CFG936's six tidal dwarfs: `ls campaign_fresh_gravity/CFG936*` shows scripts, outputs and two JSON files of
   summary values; no per-row table. They are left out (the brief's rule).

5. FRIDA: UDP1's row builder (which CDT1 executes) opens files under the sealed FRIDA lane. This lane does not execute
   it as is; it copies UDP1's row builder with the FRIDA block removed (FROZEN_CRITERIA.md, C2 build).

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
