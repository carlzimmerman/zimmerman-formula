# HSX4 departures (from CANDIDATES.md and ../FROZEN_CRITERIA.md)

1. **Memory over the limit, twice, in short runs.** The first full field run (3D grid 192^3, half-width 12 r_M) peaked at 4.58 GB
   for 93 s, above the 4 GB limit. The grid was cut to 160^3, half-width 10 r_M (2.8 GB). The first main run peaked at 6.83 GB
   for 29 s, because an unbounded cache of smoothing matrices grew. The cache is now capped at 12 entries (0.7 GB).
2. **Box size of the code control moved after a number was seen.** A trial at half-width 6 r_M gave Int s l^2 / energy route =
   1.076, outside the 5 per cent line. Widening the box gave 1.048 (7.5), 1.033 (9), and 1.027 / 1.035 at the 10 used. The
   resolution had already converged. The excess comes from the periodic box cutting the phantom density's slow tail. The line
   was not moved.
3. **The Pal 4 energy-route control was added after the Pal 4 integral had been printed.** Its line (10 per cent) was set before
   the reference was computed. It reads 1.035 on both footings.
4. **K-c was re-graded after the first run.**
   - CANDIDATES asked for "the eps^2 needed for the psi-sector to stay elliptic or ghost-free (R against eps^2)". The first run
     used one sign convention, with an upper bound of "about 1e-2" written as an estimate, and printed CONDITIONAL.
   - While writing up, the sign was found not to be fixed by the static equation. A propagating psi with standard signs is
     endangered by R > 0, while a constraint psi on the khronon's footing is endangered by R < 0.
   - Both are now computed. The upper bound is computed from matter-era growth (5.7e-3), and the words are NO-GO (propagating)
     and NOT EVALUABLE (constraint). The first word, CONDITIONAL, is withdrawn.
5. **K-a1's tables were first run on a coarse X_c grid.** The rows at 0.40 / 0.35 gave loose upper bounds: length squared up
   5.7e-2 / 2.1e-1, R up to 0.3. The exact rows at the rule's X_c (0.3646 / 0.3059) were added after the first run, and the
   printed values are from them.
6. **The X_c rule left two things open.**
   - It does not say which mass-to-light ratio sets Pal 4's own field. 1.6 (PAL1's reference) was used for the rule; the G6
     runs then use each value on P4R1's grid.
   - It takes hi from the Sun only. For K-a1 the key dips lower near massive binaries (1.33 / 1.14). X_c was not moved for that;
     G2 for K-a1 is left NOT DECIDED.
7. **Only K-a2's gate lines and the controls are asserted (PASS/FAIL).** The other candidates' lines are printed as INFO with
   met / NOT MET. This was decided when the script was first written, so that MUTATE (which acts on K-a2) is what changes the
   exit code. The first draft asserted every candidate's G1 / G3 / G6 / health and forced C0's health to pass. That draft was
   replaced before its output was used.
8. **The saturated bracket for A2's pull is a heuristic.** It replaces dl^2/dX by l_lo^4 d(-1/l^2)/dX where the length changes by
   more than a factor of two. Both brackets are printed. The frozen control passes in the first-order bracket only.
9. **Health was not recomputed from a full linearised action with the key in it.**
   - The key's own terms are graded through R (its second variation) against the khronon's stiffness w F^2 or the acceleration
     sector's coefficient 1. The mapping chi = phi and c^2 A = grad Phi is a stated premise (SFR1, C5).
   - SFR1's negative-charge growth was carried, not recomputed. Moving bodies use SHO30's response formula.
   - FRW and the uniform field use the cross term only, because s = 0 there.
10. **No literature was read on the web.** Building MOND-like terms from the acceleration of a preferred foliation has prior art
    in khronometric and Einstein-aether work, recalled from memory and not checked. No claim here rests on it.
11. **G2 was carried, not run.** As in SHO25: the boost shift per pair is below 1e-3, so SHO31's run values stand. The pooled
    estimator was not rerun.
12. **The field script has no MUTATE mode.** It computes the raw keys alongside the smoothed ones, and the main script's MUTATE
    reads the raw rows for K-a2.
13. **The Pal 4 R tables use l_hi = 30 pc,** not the refitted 32.0 / 32.3 pc. R scales roughly with l_hi^2, so a change of about
    15 per cent, far from any line.
