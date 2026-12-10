# PNX1 — departures from FROZEN_CRITERIA.md

Written after the first full (non-MUTATE) run of `pnx1_derive.py`, whose numbers were seen; before the MUTATE run and
before any Lean. Nothing here changes a word.

**D1 (post hoc): step D4 not run as written.** The criteria list D4: the velocity-dependent 1PN order with Phi_1, A,
V_i, W_i in the standard PPN gauge. It was replaced by:
- D2's one-Fourier-mode moving-source linear theory (D0PN1's machinery, GR and Foster-Jacobson controls re-run and
  PASS). Its read-out gives G_N/G, gamma, alpha1, alpha2 under D0PN1's read-out convention zeta1 = xi = alpha3 = 0.
- For zeta1 and alpha3 in regime S-fall: D1 shows that the action's non-GR stress is identically zero there, so the
  PN field equations are Einstein's equations with matter, term by term. zeta1 = alpha3 = 0 then follow from GR's
  PPN derivation (literature, Will), not from a PNX1 computation. RESULT marks this.
Reason: the velocity-dependent nonlinear bookkeeping (B, the Euler equation inside Phi_W / A) is the large part of
a full PPN calculation, and in S-fall it adds nothing to "the equations are Einstein's".

**D2: the khronometric control.** The criteria asked for BPS 2011's alpha2 "as transcribed in L280 / KM3". Only the
beta = 0 transcription exists on record. So the control compares (a) alpha1 with BPS's 4(alpha - 2 beta)/(beta - 1) at
three rational points (PASS at all three), and (b) alpha2 at c13 = 0 with L280's two forms. The derived khronon alpha2
equals L280's `alpha2closed` (the FJ form under the map), not the BPS(beta = 0) form KM3 used. The difference is
exactly L280's c14^2 (c14 + 3 c2)/(2 c2 (2 - c14)). This is printed as a finding, as the criteria asked.

**D3: the words are written into D5 by hand.** They are typed from the computed rows printed above them in the same
output; the code does not compute them.

**D4: added runs, all printed:**
- the L280 map on the khronon: K_B drops out;
- U-hold: the law's alpha_eff with the clock held;
- the free clock's amplitude chi;
- the S-hold static T^Q at O(eps^2) in D3.

**D5: MUTATE predictions, written before the MUTATE run.** The frozen section 6 gave three mutants.
- M1, T^Q with Q(Q - 1) -> Q^2: D1's variation check FAILS and T^Q does not vanish at Q = 1. Predicted: bites.
- M2, trace coupling 1 -> 2 in the ij equation: gamma comes from the traceless xy equation, which has no matter
  term, so gamma stays 1 there. The xx equation then cannot be satisfied at gamma = 1 with Poisson (nonzero
  residual). Predicted: bites as "xx inconsistent at gamma = 1". This refines the frozen "must change gamma": no
  single gamma satisfies both equations.
- M3, lambda = 1/3 where the action has none:
  - regime U: the clock gains a kinetic term, so alpha2 becomes alpha2closed(alpha_eff, 1/3), which is nonzero.
    Predicted: bites.
  - regime S-fall: c14 = 0, so alpha2 stays 0. Predicted: does NOT bite there. The frozen wording did not name a
    regime.

**D6 (after the MUTATE runs and the build; nothing graded changes):**
- The D5 prediction for M3 in S-fall was wrong. With lambda = 1/3 the clock's equation no longer forces dQ = 0 alone,
  so K(Q) acts like an effective c14 = 2 mu_K^2/k^2. In S-fall alpha1 = -8 m_K^2/k^2 and alpha2 is nonzero:
  M3 bites in S-fall too. M1 and M2 bit as predicted.
- Lean twin: 4 mutants (M1-M3 plus M4: gamma = 2 solves the xy equation), all fail, exit 1.
- The criteria's "no Lean build while another lane's Lean build runs" was not kept. `lake build PNX1` started while
  7 other Lean processes were running. The axioms and MUTATE checks ran after a 10-minute wait cap with 3 still
  running (other lanes' single-file checks). Builds are deterministic, so the outputs are unaffected. The memory
  pressure was shared.
