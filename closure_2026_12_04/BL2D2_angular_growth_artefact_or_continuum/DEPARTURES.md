# BL2D2 departures (append-only)

## D1 (after route A's frozen outputs were committed in 98a93d70a8; before any route B run)

Seen: every number in `a1_symbol.out` and `a2_grade.out` (A2 by its frozen lines: form rows BOUNDED, m6 A NOT
DECIDED between N 6400 and 12800, the numerical twin TA does not bite, so A2 is BLIND and route A reads NOT
DECIDED; the steepening times 0.016 / 0.009 / 0.225 lie before every T_half).

What the numbers show (no line changed): A2's growth rates are the same for every l at a given radial N and rise
roughly in proportion to N. The l = 2 entry is, to within its tiny transverse part, the exact tangent of BL3's own
1-D scheme. That scheme has no shock capturing, and its velocity gradient diverges in proportion to N from the
steepening time on, which is before T_half in all three rows. So the frozen window [T_half, T0] is post-shock in
BL3's own spherical solution. The norm Q is dominated by the radial tangent growth of BL3's discrete shock, and this
masks the l dependence that the twin needs to show (TA: 642 at l = 2, 1093 at l = 1024).

Added as INFORMATION ONLY (the lane word stays the frozen one):
- I1: from the existing a2_parts.jsonl, the l-dependent excess dGamma(l) = Gamma(l) - Gamma(2) per row and N.
- I2: A2 rerun (same code; an optional explicit perturbation window replaces [T_half, T0 - 2 dt]) in the SMOOTH
  part of the evolution, where the frozen steepening diagnostic says the 1-D velocity gradient is still
  resolution-converged: m6 [0.15, 0.21]; form_b0.8 [0.002, 0.011]; form_b0.4 [0.002, 0.008]; N 6400 and 12800,
  plus TA at 6400 for each row. Read with A2's frozen BOUNDED / UNBOUNDED lines, as information. Output
  `a2_info_parts.jsonl`, `a2_info.out`.
- Bookkeeping: the report-only "max 0.005-window slope" prints -inf at coarse N (a strict threshold of 0.0049 on a
  span that cannot reach it with dt 3.75e-4 / 1.9e-4); I2 uses a threshold of 0.005 - 1.5 dt. Report only.
