# RMF1 departures (append-only; each entry committed alone before use)

## D1 (2026-12-05): implementation of KA3 and KA4, fixed during development, before the script's first commit

Disclosed because outputs of the uncommitted script were read before these fixes.
- KA3 (frozen: "the PN reduction of the corner set contains SHK1's printed closure-A pair and closure-B pair"). The
  first run compared SHK1's lab-frame momentum jump s[Pi v] = [Pi v v + p] with the lane's front-frame momentum jump
  [Pi w^2 + p] equation by equation and read FAIL; the two differ by s times the charge jump, so they are the same
  pair of equations. The check now compares them on the charge equation (the residual is zero there). Charge and
  Bernoulli are still compared equation by equation. The frozen line is unchanged.
- KA4. The per-cell front numbers are now taken from the symbolic solution of the jump set (so a twin that changes
  the jump set reaches them), and a missing solution (nan) reads FAIL instead of being dropped by max().
- C2f's piecewise evaluation caches its lambdified pieces (run time only; no number changes).
No word, line, cell or input changes. The twins T1-T3 each fail at least two known answers after these fixes.
