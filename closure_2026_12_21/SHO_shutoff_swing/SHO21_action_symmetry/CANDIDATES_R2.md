# SHO21 candidates, rounds 2 and 3

## Round 2: one premise changed at a time (written before the numbers of this round)

| id | parent | premise changed | what | expected by hand |
|---|---|---|---|---|
| B1 | A2 | deep law dropped | rotations that mix Phi with position (Born-Infeld type). A real symmetry of an action that ties V to the rest: F = -T sqrt(1 - f^2/l^2) or +T sqrt(1 + f^2/l^2) | with a level, V = -T: WRONG-SIGN |
| B2 | A1 | one extra constant gradient component q; the function has no constant of its own | rotation of (grad Phi, q): W(x) = What(sqrt(x^2 + q^2)), V = What(q), adopted law in What | the deep law is lost below x = q. q <= 0.1 is demanded in advance (law seen down to y = 0.01) |
| B3 | SHO20 N1 | the weight y^2/b need not be a pure power | L(y) = (y^2/b) m(y/s) L(b/y), m(u) = (u^2 + t)/(1 + t u^2). m(u) m(1/u) = 1 is all the exchange needs | V = t b. One free number, a scan |
| B4 | SHO19 C4 | same change on the total-pull side | W(x) = (x^2/b) m(x/s) W(b/x), m(u) = (u + a)/(1 + a u), V = a b | a level (1/a - a) s/2 is now allowed, against a pure weight |

B3 and B4 are relations between solutions, not symmetries of the action (A1). They measure how much freedom such a relation leaves.
Adopted law below s, no corner at s. A scan counts as one trial; no value picked from a scan is a candidate.

## Round 3: one extra condition to fix the free number of B3 or B4 (written after round 2's scans were seen, before these numbers)

Seen in round 2: B3 runs through every kappa from above 1000 to 0.03 and the pull keeps rising in all cases tried; in B4 the pull rises for a up to
about 0.7 and falls somewhere for a = 0.8 and above, and its level never exceeds about 0.87. From those scans C2 is already known to have no solution, and C1 to
land near t = 0.8, that is kappa of about 5 to 6. They are listed for completeness, not as blind tries.

| id | parent | premise added | expected |
|---|---|---|---|
| C1 | B3 | "one scale": the level equals a0, p_inf = 1 | MISS |
| C2 | B4 | the same | no solution |
| C3 | B3 | one more degree of smoothness at s (third derivative in ln y) | not known |
| C4 | B4 | the same in ln x | not known |
| C5 | N1 | SHO14's rule p(p(x)) = p(2x)/2 at all x, together with the exchange | contradiction: the rule gives x/(1+x), whose L - y^2 grows like ln y, the exchange wants sqrt y |
| C6 | N1 | SHO14's rule only below s | the law below s is fixed, kappa = N1's value if the weight is y^2/b; t stays free otherwise |
