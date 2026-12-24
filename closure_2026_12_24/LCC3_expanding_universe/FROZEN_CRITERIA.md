# LCC3 frozen criteria: does the expanding universe really follow from the relativistic action?

2026-12-24, on Carl's request to prove it next, after [LCC2](../LCC2_from_the_relativistic_action/RESULT.md). Committed alone with [LCC3_Statement.lean](LCC3_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

[RFM3](../../closure_2026_12_23/RFM3_relativistic_form_with_a_carried_state/FROZEN_CRITERIA.md)'s claim C4: in uniform space the push vanishes, the mean charge thins as 1/a^3, and the size obeys the equation of cold matter and Lambda. There it is computer algebra: the uniform fields are put into the action first and only four functions of time are varied. Here every field is varied at every place and time, all ten parts of the metric among them, and only then is uniform space put in. Can that be proved?

## 2. The targets, in words

N is the clock rate, a the size, H = a'/(a N), rho = rest mass over a^3.

| | statement |
|---|---|
| X1 | the action used here is LCC2's for fields at rest, plus the term kap mu that LCC2 left out |
| X2 | gravity by first slopes changes exactly as Hilbert's sqrt(-g) R, for every smooth metric and every change inside a bounded piece of space-time |
| X3 | from the definitions: theta = 3H and R = 6 (H'/N + 2 H^2) |
| X4 | **the expansion:** in uniform space the action is stationary under every change of every field if and only if y = 0, kap = 0, nu = (sum of m f)/a^3, mu = (sum of m)/a^3, (1 + 3 lam/2) H^2 = (8 pi G rho + Lambda)/3 and (1 + 3 lam/2) H'/N = -4 pi G rho |
| X5 | where the universe is not standing still the second equation follows from the first; and H^2/H0^2 = Om mu/mu0 + 1 - Om for any lam, so the threshold's clock reads mu and nothing else |
| X6 | such a universe exists from its start on, a = (8 pi G A/Lambda)^(1/3) sinh^(2/3)(...), and it is the only uniform one that grows |
| X7 | a bit of any state in uniform space: a^2 X'/sqrt(N^2 - a^2 X'^2) stays the same, so own motion dies away and even y and kap do not move it |

## 3. What counts

- **PROVED:** X1 to X7 as frozen, no `sorry`, only Lean's three standard axioms, everything (LCC1 and LCC2 too) compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean:** (F1) X4 with plain H^2, the lam term forgotten; (F2) X4 with the cold charge itself counted as weight beside the rest mass; (F3) X5's first part also where the universe stands still; (F4) X6 (b) without "that grows"; (F5) X7 with X' itself staying the same.

## 4. Done before this page was committed

[lcc3_known.py](lcc3_known.py) copies the definitions and holds the statements against known answers by computer algebra: 10 of 10 pass ([output](lcc3_known.out)); with a wrong number at the lam term and in the size, 3 of 10 fail ([output](lcc3_known_MUTATE.out)). In its first run one line failed from a sign that I had typed wrong in the check; no statement was changed for it. This shows the statements to be likely true. It proves nothing.

## 5. What no word here says

- Not that the theory is right, and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. The equations are the ordinary ones of cold matter and Lambda: this lane shows that the push, the clock and the calm charge leave them standing, not that anything new comes out.
- **Uniform space only,** with flat slices and no radiation. How small ripples grow (RFM3's C8), gravity waves (C5) and the absence of new waves (C6) stay computer algebra.
- **That the universe is uniform is assumed,** and with it that every field that points somewhere is zero.
- **The state f of each kind is a given constant,** and the rest mass M holds the energy that the charge carries. Changes of state (meetings) are outside the action.
- **Matter is dust with no random motion.** X7 says what happens to own motion; the weight of moving bits is not in X4.
- The clock's time is used as time, as in LCC2. That the action does not depend on coordinates is not proved here.
- The equations of cold matter and Lambda, their solution, theta = 3H and the curvature of uniform space are textbook. The factor 1 + 3 lam/2 is known from khronometric gravity.

Expected, written now: X1 0.95, X2 0.9, X3 0.95, X4 0.85, X5 0.95, X6 0.9, X7 0.9.

Termination line: LCC3; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
