# NWT6R blind notes (written before any script, output or RESULT.md of the lane was opened)

Read so far: `../FROZEN_CRITERIA_NWT6.md` and the member as handed over. Code `blind_solver.py`, output `blind_solver.out`.
Disclosed: the task text gave the headline claim, the chi2 range and the Saturn failure. No other number of the lane was seen.

**Field equations.** With w = b - beta(|a|) a:
- vary phi: lap psi = 4 pi G rho (psi is the Newtonian potential);
- vary chi: div w = 0, so lap chi = div(beta grad psi);
- vary psi: lap phi = div{ a0 [ (Q'/2) ahat - beta w - beta' (a.w) ahat ] }.

**Isolated law.** For a round body beta a is a radial function, hence a gradient, so grad chi = beta grad psi and w = 0 for any
beta. Then grad phi = a0 (Q'/2) ahat, and Q'/2 = y nu(y), nu = 1/2 + sqrt(1/4 + 1/y), gives g^2/(a0+g) = g_N exactly.
A closed identity; no beta, C or cut enters.

**With a field.** w is minus the curl part of beta a, linear in C. The new source is linear in w times beta, so
Q2(C) = Q2(0) - K C^2 EXACTLY. In a weak perturbation of a uniform field n (c = cosine of k with n, L = dln beta/dln a):
G_eff(k)/G = nu (1 + L_nu c^2) + beta^2 L^2 c^2 (1 - c^2): never below the QUMOND value, and zero both along and across the field.
So the one-field relation between the along/across response and Q2 does not bind here. Q2 and the boost are different
functionals: Q2 weighs the region |a| of a few, the boost at wide separation only L(n)^2 beta(n)^2.

**Numbers** (canonical, a0 9.3603e-11, total field 1.778e-10, Newtonian field 1.2444 a0, one solar mass at rest).
Known answer: QUMOND with nu = 1/(1-exp(-sqrt y)) gives 2.4646e-26 (record 2.4645e-26), the field read as the total field.

| part | Q2, s^-2 |
|---|---|
| beta = 0 (QUMOND with the same law) | 2.375e-26 |
| beta part at C = 1.03 | -1.973e-26 |
| total | 4.02e-27 (0.77 of the line) |

Three grids agree to 0.06 per cent. Window in C at this field, from the C^2 identity: 0.999 to 1.248; C = 1.03 sits near its lower end.

One-body boost, sqrt of the sphere-averaged pull over Newton: 1.030, 1.143, 1.183, 1.184, 1.183, 1.183 at 2, 5, 7, 10, 15, 20 kau.
With beta = 0: 1.029, 1.132, 1.175, 1.180, 1.181, 1.181. The linear limit 1.3977 for G_eff matches the 30 kau value 1.3980.
So beta does not make the boost; QUMOND with this law already has it, and beta moves it by 0.012 at most. beta removes Q2.
This is for a light test body; two comparable masses are not covered by it, since the law is nonlinear.
