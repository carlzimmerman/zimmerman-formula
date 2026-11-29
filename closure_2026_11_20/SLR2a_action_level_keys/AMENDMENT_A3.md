# SLR2a AMENDMENT A3 (POST HOC: written after the amended K5 run had been read)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.

**What was seen first.** Under A2, FERMI and F3C pass W1 and H12 on reading J0 at mu_B1b, both footings, for
log10 xi near -2.3 to +0.6. By hand, the pass rests on the stiffness: at mu_B1b, m = mu Lstar = 193, so the edge
crossing at R = 1/xi is coercive. FROZEN_CRITERIA section 1 uses the raw quadratic stiffness gamma_L (PIK2's value) and
says the adopted Pi^6 blend is not evaluated.

**Change (a reported bracket; the frozen label is not replaced).** Re-run the K5 screen with the adopted stiffness
(OWNER_DECISION_2026-11-07_ADOPT_PI6_BLEND; AC21 iter_6 `form.json`, read, not edited): F = gamma b^2 f(Pi/b),
b = rho_DE c^2, so Pi/b = u xi Omega_d / Omega_Lambda. In CP02's coefficients the stiffness enters as F'' in D and as
F' in c and n_eff (QX17D: Pi_+ -> F'(Pi)), so m^2 -> m^2 f''(q) and gamma Pi -> gamma Pi f'(q) / q, q = Pi/b.
f'' = A q^4 below q = 1/2 (A = 734183424/8922115), the C4 layer polynomials of form.json on [1/2, 1], 1 above 1.
Everything else is as amended by A2. Output: `slr2a_k5_BLEND.out` / `.json`.

**How it is reported.** The frozen label stays the label of the frozen screen (raw quadratic stiffness). RESULT.md
states the blend reading beside it in the same line, and says plainly which one the adopted action is.
