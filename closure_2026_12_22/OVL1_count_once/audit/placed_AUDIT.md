# Audit: fourth version, galaxies in their places (lens part)

**Verdict: LOST CONFIRMED on canonical; LOST CONFIRMED BUT FRAGILE on alt.** Trial grade only: P6', P8, fine boxes and shear not graded. Footings never pooled; kappa = 1/2 FITTED. Own code: `audit_placed.py`, `.out`.

| item | audit | lane |
|---|---|---|
| formula, own derivation, 30 cases | same to 4e-4 of law(b) | - |
| share left, canonical, 1e10 Msun, e 0.005, 0.3 / 0.5 Mpc | 0.765 / 0.410 | solve 0.746 / 0.404, formula 0.785 / 0.424 |
| same, e 0.01, 0.3 Mpc | 0.243 | 0.232, formula 0.296 |
| 1e11, e 0.01, 0.7 / 1 Mpc | 0.476 / 0.147 | 0.470 / 0.140, formula 0.613 / 0.280 |
| web's median pull, canonical / alt | HMcode 0.0160 / 0.0132, linear 0.0130 / 0.0107 (random place) | 0.0136 / 0.0112 (isolated galaxies) |
| matter inside the ball taken out | median moves by at most 0.0001 a0 | not tested |
| uniform settled part doubled, formula | 1 / 3 of 6 pass | 1 / 1 undoubled |

Nothing is counted twice. Sign and size of the uniform part follow from the energy. The stack divides summed pull by summed pull, as shear does, so averaging the share is not unkind.

## Corrections

1. **"Upper estimate" needs a limit.** It holds in every case without a settled outside pull. With one (e 0.008, settled 2.1e-4, parallel) the formula falls 0.02 to 0.03 of the rule's extra pull below my solve at a few radii, and 0.38 at 0.4 Mpc round 1e11 on alt, where that extra is nearly zero. P4' never tests a settled outside pull.
2. **Alt is fragile; say so beside the word.** Two set-ups miss 30.58 by 0.6 and 1.0. By the formula alt becomes PARTLY (3 of 6) if the web's pull is 10 per cent weaker or BIAS is doubled. With the formula's share cut by 10 per cent, a rough allowance for its kindness, doubling gives 1 of 6 again but the weaker pull still 3. Canonical needs about 30 per cent weaker for PARTLY.
3. **BIAS does not act in one direction.** Tripled, alt returns to 1 of 6: a larger settled pull also swamps the galaxy's own. Section 13's "errs against the law" is too simple.
4. **Lean.** `web_closes` says what D31 claims: at one point, for total pulls, without the range term. `no_blind_law` proves only the algebra. That a blind energy must be of second derivatives or Galileon is prose; `blind_flux` covers only the first kind, and the Galileon flux rests on a sympy check with no file kept. Item 9 of the `OVL1.lean` header reads as if all were proved.

Not checked: halo finder, `keff`, the measured 1.3, G11a, the 40 Mpc solves, observed isolation.
