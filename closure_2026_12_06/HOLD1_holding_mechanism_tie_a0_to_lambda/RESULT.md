# HOLD1 RESULT: NONE: KAPPA STAYS FITTED

> kappa = 1/2 is FITTED and stays FITTED. 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark
> energy is a gravitating field component, never a particle. This lane adopts nothing and changes no gate word.

Owner, verbatim (2026-12-06): "keep pushing for a breakthrough to derive kappa to 1/2"; then "Spend the lane".

Order on record: INVENTORY.md (b96a8ca2f4); FROZEN_CRITERIA.md alone (a8c966c522); S checks (0dc0085b1e); H1
(d5a026d277); H2 (8d41f7bfc9); H3 (5c6f74edcd); H4 (ed427c6bdd); H5 (3752cf9d59); H6 (04aad178d2); this file with
FINAL_SYNTHESIS.md. Not blind: the expected words were sketched by hand before freezing (INVENTORY.md section 4). No
departures (no DEPARTURES.md). One kill category, BLIND, was added in the criteria before freezing.

| candidate | status |
|---|---|
| S1 step 1, "kappa needs c" | CHECK HOLDS: only a0/(c sqrt(G rho)) is O(1); L*, 1/mu_K need 3.1e8, 7.8e12 |
| S2 step 2, c meets a0 at the horizon | CHECK HOLDS: v = c in the law regime needs r >= c^2/a0 = 5.79 c/H (both footings) |
| H1 rule-level over-determination | KILLED: NEWTONIAN; TRADE (kappa = 224.2 / 185.5 v*/c) |
| H2 one-scale clock sector | CONDITIONAL on premise A; without it MENU (2.894, 3.545) and TRADE (shape number c3) |
| H3 held/free clock junction | KILLED: NEWTONIAN (junction only at A = 0, every a0); TRADE with an added stress |
| H4 localised-source normalisation | CONDITIONAL on premise A (adds nothing to it: 1/3, 2/3); without it MENU |
| H5 largest held system at speed c (own) | KILLED: MENU (2.894, 5.789); LEDGER DUPLICATE |
| H6 dust-stiffness holding (own) | KILLED: BLIND; TRADE (I4); FAILS the early-dust line |

Lightest re-runs (each under 1 s and about 60 MB resident, from `scripts/`): `python3 verify_s_steps.py`,
`python3 verify_h4_localised.py`, `python3 verify_h5_largest_held.py` (add `--mutate` for the twins).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
