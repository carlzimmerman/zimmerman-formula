# SFR1 addendum A2 frozen criteria: can the clock's charge term carry the filter too? (information only)

2026-12-08. Committed alone, before any A2 script or number. Not blind: written after SFR1's RESULT (origin babb31f6f7).
kappa = 1/2, 5.41 and ell FITTED. Adopts nothing. Changes no gate word. Footings never pooled.

## Question

SFR1 found the khronon's pencil (V, F H0 F), V[xi] = ∫ rho~ |grad xi|^2, unbounded where rho~ < 0. Is there an action
whose pencil is (F V F, F H0 F) (equivalently, bounded ratio V/H at high k, rate sqrt(|rho~|/w) as unfiltered C5) while
its static limit stays SFA1's Phi = phi_N + F m F phi_N?

## Derivation (script `sfr1_a2.py`, sympy)

- **Class.** C5's quadratic structure with a leaf filter allowed at each of the three places it can stand covariantly:
  on the acceleration (F_A acting on the leaf vector A), on chi in the mixing term (F_C), and in W (F_W); mu_K any.
  The tilt term comes from Q = (-g^{ab} d_a tau d_b tau)^{-1/2}, so the charge Pi multiplies (xi-dot - |grad xi|^2/2)
  with one coefficient. A leaf filter cannot act on tau itself (D tau = 0 on tau's own leaves, so F tau = tau).
- **Step 1.** Frozen-Fourier toy, general (F_A, F_C, F_W): the static ratio Phi/phi_N, the charge Pi on the static
  solution, the kinetic coefficient of xi-dot.
- **Step 2.** Impose SFA1's static law for all m (sympy, coefficient matching). Read off the kinetic coefficient and Pi
  under that constraint.
- **Words:**
  - **CHARGE FILTER EXISTS, BOUNDED**: some member of the class keeps SFA1's law and has kinetic/k^2 bounded below
    as F -> 0 (then item 2 below is computed);
  - **CHARGE FILTER CHANGES THE LAW**: every member with a bounded ratio changes the static law, and every member that
    keeps SFA1's law has kinetic k^2 w F^2 with Pi = the filtered phantom density;
  - **NO SUCH ACTION**: no member of the class has a bounded ratio at all;
  - **NOT EVALUABLE**: a control fails.
- The word is stated for this class only. Non-covariant constructions (a filter on a fixed background, a second
  foliation) are outside it and are named, not graded.

## Numbers (in every case; information)

The bounded (unfiltered-type) growth time 1/sqrt(|rho~|/w) at the EFE band minimum from SFR1's D3 shell (GA, Sun),
at 6.978 kAU on both footings and at 6.732 (canonical) / 7.105 (alt): from `sfr1_departures_A1*.json`, w = nu_e - 1 at
the Sun's field. Compared with the age (10 Gyr) and the Keplerian period of 1 Msun at the band's radius and at 50 and
100 kAU (Oort cloud).

## Item 3 (pointer only, no grade)

Whether unfiltered C5's own bounded band rate (about 1 Myr) bears on C5 / form B's relativistic rows: stated in words.

## Controls

- **KI:** F_A = F_C = F_W = 1 gives GMA1's kinetic k^2 w and the unfiltered law.
- **KR:** F_W = F, F_A = F_C = 1 gives SFR1's D2 (k^2 w F^2) and SFA1's law.
- **MUTATE:** drop the static-law constraint; a bounded member must then be found (F_A != 1), so the word must change.
- **Lean:** `SFR1_A2.lean` certifies the coefficient-matching step on integer instances, exit 0; mutant exit 1.

## By-hand expectation

CHARGE FILTER CHANGES THE LAW: the law forces F_A = 1 and F_W/F_C = F, a field redefinition of SFR1's case, so the
kinetic form stays k^2 w F^2 and Pi stays the filtered phantom density. The bounded rate would be about 1 Myr, shorter
than the orbital periods in the band (about 5 Myr at 30 kAU) and far shorter than the age.
