# SHO25 CANDIDATES, round 1. Written before any number of this lane

Information only. No kappa is computed in this lane (0 trials to add to 238). Footings never pooled. Pass lines are the gate texts, unchanged.

## Read first, and what it already gives

- MUT1 (2026-12-09) has 11 / 4 / 2 members: form B with a second branch keyed on size AND external field. They pass G1, G2, G6 and SPARC. Their
  key reads the body's mass and radius, not a field. So a SHAPE that passes G1, G2, G6 and G10a is on record. What is missing is a field that carries it.
- RGT2 / SFA1: the Gaussian filter at 6.978 kAU passes G1, G2, G3 on both footings, at the edge, and leaves Pal 4 unscreened.
- SFR1: that filter in the khronon lift is UNSTABLE (growth unbounded in k where the clock's charge is negative).
- RGT1: a tide key varied in an action adds a term (S') that breaks G1 and G2.
- SFA1 MUTATE: a one-sided (Yukawa or hedgehog) screen of about 0.09 pc breaks the planets by about 2000.
- FXG10: no key in mass, radius, depth, gas fraction or surface brightness separates the gas-rich ultra-diffuse galaxies (G10c) from SPARC at 3 r_h.

## Step 1, the geometry (fixed before running)

Sets: SCREENED = Solar System (0.387 to 9.58 AU, 1 Msun), Pal 4 (ALT1's box). ON = binaries (2 to 30 kAU, 0.5 to 2.5 Msun), 24 dwarfs (ALT1's
loader), every SPARC point with g_bar < a0 (stricter than ALT1's outermost points). Extra set, G10c: the 105 ultra-diffuse galaxies, SCREENED.
Variables: size, mass, density (= tide = orbital time = orbit count), internal field, potential, external field, total field, field ratio, speed
through the Galaxy's frame. Tests: straight boundary by linear programming; monotone boundary: for each of the four orientations look for a screened
point and an ON point on its screened side. An unknown external field of a galaxy is left free, so a separation counts only if it holds for every value.

Expectation: (size, external field), (size, total field) and (density, external field) separate; (mass, external field) does not;
adding the ultra-diffuse galaxies kills every pair of internal variables.

## Step 2, models of round 1

| id | pair | field that carries it | expectation |
|---|---|---|---|
| A | size, external field | SFA1's symmetric Gaussian filter whose length depends on the Newtonian field smoothed over about 1 kpc: l = 7 kAU in the strong Galactic field, tens of pc in weak field | G1, G2, G3, G6, SPARC pass; health is the question |
| B | tide, external field | TWA1's action C5 with T* depending on the smoothed field | fails G1 and G2 by the S' term, as RGT1 |
| C | size, external field | form B with its stiffness depending on the local clock field | fails the planets (one-sided screen) |
| D | size, speed through the Galaxy's frame | KMS1's relaxation | wrong orientation: Pal 4 is larger and slower than a binary |

Model A, action (static part), written before any number:

    L = rho (v^2/2 - Phi) - (1/8 pi G) [ 2 grad Phi . grad phi - |grad phi|^2 - a0^2 Q(|grad K phi|^2 / a0^2) ],   Q' = nu - 1
    K = exp( (1/2) d_i l^2(X) d_i ),   X = |grad C phi| / a0,   C = exp( (1/2) L_c^2 laplacian ),   L_c = 1 kpc
    l^2(X) = l_lo^2 + (l_hi^2 - l_lo^2) exp( -(X/X_c)^2 )

Fitted: l_lo = 6.978 kAU (the record's common length, not searched again here), l_hi, X_c. L_c is chosen. Form B has one length, so this is two more
fitted numbers.

What is computed: Q2 and the planets with an own solver, compared with the record; the binaries' boost against the record's table; the size of
the extra term from varying X; Pal 4 through P4R1's own likelihood in all its justified cells; SPARC through the change of each point; the
clock's negative charge.
