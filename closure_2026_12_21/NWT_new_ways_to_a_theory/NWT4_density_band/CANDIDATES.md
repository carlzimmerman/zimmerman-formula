# NWT4 CANDIDATES. Written before any number of this lane

Criteria `../FROZEN_CRITERIA.md` (binding). Question: HSX3's undecided carrier C-b2 (cold dark energy as its own field, stiff only in
a band of density), with the switch paid by a small drop in vacuum energy. Information only. Adopts nothing, moves no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings (canonical 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled.

**Not blind.** Known: every number in HSX3's RESULT and hsx3.out, CKC1's cost table, XJ1's forest table, DCS1's control values. Estimates
made in the head before this file: the mean web needs a sound speed near 160 km/s if the band holds off a median SPARC well, and that
erases k = 10 per Mpc; latent heat of the same size does the same; the outer lensing row should fail from the double count. No script
of this lane exists yet.

## 1. Free energy

One conserved charge (density rho, rest energy dropped), two phases s = A, B, zero temperature:

    u(rho, s) = eps_s(rho),   mu = d eps / d rho,   P = rho mu - eps
    A (soft, dust):   eps_A = 0,  mu_A = 0,  P_A = 0 at every density

| id | stiff phase B | numbers fitted | edges |
|---|---|---|---|
| **V** (plain vacuum drop) | eps_B = K rho^2/2 - dV | 2: K, dV | upper edge follows: rho_2 = sqrt(2 dV/K). No lower edge exists: at rho = 0, B is still lower by dV |
| **L** (liquid, the wall limit of a true band) | rho = rho_w, incompressible, eps_B(rho_w) = -dV | 2: rho_w, dV | rho_w is put in by hand; both edges sit at rho_w. dV sets only how deep a well B can fill |
| Q (band with finite stiffness) | eps_B = (K/2)(rho - rho_*)^2 - dV | 3: over the budget | rho_1, rho_2 = rho_* -/+ sqrt(2 dV/K). Used for the lemmas only, not graded as a candidate |
| B0 (HSX3's own C-b2, no vacuum payment) | stiff in [rho_1, rho_2], eps_B >= 0 | 3 (two edges, step) | by hand. Over the budget; graded through a statement that does not depend on the edges |

Two readings of the energy released when dust turns into B, stated apart:
- **heat**: it stays in the cold field as random motion (no further field);
- **sink**: it leaves in a further field. That is one more ingredient; the reading is printed, and flagged as such.

Premises: (b) of HSX3 (the clock stands inside r_ta, geodesic on the web, so the law is off there); the law reads all mass including the
cold field (model A, as DCS1 / HSX3 grade it); the region's share is 5.41 M_b; dust in contact with B can convert.

## 2. What is computed, with lines fixed now

1. **Lemmas** (sympy, Lean): pressure balance and coexistence for V, L, Q. A phase paid by the vacuum has, at the pressure of dust,
   mu_B < 0 = mu_A. SPREADS if either (i) B's front pushes into dust of the web's density, or (ii) dust touching B always converts.
2. **Payment**: B fills a well of depth dPhi only while mu_B <= 0, so dV >= rho_w dPhi. Wells: HSX3's SPARC depths (R_last to r_ta).
3. **The lead's estimate**: switch cost at rule 6's edge from CKC1's formula c_in = h_in / 2 on XJ1R's R_3(M, z), as a fraction of the
   dark-energy density, its spread over mass at one epoch (log M_b 9.4 to 10.9), and its change over z = 0, 0.3, 1, 2, 2.2, 3, 4.4. Then a
   constant dV fixed at z = 0 and at z = 0.3: where the edge would sit at the forest's epochs in units of R_fold, read on XJ1's stored
   forest table (flux level; gate 4). Conflict = the smallest f over the forest's epochs lies where XJ1 reads FAILS. Fixed at z = 2.2
   instead: where the edge sits today.
4. **Own transfer**: cold amplitude over dust's at k = 1, 3, 10 per Mpc and z = 3, HSX3's grower; line 0.95 at k = 10. V: c_s^2 = K rho
   below rho_2 with the least K that empties half (and a quarter-depth variant) of SPARC. B0: a band of any width with enthalpy step equal
   to the well depth, at every wall density up to SPARC's tolerance and beyond (scan of z_w to 3000: at which z_w does it pass?). L with
   heat: velocity spread from the released energy, redshifting as 1/a. L with sink: dust.
5. **G14**: growth at z = 2 and k = 0.1, 0.2 per Mpc within 2 per cent of dust (SHO30's line), and the background change dV / rho_DE.
6. **G10a** (line 0.0660): cold held at rho_w plus the soft remnant. The smallest soft halo is derived: a soft clump converts if its
   binding v^2 is under |mu_B|; without payment it never converts.
7. **G11a** (HSX3's harness; line of this lane: chi2 not above form B's 199.11 / 195.83; own line 73.68 also printed) and **G13a** (|Z| <= 2
   in both h cells at f* 0.034), for two layouts of the share: **ball** (all of it at rho_w) and **core** (DCS1's NFW, capped so the mean
   density inside r never exceeds rho_w). rho_w grid fixed now, in rho_crit: 3, 10, 30, 100, 300, 665, 2000 (665 is SPARC's canonical
   tolerance, 506 for alt is inside the grid's span). For wells deeper than |mu_B| the centre goes back to dust: S1 is that end.
8. **Controls**: plain dust gives HSX3's S1 numbers in all three rows (0.1051 / 0.1199; 1831.8 / 2514.5; Z -19.898 / -22.366); K0 values too.

**Word**: CARRIER FOUND needs one of V, L to pass every row at one (number, number) pair without spreading. Otherwise FAILS AT with the
rows that fail at every setting. NOT EVALUABLE if a deciding row could not be graded.

**MUTATE**: the share is taken away (no cold field falls in). G11a must stop failing and the word must change; exit 1.

Tried so far: 4 forms, 2 heat readings, 2 layouts, 7 wall densities. Additions go to DEPARTURES.md and are counted.
