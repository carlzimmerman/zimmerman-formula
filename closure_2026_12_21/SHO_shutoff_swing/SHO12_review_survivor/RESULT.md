# FAILS (equal fall of the Sun and the planets in the Galaxy's field)

M5f as written makes the Sun fall 8 to 10e-11 m/s^2 faster towards the Galaxy than its planets do. The perihelion limits are
exceeded by 4e4 to 1e5. This does not depend on c inside the window. The one reformulation that avoids it misses Cassini by
about 20 sigma. Information only. kappa = 1/2 stays FITTED.

## The failure, step by step

1. The scalar obeys div[(y/p) grad phi] = source, with p levelling off at a0 (premise: the Lagrangian of entry M5f).
2. At the Sun the Galaxy's scalar pull is p_e = 0.82 to 0.88 a0. It must be there: it is the extra pull that sets the Sun's orbit.
3. The total scalar force on the Sun is M_sun p_e. This is momentum conservation: a surface integral round the Sun. Near the
   Sun it fixes the angular part of the flux, C1 = 3 p_e (Lean: `flux_moment`). The solver gives 2.638 against 2.633.
4. Close to the Sun the scalar pull is stuck at 1 a0 pointing at the Sun. A level pull has no room for a second direction.
   The Galaxy's part drops to 0.44, 0.070 and 0.0045 a0 at 0.3, 0.1 and 0.04 r_M (canonical; r_M is about 7000 to 8000 AU).
5. A planet inside that region feels the local pull only. It is a good test body: the same surface integral round the planet
   gives m times the local pull (argued, not solved numerically).
6. So the Sun gets p_e and the planet does not. The vector removes only c y_e = 0.02 to 0.03 a0 of it.

| footing (c = 0.0195) | Sun minus planet | Earth, mas/century (limit 2.0) | Mars (0.34) | Saturn (1.45) |
|---|---|---|---|---|
| canonical | 7.9e-11 m/s^2 | 1.5e5 | 1.2e4 | 1.5e5 |
| alt | 9.2e-11 | 1.7e5 | 1.4e4 | 1.7e5 |

Limits: 2 sigma from INPOP10a, arXiv 1108.5546. The shift is 1.5 alpha |cos| sqrt(1-e^2)/(n a e). Perihelion directions are from
memory (unchecked). They change the size by a factor of a few, not by 1e4.

Test of the solver: for one field with x mu(x) = gN, mu = x/(1+x), the Galaxy's pull does reach the planets (1.54 of 1.58 a0), and the
quadrupole is 3.8e-26 s^-2, inside the published range for such laws.

**What could rescue it**
- *A quasi-linear action* (the pull computed from the Newtonian field, then made curl-free). Sun and planets then fall alike. The
  quadrupole becomes 3.9e-26 (canonical) to 4.2e-26 s^-2, against (1.6 +- 1.8)e-27 (arXiv 2602.17884): 21 to 22 sigma. The vector
  helps by only 1.4 to 2.2e-27. This is a different action from M5f.
- *A screen that removes both pulls around the Sun.* That is an added premise. Gravity is then Newtonian because of the
  screen, so the vector is no longer what makes the Solar System work.
- M5g has a level scalar too, so the same argument applies. It was not computed.

## Part A: health as a covariant theory

Simplest form tried: Einstein term + scalar + L_BI(F) + s (lam/4)(A.A)^2 + a fixed unit time direction U. Matter feels
g - 2 chi (g + 2 U U), with chi = phi - U.A.

| check | outcome | status |
|---|---|---|
| scalar, static source | no ghost, no gradient instability. Radial speed^2 is 2(1 + y^1.5) times the sideways one: 4 at 1 a0, 8e8 at Saturn. Faster than light if the sideways speed is near c | derived |
| scalar, cosmology | the law is given only for spatial gradients; its time-like side is not defined | NOT EVALUABLE |
| vector, Born-Infeld term | healthy | derived (both coefficients positive) |
| vector on a uniform background v | masses^2 3 lam v^2 (time) and lam v^2 (space); no ghost; long wave speed^2 = 1/3 | derived |
| sign of the quartic term | **no sign is good twice**: the sign that is healthy here has energy unbounded below for spatial A; the other has a ghost | derived, Lean `no_good_sign` |
| constraint | solution lost where A_space^2 = 3 A_time^2 (`constraint_singular`); the same fault as in arXiv 2204.10868. Not reached near slow matter | derived; "not reached" is an estimate |
| current | T^{mu nu} U_nu plus a stress term: conserved only for dust at rest in a static field. The quartic term tolerates the rest, with a long-wave part growing as (k/m)^2 | derived form; effect not computed |
| light bending = dynamics | holds with the metric above, but needs U. With T^{mu nu} U_nu alone light sees half | derived |
| tensor speed | gravitational waves miss chi: 58 to 215 days of delay in the Milky Way alone, against 1.7 s (GW170817). Fails for this form. Rescue: a TeVeS-type tensor term with speed c (arXiv 1905.09465); not written for M5f | derived for this form |

## Part B: data

| test | size in the model | bound and source | outcome |
|---|---|---|---|
| Sun against planets | 8 to 10e-11 m/s^2 | perihelia, arXiv 1108.5546 | **FAILS**, 4e4 to 1e5 |
| Cassini quadrupole, quasi-linear variant | 3.9 to 4.2e-26 s^-2 | (1.6 +- 1.8)e-27, arXiv 2602.17884 | fails, 21 to 22 sigma |
| left-over radial pull | 4e-9 a0 at Saturn, -4e-13 at Earth | perihelia | passes |
| equal level-off of the two pulls | must hold to 1.1e-4 (Mars) | arXiv 1108.5546 | tuning put in by hand |
| expansion rate | G(expansion) = G(lab) (1 - 1.83 V) in radiation; no factor 1 - c | 0.99 +0.06 -0.05 (2 sigma), arXiv 1910.10730 | V(0.8 MeV) < 0.033 |
| same quartic term in galaxies | keeping the static law at 1e11 Msun needs V(0.8 MeV) = 216 | as above | **conflict, 6.6e3** |
| CMB + BAO + BBN | expansion G unchanged in the model | G = 6.75 +- 0.12, arXiv 2407.15553 | no bound on c |
| pull at 1 to 50 a0 | total is always above Newton: +77 % to +0.6 % | - | no weaker G to see |
| SPARC, 149 galaxies | up to +0.055 dex from x/(1+x), +0.060 from the usual relation; 0.039 and 0.031 after rescaling a0 | chi^2 worse than x/(1+x) by 40 +- 49, 82 +- 49, 93 +- 49 (canonical, alt, 1.2e-10) | accepted; not preferred |

**The bound on c.** None in this model. The lab sees the bare G because the vector has levelled off there. The expansion also
sees the bare G, because a uniform vector has no gradient. The factor 1 - c acts only on lumps smaller than the vector's range.
If one did read G(cosmos)/G(lab) = 1 - c, the CMB value would give c < 0.018 (95 %, one-sided): c = 0.0195 is 1.7 sigma low and
0.0386 is 2.8 sigma low. That is a naive reading, not a prediction.

**The nucleosynthesis conflict has a way out.** Let the quartic term cut the vector off around masses above 6e5 Msun. The Sun
keeps its vector pull (range about 57 pc here), and galaxies change by at most 1.8 % (c = 0.0195). Then the stated law is no
longer the law in galaxies, and V still reaches 1 near 10 MeV, beyond the weak-field metric.

**1 to 50 a0.** Removing the vector changes the pull by at most 1.8 % (c = 0.0195) or 3.4 % (0.0386). Bulges and compact galaxies
have mass-to-light errors of 6 to 14 % (SHO4). Wide binaries at 1000 to 7000 AU would first show the +77 % to +0.6 % excess.
No system was found that isolates c.

## Comparison with SHO10

- **Agree:** Delta = 2(1/c - 1) is free; the left-over radial pull is safe; the quartic energy is unbounded below; the vector is healthy
  on a time-like background; the equal level-off is put in by hand.
- **Disagree, equal fall:** SHO10 passes it because all bodies couple alike. Equal coupling is not enough: a body with its own strong field
  shuts out the Galaxy's scalar pull for whatever orbits it.
- **Disagree, cosmology:** SHO10 passes a 10 Mpc range because the vector's energy is small. The matter metric also shifts by V, and V(0.8 MeV) is
  far above 1 there, even with baryons as the only source (numbers in `sho12.out`, B1).
- SHO10 listed the metric coupling, light bending and the quadrupole as not done. They are done here in part.
- NO-SELECTION for kappa is untouched. What changes is that its one healthy example is not viable near the Sun.

## Limits

Step 5 is an argument. The Sun is a point and the Galaxy's field is uniform. Growth of structure, the scalar's own cosmology and
strong fields were not done. Lean covers the algebra only, not the premises.

## Files

`sho12.py`, `sho12.out` (all pass, exit 0), `sho12_MUTATE.out` (quartic sign flipped: 2 checks fail, exit 1). `SHO12.lean`, `compile.txt` (5
theorems, exit 0, standard axioms); `SHO12_MUTATE.lean`, `compile_MUTATE.txt` (all 5 twins fail, exit 1). `DEPARTURES.md`.
