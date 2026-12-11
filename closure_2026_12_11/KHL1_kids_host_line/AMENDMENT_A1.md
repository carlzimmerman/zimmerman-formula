# KHL1 amendment A1 (before any script or graded number): known answer KA5 corrected

2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Committed alone, after `FROZEN_CRITERIA.md` (commit 151693766d) and before any script
of this lane. It changes KA5 and corrects one paragraph of section 9. No gate, member, band, bracket, mutation or
word changes.

## Why

KA5 as frozen said the retained core has radius pi / mu and holds 1/pi of its mass inside half that radius. That is
true of an isolated n = 1 core only. QX10's solver (`solve_static`) puts the core in the law-on potential of its host,
which makes it more compact. The lead's scratch test of the solver, run after the criteria commit and before any lane
script (a 4.7e10 Msun point host, canonical footing, the three members' z 0.3 stiffness values):

| mu per Mpc | isolated (law off, host off): radius; M(half radius)/M | host and law on: radius; M(half radius)/M |
|---|---|---|
| 19.5 | 161.11 kpc (pi/mu 161.11); 0.3184 (1/pi 0.3183) | 70.94 kpc; 0.345 |
| 39 | 80.56 kpc (80.55); 0.3184 | 43.19 kpc; 0.349 |
| 130 | 24.17 kpc (24.17); 0.3183 | 17.10 kpc; 0.362 |

The retained mass equals the target to 1e-5 in every case. As frozen, KA5 would have failed on a wrong expectation of
the lead's and made the lane NOT EVALUABLE for no physical reason.

## KA5, replacing the frozen text

- KA5a isolated limit (the solver's own switches law off, host off), each member: core radius equals pi / mu to
  1e-3 relative, and the enclosed mass at half the radius equals 1/pi of the total to 1e-3.
- KA5b as used (host and law on), each member and each lens-mass point the grader uses: where the solver reports a
  closed profile, the retained mass equals f_cap x 5.562 M_b to 1e-3; where it reports an unclosed one, the point is
  printed with its retained mass and graded as it stands.

## Section 9, corrected and disclosed

The lead's arithmetic in section 9 (core radii 161 / 81 / 24 kpc; about 2.6 and 0.01 M_b inside 16 kpc) was for an
isolated core and is wrong for the cores as used. The scratch test above also printed, for that one host, the cold
mass inside 16 kpc: 0.21, 0.74 and 4.15 M_b for mu = 19.5, 39, 130. These are seen numbers: they bear on the rotation
row (QX10's G5 line is 0.3 M_b inside R_opt, on its own reference galaxy and SPARC set at the z 0 stiffness, which is
not this configuration). No KiDS statistic of any member has been computed or seen. Revised expectation, lead's: the
rotation row fails for the two stiffer members and is near its line for the softest; the cores end inside or near
the lower edge of the lensing inner window, so the KiDS shape may pass with a low mass factor. Expected word: the
second (KIDS DOES NOT BIND THE MEMBERS; THE ROTATION ROW DOES) or, if the softest member also passes G5, the first.
