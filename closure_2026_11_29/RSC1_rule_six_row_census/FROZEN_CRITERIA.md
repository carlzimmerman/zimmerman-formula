# RSC1 frozen criteria: the 45 scorecard rows under the adopted rule 6 (the law unscaled inside the third caustic)

Written 2026-11-29 after the owner's decision of the same day
(`closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md`) and committed alone before any script or number
of this lane. TEST lane, not blind. Light compute. It adopts nothing, relabels nothing and changes no scorecard word:
it says, row by row, whether the row's existing reading is a reading of the adopted form. Footings canonical / alt,
side by side, never pooled. Cold dark energy is a gravitating field component, never a particle. Kappa = 1/2 and 5.41
are FITTED. Nothing here says the data favour the framework.

## 0. What the lead had seen before freezing (disclosed)

XJ1's containment of SPARC (no galaxy beyond R_3), its statement on the RC100 discs, its Milky Way run (R_3 = 99 kpc at
log M_b 10.825; enclosed masses at 150, 200 and 273 kpc), its lensing gate and forest labels; XJ1R, CSD1, BJ1 and WLJ2;
the scorecard's rows and notes. Not seen: the radii of DSC1's discs against R_3, any Euclid lens against R_3, any
projected mass under the adopted layout, RB2's rows against R_3, the mass change at RFX1's radii.

## 1. The layout

XJ1's exact junction at the third caustic, by XJ1's own code: the prefix of
`closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lens3.py` up to its boundary marker, executed as
`xj1_mw.py` does, and `profile_E(footing, log M_b, z, "k3")`. R_3 is its settled radius. The law is `1 + min(Mph(x), X)`
in units of M_b. Nothing of that lane is edited.

## 2. Classes, one per row and footing

- **U, UNTOUCHED.** The row is about a constant or the linear cosmology, or every system in it is faster than v*(z) by
  the row's own lane (the reference layout at every radius under the old rule and the adopted one).
- **G, GRADED WITH THE ADOPTED LAYOUT.** A committed lane graded the exact junction at the third caustic on this row.
  The row's reading under the adopted form is that lane's word, quoted, with the file.
- **L, THE LAW CARRIES.** Every system is slower than v* and every tested radius r (three-dimensional) obeys
  r <= R_3(M_b, z). The adopted form equals the law on the row and the existing reading carries. Reported: the largest
  r / R_3.
- **L*, THE LAW CARRIES WITHIN THE LINE.** Some tested radius lies beyond R_3, or the row is a projected (lensing)
  mass, and the adopted layout's mass at every tested radius or aperture is within 0.02 dex of the law's. Reported: the
  largest absolute change in dex.
- **N, NOT GRADED FOR THE ADOPTED RULE.** The change is above 0.02 dex somewhere, or the row's lane graded another
  layout by the scorecard's own note, and no lane graded the third-caustic layout. The census says what a re-grade
  needs. It gives no word for the row.
- **NP, NO POWER ROW, NOT RE-READ.** The scorecard's word is NO POWER and the lane's files give no radius and mass per
  system that this script can read. Not re-read; said so.

A class is FRAGILE if a bracket of section 4 moves it between L or L* and N.

## 3. Inputs, row by row (frozen)

| rows | input |
|---|---|
| 1, 3, 4 | `xj1_contain.json`: number of SPARC galaxies beyond R_3 at mass-to-light 0.5, 0.3 and 0.8 |
| 2, 32, 33, 38 | Milky Way, log M_b = log10(6.681e10) (PLT1's), z 0, largest radius 20 kpc |
| 5 | XJ1 RESULT.md's statement on RC100 at 2.2 R_e (class G) |
| 6, 7, 14, 15, 16, 19, 20 | above v* by the row's lane (class U) |
| 8 | `dsc1.json`, main run: the discs with `above` false; `Rmax_kpc` against R_3(`logMb`, `z`) |
| 9, 10, 17, 18 | NP unless the lane's json gives radius and mass per system |
| 11 | XJ1's lensing gate at the third caustic (class G) |
| 12, 13 | the scorecard's own note (class N unless a lane graded the layout) |
| 21, 22 | XJ1, XJ1R, BJ1 (class G) |
| 23, 42, 43, 44, 45 | class U; row 44 (f) is noted as not a number of the adopted form |
| 24, 25 | WLJ2 at Ec3 (class G) |
| 26 | class L if AZ2's discs are RC100's at 2.2 R_e (XJ1's statement), else NP |
| 27, 28 | Milky Way, largest radius 80 kpc |
| 29 | Milky Way, largest radius 80 kpc (NMB1) |
| 30 | XJ1's `xj1_mw.out` (class G) |
| 31 | Milky Way, largest graded radius 82 kpc (DW1, MWM1); the extrapolated M200c is not a graded radius |
| 34 | Milky Way, radii 40 to 120 kpc (RFX1): mass change at 120 kpc |
| 35, 36, 37 | `rb2.json`: each object's own radius against its own R_3 where the file gives mass and radius; for hosted rows, the host's mass change at the satellite's distance where the file gives it; else the scorecard's note is quoted and the class is NP |
| 39, 40, 41 | `lnj1_per_lens.csv`: z_l, theta_E, log_Mstar_common as M_b; R_E = theta_E D_A (flat, H0 67.74, Omega_m 0.3089); projected mass inside R_E under the adopted layout against the law's, both integrated to the halo's turnaround radius. Row 40 and 41 use the lenses with theta_E >= 1.7 arcsec. If the per-lens run would exceed 30 CPU minutes: the 200 lenses with the largest R_E / R_3 on each footing plus 200 drawn with seed 1 |

Projected mass inside R of a spherical cold mass C(r): C(R) plus the integral from R to the turnaround radius of
[1 - sqrt(1 - R^2 / r^2)] dC(r). Baryons are a point mass.

## 4. Brackets

M_b lower and higher by 0.2 dex (0.3 dex for the Euclid lenses); for row 8 also `MBm` and `MBp` of DSC1 if they change
membership. The 0.02 dex line is not bracketed.

## 5. Known answers and the wrong twin

- KA1: R_3 of the Milky Way at z 0 is 99 kpc within 1 kpc and R_fold 186 kpc within 1 kpc, on both footings
  (`xj1_mw.out`).
- KA2: the adopted layout's mass over the law's at 150, 200 and 273 kpc reproduces the ratio of `xj1_mw.out`'s printed
  lines (10.7 / 10.4, 13.8 / 13.7, 17.5 / 18.6 canonical; 11.3 / 11.4, 14.3 / 15.1, 18.0 / 20.4 alt) within 0.01.
- KA3: the projector, on an isothermal sphere cut at R_t, reproduces
  M(<R) = (v^2 / G) [R arccos(R / R_t) + R_t - sqrt(R_t^2 - R^2)] within 1e-3 at R / R_t = 0.05, 0.2 and 0.5.
- Wrong twin (`--mutate`): the first caustic (R_fold) in place of the third. KA1 must fail.
- If a known answer fails, no class is printed.

## 6. What the lane says at the end

Counts of rows by class on each footing, the rows classed N with what each needs, and every FRAGILE flag. No row gets a
new word here. Whether the scorecard takes a note is the lead's working rule under the decision file; any relabel is
the owner's.

Kappa = 1/2 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not a derived closure.
