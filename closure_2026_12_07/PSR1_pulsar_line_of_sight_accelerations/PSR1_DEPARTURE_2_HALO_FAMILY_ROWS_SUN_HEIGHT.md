# PSR1 departure 2 (PRE-RESULT): the halo is four tables, the middle is two rows, Sun height, MUTATE, extra control

Date: 2026-12-07, about 21:20 UTC. Committed alone, after reading the field agent's README and control output
(`PSR1_FIELD_README.md`, `psr1_field.out`: fields at the Sun's radius only) and **before any prediction is evaluated
at a pulsar position and before the sealed file is opened.** The coordinator has seen how far apart the two models'
vertical and in-plane pulls are at the Sun's radius (they are in `psr1_field.out`), and nothing at a pulsar.

1. **H is a family of four masses, and no mass is picked.** LFL1's prediction does not fix one halo mass: it carries
   M200 = 0.85, 1.01, 1.17 and 1.38 e12, and G12 takes the best of the four against the rotation curve. The frozen text
   says "no fit to the rotation curve or to the pulsars", so the best-mass pick is not used. **The gate must hold for
   every one of the four masses on every halo-free row, and a word needs its inequality on every row and every mass.**
   The per-row best mass is printed beside, as information.
2. **The middle is two rows.** MWC1 has 16 halo-free rows; the median total stellar mass falls between two of them
   (R_Lian_F_Val 3.23e10 and R_APO_L_Lia 3.28e10). Both are taken. "Every halo-free census row" therefore means four
   rows: low, middle lower, middle upper, high. McMillan's census stays information.
3. **Sun height.** The census models are symmetric about the plane and state no Sun height, so the graded evaluation
   has the Sun in the plane (z_Sun = 0), as the criteria say ("as the census files state them"). The primary
   compilation places the Sun 20.8 pc above the plane; the grade is repeated with that height beside, as information.
4. **MUTATE.** The criteria's parenthetical "(pulsar and Sun swapped)" is wrong as written: swapping both the
   positions and the direction leaves the value unchanged. The mutant is the reversed line of sight only, which flips
   the sign of every prediction. It must fail K1 (a planted model must no longer be recovered).
5. **Hfit** is the record's own rotation-curve-fitted round halo for each census (CFG553's fit to the Ou et al. 2024
   curve, stored in MWC1's tab files), not McMillan 2017's published halo, which the record does not encode. It is
   information only, as frozen.
6. **K0 (d) for the law.** MWC1 stores no AQUAL field with the law's mu, so the frozen 1 % match of V_c(R_0) has no
   stored value to match for L (it is met for N, H and Hfit). **Replacement control K0 (f), fixed here, coordinator's
   own:** on the committed tables alone, (i) the flux of mu(|g_L| / a0) g_L through closed annular boxes equals the
   flux of the Newtonian g_N through the same boxes (the field equation, integrated) to 1 %, for boxes around the
   Sun's radius and for the whole grid; (ii) the circulation of g_L around closed loops in the (R, z) plane is under
   1 % of the summed |g . dl| (the field is a gradient). A failure of either voids the lane's L predictions.
7. **Tables.** The 40 tables (about 28 MB) are committed as built, with their sha256 manifest, before any evaluation.
   H and Hfit read MWC1's per-census tab files, which MWC1 rebuilds with `run_all.sh` and binds by a committed hash
   manifest; the field agent checked the hashes.

The stated expectation in the criteria (vertical pulls 10 to 20 % apart) was wrong for the comparison as frozen: on
the same halo-free baryons the law's vertical pull at the Sun's radius is 35 to 98 % above the predicted halo's at
0.2 kpc and 19 to 66 % above at 1 kpc, and its in-plane pull 14 to 30 % below. Neither model is matched to the
measured rotation speed on these rows. The gate, the words and the lines are unchanged.

Adopts nothing.
