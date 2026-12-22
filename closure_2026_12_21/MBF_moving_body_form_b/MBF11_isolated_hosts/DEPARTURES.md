# MBF11 (part B, open lane) departures

From the addendum's Part B (`../FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md`, frozen at 5db076a1ab) and this lane's
`CANDIDATES.md` (a6a07ce809). Each item says what was done instead and why. No frozen line was changed.

1. **A known-answer control failed as frozen, and was checked against the set it came from.** CANDIDATES froze the KT2017
   proxy control as "137 galaxies, 45 members, U_kt range -13.23 to -10.46 (EFT1 inventory)". The counts 137 and 45
   pass. The range does not: over all 137 it is -13.234 to -10.264. EFT1's inventory prints the range over the 86
   galaxies that have both Chae's field and the proxy (`eft1_inventory.py`, the array `Uk` is taken over `both`). Over
   those 86 it is -13.23 to -10.46, and the script checks that. The proxy itself is EFT1's, imported read-only and
   unchanged; only the control's wording was wrong.

2. **Rows the words bear on.** The addendum names "G1 and the other SPARC rows, G12, G13a, G10". On the card of
   21 December 2026, G1 is Cassini and G10 is G10c (gas-rich ultra-diffuse galaxies); no card row is named after
   SPARC. RESULT lists the rows by what they test: the record's SPARC work (the law's calibration, the a0 scale and
   kappa), G12, G13a, G10c, and, as information, PLT1's outer-mass rows. Placing them on the card is Carl's.

3. **Milky Way tracer sets given by their radii.** The DR4 halo run OCR1 / OCR1B enters as its two ends, 20 and 80 kpc;
   the published DR4 points and slope rows of G12 as 20 and 27.5 kpc (as CANDIDATES). A set is exposed when its
   outermost radius is beyond the edge and drains within the time; members are also counted. On the graded reading
   the 68 satellites of the Local Volume Database are not exposed as a set (Eridanus II at 371.6 kpc drains in
   10.11 Gyr, just over 10), while 33 of their members are. Both are printed.

4. **Lane word with n = 0.** On reading (ii) no SPARC galaxy is exposed, but two Milky Way tracer sets are (PLT1's
   halo-star and satellite rows, 100 to 273 kpc). The frozen rule then gives ISOLATED-EXPOSED (0). It is written so,
   with the sets named.

5. **B-3: the driver gained a momentum diagnostic, after the main runs were seen.** The main runs kept the charge,
   against the scaling, so the result was checked as hard as a fail. `mbf11_run.py` (MBF5's driver, copied) now also
   writes each fluid's inertial z-momentum (P_charge) and the baryons' (P_baryons = V). Nothing else changed; the
   audit runs (`*_audit.json`) repeat the canonical and alt Milky-Way-like main runs and give f identical to the
   last digit at every output and graded radius.

6. **B-3: the audit found the uniform cosmic charge's momentum off, and it was traced.** The box holds 12,600 to
   16,700 M_b of uniform charge (rho_unif). Its momentum is 0.00187 to 0.00190 of M_uniform V at every output, so it
   is a fixed lag of the uniform stream on the grid, proportional to the frame speed, not a force; uniform, it does not
   gravitate. The audit is therefore read on the unit of baryons and the galaxy's own charge (U1 T3).

7. **B-3: information runs added after the main runs were seen.** The Milky-Way-like body released at reading (i)'s
   field (0.11930 a0 canonical, 0.10804 a0 alt) and at the median reading (i) field of the 109 Chae galaxies
   (7.808e-12 and 8.553e-12 m/s^2); then, after those, two fields between (0.025 and 0.045 a0, canonical). They show
   where the calibration's outcome changes. They are information and change no word.

8. **B-3: runs at reading (i)'s field stopped early.** At x_e = 0.119 and 0.108 the hold solve failed at 18.4 and
   17.9 t_M (about 1 Gyr), with charge piling up on the rigid core (0.05 a), as in MBF5 (its DEPARTURES 20 and 22).
   f at 2 and 3 r_X had fallen to 0.66 to 0.76. They are reported as NOT SETTLED. No other core was tried.

9. **B-3: the checks ran in a second queue.** The resolution run (lo) and the Milky Way's mutation run were started in
   a second queue while the no-back-reaction run ("fixed") was still going; the first queue runs them again after it.
   The two copies are identical at every output (largest difference in f and V: 0); the files kept are the second.

10. **The dwarf.** B-2's illustration treats the 4e8 Msun dwarf as a point mass (as frozen); B-3's dwarf is a Plummer
    sphere with r_h = 1.0 kpc (the stated choice). Its graded radii (r_X 6.78 kpc canonical) are outside most of its
    mass, so the two agree on the edge to 1 per cent (6.84 kpc for the point mass).

11. **Lean.** The exposure chain is certified for the census total mass (an upper bound on M(<R)), which is the
    conservative direction for "exposed" (`exposed_of_total`). The DR4 bins' "inside the edge" needs M(<27 kpc) >
    0.0942 M_tot; the census gives 0.971 (`mbf11_counts.out`, a known-answer line). The mutant's `unit_slow` was first
    written with a rewrite that failed on form, not on substance; it was rewritten so that it fails on the arithmetic
    (linarith finds no contradiction), and compiled again.

12. **The no-back-reaction run hit its wall cap.** "fixed" (stars forced to fall at g) needs small steps once the body
    is fast (6.27 million steps); it reached 91.8 of its planned 328 t_M in the 90-minute cap. That already covers the
    bound's t_f at r_X (85.8 t_M) and the first f < 0.5 at every graded radius from 0.5 r_X out, which is what the check
    needs. It was not restarted.

13. **Not run.** Perpendicular geometry (the runs are axisymmetric, the field along the axis); tides; circular orbits
    about the distant structure; mu_K not 0; the single-stream reading; P9. Hernquist bodies (Plummer only). The
    fixed, lo and box checks on the alt footing and on the dwarf.
