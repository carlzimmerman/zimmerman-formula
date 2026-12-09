# ASG1 departures (append-only; each entry committed alone before it is used)

## D1 (written after the code and before any run of it; no number of this lane seen)

Points the criteria left open, fixed here as the code does them:

1. **Q carrier with X = none.** In form B's carrier the law's halo IS the clock's charge (FORM6 section 3; JCL1). With
   no cold share there is no charge, so the phantom fraction is f_c = 0 at the galaxy test points and the member stops
   at (i). (The criteria fixed f_c <= 0.12 for action-only and said nothing about X = none.)
2. **Steps in the health filter.** A step key is graded as the limit of a logistic in ln(key / scale) of width 0.01,
   with the same sign required at width 0.003. Jet media: M1 at n_H2 = 5e2-3e4 cm^-3 (9 log points, mu = 2.8 m_p) as
   sheet diag(h,0,0), filament diag(h/2,h/2,0), sphere h I/3, plus the sheet at h = T*; M2 the vacuum tidal Hessian of
   1.5 Msun at 15 kAU; M4 Plummer cores at 1e2 and 1e4 Msun pc^-3 (sphere); M3 the Sun's vacuum Hessian at the radius
   where 2GM/r^3 + T_host = T*. Ten fixed jet directions n. Growth if N T*^2 > 1e-9 anywhere.
3. **Ls in filter (i).** The Gaussian filter's kept phantom fraction at radius r is taken as 1 - exp(-r^2 / 2 l^2)
   (l = 6.978 kAU); at the test radii (>= 0.3 kpc) this is 1 to machine precision.
4. **N carrier kinetic health** is QUMOND well-posedness, d(nu_F y)/dy > 0 on y in [1e-6, 1e8], and F != flipped.
5. **Q carrier with F other than the law's**: no record grades its health; such members already stop at (i), so the
   code marks them unhealthy without computation (they never reach (ii)).
6. **exp F in the k-essence health code** uses the simple F's kinetic expression as a stand-in for the sign only; exp
   members stop at (i), so this never decides a member.
7. **D carrier GW number** uses the law's deep-MOND potential difference of a 1e11 Msun galaxy between 10 and 100 kpc,
   sqrt(G M a0) ln 10 / c^2, as phi_s, and |dv/c| = 2 phi_s (PA6's KA0c construction, which used 4.45e-7).
8. **Gate card for Ts members** (only if any passes (ii)): SGS1 / TSS1 template words G1, G2, G3 PASSES, G6 FAILS
   (CLOSURE_SHEET section 3(a); JGS1: tidal members never pass G6), G10a PASSES; G12 and G16 carried as for lengths
   <= 272.6 pc.

## D2 (written before any run; no number of this lane seen): the watchdog's disk line

On the answer of the session that opened this lane (2026-12-09: "take (a)... Set the disk pause to free disk at start
minus 5 GB"): the 157 GB line came from AFS1's six-worker setup and does not fit one process under 1 GB writing a few
MB. Free disk measured at start: **143 GB** (`df -g /`), so the disk pause line is **138 GB**. The memory pause (< 20 %
free) is unchanged, and a swap pause is added as asked: pause if swap used grows by more than 2 GB over its start value
(5,715 MB at the measurement). One process only; if heavy workers were ever needed, the lane stops and reports first.

## D3 (written AFTER the first full run's numbers were seen; disclosed)

The first full run (main, 2 min, all controls passed, word TIES on both footings, 10,320 / 9,728 tying members) read
G12 and G16 NOT GRADED for members at JGS1's longest length k76, because the code wrote the size bound as 272.6 pc
while k76 itself is 272.63 pc. The criteria's bound is JGS1's own longest length, so the code now uses k76's value.
This can only add k76 members to the groups they would otherwise join (it moved them from 9/5/1/2). Added at the same
time, labelled information and post hoc: the tie composition by axis, an optimistic ceiling per carrier (every NOT
GRADED read as PASSES), the rows passing together with G2, and the Pal 4 class-mass sensitivity x/÷3 that the criteria
asked to be printed. No filter, line or grader changed. The first run's log is kept as `run_main_first.log`.
