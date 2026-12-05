# FMC1 departures

All were found after the criteria were committed (origin f0fd88247b), during the build or the run. None changes a Part C
class word.

## D1 (MATERIAL to the frozen word): KA-pot's deep-MOND limit is not reached at 1e8 Msun

- **What failed.** The criteria compare the numerical potential integral with the deep-MOND closed form v_L^2 ln(r_ta /
  R_3) at 1e8 Msun, to 1e-3. The integral reads 1.00612 of that form.
- **Why.** At R_3, g_N / a0 is 1.2e-3 for that mass. The law's first correction to deep MOND is of relative order
  sqrt(g_N / a0), so the deep-MOND form is itself off by more than the tolerance. The check's design is at fault, not
  the code.
- **The arbiter.** The law has an exact closed form for a point mass:
      Int g dr = (k/2)(1/r1 - 1/r2) + (sqrt(k)/2)[F(r2) - F(r1)],
      F(r) = -sqrt(k + 4 a0 r^2)/r + 2 sqrt(a0) asinh(2 sqrt(a0) r / sqrt(k)),  k = G M_b.
  Differentiating F gives sqrt(k + 4 a0 r^2) / r^2, so the form is exact. The numerical integral equals it to
  1.00000000, the Newtonian limit to 1.000000, and the scipy quad second route to 1e-9 on three systems.
- **Frozen consequence.** A failed check gives NO VERDICT on both footings, and the run prints that. The words are read
  under D1 beside it. This follows the record's practice in TAE1 D1 and KSI1 D1.

## D2 (MINOR): five X-COP clusters have no stellar profile on disk

- A1644, A2255, A3158, A3266 and RXC1825 have gas profiles only. For them M_b is the gas mass at R500.
- The bracket "stars x 1.15 where missing" is reported beside it. The class word does not move: 12 of 12 retain in
  both readings.

## D3 (MINOR): SPARC's byte table is offset in this file

- The data rows of `SPARC_Lelli2016c.mrt` are 131 characters wide. The fixed byte positions of the header's table do
  not land on the fields.
- The columns are therefore read by whitespace: L[3.6] is field 7 and MHI is field 13. A data row was checked by eye
  (CamB: L 0.075, MHI 0.012).
- All 175 galaxies are read.

## D4 (POST HOC information): the barrier window

- After the class words were seen, the run computes the range of v_b in which all three classes would read CONSISTENT:
  - 881-1316 km/s on canonical (1.32-1.97 x v*(0));
  - 923-1377 km/s on alt (1.14-1.70 x v*(0)).
- It is information only, and it sets no word.

## D5 (MINOR): the X-COP sample

- `xcop_r500_ettori2019.json` lists 13 systems. HydraA has no profile folder on disk, so the sample is the 12 the
  criteria name. It is skipped silently in the code.
- The first runs flagged two values as lying beyond a profile's edge. Those flags came from D6's units error. After the
  fix, no value lies beyond an edge.

## D6 (found by the independent review; fixed before this result): the X-COP radius units

- The FITS column RADIUS is in units of R / R500 (TUNIT1 = 'R/R500'). The first runs interpolated MGAS and MSTAR at R500
  in Mpc, which is 1.05-1.43 R500.
- The final run reads them at R / R500 = 1. The clusters' escape speeds moved from 2,044-3,013 to 2,004-2,730 km/s
  (canonical). No class word moved.

## D7 (review, disclosed): the layout grid ends at log M_b = 13.0

- Every cluster (log M_b 13.65-14.18) and the heaviest groups take the grid's top node, so their layout is
  extrapolated.
- The run now counts these cases: 84 over every call, fragility and twins included.
- ln(xta / xset) is about 2.60 at both 12 and 13, so the escape speed scales as about 2.3 (G M_b a0)^(1/4). The class
  words cannot move.

## D8 (review, MINOR): W3 uses the z = 0 node

- RGK1 and ISO1 read the node at z = 0.3 (ISO1's ZI), and the criteria say "the same layout node as RGK1".
- The ratios are about 1e-8, five orders below the 1e-3 line, so the word is safe.

## D9 (review, MINOR): what the second route checks

- The scipy-quad route shares `radii()` and `g_law` with the main grid. It is independent only in the integrator.
- The law's exact closed form (D1) checks the integrand separately.

## D10 (review, MINOR): small notes

- T-down leaves 0.983 / 0.966 of galaxies retaining, not "every galaxy". The twin still bites.
- A4 prints 1 - S = 0.0 because of float underflow. The true value is about 1e-20.
- The script computes r_M with KRR1's constants. It differs from the npz's rM by 1.1e-4.
- Two additions not in the criteria: the fragility "clusters stars x 1.15 where missing" (D2), and the post hoc window
  (D4).
- The script's comments cite D2-D7. They were written before this file existed.
