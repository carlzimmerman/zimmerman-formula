# LSM1 DEPARTURES (written after the runs; criteria origin c525467d5e, pushed as f43239a0ad)

- **D1 (dwarf host fields, M2 diagnostic).** The criteria named KSD1's six MW satellites but not their host fields.
  Chosen after freezing: distances D = 147 / 86 / 76 / 106 / 254 / 117 kpc (Fornax, Sculptor, Draco, Carina, Leo I,
  Crater II; standard literature values) and a deep-law point-mass host g_e = sqrt(G M_MW,b a0)/D with
  M_MW,b = 6.0e10 Msun. Masses and r_1/2 are KSD1 / KMS1's table. The diagnostic is not a gate and no word depends on
  it. A 2x change in M_MW,b moves each L* limit by 2^(1/4) (19 %), because x0 enters as sqrt.
- **D2 (run-1 root-finder bug, M2).** In run 1 (`lsm1_derive_run1.out`) the self-consistent radius r = lambda(x(r))
  returned the grid floor, 1e-6 pc, for the along-field branch. That branch has two crossings: an inner one at
  r_in = sqrt(2) r_M^2 / L*, deep in the Newtonian field, and the outer one, which is the screen. The bisection took
  the inner one. Fixed: the outer root is taken. The across values and every other number in run 1 are unchanged. No
  graded row used this function.
- **D3 (grader beside reads).** In run 1 (`lsm1_grade_run1.*`) members stopped by MUT1's stage (i) printed no gate
  reads. Run 2 adds, for those members only, the record graders' individual reads, marked "beside (not a card)":
  `sun_grade`, `g2_grade(full=False)`, `pal4`, `r99`. Tallies and stage words are identical in both runs.
- **D4 (Lean tie lemma).** The first build of `LSM1.lean` exited 1. `tie_coefficient_gap` was stated with the SPARC
  line (mu_K <= 7.08 /Mpc) and the bound c_mu <= 0.0002, which is false: 7.08 x 270.5 / 1e6 = 1.9e-3. It is restated
  with the record's tightest galaxy line, KiDS host-free mu_K <= 1.00 /Mpc (the line `lsm1_derive.py` used), and
  bound 0.00028. The second build exited 0. The failing log was overwritten; this entry is its record.
- **D5 (LMAX).** MUT1's grader reads LMAX = 272.6 pc. The criteria quote HFX1's 270.5 pc window top. No word depends
  on the 0.8 % difference.
- **D6 (M3 member, SPARC classes).** In `M3env_jeans`, MUT1's SPARC classes keep L = 25 pc, as if their environment
  matched the solar neighbourhood. This favours the member. The criteria gave SPARC only the rho_min line
  (7.2e-4 Msun/pc^3). The member's G12 / G16 loss comes from Pal 4's environment alone.
- **D7 (M3 dwarfs).** "Own mean baryon density inside r_1/2" is read as (M_b / 2) / (4/3 pi r_1/2^3).
