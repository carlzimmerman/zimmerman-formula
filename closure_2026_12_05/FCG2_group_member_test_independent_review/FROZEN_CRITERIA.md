# FCG2 frozen criteria: an independent, hostile review of FCG1 (the SPARC group-member test of the PROPOSED frame convention)

2026-12-05. Written and committed alone, before any script or number of this lane. **POST HOC, information only: this
lane changes no row word and no gate word, adopts nothing, and the frame convention stays PROPOSED.** kappa = 1/2 and
5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold
dark energy is a gravitating field component, never a particle.

Under review: `closure_2026_12_05/FCG1_frame_convention_sparc_group_members/` (criteria 0516837f30, D1 1283182cd6, runs
0e0a5617f6, RESULT f3e987a278).

Disclosure (what I have read before freezing): FCG1's `RESULT.md`, `FROZEN_CRITERIA.md`, `DEPARTURES.md` (so every FCG1
number in its RESULT is known to me); PD1's `pd1.py` (all), `pd1.out` lines 1-30; QX8's `qx8.py:1-90` (loader); CFG393's
`README.md`, the match-table header and its flag counts (45 members, 108 brightest, 1 T15 non-brightest); the headers of
KT2017 tables 2 and 3 and of `sparc_table1_pos.tsv`; HSG2's `REVIEW.md` and `hsg2.py:30-225` (R_3 and dwarf code); KFR1
`RESULT.md`; KFR2 `REVIEW.md:1-200`; XF1 `RESULT.md`, `FROZEN_CRITERIA.md:61` and `xf1_cells.json` cell B3; AC15
`README.md:94-100`; X15 `README.md:24-34`. I have NOT opened `fcg1.py`, `fcg1_ka.py`, `fcg1_dwarfs.py`, `fcg1_diag.py`,
`pd1_lib.py` or any FCG1 output file; I open them only after my own numbers are committed, to locate a difference
(stated in REVIEW.md).

## 1. The claims under review (FCG1 `RESULT.md`, verbatim, numbered)

- **A** (`:16-17`, `:19-22`): "| canonical | 0.05627 (0.0563) | 0.06605 (0.0660) | +0.0005 | 0.03803 (0.04751) | PASS |"
  and "| alt | 0.05583 (0.0558) | 0.06583 (0.0658) | -0.0024 | 0.03265 (0.04260) | PASS |"; "KA-0: with no member moved,
  my per-galaxy grader equals PD1's `sparc()` to 1e-17."
- **B** (`:85-98`, `:110-112`): "There are 39 members and 104 non-members with such points." "| canonical | D = ... +0.0034
  +- 0.0182 dex | [-0.030, +0.041] | +0.0004 | NO DIFFERENCE FOUND |", "| alt | +0.0039 +- 0.0186 | [-0.029, +0.043] |
  +0.0012 | NO DIFFERENCE FOUND |"; twins TW-D and TW-S "Both PASS"; "The SPARC group members follow the law as the
  non-members do."
- **C** (`:100-112`): predicted D at the primary cell L-A -0.095 / -0.133, L-B -0.140 / -0.161, L-ACT -0.140 / -0.161
  ("the data disfavour the reading's prediction"), L-PB -0.018 / -0.019 NOT SEPARATED; "The predictions of L-A, L-B and
  L-ACT sit 5-9 bootstrap sd below the measured D."
- **D** (`:35-39`, `:62-64`): L-A, L-B, L-ACT "FRAGILE (126/180 fail)" on both footings, L-PB 16 / 32; "Every failing
  cell has NGC5985 moved ... and every failing cell trips the massive-tail line. The all-points rms line alone is exceeded
  in only 35 (L-A) and 48 (L-B, L-ACT) of 180 cells".
- **E** (`:149-150`, `:154-157`): clause (3) "**forced at linear order** (KFR1 L2, L4 ...); XF1's nonlinear runs sweep
  99.9 % of a hosted phantom"; clause (4) "**a choice** ... At linear order the action streams the clock past a moving body
  beyond R_A, so this clause holds a satellite's clock against the action"; "So the convention can follow the data only by
  adding a rule beyond what the action gives. Without that rule, the action, rule 6 and clause (3) predict G10a FRAGILE
  (126/180) and a member offset of -0.14 / -0.16 dex, which the data do not show."
- **F** (`:133-152`): the six-clause PROPOSED text and its table of "forced / a choice" labels and rows decided.

## 2. Shared known answers (first; stop rule)

- **KA-A (claim A).** I exec PD1's own `closure_2026_11_09/PD1_phantom_is_dust/pd1.py` lines 1-184 from its own path (not
  FCG1's copy), build `share_table(footing_bg(f), A0[f], 0.0)` and run `sparc(trunc=False)` and `sparc(trunc=True)` with
  PD1's status rule (`pd1.py:217`). Line: rms, line and massive rms equal to FCG1's printed five decimals within 0.00002,
  status PASS on both footings. If KA-A fails: claim A DOES NOT STAND, and every later word is printed against PD1's own
  numbers, not FCG1's.
- **KA-0 (my grader).** My own per-galaxy grader (own code: QX8's loader output, PD1's share table, the law, PD1's
  truncation and leftover, the QX8 exact-field term on the 0.30-1.20 grid, argmin over Upsilon) must equal PD1's `sparc()`
  pooled rms, mean and massive rms to 1e-10 with no member moved. If it fails I STOP and report.
- **KA-R.** MW R_3 at log M_b 10.825 from RGK1's grid (variant c, z 0; my interpolation, my linear fit outside the grid):
  99.49 / 99.45 kpc to 0.5 %; host V^4 / (G a0) at 200 km/s -> 123.9 / 116.2 kpc to 1 %.
- **KA-H (two of HSG2's dwarf class statistics, own code).** RB2's class statistic (bootstrap median, 4000 draws, seed 11,
  value + normal noise x sd) with X1's Newton row for movers: canonical MW ultra-faint under test A at MW R_3 99.49 kpc,
  w 50: +1.138 (14 / 31 move); under test B: +1.709 (18 / 31 move). Line 0.002 dex and the mover counts exact.

## 3. Routes, per claim, and what makes each word

Words: **STANDS**, **STANDS WITH LIMITS**, **DOES NOT STAND**. Per footing; a claim's word is the weaker of its two
footings' words.

### Claim A
STANDS iff KA-A passes. (Nothing more: claim A is a reproduction.)

### Claim B (direct data test): own matching, own error, attacks
- **Samples.** Members: `cfg393_match_table.csv` flag OK, catalogue KT2017, pgc != group_pgc1. Non-members: flag OK and
  pgc == group_pgc1 (either catalogue). Statistic s_i per galaxy: the PD1-weighted mean of log g_obs - log g_pred over the
  galaxy's OK points with g_bar(Upsilon 0.50) < 10^-10.5 m/s^2, at the galaxy's best Upsilon on the full-galaxy fit.
- **Primary (my route).** g_pred from my exact grader (KA-0). Matching: x_i = median log10 g_bar(Upsilon 0.50) over the
  galaxy's OK points; each member against the mean s of its k = 10 nearest non-members in x. D = mean over members.
  Error: galaxy-level bootstrap, 2000 resamples of members and of non-members separately (neighbours re-found), seed
  20261205; sd and 2.5-97.5 % interval.
- **Variants (each printed, both footings):**
  - V-grader: the law alone (no exact-field term, no truncation; my own code).
  - V-match: the same nearest-10 match in each of: log SBdisk; gas fraction 1.33 M_HI / M_b(Upsilon 0.5); log distance;
    inclination; quality flag Q (exact-Q match, then nearest x within Q); a joint standardized match in (x, log SBdisk,
    gas fraction, Q); and k = 5, k = 20.
  - V-reg: no matching: weighted least squares of s_i on (1, member, x, log SBdisk, gas fraction, Q) with galaxy-level
    bootstrap of the member coefficient.
  - V-pop (fixed Upsilon, the key attack): Upsilon fixed at the population value 0.50 (bulge 0.70) for every galaxy,
    members and non-members alike; no refit; s_i at that Upsilon; acceleration match. Also at 0.40 and 0.60.
  - V-pt: point-level bootstrap (resample points within each galaxy, galaxies fixed), to show what a point-level error
    would claim.
  - V-iso: non-members restricted to KT2017 / T15 groups of one (Nm == 1).
  - V-Q: members and non-members with Q <= 2 only.
- **Power of the sample.** Minimum detectable shift: the uniform offset on members' low-acceleration points that the
  primary detects at 95 % in >= 80 % of 200 planted draws (planted at -0.02 to -0.10 dex).
- **Words.** STANDS: primary 95 % interval contains 0 on both footings, and every variant interval contains 0, and the
  twins pass. STANDS WITH LIMITS: primary contains 0 on both footings but at least one variant excludes 0 (named), or
  the minimum detectable shift exceeds 0.05 dex (named). DOES NOT STAND: primary excludes 0 on either footing; or V-pop
  at 0.50 excludes 0 with D < 0 on both footings (the refit hides a deficit); or my primary D differs from FCG1's by more
  than one of my bootstrap sd.

### Claim C (power): every cell, not one
- My own cell machinery from the KT2017 tables (FCG1's axes as its criteria define them): host position HP1 (brightest
  member, table 3) / HP2 (table 2 group position); distance D1 projected at the group distance (table 2 Dist, SPARC D if
  blank) / D2 3-D lower bound sqrt(d_proj^2 + max(0, |D_m - D_h| - 2 sigma)^2), sigma the quadrature sum of the two
  table-3 fractional errors times the distances (d_proj where a distance is blank) / D3 (4 / pi) d_proj; host baryons Ma
  0.6 x central's K light / Mb group logMK / 6.41 / Mc 0.6 x group K light; speed W1 sqrt 3 sigma_V, W2 50, W3 300, W4
  (G M_h a0)^(1/4), W5 sqrt 3 |HRV_m - HRV_group|; T1 exact-field term dropped on moved points / T2 kept. 180 cells.
  INSIDE iff d < R_3(M_h) and V_h < v* (668.5 / 807.9 km/s). Readings L-A, L-B, L-PA, L-PB, L-ACT, L-RGD as FCG1's
  criteria section 3 define them; member M_b = 0.5 L[3.6] + 1.33 M_HI; R_A = 2 G M_b / w^2 per point.
- **Predicted D per cell:** plant the reading's removal on that cell's movers (g_obs at every moved point multiplied by
  g_N / g_pred at the member's best unmoved Upsilon, with T per the cell), re-run the primary test (Upsilon refit).
  Also under V-pop (Upsilon 0.50, no refit) for every cell.
- **Counts per reading and footing:** cells whose predicted D lies more than 2 and more than 3 of my bootstrap sd from
  my measured D; the same restricted to D2 (3-D lower bound) and to W2 (50 km/s); the movers-only D (movers against
  their matched non-members) per cell beside it.
- **Physically reasonable cells** (fixed now): speeds W1, W4, W5 (from the group's own data), all HP, D, M, T. The
  smallest |predicted D| among them per reading and footing, and whether it is separated at 2 sd.
- **Words.** STANDS: primary-cell predictions reproduced within 0.02 dex and each at >= 3 sd, and >= 90 % of each
  reading's 180 cells separated at 2 sd on both footings. STANDS WITH LIMITS: primary cell reproduced and >= 3 sd, but
  more than 10 % of cells not separated at 2 sd (named by axis). DOES NOT STAND: primary-cell prediction not reproduced
  within 0.02 dex, or under 3 sd, on either footing.

### Claim D (G10a cell counts, NGC5985)
- My moved grader (KA-0 code with moved points graded Newtonian g_N at the grid Upsilon, T per cell, PD1's leftover
  kept) and PD1's four conditions against PD1's unmoved line. Counts per reading per footing; per failing cell, which
  conditions trip and whether NGC5985 is moved.
- **NGC5985 left out:** every cell recounted with NGC5985 never moved (kept in the sample, unmoved).
- **NGC5985's placement:** its table-3 row (PGC, PGC1, HRV, Dist, e_Dist), its host's, the projected distance per HP,
  |Delta V_los| against the group's sigma_V, and the 3-D lower bound against R_3 per host-baryon choice. Reads HOLDS UP
  if inside R_3 under D2 for every M and |Delta V_los| <= 3 sigma_V; DOUBTFUL otherwise.
- **Words.** STANDS: counts within +-2 cells of 126 / 126 / 126 and 16 / 32 on both footings, every failing cell has
  NGC5985 moved, rms-line-alone counts within +-3 of 35 / 48, and NGC5985 HOLDS UP. STANDS WITH LIMITS: counts reproduce
  but NGC5985 is DOUBTFUL, or the word with NGC5985 left out differs from FRAGILE. DOES NOT STAND: counts outside the
  tolerance, or a failing cell without NGC5985 moved.

### Claim E (what the action gives a moving galaxy)
- Read KFR1 (L2, L4, Limits), KFR2 (S3, section 5), XF1 (Stage B bodies, regime, limits), AC15 `README.md:98-99`, X15
  `README.md:28-31`, and state path:line what each establishes about a moving point mass and about an extended,
  self-gravitating disc with its own cold component.
- Per mover (primary cell, L-ACT, both footings): M_b, w, R_A, R_last, R_disk, r_M = sqrt(G M_b / a0), the fraction of
  its moved points with r >= 10 R_A, gpar = R_A / (2 R_disk) (XF1's G M / (a V^2) with a = R_disk), and g_N / g_ext at
  R_last (g_ext the law field of the host at d). XF1's covered ranges from `xf1_cells.json`.
- (i) LINEAR: >= 80 % of all moved points (primary cell, L-ACT) at r >= 10 R_A. (ii) HEDGEHOG: a record run with the
  body's own phantom present at t = 0 whose gpar and g_N / g_ext reach the movers' medians. (ii') UNIFORM: the same with
  a uniform start only.
- **Words.** STANDS: (i) and (ii). STANDS WITH LIMITS: (i) or (ii') holds, but not (i) and (ii). DOES NOT STAND: neither
  (i) nor (ii'). Each word names the calculation that would settle the gap.

### Claim F (the six clauses)
- Per clause: the label FCG1 gives against the cited lane's own words (path:line). A label reads STANDS if the cited
  words say it; STANDS WITH LIMITS if they say it only for a narrower case; DOES NOT STAND if they do not say it.
- Rows: G10a under clause (4) (L-PA) from my cell counts; row 35 ultra-faint and row 37 MW classical under L-PA from my
  dwarf code (KA-H machinery; class statistics and mover counts); the other rows' numbers are cited, not re-derived
  (stated).

## 4. Twins (each must bite; a twin that does not bite makes the claim it guards read NOT DECIDED (TWIN FAILED))
- **TW-P planted removal:** the L-ACT removal of the primary cell planted on the members; my primary must give a 95 %
  interval below 0 on both footings. Beside it, a uniform -0.05 dex on members' low-acceleration points (reported).
- **TW-S label shuffle:** 200 shuffles of the member label among members + non-members, 300 bootstrap draws each; mean D
  over shuffles within 0.25 of my real sd of 0, and the share of shuffle intervals excluding 0 <= 12 %.
- **TW-W wrong membership:** 45 random non-members (seed 20261205) relabelled as members, each given the host geometry of
  a real member (a random permutation of the 45), the real members returned to the non-member pool. Must hold: its
  moved set contains no real member and NGC5985 is not moved; its primary-cell L-ACT G10a numbers differ from the real
  run's (all-points and massive rms not both within 0.001); its data-test D reads no difference. Information beside it:
  over 200 such draws, the share in which the L-ACT primary cell FAILS G10a, and the share in which a Vflat >= 250
  galaxy is moved.

## 5. Ten-member spot check of CFG393's match
Members sorted by SPARC name; positions 0, 5, 10, 15, 20, 25, 30, 35, 40 and NGC5985. For each: SPARC position against
the matched KT2017 table-3 position (separation <= 60 arcsec), the KT name against the SPARC name (alias judged by me),
table-3 PGC1 equal to the match table's group_pgc1, KT distance against SPARC D (within 3 combined sigma), and the
group's table-2 row present. Word per galaxy: SOUND or DOUBTFUL (reason).

## 6. 3-D placement of all members
Per member and host-baryon choice: projected d, D2 lower bound, R_3(host), |Delta V_los| / sigma_V. Counts: inside by
projection; inside under D2; |Delta V_los| > 3 sigma_V (possible interlopers).

## 7. Output and operation
`REVIEW.md`: per-claim words; a table of predicted D against measured D over all cells (summarised per reading, axis
and footing, full table in the json); "What the owner should know before deciding on the frame convention" (at most 10
plain sentences); corrected text for anything that does not stand; what I could not check. POST HOC, information only,
stated in its header. One or two processes, `caffeinate -i nice -n 17`, `python3 -B`; `memory_pressure | tail -1` before a
heavy stage (>= 20 % free). Scratch under `work/` (git-ignored). Departures go in an append-only `DEPARTURES.md`, each
committed alone before use.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
