# FCG1 frozen criteria: the PROPOSED frame convention against SPARC group members, on the record's exact G10a grader

2026-12-05. Written and committed alone, before any script or number of this lane. **POST HOC, information only: this
lane changes no row word and no gate word, adopts nothing, and the frame convention stays PROPOSED.** kappa = 1/2 and
5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold
dark energy is a gravitating field component, never a particle.

Disclosure (what I have seen before freezing): HSG2's `REVIEW.md`, `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `hsg2.py` and the
SPARC section of `hsg2.out` (its member table and its cells); PD1's `pd1.py`, `pd1.out`, `FROZEN_CRITERIA.md`, the `RESULT.md`
G10a lines; QX8's loader (`qx8.py:37-75`); CFG393's README (satellites +0.032 +- 0.027 dex above field on the RAR); KFR1
`RESULT.md` (words), KFR2 `REVIEW.md` section 5; XF1 `RESULT.md` headline; RGD1 `RESULT.md`; FORM6 rule 6. I looked at the
column names and the first seven member rows of KT2017 tables 2 and 3 (to know which fields exist). No number of mine exists.

## 1. Known answer first: the exact G10a grader (stop rule)

- Source: `closure_2026_11_09/PD1_phantom_is_dust/pd1.py` (commit 6bd9621320), function `sparc()` with the z = 0 share table
  (`share_table`), QX8's loader and exact-field terms (`closure_2026_11_06/QX8_sparc_exact_field/parts/<footing>/NNN.npz`,
  interpolated onto UPS 0.30-1.20 as PD1 does). G10a = PD1 P2 SPARC (`pd1.out:10, :20`; TABLE.md row G10a).
- Copy: `pd1_lib.py` in this folder = `pd1.py` lines 1-184 verbatim (everything above its `RES = dict(...)` main block), only a
  header comment added. It is imported, never edited. Driver `fcg1_ka.py` builds the z = 0 share table per footing and runs
  `sparc(trunc=False)` (the law, the line's base) and `sparc(trunc=True)` (G10a), with PD1's status rule (all rms <= base +
  0.010, |mean| <= 0.05, massive (Vflat >= 250) rms <= base_massive + 0.010, |massive mean| <= 0.05).
- **KA-G:** G10a rms 0.0563 (canonical) / 0.0558 (alt) and lines 0.0660 / 0.0658 reproduced to 0.0005 dex, status PASS on both.
  If KA-G fails: STOP, report why, and grade nothing after it.
- **KA-0:** my moved-member grader (section 3) with an empty moving set reproduces KA-G's per-footing rms, mean and massive
  numbers to 1e-12.

## 2. Inputs and choices (every one named; "cell" = one combination)

- **Members:** `campaign_fresh_gravity/CFG393_group_catalogue_rar/cfg393_match_table.csv`, flag OK, catalogue KT2017,
  pgc != group_pgc1 (expected 45). Members missing from KT2017 table 3 or table 2 are counted and listed, not graded as moving.
- **Host position (axis HP):** HP1 = the group's brightest member (PGC1, table 3 position); HP2 = the group position of
  table 2 (`_RA.icrs`, `_DE.icrs`).
- **Distance (axis D):** D1 = projected, at the group distance (table 2 Dist; SPARC D if blank), as HSG2. D2 = 3-D lower bound:
  sqrt(d_proj^2 + max(0, |D_m - D_h| - 2 sigma)^2), with D_m, D_h the individual table-3 distances (D_h = the group distance for
  HP2) and sigma from their e_Dist; d_proj where either is blank. D3 = statistical deprojection, (4 / pi) d_proj.
- **Host baryons (axis M):** Ma = 0.6 x central's K light (table 3 logK); Mb = group luminosity mass / 6.41 (table 2 logMK);
  Mc = 0.6 x the group's total K light (table 2 logK). All LABELLED ASSUMPTIONS.
- **Speed (axis W):** W1 = sqrt(3) sigma_V (table 2); W2 = 50 km/s; W3 = 300 km/s; W4 = the host's law speed
  (G M_h a0)^(1/4); W5 = sqrt(3) |HRV_member - HRV_group| (tables 3, 2). A member with no defined speed in a cell does not move
  in that cell (counted).
- **Exact-field term on Newtonian points (axis T):** T1 (primary) = dropped (the term is log(g_exact / law) and belongs to the
  law); T2 = kept, as PD1 keeps it beyond R_trunc.
- **R_3:** RGK1's grid `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz` (variant c, z 0), log-interpolated
  in log M_b; outside the grid my own linear fit to it, labelled EXTRAPOLATED (HSG2's method). **KA-R:** MW R_3 at log M_b
  10.825 = 99.49 / 99.45 kpc to 0.5 %; host R_3 for V^4 / (G a0) at 200 km/s = 123.9 / 116.2 kpc to 1 %.
- **Slow host:** host law speed < v* = 668.5 / 807.9 km/s. A host at or above v* is a HOT HOST (section 4).
- **Member baryons:** M_b = 0.5 L[3.6] + 1.33 M_HI (SPARC table). Size = per point (radius of each rotation-curve point).
  R_A = 2 G M_b / w^2 in SI.
- Cells: 2 HP x 3 D x 3 M x 5 W x 2 T = 180 per reading per footing.

## 3. Readings of the convention and what each does to a member's points

A member is INSIDE iff d < R_3(host) and the host is slow. For an INSIDE member, per reading:

| reading | own region | points that lose the boost (graded Newtonian: g = g_N at the grid Upsilon) |
|---|---|---|
| K (KFR2's recommended text) | satellites NOT GRADED | none; the word is kept and marked "rests on a case the text leaves ungraded". Beside it (information): G10a's rms with the 45 members excluded |
| L-RGD (literal, RGD1's adopted state: every system has its own R_3 = R_3(M_b), no tidal test) | R_3(M_b) | none inside R_3(M_b); points beyond R_3(M_b) (if any) |
| L-A (HSG1 / HSG2 test A: own R_3 iff R_3(M_b) < r_J, r_J = d V_f / (sqrt 2 V_h), law halo) | all-or-nothing | if no own R_3: every point with R > R_A |
| L-B (test B, baryons only: r_J = d (G M_b / (2 V_h^2 d))^(1/3)) | all-or-nothing | as L-A |
| L-PA (my proposed test, section 6: a catalogued galaxy keeps a standing clock of its own inside r_own = min(R_3(M_b), r_J(A))) | r_own | points with R > max(R_A, r_own) |
| L-PB (as L-PA with r_J(B)) | r_own = min(R_3(M_b), r_J(B)) | points with R > max(R_A, r_own) |
| L-ACT (the action alone at linear order, KFR1 L2 / L4, XF1: no own standing clock beyond R_A for a body moving through a standing host clock) | none | every point with R > R_A |

V_f = SPARC Vflat (max Vobs if 0); V_h = the host's law speed from the cell's M_h. Refit on the moved grader: only what PD1
refits, the per-galaxy Upsilon on the 0.30-1.20 grid (argmin of the weighted mean square); nothing else. The line is PD1's
(law base + 0.010, unmoved). PD1's truncation stays on (as in G10a).

## 4. Hot hosts

If any member's host is HOT in a cell: H1 (KFR2's text as written) = untouched, NOT GRADED; H2 (the same text's falling-clock
sentence) = the member moves through a clock that falls with the local bulk flow, graded as L-ACT. Both printed; H1 is used in
the cell words. For rows 37 (Coma UDGs): H2 under each reading from the record's numbers (RB2 static, XF1 all-nine-moving);
a partial moving set is NOT COMPUTED (no record number).

## 5. Words and the RECOMMENDATION rule (fixed now)

- **Cell word** (G10a, per footing): PASSES iff PD1's four conditions hold on the moved grader; else FAILS.
- **Reading word per footing:** PASSES (every cell passes), FAILS (every cell fails), FRAGILE (some of each), with the axes
  that flip it named: an axis flips it if two cells that differ only on that axis have different words.
- **RECOMMENDATION rule (per reading, both footings together):** a reading under which G10a (a PASSING frozen row) fails on
  both footings in every cell is **NOT COMPATIBLE WITH G10a AS GRADED**; one that fails in some cells is **FRAGILE**; one that
  changes no word is **COMPATIBLE**. K is COMPATIBLE by construction and carries the "ungraded case" mark.
- **Never a rescue:** beside each reading I state what it does to rows that currently FAIL or are graded B FAILS HIGH (rows 35,
  36, 37 / Coma; HSG2's table, recomputed for L-PA, L-PB, L-ACT, L-RGD with HSG2's dwarf rules copied into `fcg1_dwarfs.py`:
  a dwarf INSIDE its host's R_3 moves iff r_1/2 > the reading's boundary (R_A for L-ACT; max(R_A, r_own) for L-PA / L-PB;
  R_3(M_b) for L-RGD), value = X1's Newton row, class statistic RB2's) and whether those rows' data sit closer to or further
  from the reading's prediction (sign and size of the class median against 0).

## 6. My proposed operational test (L-PA), frozen before numbers

"A body has a standing clock of its own iff it is catalogued as a separate galaxy (KT2017 / the Local Group lists the record
uses in RB2 and X1), taken as the record's proxy for a body whose own third caustic formed in the falling cosmic flow before it
entered its host. Its own region is r_own = min(R_3(M_b), r_J), with r_J the Jacobi radius with its own law halo (test A).
Stars, binaries and star clusters (formed inside their host's R_3) have none." It is a CHOICE (a rule, as rule 6 is), not a
solution of the action: KFR1 says the action at linear order streams the clock past a moving body beyond R_A. L-PB is the
same with the baryons-only r_J, printed to show the A / B bistability's reach.

## 7. The direct data test (needs no convention)

- Statistic per galaxy, on the exact G10a grader (law + PD1 truncation + T, Upsilon refit as PD1): s_i = the weighted (PD1's W)
  mean residual log g_obs - log g_pred at the best Upsilon, over the points with g_bar(Upsilon 0.50) < 10^-10.5 m/s^2. Galaxies
  with no such point are dropped (counted).
- Samples: members = the 45. Non-members = match-table rows with flag OK and pgc == group_pgc1 (either catalogue). Excluded:
  unmatched, ambiguous, T15 non-brightest.
- Matching (primary, acceleration): x_i = median log10 g_bar(Upsilon 0.50) over the galaxy's OK points; each member is
  compared with the mean s of its 10 nearest non-members in x. D = mean over members of (s_i - neighbour mean). Secondary:
  the same match in log SBdisk (SPARC table). Bootstrap: 2000 resamples of members and non-members (neighbours re-found), seed
  20261205; D's sd and 95 % interval.
- **Twins (the pair):** TW-D planted removal: the members' observed g at every point with R > R_A (W1 speed, M = Mb, HP1, D1;
  all points if sigma_V missing) is multiplied by g_N / g_law at the member's own best Upsilon (T dropped there), then the
  whole test is re-run (Upsilon refit). It must read D's 95 % interval below 0. TW-S label shuffle: 200 shuffles of the member
  label among members + non-members, 300 bootstrap draws each; it must give |mean D| <= 0.25 x the real bootstrap sd and an
  interval excluding 0 in <= 10 % of shuffles. If either twin fails, the test's word is NOT DECIDED (TWIN FAILED).
- **Power:** for each reading, the predicted D = D after planting that reading's removal on its mover set in the primary cell
  (HP1, D1, Mb, W1, T1), minus nothing else. **Word:** NO DIFFERENCE FOUND if the real 95 % interval contains 0; MEMBERS
  DIFFER (LOW / HIGH) otherwise. Per reading: DATA DISFAVOUR THE READING'S PREDICTION if the real interval excludes its
  predicted D; NOT SEPARATED otherwise.

## 8. Operational

One process at a time, `caffeinate -i nice -n 17`, `python3 -B`; memory_pressure checked before a heavy stage (>= 20 % free).
Scratch in `work/` (never committed). Files: `pd1_lib.py`, `fcg1_ka.py` -> `fcg1_ka.out`; `fcg1.py` -> `fcg1.out` / `fcg1.json`;
`fcg1_dwarfs.py` -> `fcg1_dwarfs.out`; `RESULT.md`. Departures in an append-only `DEPARTURES.md`, each committed alone before use.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
