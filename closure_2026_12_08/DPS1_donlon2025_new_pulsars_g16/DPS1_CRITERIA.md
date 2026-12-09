# DPS1 frozen criteria: G16 on binary pulsars not among the 69 rows (Donlon et al. 2025's catalogue)

Written 2026-12-09 at about 01:52 UTC (clock read first) and committed alone, before any fetch, any script of this lane
and any number of it. kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay as
adopted. A halo is a comparison model only. **Information only; adopts nothing; changes no gate word.** G16's word
changes only by Carl's dated decision. PSR1's frozen grade is never re-run or changed; DPS1 is a new lane.

## 0. Opening and fetch scope

Opened on Carl's typed "go" (twice), 2026-12-09 about 01:49 UTC, in the coordinating chat, answering the ask "GO to
fetch Donlon's 53-pulsar catalogue for G16". The GO covers only: the arXiv abstract / HTML / PDF of arXiv:2501.03409
(to locate the catalogue and read the calibration method) and the catalogue files it points to. Nothing else is
fetched (no other paper, no ATNF, no Gaia). If the catalogue is not where the paper says, the lane stops and reports.
Fetched files live outside the repository in their own new empty directory; Python that reads them runs with
`python3 -I`. A fetch log (GO line verbatim, URLs, UTC times, sha256 per file, no home paths) is committed.

Unverified going in (from deep-research notes): that Donlon et al. 2025 took the catalogue from 27 to 53 pulsars with
an empirical magnetic-braking spin-down calibration, and that the catalogue is public on GitHub. RESULT says whether
each held.

## 1. Question

PRX1 section 7 (D16(i)): line-of-sight accelerations from binary-pulsar period-derivative timing for pulsars not among
the 69 rows. On those pulsars alone, blind, is each reading of form B's vertical bracket (RM-v, RM-phi, the exact
field) and the predicted halo excluded, per footing?

## 2. Data, exclusion and cuts (fixed before the file is seen)

- **Source.** The catalogue Donlon et al. 2025 point to. Per pulsar: the catalogue's own adopted line-of-sight
  acceleration and its error. If it prints more than one per pulsar and no adopted one: the orbital-period value if
  present, else the spin-period value. Each value's method (orbital / spin) is recorded.
- **Exclusion of used pulsars (the 69 rows: Moran+2024 29, Donlon+2024 26, Chakrabarti+2021 14; 29 distinct
  pulsars, listed in `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_open_lookup.csv`).** A row is
  dropped if (a) its name, normalised (strip "PSR", spaces, case; "J0737-3039A/B", "J0737-3039A" and "J0737-3039B"
  equal), equals any of the 29, either directly or through the aliases B1259-63 = J1302-6350, B1534+12 = J1537+1155,
  B1913+16 = J1915+1606; or (b) its position lies within 0.2 deg of any of the 29 positions (catches an alias not
  listed). Every dropped row is listed with the reason.
- **Quality cuts.** Dropped: pulsars in globular clusters; systems the catalogue, the paper, or any of the three
  compilations above flags as having period variations of their own or as excluded from its own fit (black widow,
  redback, mass transfer, tides, the paper's own outlier or exclusion flag); rows without an acceleration error or a
  distance; pulsars outside the field grid (R 1 to 16 kpc, |z| <= 5 kpc, as PSR1). No cut on the size of the error.
- **Geometry.** The catalogue's own distance (its acceleration carries its own proper-motion term at that distance)
  and its own position (l, b, or RA/Dec converted; if it prints neither, the direction from the J-name, as PSR1's
  departure 1 checked to 0.24 deg). Sun at R0 = 8.122 kpc, z_Sun = 0 (PSR1's frame); z_Sun 20.8 pc beside, information.
- **Units and sign.** Converted to m/s^2; positive when the pulsar accelerates away from the Sun, equal to
  [g(pulsar) - g(Sun)] . n. The paper's stated convention is read in its text (not its table) before the grade; a
  different convention is a departure, never a silent flip.

## 3. Circularity check (frozen here, answered from the paper's method text before unsealing)

Q: does the magnetic-braking spin-down calibration use (C1) a Galactic acceleration model (potential, rotation curve,
Oort constants), or (C2) the older pulsars' measured accelerations, to set the intrinsic spin-down it subtracts?

- **Neither:** the word is read on all new rows.
- **C2 only (data-calibrated):** the word is read on all new rows and flagged NOT INDEPENDENT OF THE 69 ROWS; the
  calibration-independent subset (new rows whose value does not use the calibration, e.g. orbital-period values) is
  graded beside.
- **C1 (model-calibrated):** the spin-derived values carry the calibrating model's field, which biases them toward
  that model. The word is read on the calibration-independent subset only; all new rows are graded beside as
  information with the coupling stated. If that subset is empty, the word is NOT EVALUABLE and G16 reads as the
  "no D16" row of PRX1 7(c).
The answer, the quoted method sentence (under 15 words) and its location are written in a pre-unsealing note.

## 4. Readings, per footing (built and hashed before any measured value is read)

All on PSR1's four halo-free census rows (low R_Lian_F_Lia, middle lower R_Lian_F_Val, middle upper R_APO_L_Lia,
high R_APO_L_Val), McMillan's `mcm` as information. The law: nu = 1/2 + sqrt(1/4 + 1/y), i.e. g^2 / (a0 + g) = g_N;
a0 = 9.3603e-11 (canonical) and 1.1312e-10 m/s^2 (alt).

- **EF, the exact field:** PSR1's committed L tables, unchanged (`psr1_eval.delta_a`).
- **RM-v:** RKZ2's construction (`rkz2.py` `rmv_mc`, `g_at`): M_c(<r) = r^2 g_law(|g_R,N(r, 0)|) / G - M_b(<r), field =
  N + G M_c(<r) / r^2 toward the centre.
- **RM-phi (first build on pulsars):** RKZ3's construction (`rkz3.py` `flux_mass`, `masses`): M_c(<r) = flux of the
  exact field through the sphere of radius r / (4 pi G) - the same flux of N, field = N + G M_c(<r) / r^2. PSR1's
  tables stop at |z| = 5.6 kpc, so N and L (both footings) are re-solved on the four rows with PSR1's solver
  (`psr1_field.py`, Grid 2.0, imported read-only) and extracted to |z| = 18 kpc as RKZ3's `extract`. The M_c(r) table
  (r = 0.5 to 17.5 kpc) and the extended tables are hashed and committed before the fetch's values are unsealed.
- **Predicted halo:** PSR1's H tables, four masses M200 = 0.85, 1.01, 1.17, 1.38 e12, no mass picked.
- Beside, information: N (Newton on baryons), Hfit.

## 5. Statistic, lines and words (kill-only, PRX1 7(b))

For a reading X, census row c (and halo mass m): chi2 = sum_i (a_i - Delta a_X,i)^2 / sigma_i^2 over the graded set,
N degrees of freedom (nothing fitted), p = P(chi2_N >= chi2). The printed errors are used as published (if the
catalogue gives a total error including a calibration term, the total).

- A reading is **EXCLUDED** on a footing iff p < 0.0027 on every census row (the halo: every row and every mass).
  Otherwise **NOT EXCLUDED** (the bracket is the union over rows, decision 2026-11-24b).
- **Bracket excluded** iff RM-v, RM-phi and EF are all EXCLUDED on that footing.
- **G16 word per footing, PRX1 7(c):** all three excluded and halo excluded -> FAILS, SHARED FAIL; all three excluded,
  halo not -> FAILS, FORM B ONLY; at least one survives and halo excluded -> NOT DECIDED, ONE SIDE NOT DECIDED; at least
  one survives, halo not -> NOT DECIDED, SHARED NOT DECIDED.
- **G16-H** (table as written): the word above. **G16-P** (PASSES only once an equation of the record fixes the round
  shape and that shape is graded blind on D16): no such equation is on the record, so under G16-P the word is the
  same table's word, and PASSES is unreachable here. Both are printed.
- **RM-v alone, information (blind):** CONSISTENT if p >= 0.05 on at least one row; EXCLUDED if p < 0.0027 on every
  row; else NEITHER. A blind CONSISTENT does not make G16 PASSES.
- Printed beside (no word): chi2 / N per reading and row; S between readings (PSR1's S); leave-one-out (a word that
  flips when one pulsar is left out is flagged FRAGILE); the set with pulsars more than 5 sigma from every model
  removed; the orbital-only and spin-only subsets; PSR1's "line" number (where the data sit between RM-v and EF, and
  between RM-v and the halo, error scaled by sqrt(chi2/dof)); z_Sun = 20.8 pc.

## 6. Blind handling (lessons of PSR1's notes 1 and 2)

- No shared browser tab; the fetch is by command line into a new empty directory.
- The paper's text is read only in its method, calibration, data-availability and convention passages, found by
  keyword; no table, figure caption with values, or results paragraph is printed. The paper's headline result on the
  Galaxy (if read in the abstract) is recorded as known.
- The catalogue's header (column names, units) is read. Then one `python3 -I` script writes (a) an OPEN file with
  names, positions, distances, distance errors, acceleration errors, method and flags, and (b) a SEALED file outside
  the repository with the measured accelerations, whose sha256 is printed. No masked or whole-row print of any column
  that holds a measured value. The sealed file is opened only after the predictions, the K controls and the
  circularity note are committed.
- Any slip is written in a dated blind note, committed before unsealing.

## 7. Controls

- **K0 (a)** this lane's evaluation reproduces PSR1's committed EF predictions (`psr1_predictions.csv`, L tables) on
  PSR1's own kept rows: max |difference| <= 1e-15 m/s^2. **K0 (b)** RKZ2's RM-v chi2 on Moran2024 (low row, canonical,
  all 27: 1011.4) reproduced to 0.1. **K0 (c)** the extended N and L tables equal PSR1's committed tables at R0, z = 0.2,
  0.5, 1.0 to 1e-3. **K0 (d)** this lane's RM-phi code on RKZ3's committed `mcm` tables reproduces RKZ3's K(1.1) on
  mcm (70.86 canonical / 72.17 alt) to 0.1 %. **K0 (e)** a pulsar at the Sun gives 0 for every reading.
- **K1 planted truth** (at the new positions with the real errors, seeded Gaussian noise, values never shown before
  grading): K1a mock from EF (middle upper row, each footing) must read EF NOT EXCLUDED on that footing; K1b mock from
  H_M117 (middle upper) must read the halo NOT EXCLUDED; K1c mock from RM-phi (middle upper, canonical) must read
  RM-phi NOT EXCLUDED; K1d mock from EF with its sign flipped must give EF a larger chi2 than K1a (S printed; EXCLUDED
  is expected only if S^2 exceeds the p = 0.0027 line by 3 sqrt(2N)).
- **MUTATE** (separate outputs): M-a every sigma divided by 100 (a unit slip): K1a must then read EF EXCLUDED (the
  control must fail); M-b line of sight reversed: reported, bites only if S is large enough.
- **Lean:** the words from the integer table (p x 1e6 against 2700, per reading x row x footing), `decide`; exit 0;
  a planted-false twin (one word inverted) exit 1.
If K0 or K1a-K1c fails, or M-a does not bite, the word is NOT READY and the numbers are diagnostics only.

## 8. Stated in advance (so it can be wrong)

Spin-derived accelerations carry errors much larger than the orbital ones, and the new rows are fainter, more distant
systems. Expected: S between the readings under 2 on the new set; no reading excluded on the vector line unless the
errors understate the scatter as in PSR1 (chi2 per pulsar ~3 there), in which case every reading and the halo could
be excluded together (SHARED FAIL) for a reason that is the errors, not the field. Expected G16: NOT DECIDED, SHARED
NOT DECIDED, both footings, under G16-H and G16-P. The facts in section 0 may not hold.

## 9. Not covered

Any data beyond the fetch scope. Any re-grade of the 69 rows. RKZ4's profile. No pooled word over footings.
