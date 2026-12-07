# FTG2 RESULT: which footing sits nearer the data across the record, at kappa = 1/2 (FTG1 re-tallied, 2026-12-07)

**Frozen word: NO WORD.** The tally reads LEVEL under the rule (Delta chi2 +0.11, blocks 3 canonical / 2 alt), but the
frozen mutant misses its pass mark, so section 3 gives NO WORD.

- **Criteria:** `FROZEN_CRITERIA.md`, committed alone first (local 622e3a0b2a, origin 5d1cefa5f5).
- **Departure D1:** K1's target (pre-result, committed alone: local 225da9ef7c, origin 7a340f4266).
- **Note N1:** script edits after the first run; no number changed (`DEPARTURES.md`).
- **Script:** `ftg2.py` -> `ftg2.out` / `ftg2.json`; mutant `ftg2.py --mutate` -> `ftg2_MUTATE.out` / `.json`.
- **Lean:** `FTG2.lean` exit 0; `FTG2_MUTATE.lean` exit 1.
- **Compute:** seconds. Reruns are byte-identical.

**POST HOC and NOT BLIND.** Every input is another lane's committed result, and the lead read the MWC1 rows, the tilt
sds, RCR1's z values and MWS1's per-census direct-a0 lines before freezing.

Information only:
- it adopts nothing and changes no registered label, gate word or scorecard word;
- FTG1's word (LEVEL) stands as FTG1's;
- any footing choice is the owner's dated decision.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED.

## The tally

| tally | value |
|---|---|
| independent blocks | 5: A SPARC-type discs (CFG493 + exact-field tilt), B Milky Way halo-free census, C Gaia DR4 wide binaries, D KiDS G11a, F RC100 at z 0.6-2.5 |
| (i) sign tally | canonical nearer in 3, alt nearer in 2 (a footing needs 3 **and** \|Delta chi2\| >= 9) |
| (ii) Delta chi2 = chi2_can - chi2_alt (failing rows rescaled) | **+0.11** (unscaled, information: -4.71) |
| word under the rule | LEVEL (\|Delta chi2\| far below 9) |
| controls | K1 reproduces FTG1 (-1.68189) exactly; K2 all 12 MWC1 rows; K3 literals (47 sources); K4 SI a0 |
| twins | pass: the wrong word appears 0 of 20 at each planted footing. Power, from the 2,000-seed information runs, is 34 % (alt planted) and 41 % (canonical planted) |
| mutant | **misses**: Delta chi2 +0.112 -> +0.386, the same sign, and LEVEL -> LEVEL |
| **frozen word** | **NO WORD** |

**Why the mutant misses.** Block C's datum is itself footing-dependent: gamma-hat is reduced on each footing. So
swapping only the prediction columns does not negate C (-1.42 -> +1.92). With the total at +0.11, that asymmetry of
about 0.5 decides the mutant's sign. FTG1's identical mutant passed because its total, -1.68, was larger than the
asymmetry; FTG2's K1 reproduces FTG1's mutant exactly (+2.179). Read plainly: the record sits so close to zero that the
frozen mutant cannot tell a sign. Every reading below sits far inside the |Delta chi2| >= 9 line.

## Per row (negative Delta chi2 = canonical nearer)

| block | row | datum +- error | canonical pred | alt pred | z can | z alt | Delta chi2 | source @ commit |
|---|---|---|---|---|---|---|---|---|
| A | A1 CFG493 combined a0 | log a0 -10.1073 +- 0.0985 | -10.0286 | -9.9465 | -0.80 | -1.63 | -2.03 | `campaign_fresh_gravity/CFG493_kappa_combined/cfg493_kappa_combined.out` @ 01e24734d4 |
| A | A2 exact-field G10b tilt (QX11), AQUAL, thin discs | t +0.170 +- 0.127 / +0.090 +- 0.097 | 0 | 0 | +1.34 | +0.93 | **+0.93** | `closure_2026_11_06/QX11_fg1_tilt_exact/qx11.out` @ 1883bb4d2e |
| B | MWC1 halo-free census rows, G12 / LFL1 on the DR4 curve (39 bins); median of 12 | chi2_F per row | per row | per row | - | - | **+2.73** (12 of 12 rows alt nearer) | `closure_2026_12_07/MWC1_milky_way_census_bracket/run/mwc1_grade.out`, `run/out/*/rows.json` @ c9d39377da |
| C | REL-WB 250 pc gamma-hat vs the bare law | 1.1375 +- 0.0629 / 1.1575 +- 0.0572 | 1.1614 | 1.1917 | -0.38 | -0.60 | -0.21 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md` @ f1e9d9db8d |
| C | DR4CS1 shell gamma-hat vs H2 | 1.0525 +- 0.0365 / 1.0450 +- 0.0405 | 1.1762 | 1.2255 | -3.39 | -4.45 | -8.34 | `closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/out/S8/cs1_score.out` @ 759cafe085; `cs1_predictions.json` @ e0b9fe7309 |
| D | G11a at P9 (FBR1 audit, variant c, CENTRAL) | B21 ESD, 48 points | chi2 319.0 | 316.9 | - | - | +2.10 | `closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.out` @ 2d652a497c |
| F | RCR1 G1, RC100 V(R_e), halo-free baryons, flat a0 | D_abs -0.0597 +- 0.0532 / -0.0677 +- 0.0521 | 0 | 0 | -1.12 | -1.30 | -0.42 | `closure_2026_12_07/RCR1_rc100_raw_refit/rcr1.json`, `score.out` @ d6469fb59e |

Blocks as tallied:

| block | raw | best footing's p | used | nearer |
|---|---|---|---|---|
| A (A1 + A2, rho 0, dof 2) | -1.10 | 0.30 | -1.10 | canonical |
| B (median of 12 rows, each rescaled at 39 dof if p < 0.01) | +3.42 (median raw) | per row | **+2.73** | alt |
| C (as FTG1) | -8.71 | 0.0022 | -1.42 (rescaled) | canonical |
| D (as FTG1) | +2.10 | 3e-41 | +0.32 (rescaled) | alt |
| F | -0.42 | 0.26 | -0.42 | canonical |

**Block B's 12 rows** (Delta chi2 used):
- Lian, McKee and Flynn local columns, each in Lian's shape (L) or a flat inner disc (F), with Lian's or Valenti's
  bulge.
- L rows: +3.8 to +6.3. F rows, which every footing fails badly, rescaled: +0.49 to +1.66.
- Every row is alt nearer.
- The two disputed APO rows are not included, as frozen.
- On McMillan's halo-fitted census, FTG1's J3 read +1.45 and the G12 vector alone read +0.70.

## Sensitivities (information; every one reads LEVEL under the rule)

| | Delta chi2 | blocks can / alt |
|---|---|---|
| S1 B = FTG1's DR4MJ1 J3 (McMillan census) | -1.17 | 3 / 2 |
| S2 tilt as its own block (6 blocks) | +0.11 | 3 / 3 |
| S3 tilt left out (strict R-var) | -0.82 | 3 / 2 |
| S4 A2 = SPD1 H2 / SPD1 H1 P / QMD1 / THK1 P3 | -0.30 / -0.62 / +0.35 / +1.23 | 3/2, 3/2, 3/2, 2/3 |
| S5 F with alt on the Hubble-tied branch (p = 1) | -3.78 | 3 / 2 |
| S6 B = lowest / highest / knife-edge single row | -2.14 / +3.70 / +1.19 | 3 / 2 |
| S7 block C with rho = 0 | +0.06 | 3 / 2 |

The full range over every sensitivity is -3.8 to +3.7. None comes within 5 of the +-9 line.

Information rows (never tallied):

| row | Delta chi2 |
|---|---|
| G11c KiDS isolated A against 1 (pre-P9) | +0.36 |
| G10d QX18 ellipticals (with the IMF error) | +0.28 |
| A0ZB3 MUSE-DARK flat level, bootstrap only (NON-DIAGNOSTIC) | -2.61 |
| MWR1 reading B | +1.52 |

## (iii) The direct measurements of a0, updated

FTG1's recipe is CFG493 + KDR4, combined by inverse variance in log a0 on each footing's scan. MWS1 ran it on three
halo-free censuses.

| Milky Way census under KDR4 | combined a0 (canonical scan) | z vs 9.36e-11 | z vs 1.13e-10 | kappa_can | kappa_alt | nearer |
|---|---|---|---|---|---|---|
| McMillan 2017 (halo-fitted; FTG1) | **9.64e-11** +- 0.059 dex | +0.21 | -1.17 | **0.515 +- 0.070** | 0.428 +- 0.058 | canonical |
| N1 Lian+2025 total, 2.61e10 | 1.30e-10 +- 0.066 dex | +2.17 | +0.92 | 0.694 +- 0.105 | 0.576 +- 0.087 | alt |
| N2 star-count components, 5.27e10 | 9.81e-11 +- 0.058 dex | +0.34 | -1.06 | 0.524 +- 0.070 | 0.435 +- 0.058 | canonical |
| N3 local anchor, 3.85e10 | **1.127e-10** +- 0.061 dex | +1.32 | -0.03 | 0.602 +- 0.085 | **0.499 +- 0.070** | alt |

Information:
- MWR1 reading B (same DR4 curve): 1.17e-10, -1.25 / -0.21 sigma.
- A0ZB3 flat branch: a0 about 6.5e-11, NON-DIAGNOSTIC (systematic 0.7-0.9 dex).
- No new independent direct a0 has landed since 12-03. The change is the Milky Way census under KDR4.

N3's mass is the one nearest MWC1's passing halo-free censuses (3.8-4.0e10). It puts the combined a0 at 1.13e-10, the
alt value, with kappa_alt 0.499.

## The statement "the level of a0 says canonical, the thin-disc field shape says alt"

**NOT SUPPORTED as a record-wide statement.** The tally shows something narrower:
- **The shape part holds, weakly.** The exact-field tilt is alt nearer (Delta chi2 +0.93). Its bootstrap sd is
  0.10-0.13 against a footing difference of 0.08, so no tilt reading is resolved.
- **The level part holds only on McMillan's halo-fitted census.** There the direct a0 is 9.64e-11, kappa_can 0.515. On
  the halo-free censuses canonical is nearer in only 1 of 3 (N2). N1 and N3 sit nearer alt, and N3 sits on alt
  exactly.
- **On the Milky Way G12 vector itself, every halo-free census row is alt nearer** (12 / 12), while on McMillan's census
  the footings were level (+0.70).
- **What does still read canonical:**
  - CFG493's gas-rich discs (-2.03), which is the record's only non-Milky-Way direct a0;
  - the wide-binary shell (block C), whose lean comes from data below both bare-law predictions;
  - RC100 (F, -0.42).

So the honest one-liner is this: "the gas-rich galaxies' a0 level leans canonical, the halo-free Milky Way leans alt,
the thin-disc tilt leans alt, and none of it comes within a factor of 2.4 of the line that would let the record name a
footing."

## Forecast (unchanged from FTG1)

- To put the further footing 3 sigma from a datum sitting on the nearer one, a0 must be known to 0.0274 dex (6.5 %).
- The direct subset is at 0.058-0.066 dex today.
- The Milky Way census alone moves the combined a0 across the whole footing separation, from 9.6e-11 to 1.3e-10.
- What limits it is no longer CFG493's floor alone; it is the Milky Way stellar census (MWS1, MWC1).

## Left out (with the rule; full list in the criteria, section 7)

- **G10a:** no datum with an error.
- **CQ2X1 Cassini:** form B is screened, so its prediction is the same on both footings. The unscreened law fails both.
- **A0ZB3 / A0ZB4 MUSE-DARK:** NON-DIAGNOSTIC / UNDECIDED, with the systematic outside the CI.
- **G11c:** pre-P9, on D's lenses.
- **HFG1:** D's lenses.
- **G10d (QX18 / EIM1):** NFW+stars masses; EIM2 open; IMF 7x the footing difference.
- **SDC1:** NOT DECIDED (UPSILON).
- **RCZ1:** the same RC100 table.
- **HRC1:** NOT EVALUABLE.
- **MWR1 / MWK1 / MWS1 / MWS2:** the same DR4 curve, given as information.
- **KESC1:** a forecast.
- **The DR4 wide-binary lanes since 12-03:** NO WORD.
- **EFT1 / EFT2 / FCG1 / MVG1 / HSG1 / GFC2:** no per-footing datum, or UNDECIDED.

## For the owner

- **On this inventory, the data do not favour either footing.**
  - The frozen word is NO WORD, because the mutant cannot read a sign at a total of +0.11.
  - The rule word on the tally would be LEVEL, as in FTG1.
  - Every sensitivity also reads LEVEL.
- **The 12-07 lanes moved the Milky Way, not the answer.**
  - On halo-free stellar censuses the Milky Way leans alt, both in G12 and in the direct a0.
  - The canonical lean of the direct a0 is a property of McMillan's halo-fitted mass.
- **The Milky Way stellar census is now the largest single lever.** Across the halo-free range, 2.6e10 to 5.3e10, the
  combined direct a0 moves by 0.12 dex. That is more than the 0.082 dex separation between the footings.
- **No footing is recommended by this lane.**

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. Any footing
choice is the owner's dated decision.
