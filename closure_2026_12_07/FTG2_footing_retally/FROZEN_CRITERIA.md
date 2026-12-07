# FTG2 FROZEN CRITERIA: which footing sits nearer the data across the record, at kappa = 1/2 (FTG1 re-tallied)

2026-12-07. Committed alone, before `ftg2.py` exists and before any FTG2 tally, z value or word is computed.

**POST HOC and NOT BLIND.** Every input is a committed result of another lane, and its numbers were printed before
this file was written. While building the record check (section 8) the lead read, among others:
- the per-footing tilt values and bootstrap sds of QX11, SPD1, QMD1 and THK1;
- MWC1's per-row G12 chi2 for form B on both footings, from `run/out/<tag>/rows.json` (every halo-free row has the alt
  footing's chi2 lower, except R_APO_F_Val);
- RCR1's per-footing z for G1;
- MWS1's per-census FTG1 (iii) lines (the direct a0 on censuses N1, N2, N3).

The choice to put MWC1's halo-free rows in place of FTG1's block B (section 2, B) was made after those rows were read.
Its effect is printed both ways (S1, section 5). Information only. This lane:
- adopts nothing;
- changes no registered label, gate word or scorecard word, and does not change FTG1's word (LEVEL), which stands as
  FTG1's;
- leaves any footing choice to the owner's dated decision; FTG2's word is a recommendation at most.

kappa = 1/2 and 5.41 FITTED on both footings. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. The yardstick is
the framework's own predicted numbers and data; no fitted dark-matter reference is the yardstick.

## 0. The question

Across the record as it stands on 2026-12-07, at kappa = 1/2, which footing sits nearer the data, over every
independent measurement where the two footings predict different numbers?
- canonical: a0 = kappa c sqrt(G rho_Lambda), record value 9.3603e-11 m/s^2;
- alt: a0 = kappa c sqrt(G rho_crit), record value 1.1312e-10 m/s^2.

FTG1 (`closure_2026_12_03/FTG1_footing_comparison_across_record/`, criteria 5c4c98b27f, result c14ec3e741) answered
LEVEL, with Delta chi2 -1.68 (rescaled) and blocks 2 / 2. FTG2 adds the rows that landed after it and the G10 rows that
FTG1 did not inventory.

## 1. Machinery reused from FTG1 (copied with provenance, not reinvented)

Copied from `ftg1.py` at c14ec3e741:
- the SI second path;
- the literal-asserting source reader (`need`, `cite`, `commit`);
- the block statistics for A (CFG493), C (wide binaries, sigma_sys fully correlated) and D (G11a);
- the failing-row rescale: divide a block's Delta chi2 by chi2_min / dof when the better footing's chi2 has p < 0.01;
- the word rule;
- the twin construction (a 1-D effective reduction per block, with an orthogonal chi2);
- the mutant (prediction columns swapped);
- the direct-a0 combination (CFG493 + KDR4 by inverse variance in log a0, per footing).

FTG1's inclusion rules apply unchanged:
- **(a)-(c):** a datum with an error, both footings' predictions, and the two predictions differ.
- **R-out-1:** same prediction on both footings.
- **R-out-2:** the lane's own instrument failed (NO WORD / NOT EVALUABLE / GRADER FAILED for that reason), or the record
  grades the source NON-DIAGNOSTIC.
- **R-out-3:** the statistic is a distance from a fitted reference.
- **R-out-4:** superseded form or stiffness (before P9).
- **R-var:** alternative reductions of the same datum are printed, never tallied.
- **Blocks:** rows sharing galaxies, stars, lenses or a systematic form one block, with one Delta chi2 and one sign.

FTG2 adds three rules:
- **R-out-5:** the row's dominant systematic is stated by its own lane as larger than the footing separation
  (0.0822 dex in a0) and is not inside the row's error.
- **R-hf:** where a halo-free (framework-native) version of an input exists in the record, it replaces a version
  carrying an LCDM-fitted input. This is the owner's standing raw-data / framework-native rule. MWS1 found that
  McMillan 2017's stellar mass is fitted jointly with an NFW halo under an abundance-matching prior.
- **R-z:** at z > 0 each footing is read on the flat branch (a0 constant at its z = 0 value). That is the branch RCR1's
  graded G1 uses on both footings, and A0ZB3 calls it F. Hubble-tied a0 (p = 1, a0 proportional to E(z)) is printed
  as information (S5). The z-branch question is open in its own lanes (A0ZB1, A0ZB3, RCZ1) and is not decided here.

## 2. Primary blocks (five)

| block | rows | datum form | change from FTG1 |
|---|---|---|---|
| A, SPARC-type gas-rich discs (shared SPARC galaxies) | (A1) CFG493 combined log a0 -10.1073 +- 0.0985; (A2) the exact-field G10b tilt, QX11: t +0.170 (boot sd 0.127) canonical, +0.090 (0.097) alt | A1 as FTG1. A2: z_f = t_f / sd_f against zero tilt (FG1's statistic, whose null is no Upsilon trend with Vflat). Block chi2_f = z_A1,f^2 + z_A2,f^2 with rho = 0, dof 2 | A2 added |
| B, Milky Way (Gaia DR4 curve, 39 bins) | MWC1's 12 undisputed halo-free census rows (R_{Lian,McK,Fly}_{L,F}_{Lia,Val}; APO rows excluded because MWC1 marks that normalisation disputed), G12 / LFL1 vector, band convention | per row d = chi2_F,can - chi2_F,alt (the predicted halo's chi2 is the same on both footings, asserted). Each row is rescaled by its own chi2_min / 39 if p < 0.01 at 39 dof. **Block value = the median of the 12 rescaled d.** | replaces DR4MJ1 J3 (R-hf); J3 printed (S1) |
| C, Gaia DR4 wide binaries | REL-WB 250 pc and DR4CS1 shell, as FTG1 | as FTG1 | none. No graded per-footing gamma has landed since 12-03: DR4PG1, PG4, PG6 and TIA2 read NO WORD, and the registered label stays UNDECIDED |
| D, KiDS galaxy-galaxy lensing | G11a at P9, FBR1 audit, as FTG1 | as FTG1 | none |
| F, RC100 star-forming discs at z 0.6-2.5 | RCR1 G1: D_abs (law p = 0, halo-free SED M* + Tacconi gas), sigma_tot = bootstrap + registered systematics | z_f = D_abs,f / tot_abs,f, dof 1 | new |

**Why QX11 is the primary of the tilt family.** It is the record's G10b row: full sample, catalogue distances, AQUAL
exact field, thin-disc geometry, every control passing, and the row whose word GTL1 carries. The others are variants:
- SPD1 H2 (footing-H0 distances): its frozen word is GRADER FAILED.
- SPD1 D1: a post-result departure.
- QMD1: QUMOND, not the record's field equation.
- THK1 P3: a thickness assumption that SPARC's own V_gas convention does not make.

Each is printed as a replacement for A2 (S4).

**Block A's sharing.** CFG493's P1 uses SPARC gas-dominated points, so A1 and A2 share galaxies and go in one block.
- A1 reads the level on gas-dominated points, where Upsilon does not enter.
- A2 reads the trend of the fitted Upsilon, with the level fitted out per galaxy.

They are different statistics, so rho = 0 is used. The tilt alone as its own block (S2) and the strict R-var reading
(tilt left out, S3) are printed.

**Block B's sharing.** B shares the DR4 curve with FTG1's B, so FTG1's J3 cannot sit beside it. KDR4 and MWR1 use the
same curve and go to tally (iii) and to information.

**Block F's independence.** It uses different galaxies, instruments and baryon pipeline from A-D. RCZ1 is the same
RC100 table (f_DM statistic, word NOT SEPARATED) and is a variant, listed but not computed.

## 3. Tallies and word (FTG1's rule, n = 5 blocks)

1. **Sign tally.** Block b is canonical nearer if its used Delta chi2 < 0, alt nearer if > 0. A footing has the
   majority if it is nearer in at least 3 of the 5 blocks.
2. **Delta chi2 = chi2_canonical - chi2_alt**, summed over A, B, C, D, F. Use each block's used value: rescaled per FTG1
   4.3, with dof A 2, C 2, D 48, F 1; B is rescaled per row as in section 2. The unscaled sum is printed beside it.
3. **Words.**
   - **CANONICAL NEARER** only if Delta chi2 <= -9 AND canonical is nearer in at least 3 blocks AND the twins and the
     mutant pass.
   - **ALT NEARER** only if Delta chi2 >= +9 AND alt is nearer in at least 3 blocks AND the twins and the mutant pass.
   - **LEVEL** otherwise.
   - **NO WORD** if a twin or the mutant misses its pass mark.

## 4. Controls, twins, mutant (pass marks stated first)

- **K1, FTG1 reproduced.** With A = A1 only, B = DR4MJ1 J3 (mean over 4 R0) and no F, the script's tally must
  reproduce FTG1's used Delta chi2 -1.679 to 1e-3 and signs 2 / 2. A failure is reported first, and the word is NO WORD.
- **K2, MWC1 rows reproduced.** For each of the 12 B rows, chi2_L,best - chi2_F read from rows.json must equal the band
  Delta printed in `run/mwc1_grade.out` to 0.01. chi2_L must be identical on both footings.
- **K3, literals.** Every copied number is asserted against a literal string in its source; a miss stops the script.
- **K4, SI second path** as in FTG1 section 7.
- **Twins.** Each block is reduced to FTG1's form:
  - A1 as FTG1 (1-D).
  - A2: under planted footing X, t_X is drawn from N(0, sd_X), and the other footing keeps the observed offset
    t_other - t_X (FTG1's block C device).
  - B: FTG1's 1-D effective reduction, with D_B = 0.0822 / sigma_KDR4, from KDR4's total sigma on MWS1's census N3
    (the halo-free census KDR4 was run on nearest MWC1's passing halo-free mass), and an orthogonal chi2 from
    chi2(38). This is an approximation, stated.
  - C as FTG1.
  - D as FTG1.
  - F: D_X is drawn from N(0, tot_X); the other footing keeps the observed offset.

  T-alt and T-can run 20 seeds each. **Pass mark: the wrong NEARER word in 0 of 20.** The 2,000-seed rates are printed
  as information, and the right word's rate is the lane's power.
- **Mutant** (`--mutate`): swap the prediction columns. A1 and C swap predictions. A2, F and every B row swap their two
  footings' values. D swaps chi2. **Pass mark: the word flips, or the used Delta chi2 changes sign.**
- **Lean.** `FTG2.lean` uses `decide` on the printed tally in integer units of 1e-3:
  - each block's sign;
  - the sum;
  - the count;
  - the word rule applied, giving the printed word.

  `lean` must exit 0. `FTG2_MUTATE.lean` claims the opposite word (or ALT NEARER if the word is LEVEL) on the same
  integers, and `lean` must exit 1.

## 5. Sensitivities (information; never change the word)

- **S1:** B = FTG1's DR4MJ1 J3 (McMillan census band) instead of MWC1's halo-free median.
- **S2:** the tilt as its own block (6 blocks, majority 4).
- **S3:** the tilt left out (strict R-var).
- **S4:** A2 replaced by SPD1 H2 (+0.180 / 0.127, +0.110 / 0.090), QMD1 (+0.180 / 0.121, +0.090 / 0.088), THK1 P3
  (+0.220 / 0.120, +0.110 / 0.096) or SPD1 H1 P (+0.160 / 0.200, +0.090 / 0.136).
- **S5:** F with the alt footing read on the Hubble-tied branch, p = 1 (D_abs -0.1128 / 0.0477), canonical flat.
- **S6:** B set to the lowest and to the highest single halo-free row, and to MWC1's single knife-edge row R_Fly_L_Val.
- **S7:** block C with rho = 0.
- **Information rows** (no tally), each with its Delta chi2 where the record allows one:
  - G11c (V3W, A = 1.129 +- 0.206 / 1.035 +- 0.187 against 1; pre-P9, lenses of block D);
  - G10d ellipticals (QX18: D +0.2099 / +0.1888 with the CFG32-style error 0.158 / 0.155, against 0);
  - A0ZB3 flat level (median r -0.048 / -0.084, 95 % CI half-width read from its row, against 0);
  - FTG1's own variants as FTG1 printed them.

## 6. Tally (iii): the direct measurements of a0, updated

FTG1's combination (CFG493 + KDR4, per footing) is printed on McMillan's census (FTG1's own numbers) and on MWS1's three
halo-free censuses N1 (Lian+2025 total, 2.61e10), N2 (star-count components, 5.27e10) and N3 (local anchor, 3.85e10).
The values are read from `closure_2026_12_07/MWS1_milky_way_stellar_mass_census/run/N*/rows.out`, which ran FTG1's
recipe. For each census the lane gives:
- log a0, a0 and the combined error;
- z against 9.36e-11 and 1.13e-10;
- kappa on each footing.

Information only, beside it:
- MWR1's reading B, from the same DR4 curve;
- A0ZB3's flat-branch implied a0, log10 s_L added to each footing's log a0 (NON-DIAGNOSTIC, R-out-5).

**The statement under test:** "the level of a0 says canonical, the thin-disc field shape says alt". It is
**SUPPORTED** only if both parts hold:
- (a) the direct subset has |z_can| < |z_alt| on McMillan's census AND on at least 2 of the 3 halo-free censuses;
- (b) A2's Delta chi2 > 0 (alt nearer on the tilt).

Otherwise it is **NOT SUPPORTED**, with the failing part named. If (a) holds on McMillan's census only, the result
says so: "the level says canonical only on the halo-fitted census". (Disclosed: MWS1's N1-N3 lines were read before
this rule was written.)

## 7. Listed and left out (with the rule)

- **G10a (QX8 exact-field rms / median U).**
  - Rule (a): no datum with an error. Upsilon is fitted per galaxy and absorbs the footing.
  - rms is 0.0560 / 0.0558 and U is 0.58 / 0.52, both inside the window.
  - Printed only.
- **Cassini, CQ2X1.** It tests the unscreened standing law, which fails on both footings (3.114e-26 / 3.480e-26). Form B
  is screened in the Solar System, so its prediction there is the same on both footings: R-out-1 for form B. The
  unscreened law is not the adopted form.
- **A0ZB3 / A0ZB4 (MUSE-DARK).**
  - The record grades MUSE-DARK III NON-DIAGNOSTIC.
  - A0ZB3's level words are not robust to its own gas, H2 and kernel rows, and CFG262 puts the recipe's systematic at
    0.7-0.9 dex in a0, outside its bootstrap CI (R-out-2, R-out-5).
  - A0ZB4 is UNDECIDED (its planted-world gates failed).
  - No overlap with block A: CFG493 uses no MUSE-DARK galaxy.
- **G11c.** V3W, pre-P9 (R-out-4), on block D's lenses: information.
- **HFG1** (G11a host-free, own errors). Block D's lenses (R-var). Words FAILS both, alt FRAGILE. Not tallied.
- **G10d (QX18) and EIM1.**
  - The datum is the data team's NFW + stars mass profile (a halo-model reduction). EIM2, whether the 8 Re points are
    measured or extrapolated, is open.
  - EIM1's re-grade is NOT EVALUABLE.
  - The IMF moves D by 0.14 dex against a footing difference of 0.02 (R-out-5).
  - Information only.
- **SDC1** (SPARC transition column). Its footing words are NOT DECIDED (UPSILON) on both footings (R-out-2). Its law
  column was corrected in its D2. SPARC galaxies.
- **RCZ1.** The same RC100 table as F, word NOT SEPARATED (R-var).
- **HRC1** (HUD resolved curves): NOT EVALUABLE (R-out-2).
- **MWR1:** DOES NOT SEPARATE THE FOOTINGS. Same curve as B; information in (iii).
- **MWK1:** G12 holds with nu_simple. Kernel census, no new per-footing datum.
- **MWS1, MWS2:**
  - their G12 rows sit on McMillan's shape (N1-N3), or on Lian's profile at Lian's total (L1, L2);
  - MWC1's halo-free rows contain the Lian-shape cases at halo-free normalisations;
  - MWS1 / MWS2 rows are information, S6 range.
- **KESC1:** a forecast, no data.
- **DR4 wide-binary lanes since 12-03** (DR4PG1, PG4, PG6, TIA2, FM1, TS1-3, TD1-2, FA1-2, RS1, RW1): NO WORD or ratio
  statistics with no per-footing datum against a footing prediction (R-out-2 / R-out-1).
- **EFT1 / EFT2 / FCG1 / MVG1 / HSG1:** frame and environment lanes, NO POWER / UNDECIDED / no per-footing datum.
- **GFC2:** UNDECIDED on both footings.

## 8. RECORD_CHECK (each candidate, quoted from its own lane at the pinned commit)

| candidate | file @ commit | quoted | decision |
|---|---|---|---|
| QX11 tilt | `closure_2026_11_06/QX11_fg1_tilt_exact/qx11.out` @ 1883bb4d2e | "Tl exact +0.170 (boot sd 0.127; 63.4% of draws \|t\|>0.15)" / "Tl exact +0.090 (boot sd 0.097; 34.2% of draws \|t\|>0.15)" | PRIMARY A2 |
| SPD1 | `closure_2026_12_07/SPD1_sparc_primary_distances/spd1.out` @ ed9acb0800; README: "H2 frozen word \| GRADER FAILED (K4 0.0060 vs 0.005)" | H2 "+0.180 (boot sd 0.127" / "+0.110 (boot sd 0.090" | variant S4 |
| QMD1 | `.../QMD1_qumond_sparc_exact_field/qmd1.out` @ cff7dc414f | "tilt exact +0.180 (boot sd 0.121" / "+0.090 (boot sd 0.088" | variant S4 |
| THK1 | `.../THK1_disc_thickness_tilt/thk1.out` @ 9404b645e3 | "tilt exact +0.220 (boot sd 0.120" / "+0.110 (boot sd 0.096" | variant S4 |
| G10a (QX8 via QX11) | QX11 README @ 1883bb4d2e | "PASS rms 0.0560, U 0.58" / "PASS rms 0.0558, U 0.52" | left out, rule (a) |
| MWC1 | `.../MWC1_milky_way_census_bracket/RESULT.md`, `run/mwc1_grade.out`, `run/out/*/rows.json` @ c9d39377da | "R_Fly_L_Val ... can PASSES  -8.96 ... alt PASSES  -5.15"; "UNDISPUTED (APO excluded)" | PRIMARY B (replaces J3) |
| MWS1 | `.../MWS1_milky_way_stellar_mass_census/run/N3/rows.out` @ 66c05aaa4a; criteria @ bd7ae6c169 "chi2 values sit near 7 for 39 points" | "FTG1(iii) [canonical] KDR4 log a0 -9.8483 +- 0.0779; with CFG493 -9.9480 +- 0.0611" | (iii), twin D_B, B dof 39 |
| MWS2 | `.../MWS2_lian_profile_milky_way/RESULT.md` @ 58724dde55 | "LFL1 form B 45.51 vs predicted halo 25.71 (M200 1.01e12), Delta -19.80, PREDICTED HALO PREFERRED" (L1 canonical) | information (S6) |
| A0ZB3 | `.../A0ZB3_a0z_on_halo_free_baryons/RESULT.md` @ 7e9c55ffbf | "\| F flat, canonical \| ... -0.048 [-0.161, **-0.0006**]"; "The level is not robust for any branch." | left out (R-out-2/5), info |
| A0ZB4 | `.../A0ZB4_level_gap_diagnostic_split/RESULT.md` @ 448ff2cfce | "UNDECIDED for all nine branch rows" | left out |
| RCR1 | `.../RCR1_rc100_raw_refit/rcr1.json`, `score.out` @ d6469fb59e | "law_p0   D_abs  -0.0597  0.0123  0.0517  0.0532  -1.12"; "WORD canonical G1: LAW CONSISTENT AT R_e" | PRIMARY F |
| CQ2X1 | `.../CQ2X1_cassini_efe_quadrupole/README.md` @ d7d24b2598 | "3.114e-26 s^-2" (canonical; alt 3.480e-26), fails both | left out (R-out-1 for form B) |
| G11c | `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md` @ 27126ce5b1 | "A = 1.129 +- 0.206 (canonical), 1.035 +- 0.187 (alt); weak power" | info (D, pre-P9) |
| HFG1 | `closure_2026_12_04/HFG1_host_free_g11a_own_errors/RESULT.md` @ 913d75bb06 | "canonical: FAILS AROUND HOST-FREE LENSES"; "alt: FAILS (FRAGILE..." | left out (R-var D) |
| QX18 / EIM1 | `closure_2026_11_06/QX18_elliptical_gate/qx18.out` @ 76cb811401 | "[canonical] D (Kroupa) +0.2099 dex; ... CFG32-style 0.158"; EIM1 "NOT EVALUABLE on both footings" | info |
| SDC1 | `closure_2026_12_06/SDC1_surface_density_at_transition/README.md` @ dcdda7e4ce | "canonical NOT DECIDED (UPSILON); alt NOT DECIDED (UPSILON)" | left out |
| MWR1 | `closure_2026_12_04/MWR1_milky_way_rar_from_dr4/RESULT.md` @ 977bfac68f | "DOES NOT SEPARATE THE FOOTINGS" | (iii) info |
| DR4 WB since 12-03 | DR4PG1 / PG4 / PG6 / TIA2 RESULT.md | "NO WORD" in each; "registered Gaia DR4 wide-binary label stays UNDECIDED" | C unchanged |
| FTG1 blocks A-D | FTG1 criteria @ 5c4c98b27f, `ftg1.py` @ c14ec3e741 | "Delta chi2 ... **-1.68**" | A1, C, D as FTG1 |

## 9. Files

- `ftg2.py` -> `ftg2.out` / `ftg2.json`;
- `ftg2.py --mutate` -> `ftg2_MUTATE.out` / `.json`;
- `FTG2.lean` / `FTG2_lean.out`, `FTG2_MUTATE.lean` / `FTG2_MUTATE_lean.out`;
- `README.md`, `RESULT.md`, and `DEPARTURES.md` if needed (append-only).

Run as `caffeinate -i nice -n 17 python3 -I -B ftg2.py`. No network. Seconds of compute.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. Any footing
choice is the owner's dated decision.
