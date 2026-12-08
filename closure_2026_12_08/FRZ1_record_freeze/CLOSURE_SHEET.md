# CLOSURE_SHEET (FRZ1 stage 2, 2026-12-08): seventeen gate rows under one stated theory

**RESULT: under form B as adopted (Carl's decision 12-08b core plus the adopted completion), the seventeen rows read
10 PASSES / 5 FAILS (G0b, G2, G10c, G11a, G13a) / 2 NOT DECIDED (G15, G16) on each footing, by decision. Tonight's
lanes are information rows only and change no word. Adopts nothing.**

Status: assembled from committed results only; no new computation. Opened by Carl's decision 2026-12-08c
("closure on all gates", `closure_2026_12_08/CARLS_DECISION_2026-12-08c_NAME_AND_CLOSURE_FOCUS.md`, origin 9a27f020af)
on the coordinator's go after PA18, HCR1, LFX1 and TWR1 landed. Words are those of the FRZ1 snapshot
(`FREEZE.md`, origin 8e4671fe4e, addendum a4a71eb1e1), unchanged. kappa = 1/2 and 5.41 are FITTED. Canonical a0
9.3603e-11 and alt a0 1.1312e-10 m s^-2 are never pooled; every row reads the same word on both footings unless the
row says otherwise.

## 1. The one stated theory

- **Core (decision 12-08b):** the law g^2/(a0 + g) = g_N, i.e. nu = 1/2 + sqrt(1/4 + 1/y), with a0 from dark energy
  only.
- **The one named completion: form B as adopted** (decision 2026-11-09 final form B; rule 6 adopted 11-29; P9): the v3s
  action with the Pi^6 blend, the adopted screen at L* = 25 pc, rules 1-6, stiffness P9, and cold dark energy at 5.41
  times the baryons (a gravitating field component, not a particle).

Every row below was graded for this completion, so the "graded for" column reads **form B as adopted** on every row.
No row borrows a word graded for another completion. Alternative completions on record are listed in section 4 with
the rows they leave NOT GRADED FOR THIS COMPLETION; none of their words appear in the table.

## 2. The sheet

Word scale: PASSES / FAILS / CANNOT BE DECIDED WITH DATA IN HAND (naming the deciding data). G16's NOT DECIDED is set by
Carl's decision 12-07n and is marked as such. A parent row FAILS if any sub-row FAILS. Origins are the commit that first
added the file on origin/main. "Lean" names the deciding lane's own certificate where it has one; the seventeen words and
the tally are certified together in `closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean` (exit 0; `FRZ1_MUTATE.lean`
exit 1).

| row | what | final word (can / alt) | deciding number (can / alt) | certificate: lane, origin, Lean | the single thing that would change it | graded for |
|---|---|---|---|---|---|---|
| G0 (via G0b) | one covariant action | **FAILS / FAILS** | G0a PASSES (residuals <= 7e-40); G0b: the clock's own flow gives 1-7 % (2-12 % seeded) of rule 6's charge | JCL1 (444884c68c), `JCL1.lean`; FORM6 (11a8754087) | rule 6's charge derived from the action's own clock flow (now 1-7 % of it) | form B as adopted |
| G1 | Cassini quadrupole, line 5.2e-27 s^-2 | PASSES / PASSES | max Q2 1.9e-34 s^-2 at L* 24 pc | AX1 v3s (0c5f1cb613); FRZ1.lean | - | form B as adopted |
| G2 | wide binaries in Arm A's band | **FAILS / FAILS** | gamma_v - 1 = 8.1e-6 at 20 kAU: Newtonian on both footings | CQ2 (95303af61c); C6 (ae428dc252); FRZ1.lean | a screen that is healthy and meets every line, adopted by Carl in place of form B's, then G2 graded on it; none on record (section 3) | form B as adopted |
| G3 | PPN gamma, beta; planets | PASSES / PASSES | gamma - 1 <= 9.8e-14 / 1.3e-13; Mars 0.173 of its bound | V3W (17d7b7ecdc); FRZ1.lean | - | form B as adopted |
| G4 | c_T = c | PASSES / PASSES | \|dv/c\| <= 5.1e-32 / 6.2e-32 | V3W (17d7b7ecdc); FRZ1.lean | - | form B as adopted |
| G5 | lensing slip | PASSES / PASSES | slip <= 5.9e-15 | V3W (17d7b7ecdc); FRZ1.lean | - | form B as adopted |
| G6 | outer globular clusters | PASSES / PASSES | L* >= 21.7 / 22.9 pc | D10 (3ac0573063); information PAL1 `PAL1.lean`, P4R1 `P4R1.lean` | - | form B as adopted |
| G7 | no dark-matter particle | PASSES / PASSES | cold dark energy is a gravitating field component | final form B decision (1005946f33); FRZ1.lean | - | form B as adopted |
| G8 | health H1-H3 | PASSES / PASSES, **light-cone criterion A FAILS printed beside** (criterion B chosen after the row was graded under A) | G8a, G8b (limits L1-L5), G8c by criterion B | H2N3 (8ab0a4fab3); H2N5 (895076942f), `H2N5.lean`; decision 12-04 (21f11e37cc) | - | form B as adopted |
| G9 | alpha1 = alpha2 = 0 | PASSES / PASSES | leaf tilt 1.7e-7 of the bound | AX1 (0c5f1cb613); V3S final verdict (2980841b43) | - | form B as adopted |
| G10 (via G10c) | rotation curves, RAR | **FAILS / FAILS** | G10a PASSES (rms 0.0563 / 0.0558, line 0.0660); G10b NOT DECIDED (RED TEAM) can (+0.170) / PASSES alt (+0.090); G10c FAILS; G10d NOT DECIDED (RED TEAM) (+0.210 / +0.189; stars-only rows in FREEZE.md note a) | RTG10 (c5e13cc266), `G10bd.lean`; row file (a4766ff93f) | G10c: measured inclinations and distances for AGC 114905 and the HUDs that lift the offset above the line; HCR1 (bb04c521d0) found the justified corrections combined leave J -0.422 [.., -0.285], still FAILS | form B as adopted |
| G10c | LSB discs, AGC 114905, 105 HUDs | **FAILS / FAILS** | AGC 114905 -0.727 / -0.765 dex; HUD median -0.647 / -0.686 | RTG10 `rtg10_g10c.out` (c5e13cc266); HCR1 STANDS / STANDS (bb04c521d0) | as above | form B as adopted |
| G11 (via G11a) | galaxy-galaxy lensing | **FAILS / FAILS** | G11a FAILS; G11b CANNOT BE DECIDED WITH DATA IN HAND (KiDS rows 12, 13 have no power; KO3 `KO3.lean`); G11c PASSES (A = 1.129 / 1.035) | FBR1 (e5a27bfff3) | G11a: about +0.14 dex more lensing at 0.5-1.1 Mpc from the completion itself; EFG1 (7e7dc56105) shows the external field does not supply it | form B as adopted |
| G11a | KiDS outer lensing, rule 6 at P9 | **FAILS / FAILS** | 0.5-1.1 Mpc short by +0.142 dex (+6.2 sigma) / +0.139 (+6.0 sigma) | FBR1 `RESULT.md`, `fbr1_g11a_audit.out` (e5a27bfff3) | as above (radial shape, not level) | form B as adopted |
| G12 | DR4 Milky Way curve | PASSES / PASSES | LFL1 chi2 7.72 / 7.01 vs halo 7.24 (LEVEL) | DR4 Milky Way RESULT (731ad48284), `DP3.lean`; MWK2 `MWK2.lean` | - | form B as adopted |
| G13 (via G13a) | clusters | **FAILS / FAILS** | G13a FAILS; G13b-d CANNOT BE DECIDED WITH DATA IN HAND (X-COP, Bullet, groups as CJ1's scorecard) | ZN4 (beb7848376); RTG13 (44a4a13245); CJ1 (76634be68d) | G13a: an outer-shear re-analysis reading Z <= 2; RTG13's easiest cell is +2.18 / +2.15 | form B as adopted |
| G13a | outer cluster shear (row 20) | **FAILS / FAILS** | ZN4 +4.41 statistics only (+3.0 to +3.5 with systematics); RTG13 +2.69 / +2.65; line Z <= 2 | ZN4 (beb7848376); RTG13 (44a4a13245) | as above; LFX1 (e28939e218): the only FORM B ONLY fail by decision, FRAGILE on LCDM's side | form B as adopted |
| G14 | CMB era | PASSES / PASSES | by construction (5.41 fitted to the CMB); likelihood 3732.7558 vs LCDM 3732.7550 | CJ1 (76634be68d); FRZ1.lean | - | form B as adopted |
| G15 | registered DR4 wide-binary label | **CANNOT BE DECIDED WITH DATA IN HAND** / same | gamma-hat 1.1375, +2.19 sigma / 1.1575, +2.75 sigma; label UNDECIDED | DR4 outcome map (c0fc9548db), `DP3.lean` | deciding data: a registered wide-binary sample with sigma_b small enough to separate the label (sigma_b now 0.0629 / 0.0572) | form B as adopted |
| G16 | MW vertical field, pulsar accelerations | **NOT DECIDED (by Carl's decision 12-07n)** / same; exact-field reading alone FAILS, printed beside | 2.0 / 3.9 errors from the local K_z row (RKZ2); 1.9-4.8 sigma from the pulsars; alt excluded at 4.1 (RKZ3) | PSR1 (61b3371eaf), `PSR1.lean`, `G16.lean`, `G16n.lean`; decision 12-07n (a65f045012) | a decision on the round (non-disc-hugging) field reading, graded blind on data not yet used; NOT DECIDED is not PASSES, and the row was made a gate after it was graded | form B as adopted |

**Tally, by decision, each footing: 10 PASSES (G1, G3, G4, G5, G6, G7, G8, G9, G12, G14) / 5 FAILS (G0, G2, G10, G11,
G13, carried by G0b, G2, G10c, G11a, G13a) / 2 NOT DECIDED (G15, G16).** Certified in `FRZ1.lean`
(`tally_canonical`, `tally_alt`). No word here reads PASSES by rewording a gate after its grade; G8 and G16 carry their
beside-lines.

## 3. G2 under form B: three facts, side by side (information; G2 stays FAILS for form B)

| label | fact | source (origin) |
|---|---|---|
| **(a) Template** | One (n, T*) meets every data line on both footings (DR4's seven bins at p >= 0.05, Cassini on Hees's and Park's lines, the planets, pooled gamma in Arm A's band on 4 and 16 populations) at n 0.7 with T* 4.22e-26 to 5.62e-26 s^-2 (n 0.8 at 4.22e-26). Window narrow (factor 1.3-1.8 in T*). At n = 1 Park's line is met in the template only (T* 3.65e-26 / 4.22e-26 can, 2.98e-26 / 3.16e-26 alt), with SPARC's own grader not binding. A template is not an action. | SGS1 + A1 (ba2b457fa8); TSS1 addendum 1 (f220e87d77) |
| **(b) Action term** | The key-variation (S') quadrupole at the Sun leaves Park undecided at n = 1: total 1.02-1.11 x Park if aligned, 0.43-0.46 x Park if opposed (relative sign not stored). Not computed at n 0.7. | TWA1 A1 (22a96bc8dc) |
| **(c) Carriers on record** | C5 (khronon screen): GHOST on both footings at every eps and l, read beside a NOT EVALUABLE word (GMA1, criteria 33f070195d, result 1dcad32558). Generalised QUMOND (KT40's theorem): UNSTABLE in coherent near-thermal cold sheets; observed turbulence stabilises only sigma_NT >= 0.5 km/s (GQS1 criteria f0d017b466, result 647990e3f1; GQS1 A1 criteria 9831d6ac1c, result b1f23d1bd3). HSK's value key: HEALTHY, ROWS FAIL; its screen edge is about 17 AU (17.8 can / 16.2 alt) under the PPN bound, so it cannot reach kAU (HSK1 result ae42ecc99a, files fix 6c8d9403b1). | GMA1, GQS1, GQS1 A1, HSK1 |

Replacing form B's screen is Carl's decision. No carrier on record is both healthy and in band, so section 2's single
thing for G2 has no candidate today.

## 4. Other completions on record (NOT GRADED FOR THIS COMPLETION; no word on the sheet)

- **TWR1's tidal screen in place of L* = 25 pc** (TWR1 ba60603452, `TWR1.lean`; TWS1 d76446ed91; TSS1 97540bae69):
  static only. Under it G0a, G4, G5, G8 and G9 read NOT GRADED FOR THIS COMPLETION until a relativistic action for that
  screen is built and graded (TWA1 14f59ad442: all five candidates read G8c UNBOUNDED from the S'' lemma). Its G2 facts
  are section 3.
- **A PA18 light fermion (Path A)**: G14 reads as PA18 grades the mixed early universe: NOT EVALUABLE (PA18
  3ae7cfd18b). PA21 (f024dd0605): the mixed cold amount is frozen NOT EVALUABLE, and under D1 FAILS THE FOREST on both
  graders; the particle route has no candidate.

## 5. Tonight's results (information rows only; none changes a word)

| lane | reading | origin |
|---|---|---|
| SGS1 + A1 | SPARC's own grader does not bind the soft tidal screen; one fitted T* meets every line at n = 1 in the template | ba2b457fa8 |
| TSS1 addendum 1 | n 0.6-0.9: one (n, T*) meets bins, Hees and Park, planets and the band on both footings (n 0.7, 0.8) | f220e87d77 |
| TWA1 A1 | S' term: Park undecided at n = 1 (1.02-1.11 aligned / 0.43-0.46 opposed) | 22a96bc8dc |
| GQS1 | generalised QUMOND screen, matter stability (criteria f0d017b466) | 647990e3f1 |
| GQS1 A1 | canonical and alt M1 unstable at sigma_NT 0.1 (and 0.2 in listed subcases); 0.5 stabilises (criteria 9831d6ac1c) | b1f23d1bd3 |
| GMA1 | C5 shell modes: NOT EVALUABLE as frozen; GHOST beside (criteria 33f070195d) | 1dcad32558 |
| EFG1 | EFE DOES NOT HELP G11a under rule 6 (criteria ed4cb6c609) | 7e7dc56105 |
| PA21 | mixed cold amount NOT EVALUABLE; FAILS THE FOREST under D1 | f024dd0605 |
| HSK1 | value key: literal NOT EVALUABLE; HEALTHY, ROWS FAIL on both footings (files fix 6c8d9403b1) | ae42ecc99a |
| HCR1 | G10c STANDS on both footings with justified corrections combined | bb04c521d0 |
| LFX1 | like-for-like fail ledger: FORM B ONLY by decision 1 / 1 (G13a), FRAGILE for LCDM; SHARED G2, G10c, G11a | e28939e218 |

Changes no gate word. Adopts nothing. Cold dark energy, never a particle, in form B.
