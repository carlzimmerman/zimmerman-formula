# LFX1 RESULT (2026-12-08): the like-for-like fail ledger. Graded words: FORM B ONLY 3 rows canonical (G10b, G10d, G13a) / 2 alt (G10d, G13a); by the owner's decisions 1 / 1 (G13a). Every FORM B ONLY row is FRAGILE on LCDM's side. SHARED FAIL 3 (G2, G10c, G11a). LCDM ONLY 0.

Criteria `LFX1_CRITERIA.md` (sha256 2658b03b..., committed alone first, origin cd49321020) before any new LCDM number.
Departures D1-D3 below. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Cold
dark energy is the record's gravitating field component, never a particle; LCDM's component is LCDM's halo. **Adopts
nothing; changes no gate word.** The ledger compares each side's word at the same frozen line on the same chain; it does
not say the data favour either model beyond what the table shows.

## The ledger

LCDM is one column (no footing) except G11a, where only its two-halo cosmology is per footing and both read the same.
"FRAGILE" means a frozen LCDM variant reads the other word. Form B's word at the line is its graded word; the decision
word is printed beside it.

| row | form B: graded number and word (canonical / alt) | form B by decision | LCDM primary: number, word | LCDM variants | like-for-like, graded | like-for-like, by decision |
|---|---|---|---|---|---|---|
| G0b rules derived | FAILS (rules 5, 6 put in by hand) | FAILS | none (derivation gate) | - | **NO RIVAL ANALOGUE** | NO RIVAL ANALOGUE |
| G2 wide binaries, Arm A's band | 1.000 predicted, FAILS / FAILS | FAILS | 1.000 (Newton), FAILS | - | **SHARED FAIL** | SHARED FAIL |
| G10b FG1 Upsilon tilt, line 0.15 | +0.170 FAILS / +0.090 PASSES | NOT DECIDED (RED TEAM) / PASSES | -0.080 (sd 0.041), PASSES | DC14 +0.650 FAILS; c-D +0.220 FAILS; SHMR-B -0.070 PASSES | **FORM B ONLY** / BOTH PASS (LCDM FRAGILE) | ONE SIDE NOT DECIDED / BOTH PASS |
| G10c HUDs (105), line 0 | -0.647 / -0.686 dex, FAILS | FAILS | -0.60 to -0.68 (8 combinations), FAILS (LCU1) | all 8 FAIL | **SHARED FAIL** | SHARED FAIL |
| G10d X-ray ellipticals, line 0.15 | +0.210 / +0.189, FAILS | NOT DECIDED (RED TEAM) | -0.025, PASSES | SHMR-B -0.174 FAILS; c-D +0.033 PASSES | **FORM B ONLY** (LCDM FRAGILE) | ONE SIDE NOT DECIDED |
| G11a KiDS outer lensing (ISO1 chain) | CENTRAL chi2 199 / 196, 0.5-1.1 Mpc +0.185 / +0.181 dex short; FAILS | FAILS | CENTRAL chi2 8954, -0.46 to -0.63 dex (over) in every group; FAILS | all six FAIL every corner (best: L1 1803 CENTRAL; any corner 375) | **SHARED FAIL** | SHARED FAIL |
| G13a outer cluster shear G-OUT-M3, line \|Z\| <= 2 | +4.41 / +4.07 (f* 0.034), FAILS | FAILS | Z -1.09 / -1.30 (h 0.672 / 0.686), PASSES | c-DM -0.56 PASSES; r_t R200c -0.20, rta -0.93 PASS; **(1 - b) 0.8 -5.08 FAILS** | **FORM B ONLY** (LCDM FRAGILE) | **FORM B ONLY** (LCDM FRAGILE) |
| G15 registered DR4 label | UNDECIDED / UNDECIDED (gamma-hat 1.1375 / 1.1575) | NOT DECIDED | 1.000 predicted, UNDECIDED | - | **SHARED NOT DECIDED** | SHARED NOT DECIDED |
| G16 pulsar accelerations | exact field alone FAILS (2-4 sigma, flag NEITHER DESCRIBES THE DATA) | NOT DECIDED (12-07n) | predicted halo: no standalone frozen grade; PREFERRED over the exact field, same flag | - | **ONE SIDE NOT DECIDED** | SHARED NOT DECIDED |

## The count

| | canonical | alt |
|---|---|---|
| **FORM B ONLY, graded words** | **3** (G10b, G10d, G13a) | **2** (G10d, G13a) |
| **FORM B ONLY, by decision (12-07n, 12-08a)** | **1** (G13a) | **1** (G13a) |
| SHARED FAIL | 3 (G2, G10c, G11a) | 3 |
| LCDM ONLY | 0 | 0 |
| BOTH PASS | 0 | 1 (G10b) |

Certified in `LFX1.lean` (exit 0, `LFX1_lean.out`); `LFX1_MUTATE.lean` flips LCDM's G10d word and fails (exit 1,
`LFX1_MUTATE_lean.out`). Lean checks the bookkeeping, not the numbers.

**Every FORM B ONLY row is FRAGILE on LCDM's side.** Each has a frozen LCDM variant that fails the same line:
- G10b fails with DC14 cores or Duffy's c(M);
- G10d fails with Behroozi's SHMR;
- G13a fails with a 20 % hydrostatic bias.

So no row is a robust LCDM pass where form B fails. Equally, no row is LCDM ONLY.

## Row by row: what is shared and why

**G0b.** A derivation gate: it asks whether form B's rules come from its action. The record has no LCDM computation of
the same question (LCG1: LCDM G0 NOT IN THE RECORD). LCDM's per-object halo relations and feedback recipes are also
inputs, not solutions, but no row grades that.

**G2.** Both predict Newton (1.000) at 20 kAU; the gate's letter asks for Arm A's boost band. Shared by construction:
nothing here separates the two.

**G10b (new number).** QX11's chain with LCDM's halo added at each Upsilon node (`lfx1_g10b.out`):
- **Result.** LCDM's tilt is -0.080 ± 0.041, inside the line, against form B's +0.170 canonical. The pass rests on c(M):
  Duffy's lower concentrations give +0.220 and DC14 cores +0.650, both FAILS.
- **The fit floor.** The slow galaxies' best Upsilon sits on the grid floor (median 0.32; floor 0.30). A halo that
  already supplies the mass pushes Upsilon down, so the -0.080 is partly a floor effect.
- **Overall fit.** LCDM's pooled SPARC fit is poorer: rms 0.104 at U 0.37, against form B's 0.056.
- **What it shows.** The tilt row measures how much mass a model needs from stars at low and high speed. A halo with
  free concentration can move the tilt either way.

**G10c.** LCU1, collated. LCDM and form B both put the 105 HUDs about 0.65 dex too high in g. 23 of them sit below
baryons-only Newton. Shared: the HUDs need less gravitating mass than their baryons imply in either picture.

**G10d (new number).** QX18's chain with a predicted halo (`lfx1_g10d.out`):
- **The averages.** LCDM's mean offset is -0.025 against form B's +0.210 / +0.189.
- **Galaxy by galaxy.** The LCDM pass is an average over large misses of both signs. Per galaxy LCDM reads +0.38 to
  -0.24 (sd 0.23); form B is one-signed (sd 0.20).
- **The halo masses.** The predicted halos run from 0.35 dex lighter (NGC 720) to 1.5 dex heavier than the M_vir of Humphrey's own fits (for
  example NGC 6482: 14.37 against 12.85). Inside 8 R_e this matters less than the inner NFW slope.
- **Behroozi's SHMR** over-predicts (-0.174, FAILS). Salpeter stars with the same halo give -0.109.
- **MUTATE.** Halo x 0 reproduces QX18's Newton +0.4156 exactly.

**G11a (new number).** KRR1's harness with ISO1's isolated neighbour counts (`lfx1_g11a.out`).
- **The fail.** LCDM, unfitted, fails every corner and every variant on both footings, and fails more badly than form B.
  At CENTRAL it over-predicts every radius group by 0.46-0.63 dex (chi2 8954 / 48; form B 199 / 196).
- **Two opposite shortfalls.** UNCORRECTED, LCDM is high inside 0.45 Mpc (-0.09 to -0.14) and short beyond 0.5 Mpc
  (+0.20 at 0.5-1.1, +0.50 at 1.3-2.7). Form B is short everywhere outside, by +0.34 / +0.48.
- **What drives the CENTRAL miss.** EMR1's mass correction (+0.095 dex GAMA scale plus the IMF bracket) goes through the
  steep stellar-to-halo relation at log M* 10.5-11 and pushes LCDM's halos 0.3-0.6 dex high.
  - Reading the SHMR on Chabrier masses (L1) halves the miss (chi2 1803), and it still fails.
  - LCDM's best corner by chi2 is the one without the mass correction: 375 / 48 (L5, with scatter).
- **What both sides share.** Neither model reproduces both the inner and the outer ESD with the corrections the record
  measured. The 0.5-1.1 Mpc group is short for form B and, uncorrected, for LCDM too.
- **The checks.** K0 reproduces KRR1's LCDM chi2 (9687.5407) and ISO1's form B chi2 (199.1118 / 195.8267) exactly.
  MUTATE (halo x 0) equals the baryon point mass to 0 and bites. The planted mock missed its frozen line (D1).

**G13a (new number).** ZN4's grader, only the cold-mass function replaced (`lfx1_g13a.out`; subagent-built, K0 exact).
- **The halo masses.** LCDM's halo comes from the measured gas through a Lovisari+2015 gas-fraction fit:
  log M500 = 2.562 + 0.887 log Mgas500, rms 0.085 dex. On the heaviest tercile it gives a median M200c of 5.1e14,
  1.8-1.9 times form B's fair-share M200 (2.75e14).
- **The result.** With that mass LCDM passes the outer key (Z -1.09 / -1.30), where form B is +4.41 / +4.07.
- **What decides it.** The single difference is whether the cold content is pinned to the measured baryons:
  - form B's reference sets it at 5.41 x baryons, so the halo is as light as the gas allows;
  - LCDM's halo lets clusters be gas-poor (f_gas,500 about 0.10 here, against the cosmic 0.157).
  - Even the r_t = R200c cut passes, so the mass, not the outer profile shape, carries the pass.
- **What weakens it.**
  - **The extrapolation.** The gas-fraction fit is extrapolated about 0.5 dex above Lovisari's most gas-rich group.
  - **The hydrostatic masses.** With the standard 20 % hydrostatic bias LCDM over-predicts (Z -5.08, FAILS). The pass
    sits between "hydrostatic masses as published" and "corrected", so it is FRAGILE.
  - **The key.** LCDM also leans low on G-OUT-all (-2.7, information).
- **What this suggests (a reading, not a result).** G13a is the one row where form B's own rule, the cold share fixed to
  the measured baryons, is what fails, and a model free to let gas leave a deeper well does not fail.

**G15.** Both predict 1.000; the registered label is UNDECIDED on both footings. Shared.

**G16.** Collated from PSR1, RKZ2, RKZ3 and decision 12-07n.
- **The graded word.** Form B's exact-field reading alone FAILS, at about 2-4 sigma, with the flag NEITHER DESCRIBES THE
  DATA. The predicted halo was graded only against it: PREFERRED, under the same flag. It has no frozen standalone line.
- **By decision.** Form B is NOT DECIDED; the round reading RM-v and the halo cannot be separated (S 1.30-1.64 < 2).
- **The words.** Graded: ONE SIDE NOT DECIDED. By decision: SHARED NOT DECIDED.
- **Post-result information.** The data sit 0.6-1.9 sigma from the halo; Newton on baryons alone fits as well.

## What the fails teach (the owner's question)

1. **Three of the five failing gates are shared with LCDM** on the same chain: G2 (by construction), G10c (the HUD
   wall, about 0.65 dex for both) and G11a (KiDS outer lensing, where unfitted LCDM fails worse).
2. **G0b has no rival analogue.** It is form B's own debt, about rules rather than data.
3. **G13a is the one live FORM B ONLY fail.** What fails there is form B's cluster rule, the cold share pinned to the
   measured gas, not the law: LCDM passes only because its halo outweighs the measured baryons by 1.8x. That points to
   one concrete question for form B. Does the rule-6 layout let a cluster's cold charge exceed 5.41 x the baryons it
   still holds, for example the baryons feedback has expelled?
4. **The two red-teamed galaxy rows (G10b, G10d) are FORM B ONLY on the graded numbers**, but LCDM's passes there hang
   on the choice of c(M) or SHMR, which this lane froze but did not derive.

## Controls

| control | result |
|---|---|
| K0 G11a: KRR1's LCDM chi2, and ISO1's form B chi2 | exact (rel 0); rebuilt L0 against KRR1's M3_lcdm, exact |
| K0 G13a: ZN4's G-OUT-M3, injection off | +4.408134 / +4.073681 / +4.130087 / +3.809013, difference 0 |
| K0 G10b: QX11's law tilt and S | +0.020 and rms 0.0540874741, within 1e-9 |
| K0 G10d: QX18's D | +0.2099 / +0.1888 |
| the law's nu against udp1.py line 63 | difference 0 (glaw = nu gN to 2e-16) |
| planted mock | G13a Z = 0, G10b U = 0.50 and tilt 0, G10d D = 0: PASS. G11a 13 of 20 against the line 15: **FAILED (D1)** |
| MUTATE, halo x 0 = Newton | G11a ESD exact, G13a exact against a separate zero path, G10b exact (tilt -> +0.220), G10d exact (QX18 Newton +0.4156); all bite |
| Lean | LFX1.lean exit 0; mutant exit 1 |

## Departures

- **D1 (G11a mock, post hoc).** The frozen mock line (at least 15 of 20 noisy true-model mocks PASS) was set without
  measuring KRR1's grade's own pass rate.
  - `lfx1_g11a_mockrate.py`: the rate is 791 / 1000 on both footings. The first 20 seeds give 13, so a correct
    harness meets the line only about 63 % of the time.
  - The control therefore says nothing against the harness. It cannot touch LCDM's word: LCDM misses by 15 to 50 sigma
    per group, and the same grade carries form B's word.
  - No word is changed.
- **D2 (G10b, subagent).** Each recipe's bootstrap draws its own generator (seed 20261106).
  - M*(U) uses LNG1's disc / bulge split at the last radius (SPARC gives total L36 only).
  - SHMR-B's M_vir is read as M200c, as frozen (LNG1 used 1 / 1.2).
- **D3 (G13a, subagent).** The fit and harness conventions:
  - rho_crit(z) is ZN1's own convention for both 500c and 200c, so LCDM's M200 is defined as form B's is.
  - c(M) uses the h cell's h.
  - FGAS (h70) is applied to the harness gas without h rescaling.
  - For 20 gas-poor clusters the self-consistent R500 needed a wider root bracket. No cluster is dropped.
  - A second patch passes the cluster index and h to zn1_fn. Each patch is asserted to match once.

## Limits

- **LCDM's ingredients are published relations, frozen here, not derived.** LCDM's G10b, G10d and G13a passes depend on
  that choice (the FRAGILE flags).
- **No adiabatic contraction.** It would raise LCDM's inner prediction in G10d and G11a.
- **Behroozi 2013 at z = 0** only, as in LCU1.
- **The gas-fraction relation** is extrapolated above its 20 groups. Lovisari's masses are hydrostatic.
- **One LCDM column.** Form B's footings differ, LCDM has none.
- **Collated rows are not recomputed.** G2, G10c, G15 and G16 are quoted from LCG1, LCU1, PSR1, RKZ2, RKZ3 and the
  decisions.

## Files

| file | what it is |
|---|---|
| `LFX1_CRITERIA.md` | the frozen criteria |
| `lfx1_g11a.py` -> `.out` / `.json` / `_MUTATE.*` | G11a; logs `run_g11a.txt`, `run_g11a_mutate.txt` |
| `lfx1_g11a_mockrate.py` -> `.out` / `.json` | D1, information only |
| `lfx1_g13a.py` -> `.out` / `.json` | G13a; `cache_g13a/` holds the job outputs |
| `lfx1_g10b.py` -> `.out` / `.json` | G10b |
| `lfx1_g10d.py` -> `.out` / `.json` / `_MUTATE.*` | G10d |
| `LFX1.lean`, `LFX1_MUTATE.lean` and their `_lean.out` | the Lean certificate and the flipped mutant |

Single thread, nice 15. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
