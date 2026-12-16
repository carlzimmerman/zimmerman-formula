# GATE COMPLETION LEDGER — 2026-12-14

Companion to `README.md` / `STEPS.md` in this folder. Written after a live check of the four
registered deciding datasets (web, 2026-12-14) and a re-run of the unlanded QW17 build.
Information only: no gate word moves here; no criterion is re-registered here.

## 0. What "completion" is, in this record's own registration

PRX1 (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`, adopted
2026-12-09b) fixes, row by row, the outcome-to-word table and the deciding datum. Under it:

- every one of the 17 rows already has a final word: **10 PASSES / 5 FAILS / 2 CANNOT BE
  DECIDED WITH DATA IN HAND** (`10/5/2`; FINAL_CLOSURE §42; `check_final_closure.py` PASS);
- the 7 non-PASS rows are **not** waiting on a computation: 6 of them name an external dataset
  or a criterion decision, and 1 (G0b) is theory-only and closed;
- **no in-repo computation can turn any of the 7 into a PASS.** That is what the registration
  says, not a mood: each row's word follows its own outcome table, and each table's PASS cell
  requires either a named measurement that does not exist on the record, or a criterion
  re-registration committed before the number (owner's act).

So "completion on all gates" is delivered as: **the 17 rows carry their final words, the
certificate stands, and the price of each remaining word is printed below.** 17/17 is not a
reachable state of this registration; it would need the external data plus two criterion
rewrites (G0b, G11a).

## 1. The 17 rows at their final words

| row | word | deciding line (registered) | datum status 2026-12-14 |
|---|---|---|---|
| G1 | PASS | Cassini quadrupole, line 5.2e-27 s^-2; max Q2 1.9e-34 | — |
| G3 | PASS | PPN gamma, beta; planets; gamma-1 <= 9.8e-14 / 1.3e-13 | — |
| G4 | PASS | c_T = c; abs(dv/c) <= 5.1e-32 / 6.2e-32 | — |
| G5 | PASS | lensing slip <= 5.9e-15 | — |
| G6 | PASS | outer globular clusters; L* >= 21.7 / 22.9 pc | — |
| G7 | PASS | no dark-matter particle; cold dark energy is a field component | — |
| G8 | PASS | health H1-H3; light-cone criterion A FAILS printed beside | — |
| G9 | PASS | alpha1 = alpha2 = 0; leaf tilt 1.7e-7 of bound | — |
| G12 | PASS | DR4 Milky Way curve; LFL1 chi2 7.72 / 7.01 vs halo 7.24 | — |
| G14 | PASS | CMB era; likelihood 3732.7558 vs LCDM 3732.7550 | — |
| G0b | **FAILS — POSTULATED** | frozen rule: rule 6's charge derived from the action's own clock flow; D_3 >= 1 needs 8.9683 / 9.8998 M_b vs the 5.41 M_b share; delivery D_3 = 0.08570 / 0.07770 (phase avg 0.0255 / 0.0234) | theory closed: no period functional exists (QW15, 39 thm); POSTULATE-P declared (P = tau*, A = 0.01692958116 / 0.01853029632, 2.720%) |
| G2 | **FAILS (standing) / WAITS (DR5)** | gamma_v in Arm A's band 1.1614-1.1814 / 1.1917-1.2267; DR5 table: PASS only SCREENED_EXCLUDED + in band + gamma_hat-1 > 3 sigma_b | DR4 label UNDECIDED (z_A +0.380/+0.598); sigma_b 0.0629 / 0.0572; needs <= 0.0458 / 0.0525 for a boost-side label at today's gamma_hat; canonical floor 0.0412 > 0.0269 |
| G10c | **FAILS — NO-DATA** | 105-HUD median upper 95% end >= -0.10 AND AGC 114905's +2 sigma end >= -0.10; >= 12 admissible resolved-HI HUDs | HUD median -0.422 [-0.502,-0.285] / -0.459 [-0.540,-0.323]; AGC 114905 -0.658 / -0.697; 10 strict / 11 permissive; resolved cubes read deeper (-0.79 / -0.83) |
| G11a | **FAILS — UNIVERSAL (NO-GO)** | every radius group within 2 sigma and chi^2 p >= 0.01 at CENTRAL in every R_3 variant | 0.5-1.1 Mpc short +0.077 / +0.074 dex (3.3 / 3.2 sigma); 1.3-2.7 Mpc over -0.671 / -0.673 dex (15 sigma); chi^2 547 / 549 on 48 dof; universal supply ceiling A/F 0.780043 < m_min 0.836789 / 0.787286; v2 table reading FAIL 1/4 (QW17) |
| G13a | **FAILS** | ZN4 G-OUT-M3 Z; abs(Z) <= 2 in both h cells | Z +4.408 / +4.074 (KiDS-1000); shape passes, level +0.239 / +0.252 dex; six normalizations dead |
| G15 | **CANNOT BE DECIDED** | D15 label: LAW_FIRST_EXCLUDED -> PASSES, SCREENED/BOTH -> FAILS | DR4 label UNDECIDED; DR5 not before end-2030 |
| G16 | **NOT DECIDED** | D16 kill-only bracket: d >= 3 scalar / p < 0.0027 vector; no PASS without an equation fixing the round shape (G16-P) | DPS1 24 accelerations unblind (B1 NO), not independent (B2 NO); R1 excluded both footings (chi^2/N 11.94-13.35 / 11.96-13.39, p <= 8.8e-47) |

## 2. Live check of the four registered deciding datasets (2026-12-14)

- **D15 (DR5) — absent, dated.** ESA: DR5 "not before the end of 2030". DR4 landed 2026-12-02
  and was processed (G15 UNDECIDED; unreachable at any N at the filed gamma_hat).
- **D16 — absent.** No blind independent pulsar-acceleration sample; public samples remain
  Donlon-lineage. A 2026-11-10 Gaia snail-shape K_z paper (arXiv:2611.13837) predates DR4 and
  uses DR3-era data — not D16 (ii).
- **D13-B — absent.** eRASS1 weak-lensing products on the web are the KiDS-1000/DES-Y3/HSC-Y3
  mass-calibration profiles (same surveys, inner radii), not an independent outer 1.42-3 Mpc
  shear profile on the 109-cluster G-OUT-M3 sample.
- **D10c — absent.** No processed VLA 17A-210 cubes; AGC 198596 unrecoverable in the Gault
  archive; N_strict_max = 11 vs floor 12.
- **One new adjacent datum, not D11a:** arXiv:2612.18036 (Li et al., submitted 2026-12-11),
  "It's only a paper MOND: flat megaparsec-scale rotation curves as an artifact of photometric
  isolation". DESI DR1 BGS spectroscopic isolation + DES Y3 / DECADE lensing: spectroscopically
  isolated galaxies have declining rotation curves (slope b = -1.43 +- 0.55 x 10^4 km^2 s^-2,
  2.6 sigma); NFW preferred over SIS at 6.1 sigma (full fit), SIS rejected at 4.5 sigma in the
  outer interval 0.3-1 R/Mpc; dense environments show flat/rising curves (+0.68 +- 0.44);
  LOW-HIGH slope difference -2.04 +- 0.64 (3.2 sigma); injecting KiDS-scale photo-z errors
  into the spectroscopic sample flattens the curve (paired slope difference 3.2 sigma) and
  75.5% of the noisy-branch "isolated" lenses fail the spectroscopic isolation criterion.
  **Bearing on G11a:** G11a's datum is B21's raw ESD around photometrically isolated lenses
  at 0.5-1.1 and 1.3-2.7 Mpc, the range B21's own mocks flagged as raised ~30% by photo-z
  errors. The paper is not the registered D11a (not KiDS-Legacy/Euclid; not KRR1's bins) and
  it cuts BOTH ways: it attacks the photometric-isolation outer signal, and its SIS rejection
  is a rejection of the flat (MOND-like) outer curve form B shares. It is recorded here as
  information for a selection-channel lane, not as a word mover.

## 3. One mechanism per remaining row, with the number to beat and the kill

| row | mechanism left | the number it must beat | the kill | price |
|---|---|---|---|---|
| G0b | none in class: the theta-sector has no period (QW15 `no_period_functional`, every P > 0 realised); amplitude A = Q_req/tau* is a declared postulate | D_3 >= 1 vs delivered 0.0857 / 0.0777 (11.7x / 12.9x short); phase avg 39.2x / 42.7x short | the frozen rule demands action data; a postulate is not action data (QW17 P8) | an owner re-registration of G0b's criterion (dated, before a number); then the word is whatever the new rule says |
| G2 | DR5 label; the model side is met (asymptote 1.177377080 / 1.212800198 BAND-IN, 19/20 seeds; kernel fork K-AQUAL vs K-ROUTEA named) | sigma_b <= 0.0458 / 0.0525 for a boost-side label at today's gamma_hat; <= 0.0538 / 0.0639 for a label if truth is Newton/anchor; canonical floor 0.0412 must fall below 0.0269 | DR5 table: PASS only SCREENED_EXCLUDED + in band + gamma_hat-1 > 3 sigma_b | data wait (DR5 <= end-2030) |
| G10c | a 12th admissible resolved-HI HUD incl. AGC 198596; AGC 114905's primary distance | HUD median upper 95% end >= -0.10 (today -0.422 / -0.459); AGC 114905 +2 sigma end >= -0.10 (today -0.658 / -0.697) | resolved cubes read deeper (-0.79 / -0.83): the reading is not a single-dish artefact (RHC1) | data wait (processed VLA 17A-210 / new HUD sample) |
| G11a | selection-channel audit on a spectroscopically isolated lens sample (Li et al. 2026-12-11 is the live ingredient) | 0.5-1.1 Mpc within 2 sigma (today +0.077 / +0.074 dex short) AND 1.3-2.7 within 2 sigma (today -0.671 / -0.673 dex over) with chi^2 p >= 0.01, CENTRAL, every R_3 variant | supply: universal A/F 0.780043 < m_min 0.836789 / 0.787286 (1.0728x / 1.0093x); table reading fails V2-B/C/D | lane (selection) + data wait (D11a: KiDS-Legacy or Euclid raw ESD, KRR1 bins) |
| G13a | independent outer shear D13-B on the same 109 clusters (survey other than KiDS-1000) | abs(Z) <= 2 in both h cells (today +4.408 / +4.074); level +0.239 / +0.252 dex | six normalizations dead (share, member fraction, projection, outer profile, IMF, 2-halo); share as one number fails Planck (+908.9 / +900.2 at X=7) | data wait (D13-B) |
| G15 | DR5 label | sigma_b <= 0.0538 / 0.0639 if truth is Newton/anchor; sigma_b <= 0.0269 / 0.0320 for a label wherever gamma_hat lands | no sigma_b at all yields PASS at the filed gamma_hat (the interval is empty); alt PASS edge sits on the data-disfavoured content (LR 49/79) | data wait (DR5) |
| G16 | a blind, independent pulsar-acceleration sample (or a DR4 K_z not RKZ4's source) | kill-only: d >= 3 scalar / p < 0.0027 vector; a PASS needs G16-P (an equation fixing the round shape) | DPS1: B1 blind NO, B2 independent NO; R1 excluded both footings | data wait (D16) + an owner decision (G16-H vs G16-P) |

## 4. What was verified while writing this ledger

- QW17_ONE_SHOT re-run against its own frozen build script: `QW17_ONE_SHOT BUILD OK`
  (61 theorems, non-standard axioms 0, 0 sorry; twins 8/8 rejected on content; controls 6/6;
  results ok=True; words POSTULATE-DECLARED / G11A-V2 FAIL (1/4) / HARNESS-SEALED four specs,
  delivered 0/4). The first captured run's BUILD FAILED read a stale axiom line.
- The seven staged deletions in the shared index are index-only (worktree blob equals HEAD for
  every one); nothing is lost by a pathspec reset.
- The four registered datasets: live check above, none delivered.

## 5. The honest bottom line

Completion of the card = the 10/5/2 table with every row's word and deciding fact printed.
That is what exists. The remaining 7 words cannot move without: DR5 (G2, G15; <= end-2030),
D16 (G16), D13-B (G13a), D10c (G10c), D11a (G11a), and an owner re-registration (G0b; and
G11a if its frozen universal text is ever replaced). The two computable closers (a1 projected
grade; second invariant at matched u) cannot move a gate word; they close open questions only.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
