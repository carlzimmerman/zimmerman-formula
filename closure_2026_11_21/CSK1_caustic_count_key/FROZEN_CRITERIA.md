# CSK1 FROZEN CRITERIA: the caustic-count key against the SLR1 sheet

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Scratch TEST lane, untracked (commit freeze until Gaia DR4);
nothing committed or pushed. Cold dark energy is a gravitating field component, never a particle. Footings canonical
(a0 9.3603e-11) and alt (1.1312e-10), never pooled. Frozen 2026-11-21 before any graded number of this lane.

## 0. What was read before freezing (disclosed)

- SLR1 `REQUIREMENTS.md` (sha256 e5ee23e7..., matches SLR1 `SEAL.md`), SLR2b `FROZEN_CRITERIA.md`, `AMENDMENT_A1.md`,
  `RESULT.md`, `slr2b_screen.py`; NED2 `FROZEN_CRITERIA.md` (gates table, sections 4-5), `AMENDMENT_A1.md`, `RESULT.md`
  (kill map, audit list); XJ1 `RESULT.md` and its dated notes; XJ1R `RESULT_BLIND.md`; SRH1 `RESULT.md` head; SRH1R
  label table; RRG1 `RESULT.md` head; `xj1_lens4.out` (G4 lines for Ec2 / Ec3).
- Record numbers therefore already seen: XJ1's caustic ratios (R_2 0.68 R_fold at z 0, 0.60-0.65 at z 2.2-4.4; R_3 0.535,
  0.47-0.51; R_4 0.448, R_5 0.389; at z 2.2 0.405 / 0.350; R_3 smallest 0.446-0.480 over z 0-2.7), and one shell file
  (canonical log M_b 10: R_2 / R_fold = 54.64 / 80.65 at z 0.3 and 20.25 / 31.02 at z 2.2). SRH1's edges E1 0.722 /
  0.725 and E4 1.004 / 1.050 were built on FZS1's rescaled junction with constant f. Under XJ1's exact junction the
  KiDS gate G4 passes at every radius down to 0.5 R_fold (`xj1_lens4.out`: Ec2 / Ec3 PASS on both footings) and SRH1R
  finds G4 cannot see f at all. These facts shape section 5 below and are stated here, not hidden.
- So the primary word on the sheet's edges is close to foreseeable from record numbers (expectation, section 9).

## 1. The key, and the closed-class question

**Key KC(k).** A shell of cold dark energy switches from falling (stiff, reference layout) to standing (the law's layout,
unscaled) once it has passed through the centre k times. In the harness this is a settled surface:
R_set(z, M_b) = R_k(z, M_b), the largest current radius among shells with at least k centre passages, read from XJ1's
shell runs (`closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells/` for k = 1-3 and `shells45/` for
k = 4, 5; FLD1's shell code with a passage counter; z_i 10, N 2400; every mass log M_b 6.5-12; read-only).
f_k(z, M_b) = R_k / R_fold from the same run. Count, no fitted constant; k in {2, 3} graded; k = 1, 4, 5 reported.

In NED2 / SLR2b terms: mu_K -> F(n_c), n_c the shell's passage count, F = F_stiff (>= 8.89e6 per Mpc) for n_c < k and
F_soft (1.00 / 0.765 per Mpc) for n_c >= k (STEP, the most lenient soft value, as SLR2b / NED2).

**How it relates to SLR2b's K2-N (orbits since the latch).** K2-N: sigma = integral of sqrt(G rho) / 2 pi along the
BARYON flow since the gas first converged; graded as a self-similar surface R_set = q R_ta, any q. KC(k): the cold
shell's own number of centre passages, which is a discretised orbit count of the infalling cold shell itself (k passages
<-> between k - 1/2 and k + 1/2 radial orbits since its turnaround). Same family (an orbit count, self-similar, no
constant beyond the integer), different realisation: its surface is tied to the caustics of the actual shell flow, not
to a fixed fraction of R_ta.

**Frozen test for ALREADY CLOSED.** Compute r_K2N = min_KiDS [R_ta/R_fold](0.3) / max_forest [R_ta/R_fold](2.2-2.8)
(SLR2b's K2-N statistic, KA2 below) and r_k = min_KiDS f_k(0.3) / max_forest f_k(2.2-2.8), same masses and redshifts.
If |r_k / r_K2N - 1| <= 0.05 for k = 2 and k = 3 on both footings, the caustic surface IS SLR2b's K2-N surface and the
lane word is **ALREADY CLOSED (SLR2b K2-N, FAILS AT H7 / H9; NED2 "orbits" 17 of 17)**: the lane stops there and
reports only that test. Otherwise the key is graded below as its own surface.

## 2. Gates applied (as SLR2b / NED2 apply them to keys) and how each is computed

Masses and redshifts as SLR2b: KiDS lenses log M_b 10.75, 10.9, 11.0 at z 0.3; forest LENIENT log M_b 10.0 at z 2.2,
2.5, 2.8 (graded), STRICT log M_b 8.0-11.0 step 0.5 (reported); RC100 at z 2.29. Interpolation in mass: log-radius
linear in log M_b between run masses (SLR2b's rmass); in z: linear in the series after sorting on z (SLR2b's at_z).

| row | computation for KC(k) | decides |
|---|---|---|
| S4 (section 4) | the key is a passage count of the cold shells: not Q - 1, not theta, not acceleration, not Pi, not time-only, not the sector's density, not potential depth, not a measured host property, not a multiplier switch, not late warmth, not a coupling, not a medium, not a supply route, not a listed FA3 kernel. It is closest to K1 (continuation past the fold, never graded). Stated by hand | label if a section-4 key is named |
| W1 early (H1, H2, H3, H13) | n_c = 0 on FRW, at BBN, the CMB and in the dark ages (no shell has turned around, let alone crossed): F = F_stiff >= 8.89e6 (closed form) | pass / fail |
| H4 seeds | linear phase n_c = 0 (closed form). Inside a collapsed minihalo n_c >= k once it virialises: law-on there; QSG2's law-on line (>= 5.6e3) vs F_soft reported, NOT GATED (as NED2) | pass in linear phase |
| H5, H6, H7lin | linear web n_c = 0: S = 1, D / D_ref = 1 exactly (closed form; KA3 of SLR2b is not re-run) | pass |
| W1 galaxy (KiDS soft region; SPARC; Saturn) | soft only inside R_k. SPARC: XJ1 / XJ1R containment (0 of 175 last points beyond R_2 or R_3) read from the record. Saturn: deep inside R_k, n_c >> k: soft. KiDS soft region (30 kpc to E4 R_fold(0.3)): soft only to R_k; booked under H9 (it is the same condition) | as H9 |
| **H7** (forest) | max over forest masses / redshifts of f_k <= E1 (0.722 / 0.725) | FAILS AT H7 if exceeded |
| **H9** (KiDS) | min over KiDS masses of f_k(0.3) >= E4 (1.004 / 1.050) | FAILS AT H9 if short |
| H8rc (RC100) | min over log M_b 8.0-12 (run masses) of f_k(2.29) >= 0.391 | FAILS AT H8rc if short |
| H8 SPARC, H10 | as W1 galaxy | reported |
| H11 Bullet | as form B: the count is collisionless (shells pass through); not computed | NOT GATED |
| H12 health | the count is defined only on a multi-stream description; the single-valued clock breaks at the fold (COL1) and the action gives no equation behind it. Stated by hand | NOT SCREENABLE (multi-stream equation) if no other row fails |
| H14 | no exchange: unaffected | pass |
| W2 | a switch on where charge stands does not change the charge or the delivered 1.06; CSD1 (flow delivers 1-12 % inside the caustic) and RRG1 (rearrangement inside R_ta suffices; no mechanism) cited | unanswered -> PARTIAL (W1 ONLY) at best |
| W3 | barrier in W, not K: untouched | stated |

## 3. Label rule (per footing, per k)

Order: S4, then the computed H rows in sheet order (H1-H6 by closed form, H7, H8rc, H9), then H12, then the walls.
- A section-4 key: **S4 (<class>)** (not expected).
- A computed failure: **FAILS AT <first failing row in sheet order>** with its number. If both H7 and H9 fail, the
  word is FAILS AT H7 / H9 (SLR2b's pair form).
- No computed failure, H12 not screenable: **PARTIAL (W1 ONLY); H12 NOT SCREENABLE (multi-stream equation)**.
- **PASSES THE SHEET** only if every reached row passes AND W2 and W3 are answered (they are not: so not reachable here).
- **NOT EXPRESSIBLE (<missing>)**: if the shell tables cannot give f_k at the gate's masses / redshifts.
- **ALREADY CLOSED**: section 1's test.

## 4. Known answers (all must pass, else NO VERDICT for the rows they guard)

- KA1 (SLR2b KA1): R_fold canonical from FLD1's run files: log M_b 9.4 -> 62.17 / 21.26 / 7.59 kpc and 10.9 -> 196.86 /
  67.56 / 24.51 at z 0 / 2 / 4 (|d| <= 0.01 kpc).
- KA2 (SLR2b's dead key, H7 / H9): SLR2b's K2-N ratio min_KiDS [R_ta/R_fold](0.3) / max_forest [R_ta/R_fold] = 0.847
  on both footings (+-0.002, SLR2b prints 4 decimals: 0.8470 expected), against E4 / E1 = 1.391 / 1.448: NO WINDOW,
  FAILS AT H7 / H9.
- KA3 (SLR2b's partial, K2-T bound): FLD1 z_i 30 run, log M_b 10.45, canonical, Delta t* = 2.25 Gyr: f_ub(0.3) = 1.77,
  f_ub(2.29) = 0.48, max f_ub(2.2-2.8) = 0.59 (+-0.01; SLR2b RESULT) -> the cell passes all three edges.
- KA4: the shell files' first five series columns equal FLD1's stored series (XJ1's own check, re-run here: max rel
  dev <= 1e-9), and R_1 / R_fold = 1.000 at every tabulated z (R_fold is the first caustic).
- KA5: XJ1's printed caustic ratios: R_2 / R_fold at z 0 within 0.675-0.685 and R_3 / R_fold within 0.530-0.540 for log
  M_b 9.4-12 on both footings.

## 5. Second reading (frozen now, reported beside the label, never replaces it)

The sheet's E1 / E4 belong to FZS1's rescaled junction at constant f. KC(k) carries XJ1's exact junction (law unscaled
inside R_k). For that layout the record has direct grades with the key's own R_set(z, M): forest at flux level (XJ1
build B Ec2 / Ec3; XJ1R blind SEc2 / SEc3) and KiDS G4 (`xj1_lens4.out`). Second word per footing and k:
**H7 / H9 MET ON THE RECORD'S EXACT-JUNCTION GRADES** if the forest labels are HOLDS in both builds and G4 PASS (with
FRAGILE carried), else **H7 / H9 NOT MET ON THE RECORD'S EXACT-JUNCTION GRADES (<which>)**. BJ1 (charge-conserving
junction: FAILS THE FOREST for every caustic) is reported beside it. This is a read of record numbers, no new compute.
It is what NED2's audit item 2 asked for ("the forest at flux level and KiDS with the key's own R_set(z, M), not
constant-f edges").

## 6. MUTATE (each must change its stated thing)

- MU1: k = 1 (the fold): the primary word must change from the k = 2 word (f_1 = 1.000 > E1 at the forest).
- MU2: R_k read at 3.1 - z for the forest and KiDS reads (SLR2b's M1 device): r_k must move by >= 10 %.

## 7. Compute

One script `csk1_grade.py` (`nice -n 19 python3 -I -B`), reads only; writes `csk1_grade.out` / `.json` in this folder;
twins via CSK1_MUTATE=MU1|MU2 -> `csk1_grade_MUTATE_<id>.out/.json`. Seconds. Relative to this file: REPO = parents[2].

## 8. What the lane cannot say (stated in advance)

Nothing about formation (whether the clock's flow reaches the layout: NED5, CSD1, BJ1); the caustic radii come from
FLD1's reflecting-centre device behind the fold, where the action gives no equation (COL1); no health; W2 / W3 not
answered; the integer k is a choice among 2-4 on the record.

## 9. Expectation before numbers

ALREADY CLOSED test: r_k differs from 0.847 by more than 5 % (85 %): not the same surface. Primary word on the sheet's
edges: FAILS AT H9 for k = 2 and 3 on both footings, forest side met (85 %). MU1 flips to FAILS AT H7 (90 %). Second
reading: H7 / H9 MET (FRAGILE) (80 %).
