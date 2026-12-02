# AST1 result: Astra's ideas against the Gaia DR4 wide-binary result

Everything here that is compared with or fitted to DR4 is POST HOC and INFORMATION ONLY. No line says the data confirm or support a theory; nothing is adopted. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Criteria `FROZEN_CRITERIA.md` (commit 29a77d5f76) were committed alone before any number below. Code `ast1_run.py`; outputs `ast1_results.json` / `.out`; error twins `ast1_results_MUT_E{1,2,3}.*`. DR4 inputs: the registered primary catalogue (7,416 pairs) and DP8's registered r_b code, read-only; K1 reproduces DR4HIS1's W5 rows to 4 decimals.

Provenance note: the 2026-09-04 support brief and its addendum (`hunt_2026/SUPPORT_BRIEF_FOR_ASTRA_*`) were written by a Claude session for Astra; they are counted here because the brief lists them with Astra's work, and are marked "brief to Astra". Astra's own work is the AZ lanes, the September idea lists, the sol61 CE-FM audits and `campaign_fresh_gravity_astra/`.

## Top five

1. **One screen length cannot serve the binaries and the outer globulars (T3, Astra's CE-FM-076 proxy).** Idea: Astra's joint globular + dwarf profile of a single screen length L. Re-implemented and replayed to 1e-8 (K3). In the same proxy, the length that leaves a 1.25 Msun pair half-screened at 10 kAU is L_WB = 0.050 pc canonical / 0.048 pc alt; at that length the three primary outer globulars pay Delta chi2 = +18.9 / +21.2 against their own best (L ~ 130 pc), on both branches. At the globulars' best length the binaries are screened to S ~ 1e-7. Dwarfs prefer the shortest L on the grid either way. Reading by the frozen rule: "a single proxy screen length short enough to leave the 5-30 kAU binaries unscreened costs the outer globulars >= 9 in chi2 (proxy, post hoc)". This sharpens X27 (L* >= 21.7 / 22.9 pc from the outer globulars). **Next step:** ARA6 (form B with its screen moved) must carry the outer-globular gate (Pal 4, Pal 14, NGC 2419) with v3s's own solves; a screen moved to 0.02-0.05 pc is about 500 times below that bound. Also for ARA3 family S (fixed screening length).

2. **The excess depends on mass more than any law in this record predicts (T1 by-product, unregistered).** T1 itself reads NOT DIAGNOSTIC (NO POWER): neither planted twin reached its line (P1 Delta -1.64, P2 -1.95; real Delta +3.03). But in the per-bin output the low-mass half (M_tot < 1.2535 Msun) has the larger r_b in 6 of 7 s-bins and 6 of 7 s/r_M bins. The inverse-variance mean difference (low minus high) is +0.061 +- 0.019 at fixed s and +0.053 +- 0.020 at fixed s/r_M. This statistic was not frozen; it is a post hoc observation. An acceleration-keyed law predicts zero difference at fixed s/r_M. A fixed-length screen predicts zero at fixed s. The bare law at fixed s predicts roughly 0.01 for this mass split (an estimate: the mass ratio of the halves is equivalent to a 1.3 times shift in s). The pattern fits a mass- or brightness-dependent systematic, for example underestimated proper-motion noise for faint low-mass stars, or companion contamination that rises toward low mass. Contamination can only raise the ratio. **Next step:** the contamination / sigma_sys and VET1 lanes should check the excess split by mass and by G magnitude before any law reads its shape. ARA5 should report its fits per mass half.

3. **The coherence-length idea (brief to Astra 09-04 §E-§G, now the A14 chain) against the binned excess (T2).** The 09-04 table compared with 1 + r_b (DR4HIS1 S7 convention), chi2 over 7 bins with no offset:
   - xi = 0.04 pc: 15.2
   - xi = 0.05 pc: 16.8
   - xi = 0.07 pc: 19.8
   - xi >= 0.3 pc: 27.5
   - the unscreened law as scaled in that table: 49.2
   - Newton: 27.7

   The 5-7 kAU bin is the largest pull for every screened row (+2.35 to +3.19). The A14 chain's own templates (DR4HIS1 W5) give xi-hat 0.0243 / 0.0268 pc, on the grid's Solar-System floor, chi2 14.3 / 13.1. The pooled reading is above the chain's ceiling and is not a kill (P6). The same brief's cuspy-core host (§G, xi >= 0.8 pc) predicts Newtonian binaries, which sit +2.67 / +2.99 sigma_tot below the fit. Its smooth-core two-length host is the only branch of the idea that the data leave near. **Next step:** compute the smooth-core host's (sixth-order, two lengths) Solar monopole and quadrupole at xi = 0.024-0.05 pc, the region the binned excess points to and where the brief's Gaussian numbers already exceed both Solar bounds (quadrupole 4.5 / 5.4 times at 0.02 pc, 1.12 / 1.32 at 0.03; Saturn monopole 3.4 times at 0.03 pc). Hand to ARA3 (family K, kernel shape, with gate G1).

4. **A mass-scaled screen needs p close to 0.45, and Astra's native-stiffness result says p_mass < 1/4 (AZ41, with FN6's seal).** DR4HIS1 S5 scores the FN6 window by its seal. On canonical every point is EXCLUDED (3.2-4.2 sigma_tot). On alt only the two p = 0.45 points are CONSISTENT (1.75 and 1.05 sigma_tot); all p <= 0.40 points are EXCLUDED. AZ41 derives p_mass = (q-3)/(4q-6) < 1/4 for v3s's native power-law stiffness, and a Vainshtein radius scales as M^(1/3). Both sit in the region DR4 excludes on both footings. **Next step:** AZ43 (Astra's FN6 robustness grid, in progress, uncommitted batch outputs) should report whether any canonical cell at p = 0.45 passes the five static gates. ARA3 family E (Vainshtein / k-mouflage) should carry the M^p exponent as a gate.

5. **The kappa-tied filter length is the length the chain's reading lands on (T4, a number, no label).** Astra's AZ1 and KT25 key the filter to the system, xi = (1/2) r_M. For the DR4 pairs the median is 0.0216 pc canonical (16-84 %: 0.0177-0.0261; 4.5 kAU) and 0.0197 pc alt (0.0161-0.0237; 4.1 kAU). That is 0.89 / 0.73 times the chain's xi-hat (0.0243 / 0.0268 pc, on the floor). It puts 73 % / 95 % of pairs below the A14 Solar floor. The same rule puts the Sun at xi = 0.0193 / 0.0176 pc, also below that floor. KT25 recorded on its own Gaussian filter: canonical Cassini passes, alt fails at 1.06 times. T1 cannot separate a per-pair length from a fixed one with 7,416 pairs (no power). **Next step:** ARA5's M3 scan (r_s 0.3-8 kAU) should be read at r_s = (1/2) r_M per pair, with no free parameter. Hand to ARA5, and to ARA3 family S as a fixed-coefficient member.

## Class counts (27 rows)

| class | rows |
|---|---|
| SHARPENED BY DR4 | 9 (A1, A2, A4, A5, A8, A9, A14, A24, A26) |
| TESTABLE TONIGHT (run here) | 3 (A3 = T2, A6 = T1 + T4, A17 = T3) |
| TESTABLE, NOT RUN HERE | 1 (A18: CFG816 / CFG825 R statistic, a once-only registered run that belongs to the chain) |
| NEEDS NEW DATA | 3 (A16, A21, A25) |
| NOT TOUCHED BY DR4 | 9 (A10, A11, A12, A13, A15, A19, A20, A22, A23) |
| ALREADY DEAD IN THE RECORD | 2 (A7, A27) |

## Full table

| id | where | claim | already tested? | what DR4 does | class |
|---|---|---|---|---|---|
| A1 | brief to Astra, `hunt_2026/SUPPORT_BRIEF_FOR_ASTRA_2026-09-04_ADDENDUM.md` l.20-24 | the static limit must carry a length xi, 0.1 pc << xi <= 200 pc; binaries then Newtonian | Arm C / A13 (gamma 1.000) | z_C +2.67 / +2.99 sigma_tot above 1.000: not a kill, not consistent (DR4HIS1 P5) | SHARPENED |
| A2 | same, l.33-46 (f27) | large xi: Gaia gamma_v = 1.00, outer globulars Newtonian | as A1 | as A1; the globular half is unchanged by DR4 | SHARPENED |
| A3 | same, l.141-175 (f29 table) | xi 0.045-0.1 pc keeps the boost at 20-30 kAU, knee moves to 15-20 kAU | superseded by A14 (b)/(c) templates | T2: chi2 15.2 / 16.8 / 19.8 / 27.5 (xi 0.04 / 0.05 / 0.07 / >= 0.3 pc), law row 49.2, Newton 27.7 | TESTABLE TONIGHT (run) |
| A4 | same, l.222-247 (f30) | cuspy core: xi >= 0.8 pc, Newtonian binaries; smooth core (two lengths) keeps the window | partly: A14 chain = smooth branch | cuspy branch: +2.67 / +2.99 sigma_tot from 1.000; smooth: P6 above ceiling, not a kill; xi-hat on the floor 0.0243 / 0.0268 pc | SHARPENED |
| A5 | `hunt_2026/SUPPORT_BRIEF_FOR_ASTRA_2026-09-04.md` l.66-68 | Cassini <-> wide-binary lock: DR4 is the experiment (band 1.16-1.23 vs 1.00) | f23 / f24 quadrupole 6-9 times; ARA1 tonight | DR4 lands between (1.1375 / 1.1575): Arm A not falsified (+0.46 / +0.65 sigma_tot below floor), Newton 2.7-3.0 sigma_tot below; ARA1 confirms the lock on the bare kernel | SHARPENED |
| A6 | `astra_goal_2026_11_03/P2/STATUS.md`, AZ1; KT25 | filter length keyed to the system, xi = kappa r_M | AZ1: alt Cassini 1.057 FAIL, canonical 0.48; KT25 canonical passes | T4: median xi 0.0216 / 0.0197 pc vs xi-hat 0.0243 / 0.0268; T1 cannot tell per-pair from fixed (NO POWER) | TESTABLE TONIGHT (run) |
| A7 | P2/STATUS.md, AZ9-AZ13 | resolvent filters (first, squared) | AZ12 Saturn Z = 6.98 / 11.33 FAIL; AZ13 canonical SPARC FAIL | no change | ALREADY DEAD |
| A8 | `astra_goal_2026_11_05/AZ41_native_screening/README.md` | native stiffness gives p_mass = (q-3)/(4q-6) < 1/4; no native source for FN6's p 0.30-0.45 | NO VERDICT (derivation screen) | FN6 window: canonical EXCLUDED, alt only p = 0.45 CONSISTENT (S5): the needed p moves further from 1/4 | SHARPENED |
| A9 | `AZ43_fn6_robustness/README.md` | FN6 canonical robustness over p 0.25-0.5 | IN PROGRESS; 42 batch_verified files uncommitted | DR4 says only p near 0.45 matters (alt); the canonical window had no p = 0.45 cell | SHARPENED (lane unfinished) |
| A10 | `AZ31_w2_graded_radius/README.md` | v3s Solar Q2 at the graded radius PASS both (L* 24 pc); screening-off mutant 3.9 / 4.3 times the band | yes | Solar System only; feeds ARA6: with the screen off the Solar Q2 rises to about 4 times the band | NOT TOUCHED |
| A11 | `AZ37_moving_sun/README.md` | moving Sun: exact GR branch, downstream focusing, NO VERDICT | yes | none | NOT TOUCHED |
| A12 | `AZ34_switched_relativity` | six relativity tiles regraded on v3s | yes | none | NOT TOUCHED |
| A13 | `AZ40_canonical_coupling` | a0 / kappa from the action: NO VERDICT, no reopen condition met | yes | DR4 does not measure kappa (the shape lanes fit it) | NOT TOUCHED |
| A14 | AZ33 / AZ34 board tables l.40 | "Gaia DR4 wide binaries (Dec): open" | n/a | the tile now has a post hoc number (1.1375 / 1.1575, no registered label yet) | SHARPENED |
| A15 | `AZ42_a0z_carrier` | a0(z) carrier NOT EVALUABLE | yes | none | NOT TOUCHED |
| A16 | `campaign_fresh_gravity_astra/README.md` (AFG-003) | a0 evolution must leave a line-shape signal | proof only | needs IFU spectra, not Gaia (a fetch needs the owner's approval) | NEEDS NEW DATA |
| A17 | `sol61_push/ASTRA_TO_CLAUDE_FINAL_MILE.txt` l.316-372 (CE-FM-076) | one shared screen L for globulars and dwarfs: best 30 / 29 pc isolated, 19 pc with external field, tension 8-10 | replay of CFG820 / CFG821 | T3: unscreening the binaries costs the globulars Delta chi2 +18.9 / +21.2 | TESTABLE TONIGHT (run) |
| A18 | same, l.130 (CE-FM-070) and l.876 | CFG816 = CFG825 R-statistic scoring audit (positive monotonicity label holds under shuffles) | DR4HIS1 P9: R result file absent | the once-only G14 run is the chain's; not touched | TESTABLE, NOT RUN HERE |
| A19 | `ASTRA_CRISPY_IDEAS.md` C02, C05, C35, C36, C39 | constraint count, physical PPN parameters, tensor waves, non-tensor radiation | proposals | relativistic completion: DR4 has no bearing; ARA1 / ARA2 carry the question | NOT TOUCHED |
| A20 | same, C01 / C09 | remove the activation dead zone at zero field | proposals | wide binaries sit in a nonzero Galactic field; no DR4 observable | NOT TOUCHED |
| A21 | `FRESH_AND_CRISPY_ASTRA_IDEAS.md` F08 | phantom-force covariance from discrete stars in an external field | proposal, never computed | could predict extra velocity scatter, but no prediction exists; DR4 per-star columns need GO VET1 | NEEDS NEW DATA |
| A22 | `BOLD_INVERSE_CRISPY_ASTRA_IDEAS.md` I10 | three-wavenumber null of the heat filter in a uniform field | proposal | the heat-filter law is A14's; its xi-hat sits on the Solar floor; the null itself is not a DR4 quantity and was never computed | NOT TOUCHED |
| A23 | `ASTRA_CRISPY_IDEAS.md` C32, C29, C31 | 3D disc external-field response; filter length vs a0(z); Local Group turnaround | proposals | no computed prediction; DR4 MW rows read NOT DIAGNOSTIC | NOT TOUCHED |
| A24 | `ASTRA_GOAL_2026-11-05_HANDOFF_LANES.md` l.70; `ASTRA_HANDOFF_2026-11-04_FINISH_PUSH.md` l.20 | DR4: score CW1, D2 law-first rows, FN6 window | DR4HIS1 S4 / S5 | CW1 PQ (bare law) -0.24 / -1.04 sigma_fit; FN6 as A8 | SHARPENED |
| A25 | `astra_goal_2026_11_03/P5/STATUS.md` | MW: law overshoots K_z by 4.7-6.6 sigma; miss set by baryons (KT13) | yes | DR4 MW rows NOT DIAGNOSTIC; the DR4 vertical-force lane (KZD1) needs its own fetch | NEEDS NEW DATA |
| A26 | T1 by-product (this lane) | excess larger for low-mass pairs | new, unregistered | +0.061 +- 0.019 (fixed s), +0.053 +- 0.020 (fixed s/r_M), post hoc | SHARPENED (observation, no rule) |
| A27 | `astra_goal_2026_11_03/P3`, AZ18-AZ30 | dynamical selection of kappa (moduli, curvature, critical response) | each selection FAIL | DR4 does not fix kappa | ALREADY DEAD |

## Test outcomes, plain

- **T1 (mass split, self-similar versus fixed length):** NOT DIAGNOSTIC (NO POWER). Power twins P1 Delta -1.64 and P2 -1.95 both missed their lines (<= -4, >= +4). Real Delta +3.03 (D_s 14.44, D_x 11.41, 7 bins each). The x-binning is footing-independent by construction (r_M(M*) = 8.91 kAU canonical, 8.11 alt; bin membership the same).
- **T2 (09-04 coherence-length table):** chi2 printed in A3; history, no verdict word. The convention 1 + r_b against the table's gamma_v is the session's choice.
- **T3 (one screen length, Astra's proxy):** Delta chi2_GC +18.90 canonical, +21.16 alt (both branches), at L_WB 0.0501 / 0.0478 pc; the frozen reading above applies. Proxy, not v3s's own solve.
- **T4:** numbers in top-five item 5.

## Checks and twins

- PASS: K1 (DP8 path equals DR4HIS1 W5), K2 (table interpolation), K3 (Astra's run_076 replay to 1e-8, both footings, both branches), K4 (x-binning at M = M* equals s-binning).
- FAIL as frozen: P1 and P2 power lines. That is why T1 is NO POWER, and the run exits 1.
- Error twins: E1 (table shifted one column) caught by K2. E3 (Astra's screen table shifted one entry) caught by K3. E2 (sign of Delta flipped) is NOT caught as a separate failure: the power lines already fail without it. It flips Delta's sign, as expected (+1.64 / +1.95). Two planted errors were caught, as the criteria require.

## Astra's uncommitted work that looks finished (listed only, nothing committed)

- `campaign_fresh_gravity_astra/stage_31` to `stage_43`: each has a README and `COORDINATOR_VERIFICATION.json`, plus coordinator and independent-audit folders. They are fluid and lifespan existence results, not touched by DR4. The top-level `CONTRACT.md`, `README.md`, `run.py`, `run_001/manifest.json`, `run_002/manifest.json` and stage_02 to stage_08 audit files also show as changed or untracked.
- `astra_goal_2026_11_05/AZ43_fn6_robustness/batch_verified/` (42 files) and `mutate/` (7 files): mutation and grid evidence. The lane README says IN PROGRESS.
- `astra_goal_2026_11_05/AZ40_canonical_coupling/clock_repair/evidence/gradient/` (manifest, splines, stdout) and `inhomogeneous_cap/evidence/*/stderr.txt` (21 files).
- Evidence folders in AZ44 (main, repeat), AZ45 (batch_verified, contracts), AZ46 (about 900 files: raw, prepare, mock, fit), AZ47 (census, stream) and AZ48 (verified evidence, sampling, worker). Several have verified / repeat pairs. Every lane README says IN PROGRESS or pending, so these are evidence, not finished lanes.
- `sol61_push/` cold-sector runs (cold_pair_excitation, mechanism_reassessment, cold_merger_transport). Retired sector.

## What could not be checked

- A forward model from FN6's or the 09-04 table's 3D gamma_r(r) to the registered r_b. T2 uses the S7 convention instead, and a proper mapping is CW1 / XR22 work (ARA5's route).
- v3s's own solve for a moved screen against the outer globulars (ARA6's). T3 is Astra's proxy only.
- AZ43's canonical p = 0.45 cells (lane unfinished). The registered systematic error, the NSS-off rung and the stability ladder (absent in the release folder) are also unavailable. Every comparison here uses statistical errors only.
- Whether the low-mass excess (A26) is magnitude-driven. The catalogue has masses and distances but no G magnitudes, and this lane does no fetch.

kappa = 1/2 FITTED; footings never pooled; POST HOC, information only; adopts nothing.
