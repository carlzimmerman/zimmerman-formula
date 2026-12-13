# QW5_LENS_Q2 · SOURCES

Every record or sibling file read for this lane, with the commit at which it was read (branch main).
All are READ-ONLY; none was edited. Pins were taken with `git log -1 --format='%h %cs' -- <path>` at run
time. Paths are repo-relative.

## Wave and brief

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | 393f0a9049 2026-12-11 | the shared wave rules, words, commit discipline, the standing physics |
| qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md | 9bc6ee4169 2026-12-12 | the open list; this lane is its item "does the q2 < 0 central charge lift f_DM(<R_E) toward the data?" |
| qwen_4_push/AGENTS_2026_12_12/WAVE5.md | 6dfecff195 2026-12-12 | the wave-5 dispatch frame (cited through WAVE5_STATUS) |

## The member and its construction (read-only siblings)

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_12/QW5_Q2NEG/FROZEN_CRITERIA.md | 80f3c76946 2026-12-12 | the F2K34 family definition, the (K1)-(K5) conditions, the frozen battery thresholds, the q2 < 0 origin class |
| qwen_4_push/AGENTS_2026_12_12/QW5_Q2NEG/REPORT.md | 2b36579c6f 2026-12-12 | the F2K34 witness, its battery rows, the deeper q2 = -0.05 diagnostic (§8) |
| qwen_4_push/AGENTS_2026_12_12/QW5_Q2NEG/DEPARTURES.md | 2b36579c6f 2026-12-12 | D2 (the Z1a four-term fit is an estimator with an O(u^4) truncation bias), D8 (witness tie-break), D10 (footings never pooled) |
| qwen_4_push/AGENTS_2026_12_12/QW5_Q2NEG/QW5_Q2NEG_results.json | 2b36579c6f 2026-12-12 | `witness_table` (the A0 reconstruction targets) and `exact_class_member.table` (the S1 q2 = -0.05 row) |
| qwen_4_push/AGENTS_2026_12_12/QW5_Q2NEG/scripts/qw5q2_common.py | 2b36579c6f 2026-12-12 | imported READ-ONLY: `Cell`, `Basis`, `linear_member`, `battery`, `KNOTS`, `charge_factory` — the committed construction and battery |
| qwen_4_push/AGENTS_2026_12_12/QW5_Q2NEG/scripts/qw5q2_solve.py | 2b36579c6f 2026-12-12 | read for the exact call pattern (`Basis(..., grid=cell.grid_inner)`, `linear_member`) |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_results.json | 183b5fcafa 2026-12-12 | the stored q2 = 0 member coefficients `c_k` used as the baseline (through `qw5mvl_common.member_stored`) |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/DEPARTURES.md | 183b5fcafa 2026-12-12 | D4 (no general no-go for all q2 < 0 claimed by the prior lane) |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/QW5_CARRIER_NONHELD_results.json | 68a731632c 2026-12-12 | the annulus member control values read by the Q2NEG construction |
| qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/FROZEN_CRITERIA.md | fc09dd2e05 2026-12-11 | the carrier-first convention and the two-radius test definition (cited through QW5_Q2NEG) |

## The frozen estimator and data readers (read-only sibling)

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/FROZEN_CRITERIA.md | 19349cbf6b 2026-12-12 | the frozen estimator definitions (Sigma_dark, Sigma_bar, DeltaSigma, kappa, f_DM), the same-Lambda subtraction, the geometry, the MATCH/GAP/FAIL thresholds |
| qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/REPORT.md | fdebbb9ebe 2026-12-12 | the q2 = 0 member's numbers and the SLACS/X-COP words this lane compares against |
| qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/QW5_MEMBER_VS_LENS_results.json | fdebbb9ebe 2026-12-12 | the stored P1 medians (control B), the X-COP medians, the SLX1 frozen predictions |
| qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/scripts/qw5mvl_common.py | fdebbb9ebe 2026-12-12 | imported READ-ONLY: the projection/ESD (`sigma_dim`, `m2d_dim`, `lens_observables`), the constants, `kappa_bg`, `r_M`, `member_stored`, `law_profile`, the SLACS/MMR1 readers |
| qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/REPORT.md | 8868a98052 2026-12-12 | the same-Lambda background, the ray geometry, the cancellation, the `kappa_bg` value and the `Lambda` column |

## The record's physics and data

| file | pin | used for |
|---|---|---|
| astra_63_push/THEORY.md | fbb4b0d5be 2026-12-11 | `T = 1 + Q`, `g = G M T/r^2`, the non-held local system and the 99% certificate |
| astra_63_push/CLOSURE.md | 6d19b7f2a9 2026-12-11 | the carrier-first convention (cited through QW5_Q2NEG) |
| astra_63_push/compensated.json | 74fbabafbb 2026-12-11 | the record's shell edges, donor edges and the 10.75 tenths table — the `Q_rec` source |
| astra_63_push/compensated_results.json | 74fbabafbb 2026-12-11 | the six stored static records at log10 M_b = 10.75, z = 0.3 |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py | 2b49fa87e9 2026-11-29 | `node_params`, `M3` (the adopted-layout cold enclosed mass) |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz | 2b49fa87e9 2026-11-29 | the node grid (LMG, ZG) and the adopted layout parameters |
| closure_2026_11_10/SRH1R_blind_lensing_regrade/srh1r_model.py | d74922437a 2026-11-12 | the record's exact projection/ESD, imported read-only in the A3/C2 control |
| closure_2026_12_11/SLX1_strong_lens_fdm/slx1.py | 5ae71b2c0d 2026-12-11 | the frozen SLACS data medians 60.5% / 31.0% and the registered SLX1 predictions |
| closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json | ee2666f778 2026-12-11 | the 12 X-COP points (`r_kpc`, `Mb_tot`, `R = M_obs/M_B`, `yN`) |
| real_research/data/slacs_auger2009_lenses.tsv | f33d4e86a9 2026-09-03 | the 70 Auger+2009 SLACS lenses (`R_E`, `F_c`, `F_s`, `log M_c`, `log M_s`), sha256 checked |

## What was NOT read or NOT used

- No new survey, catalogue or external data (no network at all).
- No Lean build is claimed. The algebraic layer is `QW5_Q2NEG`'s committed sympy literal zeros (cited);
  this lane's construction, projection and comparison are numerical (double precision, residuals printed).
- `astra_63_push/Bridge.lean`, `Moving.lean`, `Unheld.lean`, `check_bridge.sh`: not re-run; this lane
  does not touch the moving solution, the H1-H6 bridge or the certificate chain.
- No cluster-mass member is constructed: the record's RGK1 node grid ends at `log10 M_b = 13.0` and the
  compensated table at 11.3 (the X-COP comparison is a PORT, labelled as such).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
