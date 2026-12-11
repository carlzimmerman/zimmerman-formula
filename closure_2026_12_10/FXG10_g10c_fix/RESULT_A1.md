# FXG10 A1 RESULT: tide key NO KEY / NO KEY; formation-epoch key NOT EVALUABLE (products missing) and not in action (A)

2026-12-11. Criteria `A1_FROZEN_CRITERIA.md` committed alone first (3eb60da9ad local). Carl's decision (2026-12-11).
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Nothing
fetched. G10C_ENV's table was read as data. Not blind (see the criteria).

## Words

| key | canonical | alt |
|---|---|---|
| 1. large-scale tide q_tid, as action (A) predicts it | **NO KEY** | **NO KEY** |
| 2. formation epoch theta(z_form) (GC S_N, ages, [alpha/Fe]) | **NOT EVALUABLE** (no data for the 105) | same |

The G10c word and the card (10/4/2/1) are unchanged.

## Key 1: the tide

What (A) gives:
- In the held branch the layout is unique given the baryons and the boundary. A tide enters in two ways:
  - an added acceleration T r inside R_out, worth at most log10(1 + 1.5 epsilon), with epsilon = T R_out / g_obs;
  - an l = 2 boundary mode at turnaround. It reaches R_out reduced by (R_out / r_ta)^sqrt3: linearised deep-MOND gives
    2 s^2 = l (l + 1), so s = sqrt 3 (Lean `mode_l2`).
- At first order the quadrupole averages to zero over orientation. So (A) predicts no sign at first order.
- Free branch: tidal stripping acts outside r_t = (G M / T)^(1/3), hundreds of kpc, so the charge inside R_out is kept.

The frozen bound uses each HUD's own neighbours, with generous caps: host 10^12.5 Msun at d_host, cluster 1e15 Msun at
d_clu, mean-field delta = 3.

| | canonical | alt |
|---|---|---|
| epsilon median / max | 1.58e-3 / 0.101 | same |
| lift bound median (i) + (ii) | **0.0027 dex** | **0.0027 dex** |
| largest single-HUD bound | 0.063 dex | 0.063 dex |
| needed lift (median to -0.10) | 0.547 | 0.586 |
| HUDs whose bound reaches the need | 0 / 105 | 0 / 105 |

(A)'s tide is about 200 times too small at the median (Lean `factor_short`).
- A q_tid key large enough to matter would be a new assumption: a 0.5 dex response to a field that changes the force by
  about 1e-3.
- So no blind cross-match was run. A correlation search would test that new assumption, not (A). Whether to test one is
  the lead's and Carl's call.
- If it is run, it must carry G10C_ENV's distance control. G10C_ENV showed that every nominal environment signal is the
  distance channel (selection): with log D fitted, partial AUCs fall to 0.58-0.64, and nothing ranks the deficit within
  the HUDs.
- The grid products below would sharpen q_tid. They cannot lift (A)'s bound, which already uses caps above any
  reconstructed field.

## Key 2: formation epoch

Nothing on disk covers the 105 HUDs: no GC counts, no ages, no [alpha/Fe]. Only colours exist, and AGE1 and G10C_ENV
already graded them: no proxy ranks the deficit.

(A) gives no theta(z_form) dependence:
- the held layout is unique given the baryons and the boundary;
- on the free branch the charge N is conserved and its share is cosmic.

A theta-keyed capture would be a new term, and its smooth class m(theta_e) is TKS1's, CLASS CLOSED (A1).

## Products a fetch would need (nothing fetched; the lead asks Carl)

- Carrick et al. 2015 (MNRAS 450, 317): 2M++ density and velocity grids, order 100 MB, academic use with citation.
- Cosmicflows-4 reconstructions: Courtois et al. 2023 (A&A 670, L15); Hoffman et al. 2024 (MNRAS 527, 3788). Via the
  Extragalactic Distance Database / cosmicflows pages, order 100 MB to 1 GB, academic use with citation.
- GC counts: HST or deep imaging per HUD. As far as the record knows, no catalogue covers the ALFALFA HUDs.
- Ages and [alpha/Fe]: IFU spectroscopy (KCWI / MUSE), which exists for a handful of UDGs, not this sample.
- Sizes and licences must be checked at the source.

## Controls

| control | result |
|---|---|
| K0 LAW1 HUD medians -0.6466 / -0.6862 | PASS |
| K1 105 / 105 HUDs join env_table | PASS |
| MUTATE (M_cap x 1e6, delta_cap x 1e3) | median bound 0.0027 -> 3.07 dex, the word flips: BITES |
| Lean `FXG10_A1.lean` | exit 0; propext, Quot.sound only; 0 sorry |
| Lean twin (s^2 = 4; word claimed KEY FOUND) | 2 errors, exit 1: BITES |

## Files

`fxg10_a1.py` writes `fxg10_a1.json` / `.out` and `_MUTATE_caps`. `FXG10_A1.lean` and `FXG10_A1_MUTATE.lean` write
`*_lean.out`. Each run takes under 1 s.
