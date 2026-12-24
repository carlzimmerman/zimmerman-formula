# DR4VAR1 result: the registration's reported sample variants on Gaia DR4

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** "not build noise alone" does not stand: the registered draw is itself a high one.

Information only. Criteria `FROZEN_CRITERIA.md` (2bbf645891); code and outputs 0f54175a53; departures D1-D3 in
`DEPARTURES.md`. The registered result is unchanged: 1.1375 +- 0.0475 (canonical) / 1.1575 +- 0.0487 (alt), 7,416
pairs, label UNDECIDED on both footings. No row below is substituted for it and none carries a verdict word.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## Gate and twins (all PASS)

| check | what | result |
|---|---|---|
| G0a | the primary's G8 command, offline (no network; cache only) | 7,416 pairs, sha256 43badf73ec687097... byte-identical; fit 1.1375 +- 0.0475 / 1.1575 +- 0.0487; 0 uncovered correlation ids |
| G0b | same, default extract stage F instead of the SF1 file | byte-identical (the two stage_F.npz files differ in bytes, not in catalogue) |
| T1 | orbit-aware route with allowance 0 and multiplier 5 (= literal) | byte-identical to the primary |
| T2 | literal route with cut13._MUTATE | 6,738 pairs: caught by the count |
| T3 | V17a (0 own-pair entries exist) | byte-identical to the primary, as expected |

## Every reported variant

Delta = gamma-hat(variant) - registered gamma-hat, in units of the registered sigma_fit (0.0475 / 0.0487).

| id | variant (as the registration words it) | status | pairs | canonical | alt | Delta / sigma_fit |
|---|---|---|---|---|---|---|
| L1 | ladder: R_chance < 0.001 | ALREADY RUN (O12, 8dd8f50f84) | 6,599 | 1.2225 +- 0.0575 | 1.2125 +- 0.0575 | vs dp3 base 1.1400 / 1.1525 |
| L2 | ladder: 3-20 kAU | ALREADY RUN (O12) | 4,994 | 1.1675 +- 0.0650 | 1.1850 +- 0.0688 | vs dp3 base |
| L3 | ladder: NSS screen off | ALREADY RUN (O12, G11 / G11S seed mean) | 7,909 | 1.1075 +- 0.0463 | 1.1225 +- 0.0425 | vs dp3 base |
| L4 | ladder: RUWE < 1.2 | ALREADY RUN (O12r, information) | see `sigma_sys_dr4_ruwe_info.json` | | | |
| L5 | ladder: RV-screened subsample only | NOT IMPLEMENTED (definition not fixed in code; not a fetch question) | - | - | - | - |
| A15c | all_source_* base | NOT RUNNABLE WITHOUT A NEW FETCH (the G3 extract is gaia_source only; needs all_source_astrometry / photometry / flags (/ rvs) under the frozen WHERE, 12 chunks, plus correlations and cones for new candidates) | - | - | - | - |
| A16a | ap_* extinction for cut 9 | NOT RUNNABLE WITHOUT A NEW FETCH (no extinction column on disk; needs gaia_source.ag or ebpminrp + extinction_origin, or ap_xp.ag_gspphot, for the components) and the cut-9 variant quantity (A_G vs the registered A_V, conversion) is still unstated | - | - | - | - |
| **A16b** | orbit-aware cut 13 (`dmu < orb + 2 sdmu`) | **RUN** | 7,437 | 1.1075 +- 0.0450 | 1.1125 +- 0.0450 | **-0.63 / -0.92**; \|Delta\| < sigma_fit on both footings, so not reported as a systematic under A16(b)'s sentence |
| V17a | own-pair linear entries also reject | RUN | 7,416 | 1.1375 +- 0.0475 | 1.1575 +- 0.0487 | 0.00 / 0.00 (identical catalogue) |
| V17b | nss_resolved_pair not counted | RUN (34 pairs reached cut 13 without a cone: extract fallback, 0 flagged) | 7,460 | 1.1300 +- 0.0450 | 1.1425 +- 0.0437 | -0.16 / -0.31 |
| A17six | the six-table cut-12 set (12-02b) | RUN (46 pairs without a cone: extract fallback, 0 flagged) | 7,473 | 1.1175 +- 0.0437 | 1.1200 +- 0.0437 | -0.42 / -0.77 |
| VARI | vari_eclipsing_binary / vari_compact_companion | NO REGISTERED VARIANT (frozen list: not counted; a counting reading needs an owner amendment and a fetch of both id files) | - | - | - | - |
| VRUWE | per-star RUWE fallback (12-02h) | ALREADY RUN (f1e9d9db8d) | 7,454 | 1.1075 +- 0.0425 | 1.1150 +- 0.0412 | extract-builder cut 13; compared there with G10's k = 0 build |
| CFG825 | R-analysis catalogue (NSS screen removed, 2-50 kAU) | BUILT (count only; D1) | 7,961 | not fitted | not fitted | not a gamma-hat input; R is once-only, not rerun |
| A3e | orientation-resolved fit | ALREADY RUN in the primary fit; carries no reading (frame defect note) | | | | |
| A18 | build-seed sweep | ALREADY RUN (G10, K 50; sigma_build 0.0096 / 0.0090) | | | | |

Pair-set churn against the registered 7,416 (`pairsets.json`): A16b +95 / -74, V17b +112 / -68, A17six +131 / -74,
CFG825 +611 / -66 (34 of the added beyond 30 kAU). The cut itself moves few pairs (cut 13: the literal form flags 19
of 8,769 cone-covered candidates, the orbit form 16; V17b and A17six let 220 and 89 more candidates past cut 12 at
stage F); the rest is the stage-G velocity-error Monte Carlo re-drawn because the pair array changed (Amendment 18 (f);
on DR3 about 2.6 % of pairs flip per reseed).

## Caveats

- Every changed catalogue also carries the stage-G re-draw: a variant's Delta mixes its cut with build noise of size
  sigma_build (0.0096 / 0.0090). A16b's -0.030 / -0.045 is about 3 / 5 sigma_build, so it is not build noise alone,
  but the split between the 3 cut-13 pairs and the re-draw is not measured here.
- The variant errors are statistical sigma_fit only; the variants share most pairs with the primary, so Delta / sigma_fit
  is not a significance.
- V17b and A17six: 34 and 46 pairs reached cut 13 without a bulk cone and took the extract fallback (the G11 rule);
  a cone fetch for them would remove this.
- CFG825: 342 correlation ids of its stage G are not in any on-disk DR4 cache and got zero correlation (the driver's
  offline rule); an exact CFG825 build needs those ids fetched. Its plain command line fails on DR4 (D1).
- Offline throughout; no fetch, no network. The union of on-disk caches equals the primary cache (D2). kappa stays inside [0.95, 1.05] in every variant fit (0.993-1.000).

## Plain language

The registered DR4 wide-binary number does not depend on the code path: rebuilding the registered catalogue offline
from the files on disk gives the same 7,416 pairs to the byte and the same fit. Of the registration's own reported
variants, four could be run today. Switching cut 13 to the orbit-aware form (Amendment 16(b)) gives 7,437 pairs and
gamma-hat 1.1075 (canonical) / 1.1125 (alt), lower than the registered values by 0.63 and 0.92 of sigma_fit; that is
less than one sigma_fit, so under the amendment's own sentence it is not reported as a systematic. The two other cut-12
readings (V17b, six tables) land between the registered values and that, and V17a is identical. The all-source base
(15(c)) and the ap_* extinction route (16(a)) need data that were never fetched; the vari_* tables have no registered
variant. None of this changes the registered result or its UNDECIDED labels, and none of it is a verdict.
