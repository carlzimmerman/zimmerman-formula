# DR4PAR1 RESULT: running the offline steps of the DR4 wide-binary chain in parallel, with identical results

Criteria `FROZEN_CRITERIA.md` (e4f2f0ecdf), committed before any code. Everything here was run on DR3, offline: no network, nothing on
DR4, nothing in `release_2026_12_02/` or `dr4_extract*/`. No frozen file was edited (DP7's K5 confirms this for the 35 pinned files,
and the pipeline's sha256 is 7c884e0e... before and after). DR3 numbers are code-path tests, never results. kappa = 1/2 FITTED;
footings never pooled. No verdict of any kind.

## Words

| route | word | evidence |
|---|---|---|
| **P1** G10 seed sweep, `--jobs N` added | **PARALLEL ROUTE IDENTICAL** | `par1_e1.out`: 3,771 of 3,771 numeric leaves equal the committed G50 manifest; `seed_label.py --evaluate` output byte-identical; ladder k = 0..2: 129 of 129 values equal the committed serial dry run; twin T1 bites (`par1_twin_t1.out`) |
| **P1L** G10's ladder fits side by side (departure D1) | **PARALLEL ROUTE IDENTICAL** | `par1_e1_ladder.out`: 5,760 of 5,760 numeric leaves equal the P1 run, whose 153 ladder fits `seed_sweep.py` ran one at a time. This includes every ladder fit's stdout sha256, because the fits ran at the same paths. 3,771 of 3,771 equal the committed G50 reference. `seed_label` output is byte-identical. All 153 ladder fits were served from the prefetch, none refitted. Wall time 1,512 s, against 7,333 s for P1 with its serial ladder, beside about 10 fits of the release-day session. The bite is the same comparison as twin T1 |
| **P2** G11S seed-mean sweep, fit-cache prefill | **PARALLEL ROUTE IDENTICAL** | `par1_e2.out`: 351 of 353 numeric leaves of `dp7.json` equal DP7's committed serial run, none differ; the 2 others differ for a stated reason (cache-hit count 102 vs 0; K5's pinned-file count 35 vs 32 because the wrapper's list grew on 11-15); `dp3_sigma_sys --nss-off-seed-mean` 84 of 84 numbers equal `dp3_seedmean_releasepath.json`; twin T2 bites (12 values differ) |
| **P3** steps side by side | see `par1_e3.md` | G10 may run entirely during the cone fetch G7. No two BUILD phases at once on DR4 (shared correlation caches). Fit phases overlap anything. DR3 demonstration: the G10 sweep (serial ladder phase) and the whole G11S route ran side by side; both equal their serial references |

## Key findings

1. **`--jobs` covers only 101 of G10's 254 fits.** The 153 ladder fits run one at a time after them. On DR3 the P1 run took 7,333 s:
   builds 2.5 min, 101 fits at 8 at a time 8.8 min, then 1.7 h of serial ladder (including a coordinator pause of about 20 min).
   The runbook's "~100 fits, 1-2 h" leaves the ladder out.
2. **The G11S fits can run in parallel without editing DP7.** DP7's own sha-keyed fit cache is filled beforehand by DP7's own fit
   call, at the same paths. The unmodified run then serves every fit from the cache. A cache entry is used only for byte-identical
   catalogues at the same seed and pipeline sha, so it cannot change a number. DR3: 895 s prefill (4 workers, beside the DR4 builder)
   + 582 s unmodified pass = 25 min, against DP7's serial 4,010 s.
3. **Fit memory does not grow with the sample.** One fit: 3.90 GB on 6,210 pairs, 3.88 GB on 18,630 pairs (the DR3 catalogue three
   times), 34.5 s against 35.2 s. The fixed 3,000,000-pair master Monte Carlo sets both. DR4's larger sample needs no lower N.
4. **Builds must not overlap on DR4.** Every k = 0 build (G6, G8, G10, G11, G11S) uses the frozen builder's `fetch_correlations` on
   `dr4_extract/stage_G_corr_primary.npz`, which rewrites the whole file when an id is missing. G10 and G11S write the same per-seed
   caches `seed_k<k>/stage_G_corr_primary.npz`. `np.savez` is not atomic.
5. **G10 depends on nothing produced after G6** (it reads `M`, stages A/F, AV and the k = 0 cache that G6 writes). It can run in full
   during the cone fetch G7, with its builds over before G8. This removes G10 from the critical path.

## Measured (DR3)

| item | value |
|---|---|
| one registered fit, peak RSS | 3.88-4.01 GB |
| one fit, wall | 34-38 s alone; about 41 s effective each at 8 side by side |
| `seed_sweep.py` wrapper RSS | 1.6 GB |
| DP7 wrapper via DP8 / the prefill, peak RSS | 3.36-3.61 GB / 4.30 GB |
| 8 fits + sweep wrapper | about 33 GB |
| `dp3_sigma_sys.py` | 11.7 s, 1.55 GB |
| P1 sweep total, N = 8 | 7,333 s (serial ladder about 1.7 h of it) |
| P2: prefill N = 4 + unmodified pass | 895 s + 582 s, against DP7's serial 4,010 s |

## Recommended N on DR4 and the schedule

N = 10 for G10 while only the cone fetch runs (about 42 GB). N = 8 for the G11S prefill beside O9 (about 41 GB). Keep at least
12 GB free. Fits must not overlap a builder (G4 held about 35 GB and every core today). `SCHEDULE.md` gives the graph, the exact
commands and the times. After G7, the offline critical path drops from about 4 h serial to about 45 min.

## Unsure / not tested

* The DR4 network path of `par1_g11s_prefill.py` and `par1_g10_ladder.py` is untested, as DP8's own is. Both call only the
  unedited tools' own code with their own flags.
* On DR4, G10's and G11S's per-build delta fetches take an unknown time. The build-phase times above exclude them.
* Whether to run G10 by hand during G7 (outside the wrapper's strict order, then the wrapper's own follow-up lines and marker) is
  the release-day session's and the owner's decision. G10 needs its own `GO G10`.
