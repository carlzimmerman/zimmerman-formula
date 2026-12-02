# DR4PAR1 SCHEDULE: the release-day offline steps, side by side where the code allows

Only routes whose DR3 check passed are given (see `RESULT.md` for the words). Every command runs from the repo root with the
wrapper's environment, `export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
PYTHONDONTWRITEBYTECODE=1`, and its variables: `PY="nice -n 10 python3 -B"`, `OUT=dr4_push_2026_11_05/DP3_release_day/release_2026_12_02`,
`EXT=real_research/data/widebinaries/dr4_extract`, `M=$OUT/manifest_dr4.json`, `NM=$OUT/neighbours_manifest_dr4.json`,
`READY=prep_2026/gaia_dr4_prep/dr4_ready_1`, `DP6=dr4_push_2026_11_05/DP6_cut12_wiring`, `DP8=dr4_push_2026_11_05/DP8_release_path_wiring`,
`PAR=closure_2026_12_02/DR4PAR1_parallel_execution`. The archive steps still need their GO lines; nothing here replaces a GO.
kappa = 1/2 FITTED; footings never pooled.

## 1. Dependency graph (what may start when)

```
G4 builder -> G5 cut-12 ids -> G6 candidates (writes EXT/stage_G_corr_primary.npz)
                                  |
                                  +--> G7 cone fetch (~31-77 h, network) ------------------------------+
                                  |                                                                    |
                                  +--> G10 seed sweep  [builds: ~3 min + delta fetches | fits | ladder] |
                                       (all of it may run during G7; its BUILD phase must end           |
                                        before G8 starts)                                               v
                                                                         G8 primary build (cones-literal)
                                                                              |
                                              +-------------------------------+------------------+
                                              v                               v                  v
                                         O9 fit (one fit)           G11 rung build (k = 0)   O16 (after labels, Q8)
                                              |                               |
                                              |                               v
                                              |                 G11S prefill (P2): builds serial, fits N at a time
                                              |                               |   (no other build may run; fits of O9 may)
                                              |                               v
                                              |                 G11S unmodified run: builds again, every fit from the cache
                                              +-------------------------------+
                                                                              v
                                                        O12 / O12r (side by side) -> G14 -> O15 -> O16
```

Rules from the code (`par1_e3.md`): no two BUILD phases at once on DR4 (they share `EXT/stage_G_corr_primary.npz`, and G10 / G11S
share `EXT/seed_k<k>/stage_G_corr_primary.npz`); fits may run beside anything; the G11S prefill must exit before the G11S run starts;
two seed sweeps never on one extract (untagged `ladder_*.csv`).

## 2. Exact DR4 commands

**G10, route P1** (the wrapper's G10 line with `--jobs N` added; may be run by hand during G7, then the wrapper's own two follow-up
lines, then the marker, as the wrapper would write it):
```
$PY $DP6/dp6_with_a17.py --a17-manifest "$M" --report-json "$OUT/G10_a17.json" -- $READY/seed_sweep.py --release dr4 --mode g-only --K 50 --cut13 extract-builder --fit --ladder --allow-network --tag dr4_g50 --jobs 10 > "$OUT/G10_seed_sweep.out" 2>&1
cp $EXT/seed_sweep/seed_sweep_manifest_dr4_g50.json "$OUT/"
$PY $READY/seed_label.py --evaluate "$OUT/seed_sweep_manifest_dr4_g50.json" > "$OUT/G10_seed_label.out" 2>&1
```
**G10, route P1L** (only if RESULT.md gives it IDENTICAL; it also runs the 153 ladder fits N at a time). First line replaced by:
```
$PY $DP6/dp6_with_a17.py --a17-manifest "$M" --report-json "$OUT/G10_a17.json" -- $PAR/par1_g10_ladder.py --jobs 10 -- --release dr4 --mode g-only --K 50 --cut13 extract-builder --fit --ladder --allow-network --tag dr4_g50 --jobs 10 > "$OUT/G10_seed_sweep.out" 2>&1
```
**G11S, route P2** (after G11 has finished and before the wrapper reaches G11S; the same GO G11S line; then the wrapper's own G11S
step, unmodified, serves every fit from the cache):
```
GOS=$(grep -E '^GO G11S' dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md | head -1)
caffeinate -i $PY $DP6/dp6_with_a17.py --a17-manifest "$M" --report-json "$OUT/G11S_prefill_a17.json" -- $PAR/par1_g11s_prefill.py --jobs 8 --prefill-dir "$OUT/G11S_prefill" -- \
    --release dr4 --manifest "$M" --neighbours-manifest "$NM" --cut13 cones-literal --fit-path pipeline --K 50 --rung-missing-cones extract-fallback \
    --allow-network --out dp7_dr4 --out-dir "$OUT/G11S_seed_mean" --owner-go-recorded "$GOS" > "$OUT/G11S_prefill.out" 2>&1
```
The prefill does the same stage-G delta correlation fetches the G11S run would do (so it needs the same GO); the G11S run then finds
every cache complete. Check `$OUT/G11S_prefill/prefill_manifest.json` (`errors` empty, `n_in_cache` 102) before the wrapper's G11S.
A fit missing from the cache is simply fitted by the G11S run itself.

**O9 beside the G11S prefill:** the wrapper's O9 line is unchanged; it may run while the prefill's fits run (one more fit, 3.9 GB).

## 3. Memory (measured on DR3; DR4 scaling)

* One registered fit: peak 3.90-4.01 GB. Run on the DR3 catalogue tripled (18,630 rows) it peaked at 3.88 GB in 35.2 s, against 3.90 GB
  in 34.5 s for 6,210 rows: the fit's memory and time are set by the fixed 3,000,000-pair master Monte Carlo, not by the number of
  pairs. DR4's larger sample (about 1.5x) does not change it.
* `seed_sweep.py` wrapper: 1.6 GB on DR3 (stage A 455 MB on disk; DR4 stage A about 1.5x, so plan 2.5 GB).
* DP7 wrapper through DP8 (and the prefill): 3.4-3.6 GB on DR3; DP7's RESULT states 4-5 GB for DR4 (bigger stage A and cone table).
* Totals: G10 at N = 10: 10 x 4.0 + 2.5 = about 42.5 GB, leaving about 21 GB of 64 GB when nothing else heavy runs (G7 is network-bound).
  G11S prefill at N = 8 plus O9: 8 x 4.0 + 5 + 4.0 = about 41 GB. During a builder (G4: 17 processes, about 35 GB resident measured
  today) only about 2-4 fits fit beside it; do not overlap fits with G4.
* Recommended N: **10** for G10 while only G7 runs; **8** for the G11S prefill (it overlaps O9). Check `memory_pressure` first; lower
  N if free memory is under 20 GB at start.

## 4. Expected wall time (DR4 estimates from DR3 measurements; builds' archive fetch time excluded)

Measured on DR3: one fit about 34-41 s (41 s effective each at 8 at a time); seed-sweep builds 2.6 s each; DP7 builds about 11 s per k.

| step | serial (as the wrapper runs it) | parallel route |
|---|---|---|
| G10 | builds 51 x ~4 s + 101 fits x 35 s (59 min) + 153 ladder fits x 35 s (89 min) = about 2.5 h | P1 N = 10: builds + 101/10 x 41 s (~7 min) + 89 min ladder = about 1.6 h; P1L N = 10: builds + 254/10 x 41 s = about 20 min |
| G11S | 51 x (17 s builds + 2 x 35 s) = about 74 min (DP7 DR3: 67 min) | P2 N = 8: prefill about 15 min (DR3 at N = 4 beside a builder: 15 min) + unmodified run about 10-15 min (DR3: 9.7 min) = about 25-30 min |
| O9 | 35 s | beside the G11S prefill: 0 |
| O12 + O12r | 2 x ~12 s | side by side |

Critical path after G7 ends: serial G8 + O9 + G10 + G11 + G11S + O12 = about 4 h of offline work; with G10 run during G7 and P2 for
G11S: G8 + G11 + G11S (about 30 min) + O12 = **about 45 min**. G7 itself (31-77 h) is untouched by this lane.
