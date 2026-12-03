# DR4CS1 post-build RUNBOOK: steps S5-S8 on the real shell (criteria `FROZEN_CRITERIA.md` section 8)

One command to the commit point, the lead's commit, one command after it. Everything runs from the repository root, under
`nice -n 10`, with at most 3 busy processes. Readings: `DEPARTURES.md` D-CS1-PB01..PB08. kappa = 1/2 FITTED; footings never
pooled; adopts nothing. No sentence here says data confirm, support or rule out a theory.

## 0. Before starting (no command of this runbook reads a velocity before step 3)

1. The fetch lane's driver has finished: `real_research/data/widebinaries/dr4cs1_shell/driver/STATUS` reads `DONE` (it writes
   the catalogue, the NSS-off rung and the 50 seed builds, each split by `cs1_seal.seal` into `catalogue/<name>_open.csv` and
   `sealed/<name>_sealed_velocity.csv`, and its JSON records into `fetch_build/`). The driver refuses S5 before that unless
   `--force-incomplete` is given (then a missing ladder file caps every word at UNDECIDED (sigma_sys incomplete)).
2. The fetch lane's G-count record `fetch_build/wide_binaries_cs1_shell.json` is within a factor 2 (its driver stops otherwise).
3. Optional inputs for C2 (criteria section 6: without either, C2 is reported NOT BUILT and R / C1 are unaffected):
   - `DR3PM`: the DR3 proper motions delivered by the release-day session (npz, or any table astropy reads, with source_id or
     dr3_source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, phot_g_mean_mag), covering the shell's
     candidate components AND the field-calibration stars (Q3's thresholds and its frame / k calibration use field stars only);
   - `VET1`: VET1 columns for the shell's stars in the layout of `../_external_data/vet1/dr4/vet1_columns_dr4.csv`.
4. Disk: the scratch folder `real_research/data/widebinaries/dr4cs1_post/` (gitignored by its own `.gitignore`) takes about
   0.5 GB; S8 writes the unsealed temporary CSVs into its `S8_tmp/`. RAM: S5 holds the base extract (20-40 M rows, about 5-10 GB);
   S8 runs three frozen-pipeline fits at once (about 4 GB each).

## 1. S5 -> S7 (field tables, flags, G-count, predictions, H4, S8 inputs), stops at the commit point

```
P=closure_2026_12_03/DR4CS1_shell_250_500pc/post_build
L=real_research/data/widebinaries/dr4cs1_post; mkdir -p $L
nohup caffeinate -i nice -n 10 python3 -B $P/cs1_post_build.py --dr3-pm "$DR3PM" --vet1-csv "$VET1" all > $L/post_build_all.log 2>&1 &
```
(leave out `--dr3-pm` / `--vet1-csv` if the file does not exist; C2 is then NOT BUILT.) Each step runs in its own process, writes
`post_build/out/.done_<step>` and its inputs' / outputs' sha256 into `post_build/out/manifest.json`; a rerun of the same command
resumes (a step whose inputs and outputs still hash as recorded is skipped). Logs: `post_build/out/s5_field.out`,
`s6_checks.out`, `s7_predictions.out`; sub-process logs in `$L/s7*_*.log`.

- S6 prints the G-count (count vs 16,509, C1 vs 0.267, C2 vs 0.067, each within a factor 2), the cut flow, the cut-12 tables
  read, the cut-13 cones, the leak audit and the G-veto twin, and writes `post_build/out/s8_inputs.json`. Outside the band it stops
  with exit 7 (criteria section 5: a transport or selection fault; nothing is unsealed).
- S7 ends with `COMMIT POINT` and the exact command, also saved in `post_build/out/COMMIT_POINT.txt`.

## 2. The commit point (the lead)

Read `s5_field.out`, `s6_checks.out`, `s7_predictions.out`, then run the command in `post_build/out/COMMIT_POINT.txt` from the
repository root. It is `git add <paths> && git commit -m '...' -- <paths>` with explicit paths only: the predictions
(`cs1_predictions.json`, merged with H4, the NSS-off realisation SD and the unconditioned information), the raw mock predictions,
the removed-pairs predictions, the H4 file, the shell field tables (and the H4 copy), the S5 / S6 outputs, `s8_inputs.json`,
`manifest_S5_S7.json`, `manifest.json`, `s7_predictions.out` and `COMMIT_POINT.txt`. Push as the lead decides.

## 3. S8 (unseal once, inside one `cs1_score.py` run)

```
nohup caffeinate -i nice -n 10 python3 -B $P/cs1_post_build.py --dr3-pm "$DR3PM" --vet1-csv "$VET1" s8 > $L/post_build_s8.log 2>&1 &
```
The driver refuses unless `post_build/out/manifest_S5_S7.json` equals `git show HEAD:` of it, the predictions' sha256 equals the
committed one, every S5-S7 output and every open / flagged pair file hashes as committed, and every sealed file hashes as the
fetch lane's seal record. It writes the pins, ladder and G-pos files into `post_build/out/S8/` and runs `cs1_score.py` once
(`--ladder-inputs`): G-hash, footing identity, G-twin gates, G-count, run-once marker, unseal the catalogue, the frozen pipeline
CLI and DP8 on R, C1, C2, then the ladder (D-CS1-PB01: the NSS-off rung and the 50 seed builds unsealed in the same run, 6 x 50
pipeline fits plus three `dp3_sigma_sys.py` runs), G-pos, every word. Output: `post_build/out/S8/cs1_score.out`,
`cs1_score_result.json`, `s8_summary.json`, `s8_driver.out`. Printed beside the words, never in a word: the unconditioned
(DR4NZ1-style) references (owner decision 2026-12-03b item 1) and the parallax zero-point bracket of the mock shell
(`post_build/cs1_plx_bracket.json`, D-CS1-PB09, OCR1's 0.044 mas). A second `s8` is refused by the driver before anything is
touched (exit 4); after a crash only, rerun the same command with `--second-run-after-crash` (the first run's outputs are kept
with a `.before_second_run_<utc>` suffix and `cs1_score.py` prints that it is the second run).

After S8 (criteria section 8): audit the output, re-run the scoring script's planted-error twins
(`python3 -B closure_2026_12_03/DR4CS1_shell_250_500pc/cs1_score_twins.py`, 11 of 11 must be caught), commit
`post_build/out/S8/` and `post_build/out/manifest.json` with explicit paths, push.

## 4. Expected wall times (dry run on a MOCK shell of 16,500 pairs, this machine while a 6-stream download and its builder ran)

| step | measured on the mock (16,500 pairs; 3 processes) | expected on the real shell |
|---|---|---|
| S5 field tables, flags | 3 s (mock base extract 336,400 stars) | about 5-15 min, 5-10 GB RAM (the 250 pc calibration took 74 s on 5.0 M rows; the shell's base extract has 20-40 M); NOT measured |
| S6 checks | < 1 s | seconds |
| S7a `cs1_mocks.py` (R = 64, 9 hypotheses; R, near, far, C1, C2, top-RUWE third; conditioned skies) | 256 s | about 4-5 min |
| S7b removed-pairs mocks (1,100 pairs) | 74 s | about 1-2 min |
| S7c NSS-off rung SD (17,518 rung pairs, H0, R = 64) | 37 s | under 1 min |
| S7d unconditioned references (information) | 9 s | seconds |
| S7e H4 `cs1_h4.py --catalog` (R = 64) | 46 s | about 1 min |
| **to the commit point** | **7 min** | **about 15-25 min** |
| S8: G-hash, unseal, frozen CLI + DP8 on R, C1, C2 | about 55 s | about 1 min |
| S8: ladder fits (frozen pipeline CLI, 45 s each, 3 at a time) | 24 fits (K = 4): 363 s | 300 fits (K = 50): about 76 min (extrapolated from the median fit time) |
| S8: `dp3_sigma_sys.py` x 3, G-pos, words, information rows | about 30 s | about 1 min |
| **S8 in all** | **449 s at K = 4** | **about 80 min at K = 50** |

The registered K = 50 ladder was not run on the mock (K = 4 there); the 76 min is per-fit median x 300 / 3. The pipeline fit
peaks near 4 GB per process.

## 5. Dry run (MOCK data; how it was done, and how to repeat it)

```
M=real_research/data/widebinaries/dr4cs1_mockshell
python3 -B $P/cs1_mockshell.py build --n 16500 --seeds 4
for T in T N; do nice -n 10 python3 -B $P/cs1_post_build.py --dry-run-mock --data-root $M/$T --fetch-records $M/$T/records \
    --work $M/work --scratch $M/scratch --dr3-pm $M/$T/extra/dr3_pm.npz --vet1-csv $M/$T/extra/vet1_columns.csv --seed-k 4 all; done
python3 -B $P/cs1_mockshell.py check        # T run: no NOT REPLICATED; N run: no REPLICATED
python3 -B $P/cs1_mockshell.py bracket      # information: OCR1's +-0.044 mas parallax offset -> post_build/cs1_plx_bracket.json
python3 -B $P/cs1_mockshell.py clean
```
With `--dry-run-mock` every path must lie under the mock folder, the commit is simulated by a local copy of the manifest, and S8
writes into `<work>/S8_<T|N>/`; the two roots share every non-velocity file byte for byte, so the N run resumes S5 and S7 and only
re-runs S6 (its fetch record differs) and S8. Result: `post_build/cs1_post_build_dryrun.out`.
