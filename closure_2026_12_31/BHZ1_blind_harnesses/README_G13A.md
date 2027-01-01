# H13: G13a, survey-team cluster shear with an independent outer gas profile. What to feed and how

**Data it waits for (PRX1 section 1 (a), D13-B; A4).** Tangential shear at 1.42-3 Mpc around the same eRASS1 clusters
(ZN4's 326; G-OUT-M3 = the heaviest Mgas500 tercile, 109) from a survey other than KiDS-1000 and KiDS-Legacy (DES Y6,
HSC, UNIONS, Euclid, ...), produced by that survey's team, per cluster, with the per-cluster errors the ZN4 chain uses.
Beside it, an outer gas profile of the same clusters that does not come from the catalogue's single-aperture masses
(e.g. eROSITA stacked surface brightness to 3 Mpc, or SZ), reduced to RAW13b's two numbers. Optionally the LCDM side's
deciding data: a direct hydrostatic vs weak-lensing (1 - b) at R500 (D13-L1) or eRASS1's weak-lensing mass scale (D13-L2),
each with its range.

**Step 1, arrival (commit alone).** A directory `D/`:

| file | content |
|---|---|
| `arrival.json` | `shear_source`, `survey`, `team_produced` (bool; false is a departure, as A4 recorded for KLC1), `holds_zn4_326` (true), `g_out_m3_measured` (>= 100) |
| `set/` | KLC1's set schema: `x7_measure_percluster.npz`, `x2_replay_percluster.npz`, `x7_analysis_results.json`, `x7_psf_regression_results.json`, `set_info.json`, built from the team's per-cluster profiles by `closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1_x7.py` (`build`, then `analysis`) |
| `gas.json` | `{"F": [F1, F2, F3], "s": s, "source": "...", "independent": true}`: F multiplies the catalogue gas template per Mgas500 tercile and s is the outer slope, as RAW13b defined them. Without it A4's RAW13b values are used |
| `lcdm.json` | optional: `{"route": "L1", "omb": [central, low, high]}` or `{"route": "L2", "q": [central, low, high]}` |

**Step 2, one run.**

    nice -n 17 python3 -B closure_2026_12_31/BHZ1_blind_harnesses/bhz1_g13a.py D/

(No `-I`: the LCDM worker needs KLC1's sitecustomize on PYTHONPATH, which the script sets.) It re-runs its controls
(K0, K0L, K-lin) and mocks from its caches in `g13a_work/` and `cache_grade/` (remove both for a clean rerun), then grades `D/`:
ZN4's G-OUT-M3 Z on each footing, both h cells, f* 0.034.

**Words.** Form B, rule 5 as written: **FAILS** if Z < -2 in either h cell (the data lie more than 2 sigma below the
floor of held baryons); else **NOT FALSIFIED (ONE-SIDED)**, and G13a reads NOT DECIDED. It can never read PASSES. ZN4's
two-sided |Z| <= 2 reading is printed beside as information. LCDM: PASSES / FAILS / CANNOT BE DECIDED over central and
both ends (PRX1 section 1 (b)); like for like as FROZEN_CRITERIA section 3. Without `lcdm.json` the like-for-like word is
PRX1's today word, CANNOT BE DECIDED. A two-sided G13a (kinetic SZ baryons out to turnaround) needs a new registered
reading; this harness does not provide one. Output: `bhz1_g13a_data.out` / `.json`.

**Side effect, stated.** LFX1's text, when run, makes an empty `tmp_g13a` folder in LFX1's own lane folder; the harness
removes it if it is empty.

kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Information only.
