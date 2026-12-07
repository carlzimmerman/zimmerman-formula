# MWS2: the Milky Way rows on Lian+2025's own stellar profile

MWS1's decisive follow-up. Every Milky Way row MWS1 regraded is graded again on Lian+2025's measured radial stellar profile
(arXiv:2508.13665): its shape and its published normalisation. The profile is put into CFG514's grid in place of
McMillan 2017's stars.

**Verdict:** on Lian's galaxy, G12 FAILS on both footings. The LCDM halo, predicted in advance on the same baryons, is
preferred by Delta chi2 -19.80 (canonical) and -13.87 (alt). KDR4 and MWR1 a0 flip, FTG1 canonical flips, and KZD1's
MW12 vector reads tracer dependent. Every word equals MWS1's N1: **the fail comes from the mass, not the shape.** At Lian's
unexplained APOGEE normalisation (3.6e10, reported beside the verdict), G12 alt passes by 0.54 and G12 canonical still
fails. Controls 10/10; the mutation was detected; Lean exit 0, and the twin exits 1. **Adopts nothing.**

- Criteria: `MWS2_CRITERIA.md`, committed alone first.
- Result: `RESULT.md`.
- Re-run:
  - `cd run && python3 -B mws2_inputs.py` (builds the inputs)
  - `./run_all.sh` after `python3 -B mws2_run.py tab mcm` (the runs)
  - `python3 -B mws2_grade.py` (the grade)
  - `lean ../MWS2.lean` and `lean ../MWS2_MUTATE.lean` (the certificates)

The KZD1 step needs the raw DR4 rows in `_external_data/kzd1_dr4/`, outside git.
- How the profile is used: `run/mws2_common.py` wraps text-mode `open`, so that CFG532's `b_st` line and CFG553's `rho_b1`
  line (each asserted to occur once) go through a hook. Every scorer then builds its stars from the chosen shape. No
  committed file is edited. The controls run through the same hook: McMillan's shape reproduces MWS1 exactly.
