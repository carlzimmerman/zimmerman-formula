# DR4PAR1 FROZEN CRITERIA: running the offline steps of the DR4 wide-binary chain in parallel, with identical results

Written 2026-12-02 at about 16:15 UTC and committed alone, before any code of this lane exists. At this time the
archive base extract is at 11 of 12 chunks; no builder stage, catalogue or fit exists on DR4. Owner's words (second lead
session): "we need to find a way to parallelize the work i have a macbook pro m4 max with 64gb memory", after "no
memeory limits bro.. this is a big deal we need results pushed out as hard and fast as posssible".
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 0. What this lane may and may not change

It changes WHEN and HOW MANY AT ONCE, never WHAT. No frozen file is edited: not the pipeline, the builder, the driver,
`seed_sweep.py`, DP1 / DP6 / DP7 / DP8, the scorers, the wrapper or the runbook. No cut, seed, seed set, K, fit
setting, input or output format changes. Every fit remains the registered fit: the frozen pipeline's own `--catalog`
run as its own process with its registered seed. A parallel route is admitted only if it is shown below to give the
same numbers as the serial route.

## 1. Routes to establish

- **P1, the Amendment 18 seed sweep (step G10).** `seed_sweep.py` already has the option `--jobs N` ("run this many
  pipeline fits at a time"). The route is the registered command with `--jobs N` added and nothing else.
- **P2, the seed-mean NSS-off sweep (step G11S).** `dp7_seed_mean.py` through DP8's launcher has no such option. A
  route that leaves both files unedited is to be found (for example: its per-k parts, or its sha-keyed fit cache
  filled beforehand by the same fit command run on the same bytes), or the lane reports that none exists.
- **P3, steps side by side.** Which steps have no input in common beyond finished files and may overlap: the G10
  sweep (it uses the extract-based cut 13 and needs no cone) against the cone fetch; after the primary catalogue
  exists, the O9 fit, the G11 rung and its G11S sweep, and the O16 separation bins. For each: its inputs, its
  outputs, what it writes and where, and whether two of them write the same file or cache.

## 2. Checks, on DR3, against references already committed

- **E1 (P1).** The registered DR3 form of G10, K = 50, g-only, extract-builder, `--fit --ladder`, run with `--jobs N`
  (N >= 8) under a new tag, gives a manifest whose every gamma-hat, sigma_fit, kappa, pair count, catalogue sha256 and
  ladder value equals the committed serial reference `prep_2026/gaia_dr4_prep/dr4_ready_1/seed_sweep_manifest_g50_dr3.json`,
  and `seed_label.py --evaluate` prints the same label and sigma_build.
- **E2 (P2).** The parallel route for the DR3 form of G11S, K = 50, cones-literal, pipeline fit, extract-fallback, gives
  a result whose every numeric leaf equals DP7's committed `dr4_push_2026_11_05/DP7_seed_mean_check/dp7.json`
  (Delta-bar, its standard error, every per-k value, the fallback counts), and `dp3_sigma_sys.py --nss-off-seed-mean`
  on it reproduces `dp3_seedmean_releasepath.json`.
- **E3 (P3).** For each pair of steps proposed to overlap: no output path, cache file or temporary name in common,
  shown from the code; and one DR3 demonstration in which two overlapped steps give outputs equal to their serial
  outputs.
- **E4 memory and time.** Peak memory per fit and in total at the chosen N, measured; wall time against the serial
  reference. The plan keeps at least 12 GB of the machine's 64 GB free.
- **Twins.** T1: one seed's fit run with a different fit seed; E1 must fail. T2 (if P2 uses a cache): one cached fit
  replaced by the fit of a different catalogue; E2 must fail.

## 3. Words

**PARALLEL ROUTE IDENTICAL** for a route whose check passes and whose twin bites; **NOT IDENTICAL: <what differs>**;
**NO ROUTE** where none exists without editing a frozen file. Only an IDENTICAL route is offered to the release-day
session, with its exact command line. DR3 numbers are code-path tests, never results.

## 4. Limits

No network (the DR3 runs are offline; sockets disabled where the tools allow). Read-only on every lane folder; new
tags and a scratch output folder, never a committed output overwritten. The frozen DR3 extract's existing caches may
be read; if a tool would rewrite one, the run uses a copy. While the release-day chain's builder (step G4) is running,
this lane uses at most 6 cores at low priority.
