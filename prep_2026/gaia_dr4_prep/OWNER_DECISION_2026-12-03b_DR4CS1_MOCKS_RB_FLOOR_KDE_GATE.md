# Owner decision, 2026-12-03b (about 01:30 UTC): DR4CS1 conditioned mocks, the r_b floor, and the re-worded chance-score gate

Written by the DR4CS1 side session on the owner's answers in its own chat; committed alone. Every item was decided
before any shell row had been scored: no shell pair's R, velocity, vtilde, r_b or gamma existed. It edits no frozen file;
the frozen criteria stand except as these readings say, and each is recorded in the lane's `DEPARTURES.md`. kappa = 1/2
FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## State when the decision was taken

Pre-data machinery committed locally in `closure_2026_12_03/DR4CS1_shell_250_500pc/`: harness K0 PASS (reproduces the
frozen pipeline's 1.1375 +- 0.0475 / 1.1575 +- 0.0487 and DP8's seven r_b on the 250 pc catalogue); score twins 11 of 11
caught; G-twin-N and G-twin-B PASS on both footings with mocks conditioned on the builder's cuts. Fetch lane: gate E0
WRAPPER EQUIVALENT (sha256 43badf73...), E-stageE 30 of 30 realisations identical, gate E-KDE as worded on 2026-12-03 FAILS
(details below). The shell download is running (about 535 of 2,790 files).

## The questions and the owner's answers (verbatim, the option labels he selected)

1. Shown: the frozen per-pair mocks (DR4NZ1-style) do not ask whether a mock pair passes the builder's own cuts (parallax
   consistency, the vtilde-error cut, distance and separation windows); on mock shells this makes the Newton and 250 pc
   size references about 0.02-0.03 too high in gamma and the boost twin FAILS on both footings, so by the frozen rule
   every word would be UNDECIDED (no power); proposal: condition the mocks on the builder's cuts (references move by about
   -0.02; both twins then pass).
   Answer: **"Condition on cuts (Rec.)"**
2. Shown: the frozen text gives r_b "the same recipe" for sigma_sys, which includes a 0.020 floor in gamma units; in r_b
   units the whole Newton-to-1.1375 distance is about 0.05, so the literal floor makes every r_b word UNDECIDED; r_b never
   changes the main word. Options: scaled floor about 0.007; no floor; literal 0.020.
   Answer: **"Scaled floor ~0.007 (Rec.)"**
3. Shown: the chunked chance-score route on the 12-02 data gives the same R < 0.01 verdict for all 13,131 needed pairs
   and at most 5.2e-4 relative difference where R >= 1e-4, but 159 pairs differ by more than 1e-3, all with R <= 4e-6
   (at least 2,500 times below the cut, near-zero densities); as worded, the gate fails and the build stops at stage F.
   Options: re-word the test; bit-equal single-tree route only, else stop; stop at stage F.
   Answer: **"Re-word the test (Rec.)"**

## What is decided

1. **Mocks (departure D-CS1-25 adopted):** every per-pair mock sky is drawn conditional on each pair passing the builder's
   cuts that act on noise or velocity (cuts 3, 4, 5, 6, 9 and 15, as `cs1_mocks.py` implements by rejection). gamma_N,
   T'_f, rb_N, rb_T,f and every hypothesis's prediction come from the conditioned mocks; the unconditioned (DR4NZ1-style)
   values are printed beside as information.
2. **r_b floor:** for the r_b statistic, recipe (b') is floored at 0.020 x (rb_T,f - rb_N) / (T'_f - gamma_N), per
   footing, from the conditioned shell mocks (about 0.007); the no-floor and literal-0.020 variants are printed beside as
   information. Recipe (b) has no floor, as for gamma.
   **Correction, 2026-12-03 about 01:55 UTC, before any shell row was scored:** the sentence just above is wrong. The
   registered recipe (b) for gamma is floored too (`dp3_sigma_sys.py`: (b) = max(0.020, half the full spread)). So "the
   same recipe" floors BOTH r_b recipes, (b) and (b'), at the scaled value, which is what the owner chose. `cs1_score.py`
   applies the scaled floor to both.
3. **Chance-score gate, re-worded (replaces item 2 of decision 2026-12-03):** on the 12-02 data the chunked route must give
   (i) |dR|/R < 1e-3 for every needed pair with reference R >= 1e-4, and (ii) the identical verdict for every one of the
   13,131 needed pairs at both R < 0.01 (cut 13 of the chain) and R < 0.001 (the sigma_sys ladder rung). If (i) or (ii)
   fails, the shell build stops at stage F and reports.
4. Builder stages A-E may run on the shell rows now: their gate E-stageE passed, and they compute no R and no word.
