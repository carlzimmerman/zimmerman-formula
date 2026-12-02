# Owner decision, 2026-12-02 (release day): row V1 of lane VET1 takes reading R1

Written by the second lead session on the owner's word in chat, at about 23:50 UTC, and committed alone. It edits no
frozen file. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the
framework.

## State when the decision was taken

The registered DR4 wide-binary results are complete and final (label UNDECIDED on both footings; R UNDECIDED). The
owner approved lane VET1's fetches earlier the same evening ("yes publish v2.0 and go on vet1"; approval lines
GO VET1 DR3 and GO VET1). No VET1 query has been accepted by ESA's archive yet (the anonymous queue refused all of
them), so no per-star VET1 column and no V1 table has been seen by anyone. Tonight's post hoc lanes had shown that
the excess over Newton rises with RUWE inside the registered cut and sits in the low-mass half
(`closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/`, `closure_2026_12_03/DR4NZ1_noise_inflation/`); the owner
knew this when he chose.

## What the owner was shown

The five readings of row V1, as lane VET1's `RESULT.md` states them and as its agent restated them in one sentence
each: R0, V1 never computed; R1, veto any star with `astro_scanangle_sig35 > 3.7`, ESA's empirical validation cut,
which ESA calls preliminary; R2, ESA Table 15.11's cuts, calibrated for variable sources; R3, veto stars with
`gbms.scan_angle_spurious = true`, which covers only the faint bottom of the main sequence; R4, veto stars with
`all_source_astrometry.spurious_class != 0`. The second lead recommended R1 and said why: it is the only reading
that gives a general per-star astrometric veto across the whole sample, and it uses ESA's own threshold.

## The owner's word

Verbatim: **"R1"**.

## What is decided

1. Row V1 (and V12, which combines it) is computed under reading R1 and no other: a star is vetoed if
   `astro_scanangle_sig35 > 3.7`. The other readings are not computed.
2. The V1 table may now be fetched as the lane's departures say (after the reading is set), for the stars of the
   registered primary catalogue, under the GO VET1 line.
3. Unchanged: VET1 is information only, has no verdict weight for any theory and changes no registered label; its
   frozen criteria, thresholds for the other rows and checks K1 to K3 are not edited; the reading was chosen before
   any V1 value was seen.
