# DR4VAR1 departures (append-only)

## D1 (2026-12-03): CFG825's own command line fails on DR4; built through the A17 launcher

`build_variant_catalogue.py --release dr4 --manifest ... --out ...` stopped with `KeyError: 'non_single_star'`
(`out/CFG825_run1_plain_KEYERROR.stdout`, home path scrubbed to repo-relative). The registered `frozen_cuts` builds the
`nss` array from `S["non_single_star"]` (build_catalog.py line 328) before CFG825's patch removes the cut line, and the
DR4 stage A has no such column (DP5 dropped it from the SELECT; cut 12 comes from the A17 union). Rerun once, unchanged,
as the target of `dp6_with_a17.py --reading A17_primary`, which supplies the column; CFG825 then removes the NSS cut, so
the reading cannot change its catalogue. Decided before its count was seen. No file edited.

## D2 (2026-12-03): the union-cache route of section 2 was not needed

`make_union_cache.py` (output `union_cache.json`) found that every on-disk DR4 stage-G cache is the same 26,262-id table
as `dr4_extract/stage_G_corr_primary.npz` (0 value conflicts once the three DR3 rehearsal caches under `sf1/dr3_*` are
excluded; a first pass that included them showed 35,652 conflicts, which is how they were found). A union adds no id,
so no variant was rebuilt through it and gate G0c was not run. Every variant built through the primary route had 0
uncovered ids; CFG825 had 342 (given zero correlation by the driver's offline rule; see RESULT).

## D3 (2026-12-03): `summarize.py` skips builds still running

A first call during batch 2 read an empty build file; a two-line guard was added. No number changed.
