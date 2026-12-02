# Owner decision, 2026-12-02 (release day): ESA's bulk-download repository as the transport for the DR4 fetches

Written by the second lead session on the owner's words in chat, at about 14:30 UTC, and committed alone. It edits no
frozen file: not `PREREGISTRATION_DR4.md` or its 22 amendments, not a cut, a WHERE clause, the estimator, a scorer, the
wrapper, the runbook or SB1's Amendment A2. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here
says the data favour the framework.

## State when the decision was taken

ESA released Gaia DR4 on 2026-12-02 at 11:00 UTC. For three and a half hours every archive query of this record was
refused (HTTP 429: the job queue shared by all anonymous users full at 50). The base extract (step G3) had failed nine
times; the Milky Way proper-motion fetch (SPM1) had cached no batch. **No Gaia DR4 data row had been received.**

## The owner's words

The owner asked how to set up a registered ESA account, then sent the address of ESA's bulk-download repository:
"https://cdn.gea.esac.esa.int/?prefix=Gaia/gdr4/". The second lead read the repository's listings and size files and
put this to the owner (quoted from its message):

> "**What is there:** every table the chain needs, as Parquet files split by sky region: `gaia_source` (586 GB in
> 2,813 files), `dr3_neighbourhood` (29 GB), `all_source_astrometry` (610 GB), `all_source_photometry` (755 GB), and
> the multiple-star tables (a few GB in total)."
> "Rough transfer sizes (my estimates, nothing measured yet): Milky Way proper motions: at most ~70 GB, likely far
> less; Wide-binary base extract: ~100-150 GB, a few hours; Neighbour cones: a few GB to tens of GB, replaces the
> ~47-hour archive fetch."
> "**What it costs:** this is a different transport from the registered one, which is archive queries with the frozen
> query text. It would be a recorded release-day departure. It needs new reader code that writes exactly the files the
> frozen steps consume. It also needs a registered spot-check of bulk rows against archive rows once ESA's queue
> opens, with the archive governing any difference. The cuts, the estimator and every scorer stay untouched."
> "Shall I go ahead with ESA's bulk files as the transport, starting with the Milky Way fetch?"

The owner's answer, verbatim: **"Yes, go ahead"**.

## What is decided

1. **Transport.** The rows that the registered archive queries would return may be read instead from ESA's
   bulk-download repository (`https://cdn.gea.esac.esa.int/Gaia/gdr4/`, the same DR4 tables as VOParquet files), in
   this order: the Milky Way proper motions (SPM1's three tables), the wide-binary base extract (G3), then the
   multiple-star id files (G5) and the neighbour cones (G7) when their inputs exist.
2. **Nothing else changes.** Same tables, same columns, same WHERE clauses, same selection rules (SB1 A2.1 and A2.2),
   same file formats, same cuts, estimator, scorers and labels. A row the archive query would not return is not used;
   a quantity the archive table does not carry is not substituted.
3. **This is a release-day departure** from the registered transport (archive queries; Amendment 19 allows only a
   synchronous fallback). It was decided after the release and before any DR4 row was received. Every result built on
   bulk-fetched rows says so: "transport: ESA bulk-download repository (departure, owner 2026-12-02); archive
   spot-check <word>".
4. **Archive spot-check, registered now.** When ESA's queue admits a query, bulk rows are compared with archive rows
   for the same stars, using the queries and approvals already on record. If they differ, the archive rows govern and
   every bulk-derived result is re-run on them. Until then the word is SPOT-CHECK PENDING.
5. **Sizes approved** (as stated to the owner): at most about 70 GB transferred for the Milky Way fetch, about
   100-150 GB for the base extract, a few GB to tens of GB for the cones; the multiple-star tables a few GB. Only
   filtered rows are kept on disk. Anonymous HTTPS, no login.
6. **Who.** The second lead's lane DR4BLK1 (criteria committed alone before any code) builds and runs the readers and
   hands the files to the release-day session, which runs every scored step as its runbooks say. The archive loops
   keep retrying beside it.

## Not decided here

A registered archive account (the 2026-11-15b decision T3, anonymous access, stands). Whether a bulk-derived file
replaces or sits beside an archive-fetched one if both come to exist: the archive file governs (item 4).
