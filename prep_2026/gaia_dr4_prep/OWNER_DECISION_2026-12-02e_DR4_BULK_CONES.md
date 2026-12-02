# Owner decision, 2026-12-02 (release day): the neighbour cones of cut 13 are read from ESA's bulk files, and the chain may build on them

Written by the second lead session on the owner's words in chat, at about 14:57 UTC, and committed alone. It edits no
frozen file. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the
framework.

## State when the decision was taken

Archive data were arriving on the owner's login: 171 of about 480 Milky Way batches and 2 of 12 base-extract chunks
(step G3). No builder stage had run; no candidate list, cone, pair or fit existed. The cone fetch (step G7) is planned
at about 39,000 archive queries and about 47 hours.

## The owner's words

The second lead put this to the owner (quoted from its message):

> "The cones are the long pole at about 47 hours through the archive."
> "If you want the headline sooner, the bulk files could deliver the cones in roughly an hour or a few, instead of two
> days. Under the rule we agreed, the chain builds on a bulk file only on your word, with the archive version as the
> later check. Say so and I'll start that fetch once the candidate list exists."

The owner's answer, verbatim: **"yes use the bulk files for the cones"**.

## What is decided

1. **The cone rows of step G7** (the `all_source_astrometry` rows inside each candidate's cone, with G from
   `all_source_photometry`, Amendment 16(b)) are read from ESA's bulk-download repository by lane DR4BLK1 (product W3),
   under decision 2026-12-02c and a dated addendum to that lane's criteria written before its code.
2. **The chain may build on the bulk cone file** (step G8 and everything after it) once W3's checks pass, without
   waiting for the archive cone fetch. This is the owner's word that the two-route rule asked for.
3. **The archive cone fetch remains the later check.** It runs beside the chain, with the queries and approval already
   on record (GO G7). When it has returned cones, they are compared with the bulk rows; if they differ, the archive
   rows govern and every step built on the bulk cones is re-run.
4. **Unchanged.** The cut (row 13, literal form primary), the cone radius, the columns, the join, the exact-cone
   filter, the completeness check and its treatment under decision 2026-12-02d (B1), the optional tables not searched
   (2026-11-15b Q10). Every result built on bulk cones says: "transport: ESA bulk-download repository (departure,
   owner 2026-12-02); archive spot-check <word>".
5. **The once-only R run (step G14)** is not covered by these words. The rule agreed between the two sessions
   stands: it is not spent on a catalogue built with bulk cones unless the archive spot-check for the cones reads
   TRANSPORT IDENTICAL, or the owner says so in words.

## Not decided here

How the wrapper's step G7 is marked when the chain proceeds on the bulk file (the release-day session's to record as
a departure). Whether the wide-binary base extract may also be taken from the bulk files: it is not needed, the archive
chunks are arriving; the bulk extract is a transport check only.
