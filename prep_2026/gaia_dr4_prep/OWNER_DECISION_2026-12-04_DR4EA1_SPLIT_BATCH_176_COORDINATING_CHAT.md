# Owner decision, 2026-12-04 (relayed about 20:57 UTC): split DR4EA1 phase A batch A1 176 (the coordinating chat's word)

Written by the DR4CS1 / DR4EA1 side session on the owner's words as relayed verbatim by the coordinating session; committed
alone. It records a second word on the same question. kappa = 1/2 FITTED; footings never pooled; not theory closed.
Nothing adopted.

## The question and the owner's words (verbatim, as relayed)

The coordinating session asked: "Do you want batch 176 split into single-star requests, skipped whole, or retried as is?"
The option he chose was described to him as: "Split the batch into single-star requests with the same limits, keep every
star that delivers, and skip and list by id any that still fails."

**"Split it"**

## How it stands beside the first word

The owner gave "Split batch 176" in this session's chat a little earlier, on a description that requested the batch in
groups of 5 and then one star at a time (`OWNER_DECISION_2026-12-04_DR4EA1_SPLIT_BATCH_176.md`, 5ba15494ca on origin). The
fetch was restarted on that decision at 20:55 UTC (code and tests 8589a53fc2 on origin, DEPARTURES D-EA1-L10). The two
words agree on what happens to each star: every star that delivers is kept, and a star still refused on its own is
skipped (recorded as without epoch data, `refused_alone`) and listed by id in the lane's files (DEPARTURES and the phase A
report). The running code reaches single-star requests only for a group of 5 that is refused, which sends fewer requests
when one star is the problem; requesting single stars from the start is a one-line change (`SPLIT_SIZE = 1`) if the owner
wants that literally.

## Limits (unchanged)

"The same limits" for this fetch are the frozen DataLink limits: anonymous access to the same host, at most 2 connections
(the 8-connection limit is the bulk repository's, not DataLink's), at most 25 ids per request, every back-off and stop rule,
the 60 GB cap. A star counts as refused on its own only if another request of the fetch was delivered during its back-off;
otherwise the usual refusal stop applies.

## Scope

Batch A1 176 only. Not covered: splitting or skipping any other batch, any change to limits, any new fetch. Another batch
behaving the same way is a new question for the owner.
