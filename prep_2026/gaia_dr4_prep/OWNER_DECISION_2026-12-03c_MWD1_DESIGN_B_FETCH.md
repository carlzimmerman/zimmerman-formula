# OWNER DECISION 2026-12-03c: lane MWD1, design B frozen and fetched (owner's words relayed verbatim)

Recorded 2026-12-03 by the MWD1 session, before any criteria, code or new row of design B. kappa = 1/2 and the share
5.41 FITTED; footings never pooled; not theory closed. Adopts nothing.

## The words

Relayed verbatim by the coordinating session (the lead session that started lane MWD1). The owner wrote in the
coordinating chat, not in the MWD1 session's chat, about 03:25 UTC on 2026-12-03.

- The coordinating session's list to him: 'Waiting for your word, no rush: the Milky Way "design B" fetch, the
  epoch-astrometry screen draft, the bare-law paper, and the slight-rise lane.'
- His reply, verbatim: "the Milky Way "design B" fetch, the epoch-astrometry screen draft, the bare-law paper, and the
  slight-rise lane. yes to all i want my mac cranking"
- He had just said "im going to sleep now", so no question can reach him tonight.

## What it approves for MWD1

1. Freezing design B of `closure_2026_12_03/MWD1_milky_way_decision_design/PREREG_DRAFT.md` (origin c66972bc4a) as
   that folder's `FROZEN_CRITERIA.md`, committed alone before any code of the run or any new row.
2. The fetch of the draft's section 5:
   - one COUNT query, then logged-in chunked TAP jobs on `gaiadr4.gaia_source`, stopping above 20 M rows
     (about 2-5 GB);
   - the Zhang+23 XP parameter catalogue from Zenodo (about 41 GB);
   - both kept outside the repo. The GO line goes in `dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md`.

## Stated beside it, as the draft states it

- The draft recommended **no fetch for a decision**.
- The lane's map puts the chance of a preference word from design B at about 0.14-0.18, whichever prediction is true.
  The expected word is LEVEL on both footings.
- The owner chose to run it. Its word is INFORMATION beside SB1's (decision 2026-11-25 gives P2 one self-built
  analysis) and carries "self-built only".

## Choices the draft left open

The coordinating session asked for this rule:
- take the draft's recommended option wherever it states one;
- otherwise take the more conservative option and list it in the lane's `DEPARTURES.md` as "chosen without the owner,
  for his review", or hold that part until morning.

## Operating limits relayed by the coordinating session (not the owner's words)

- No ESA bulk file is read before about 05:00 UTC; never more than 8 bulk connections in all.
- The DR4CS1 chain has priority. Work runs at nice 10 or lower priority, with at most 6 workers, and is
  checkpointable.
- Stop and report if free disk falls below 150 GB.
- Model work stops at a weekly meter of 89 % (the owner's cap tonight is 90 %).
- Neither the coordinating session nor MWD1 handles the owner's ESA login in any form. The logged-in TAP jobs are
  handed to the release-day session. If its login is not live, everything else is prepared and the lane stops there
  for the owner.
