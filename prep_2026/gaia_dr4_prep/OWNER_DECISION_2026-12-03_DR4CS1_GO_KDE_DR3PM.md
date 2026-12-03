# Owner decision, 2026-12-03 (about 00:10 UTC): DR4CS1 fetch GO confirmed; chance-score tolerance gate; DR3 motions via the release session

Written by the DR4CS1 side session on the owner's answers in its own chat, and committed alone. It edits no frozen file.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## State when the decision was taken

Criteria frozen (`closure_2026_12_03/DR4CS1_shell_250_500pc/FROZEN_CRITERIA.md`, commit dd880d06b6). Owner decisions
2026-12-02r (the four choices) and 2026-12-02s ("approve", relayed by the lead session). Leak audit S2 committed
(af91605ac4): NO LEAK FOUND; every pair file on disk is below 250 pc. The build plan (`BUILD_PLAN.md`, same commit)
gives for 500 pc: about 160-220 GB read from ESA's bulk files, 17-45 GB kept, 8-20 h to the sealed catalogue, about 3 h
after unsealing; it found two items the frozen text does not settle (chance-score memory; DR3 proper motions).

## The questions and the owner's answers (verbatim, the option labels he selected)

1. Shown: "your 'approve' reached me through the lead session ... about 160-220 GB read from ESA's bulk files, 17-45 GB
   kept on disk (282 GB free), 8-20 h to the sealed catalogue, then about 3 h to the result. The leak audit found no
   leak. Record GO DR4CS1 FETCH (cap 300 GB, velocities sealed) and start?"
   Answer: **"GO, start the fetch (Rec.)"**
2. Shown: the 12-02 chance-alignment code would need 22-62 GB of RAM at 500 pc; the fix sums the same kernel density over
   chunks of the training set and matches the original only to sklearn's tolerance (rtol 1e-4); proposed gate on the
   12-02 data: |dR|/R < 1e-3 on all 13,131 needed pairs and the same R < 0.01 verdict for every one.
   Answer: **"Accept tolerance test (Rec.)"**
3. Shown: clean set C2 needs DR3 proper motions; DR4 bulk files hold only DR3 ids; the anonymous archive queue refuses
   queries (HTTP 429); proposal: the release-day session runs the id-list queries under the owner's logged-in archive
   account; this session never uses the login.
   Answer: **"Yes, via release session (Rec.)"**

## What is decided

1. The line `GO DR4CS1 FETCH ...` (criteria section 9) is recorded in
   `dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md` with these words, in its own commit, and the fetch starts.
   The W1 reader's own 150 GB per-product cap is raised in a recorded patched copy; the GO line's 300 GB total cap
   governs and the fetch stops and reports at it.
2. The chunked chance-density route is accepted under the gate above, run on the 12-02 data before any shell row is
   scored; if the gate fails the shell build stops at stage F and reports. Recorded as a departure in the lane's
   `DEPARTURES.md`.
3. The DR3 proper motions for the shell's candidate components and field-calibration stars are requested from the
   release-day session (which holds the login) as id-list queries; under 1 GB returned. If they cannot be obtained, C2
   is reported NOT BUILT (criteria section 6).
4. Not asked; the 12-02 precedents apply and are recorded as departures: bulk row order accepted as Monte Carlo noise
   in seeded stages (W1 note N3); the transport check is the offline comparison of the shell extract with the 12-02
   archive files on stars inside 286 pc; the R statistic (CFG825) is not part of DR4CS1 and is not scored.
