# OCR1 DEPARTURES (each with the as-frozen reading first)

## D1 (2026-12-02, before any DR4 row was read): DR4 tables fetched from the ARI mirror, not ESA

Criteria section 9 names ESA's TAP. ESA answered HTTP 429 ("User (anonymous) has reached the maximum number of jobs
allowed per user in the queue (50)") to every OCR1 request from about 13:00 to 14:25 EST. The ARI Heidelberg TAP
service (gaia.ari.uni-heidelberg.de/tap), a mirror of the Gaia Archive, serves `gaiadr4.vari_cepheid`,
`gaiadr4.vari_rrlyrae`, `gaiadr4.gaia_source` and `gaiadr4.dr3_neighbourhood`. The three DR4 queries (Cepheids, RR
Lyrae, BHB cross-match) go there, async, one at a time, with the same ADQL text; nothing else changes
(`ocr1_fetch.py`, `OCR1_TAP=ari`). As frozen the queries would wait on ESA, with no DR4 word today.

## D2 (2026-12-02): owner's login words relayed; not used by this session

Through the coordinating session the owner wrote, 2026-12-02: "Yes, use login" (ESA login through the DP9 hook,
`dr4_push_2026_11_05/DP9_gaia_login_hook`). This session's permission check refused the step of locating the
credentials file, and OCR1 did not work around it. The fetches ran anonymous (D1). `ocr1_fetch_queue.sh` can be run
logged in by the owner in their own shell; it never reads or prints a credential.

## D3 (2026-12-02): DR3 rehearsal of the Cepheid and RR Lyrae paths

Criteria section 9 orders a DR3 rehearsal (CDS VizieR). CDS's TAP and VizieR did not answer (timeouts), ARI does
not serve the DR3 variability tables, and ESA answered 429. The BHB path is rehearsed on DR3 locally (no fetch). The
Cepheid and RR Lyrae DR3 rehearsals run only if ESA serves the DR3 queries in time; otherwise their code path stands
on the twins (TW-DC, TW-H HR, MU-DC, MU-H) and this is stated beside each DR4 word.

## D4 (2026-12-02, 16:10 EST, no DR4 row read yet): ARI mirror overloaded; longer timeout, slower retries

From 14:32 to 16:04 EST every ARI request timed out (pyvo's 10 s read timeout) or returned 502 (proxy error); the
first queue gave up on all three DR4 tables. ESA still answers 429. `ocr1_fetch.py` now gives ARI a 180 s read
timeout; the queue retries each table up to 12 times, 10 minutes apart, one query at a time. Query text unchanged.

## D5 (2026-12-02, 20:14 EST, no DR4 row read yet): the owner runs the logged-in fetch queue

The owner ("Yes, use login", relayed earlier today; D2) started `ocr1_fetch_queue.sh` himself, logged in through
the DP9 hook, writing the lane's data folder. This session stopped its own anonymous ESA DR3 queue and its ARI DR4
queue so the two never write the same files. No credential is read, printed or stored by this lane; the query text
is unchanged. Files from the owner's queue are used as they land (sha256 printed in the run output).

## D6 (2026-12-02, about 21:50 EST, before any DR4 number): DR4 run started before the BHB cross-match landed

Owner's words, relayed by the coordinating session: "or just swing it now". As frozen, the DR4 run waits for the
BHB DR3->DR4 cross-match (`ocr1_xm.csv`, still fetching in the owner's queue). The run starts now on the DR4
Cepheid and RR Lyrae files. The anisotropy beta that the HR route takes from the BHB stars uses the BHB file's own
DR3 proper motions until the cross-match lands (the code path already run in the DR3 BHB rehearsal). The HB slope
from that run is printed as PENDING, not a DR4 word. When `ocr1_xm.csv` lands, the frozen run (DR4 proper motions for
beta) is re-run and reported beside this one; neither replaces the other. Missing DR3 RR Lyrae rehearsal: the queue
gave up on `ocr1_rrl_dr3.csv`; the HR code path stands on the twins (D3).

## D7 (2026-12-03, 02:15 EST): the BHB cross-match never landed

The owner's queue exited without `ocr1_xm.csv` (the cross-match job gave up). This lane starts no fetch of its own
(the queue is the owner's). The frozen BHB run with DR4 proper motions is NOT RUN; BHB stays PENDING, and the HR
route's beta stays the one from the BHB file's DR3 proper motions (D6). Re-running `ocr1_fetch_queue.sh` fetches only
the missing files (it skips any already on disk); then `ocr1.py --run dr4 ... ocr1_xm.csv` gives the frozen run.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
