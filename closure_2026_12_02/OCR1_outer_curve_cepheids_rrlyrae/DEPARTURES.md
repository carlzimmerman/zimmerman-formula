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

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
