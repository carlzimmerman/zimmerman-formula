# RPC1 departures from FROZEN_CRITERIA.md (c8b246663e)

D1 (2026-12-02, before any DR4 row was read): **archive access by login, not anonymous.** ESA's anonymous queue was
full archive-wide (HTTP 429 "maximum number of jobs allowed per user in the queue (50)"; RPC1's anonymous attempts at
18:09Z and 18:19Z both got 429). The owner's words, relayed by the coordinating session on 2026-12-02: "Yes, use login".
The fetch now runs with the existing DP9 login hook (`dr4_push_2026_11_05/DP9_gaia_login_hook`, unchanged): the hook
folder on PYTHONPATH and DR4_GAIA_CREDENTIALS naming the owner's credentials file (path only; the file is never read,
printed or logged by this lane). One job at a time, started only after no release-chain fetch process is alive; the
release chain's own jobs are never touched. The query text, cuts and statistic are unchanged.
