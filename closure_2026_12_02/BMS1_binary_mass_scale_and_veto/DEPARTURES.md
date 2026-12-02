# BMS1 departures and implementation readings (written as they arose; none changes a rule after data)

- **D1 (twin A planting domain, before any BMS1 data).** The Banik+2024 cubic is defined for ln M in [-1.46, 0.99]
  (M in [0.232, 2.69] Msun); outside it the pipeline's `MG_of_mass` saturates. Twin A therefore plants only systems
  whose planted masses lie inside that domain. Found on a synthetic table (no Gaia data).
- **D2 (twin A faintest bin, before any BMS1 data).** On the synthetic table twin A recovers the planted ratio in
  8 of 9 bins; in M_G [10, 11.1) it reads ln r -0.0162 against -0.0090 planted (z = -3.3 on a 0.002 error). Cause: the
  chain's clip at M_G 11.1 and the A2 rule M_G <= 11.1 truncate the magnitude noise at the faint edge. By the frozen
  rule that is a twin FAIL in that bin; it is reported as such, not tuned away. The same edge effect applies to the
  real data (with larger scatter), so the faintest bin carries a known one-sided bias.
- **D3 (rate rule).** The fetch runner waits until no release-chain fetch (fetch_nss_dr4, fetch_extract_dr4, cones,
  VET1, SPM1) is alive before each query, then sends DR3 then DR4, one at a time.
- **D4 (rate rule changed by the owner, 2026-12-02).** The owner, relayed by the coordinating session ("if compute is
  not available then at least try to fetch ... so it will be ready"), asked for the prefetch now. The release chain's
  G5 fetch had 17 of 19 tables left after 20 minutes, so BMS1 sends its own single query beside it: one BMS1 query
  at a time, DR4 first, then DR3; on 429, back off >= 11 minutes and retry.
- **D5.** Anonymous queries get an instant 429 while the release chain's G5 job runs (per-IP job slot, inferred: G5 keeps succeeding). Retries raised from 6 to 20 (11-minute back-off) so the fetch outlasts G5.
- **D4 amended (login, 2026-12-02).** The owner answered the login question, relayed by the coordinating session, in
  exactly these words: "Yes, use login". From then on BMS1's DR3 and DR4 mass queries run logged in through the existing
  DP9 hook (`dr4_push_2026_11_05/DP9_gaia_login_hook`, PYTHONPATH + DR4_GAIA_CREDENTIALS naming the owner's file outside
  the repository; BMS1 passes the path only and never reads, prints or logs any credential). Still one BMS1 job at a time,
  never touching the release chain's own jobs; reading of "after the release chain's jobs": BMS1 sends its job while
  the chain's G5 job runs, and the archive queues the account's jobs behind the chain's. The anonymous retries before
  this all returned HTTP 429 and fetched nothing. Query text unchanged ("anonymous" in A1 is superseded by this line).
- **D4 amended, status.** Starting `run_fetch_login.sh` (the DP9 login route) was refused by this session's permission settings (auto-mode classifier: unauthorized access). It has not run, and no logged-in BMS1 job was sent. The anonymous route (20 tries, 11-minute back-off) continues until the owner allows the login route in this session's permissions.
- **D4 amended, run.** The owner started `run_fetch_login.sh` himself in his own terminal at 13:32 local on 2026-12-02 (relayed by the coordinating session). BMS1's own anonymous loop was stopped then, so only the owner's logged-in job writes the mass files.

D6 (2026-12-02, 21:35 UTC). The DR3 `binary_masses` query (A7 rehearsal, non-scoring) returned HTTP 500 on all 20 tries of the owner's logged-in run and gave up. The DR3 rehearsal of the Part A mass path is not run; the DR4 numbers do not depend on it. Twin A and its mutant were run on the real DR4 sample instead (twin A strict FAIL in 3 bins at |z| 2.2-2.7, recovery error <= 0.005 in ln r; mutant bites). Reported, not tuned.

D7 (2026-12-02, after 21:35 UTC). VET1's default fit gate waits for a release-wrapper fetch window; the release-day loop has ended for good (no `dr4_release_day.sh` or `fetch_extract_dr4.py` process alive; origin holds G14 and RESULT_2026-12-02.md), so that window never opens again. BMS1's fits use VET1's own documented `VET1_FIT_GATE=idle` mode (no heavy job), which vet1_rows.py reserves for exactly this case. vet1_rows.py unchanged (sha checked). Fits run one at a time, nice 15.
