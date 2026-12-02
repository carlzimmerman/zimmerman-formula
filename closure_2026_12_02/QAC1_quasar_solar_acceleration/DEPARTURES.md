# QAC1 DEPARTURES

## D1 (2026-12-02, before any quasar data was read): archive login for the two fetches

ESA's TAP server refused every anonymous job and sync query from this lane (12:58, 13:04, 13:13, 13:14, 13:26 EST) with
HTTP 429, "User (anonymous) has reached the maximum number of jobs allowed per user in the queue (50)": the queue shared
by all anonymous users was full. Owner's words, 2026-12-02, relayed by the coordinating session in answer to this lane's
question: **"Yes, use login"**. The DR3 and DR4 jobs therefore run logged in through the existing DP9 hook
(`dr4_push_2026_11_05/DP9_gaia_login_hook`, v2), one job at a time, never touching the release chain's jobs. No query,
table, column, cut or output changes; only who the archive sees. The session passes the credentials file's path only;
no credential value is read, printed or written anywhere.

D1 status: this session's permission settings refused to launch the logged-in fetch itself (the tool's own decision, not
the owner's). The logged-in fetch is left as one command for the owner to run in a terminal:
`closure_2026_12_02/QAC1_quasar_solar_acceleration/qac1_fetch_login.sh dr3 dr4`. Meanwhile anonymous retries continue
every 12 minutes (`qac1_fetch_retry.sh`); whichever lands first writes `data/<release>_crf_pm.fits`, and both scripts skip
a release whose file exists. If both fetches run, they still run as one job at a time each; RESULT.md states which
route fetched each file.
