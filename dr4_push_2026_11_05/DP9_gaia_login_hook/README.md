# DP9: Gaia archive login for the DR4 release-day fetches (2026-12-02)

Owner's words in chat, 2026-12-02 ~09:30 EST, after ESA's anonymous TAP queue refused every job from 06:00 EST
("User (anonymous) has reached the maximum number of jobs allowed per user in the queue (50)"): **"log me in then
bro"**, then "Yes, I have one" (an ESA Gaia archive account). This reverses decision 2026-11-15b T3 (anonymous access)
for the release-day fetches. No query, table, column, cut or output changes; only who the archive sees.

- `usercustomize.py`: with this folder on `PYTHONPATH` and `DR4_GAIA_CREDENTIALS` naming the owner's credentials file
  (outside the repository, mode 600, written by the owner), every Python process logs in once through astroquery's
  shared `Gaia` object, which all fetchers of the chain use. Missing file, wrong mode or bad credentials: it prints
  `DP9: Gaia archive login FAILED (...)` and continues anonymous. `python3 -I` processes ignore it.
- Checks (2026-12-02, no credentials involved): no variable -> silent; missing file -> FAILED FileNotFoundError;
  mode 644 -> FAILED PermissionError; a planted wrong user/password -> ESA answers 401 "Bad Credentials", FAILED,
  the script still runs; `-I` ignores it.
- The session never reads, prints or logs the credentials file; it passes the path only.
