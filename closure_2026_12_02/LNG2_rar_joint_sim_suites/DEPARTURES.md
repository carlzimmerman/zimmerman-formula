# LNG2 DEPARTURES and readings (2026-12-02/03)

- **D-LNG2-00: OWNER DECISION, 2026-12-03 (UTC).** The owner's words, relayed verbatim by the coordinating session:
  "m11 only".
  - What was asked: whether to download FIRE-2 public z = 0 snapshots. The choices were m11 only (about 22 GB) or m11
    plus m12 (about 60-100 GB more).
  - Effect: only m11b, m11d, m11e, m11h, m11i and m11q are downloaded and reduced. No m12 file is fetched.
  - Consequence (from the frozen matching rule): SPARC galaxies whose M_bar is more than 0.5 dex from every m11 track
    are excluded from the FIRE comparison. FIRE-2 is therefore scored on the dwarf / low-mass subset, which sets the
    low-acceleration slope. Its size is reported in the result.
  - The criteria listed the m12 runs. This is a departure by the owner's decision, made before any FIRE number existed.
- **D-LNG2-01: reading of ambiguous text.** "interpolated in log at the SPARC point's g_bar".
  - FIRE tracks can hook (g_bar is not monotone in r near the centre; Mercado et al. 2024).
  - The track used is the outer monotone branch: walk inward from 0.15 R200c while g_bar increases.
  - Fixed in code before any FIRE file was downloaded.
- **D-LNG2-02: reading of the error-model check E.**
  - Check E was frozen only for UNDER-prediction (form B forward R below the data by more than 0.03).
  - The smoke run (no FIRE data) found the opposite. Form B's forward R is 0.136 against the data's 0.099, so SPARC's
    stated errors (eD, eInc, 0.11 dex Upsilon) over-predict the observed scatter by about 0.036 dex.
  - This is reported as information. It means the scatter axis has little power: an intrinsic scatter of up to about
    0.1 dex hides inside the stated errors. That helps LCDM's suites and form B alike.
  - No criterion was changed.
- **Smoke run:** `lng2_joint.py --fast` with no FIRE data. It ran the form-B and published-fit rows only, and its output
  is `lng2_FAST.out`. The same rule applies as in LNG1: nothing in the criteria changed after it.
- **D-LNG2-03: code fault in centring, fixed before any FIRE score (2026-12-03 04:15 UTC).**
  - The FIRE-2 snapshots store no Potential field. My fallback centre was the densest stellar histogram cell over the
    whole zoom region, followed by the frozen shrinking sphere. It missed the host by 2.7-19.8 kpc for m11d, e, h and q,
    measured against the release's own `track/host_coordinates.hdf5` (host.position, snapshot 600). It crashed for m11b,
    and that snapshot was deleted despite the crash; the fetch script now keeps a snapshot if its reduction fails.
  - Only m11i was right, at 0.06 kpc from the host, and its profile is kept.
  - The fix: start from the release's host position, then run the frozen shrinking sphere. If that sphere ends more than
    1 kpc from the host position, the host position is kept.
  - m11b, d, e, h and q are re-downloaded and re-reduced. The wrong-centre profiles are kept in
    `fire2_profiles/old_wrong_centre/` for the record and are never scored.
  - A debug pass of the scoring code had been run on the wrong-centre m11e and m11i profiles. It is not a result and
    was not kept.
