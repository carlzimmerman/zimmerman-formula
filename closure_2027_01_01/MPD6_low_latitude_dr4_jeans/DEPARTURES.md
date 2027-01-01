# MPD6 departures

Frozen page: 6f70399c8e.

- **D1 (transport only; written into the fetch script before any row was read by the lane's program).** Three of the
  24 source_id ranges (07, 14, 20: the Galactic-centre and Cygnus directions) were ABORTED by the archive when asked in
  one anonymous job, though their COUNTs ran. `mpd6_fetch.py` was changed to fetch an aborted range in four sub-ranges,
  recursively up to three levels, and to join the pieces in source_id order under one header. The page's rule is kept:
  each range's file has as many rows as the COUNT of the whole range (07: 36,651; 14: 55,914; 20: 51,671), and the
  total, 554,390, equals the total COUNT of the joined query. The selection, columns and ranges are unchanged; the
  sub-range queries are in `mpd6_fetch.log`. The fetcher was stopped and restarted twice (my own process ids only) to
  make this change; the ranges already on disk were not re-fetched.
- **D2 (information, no number used in a word changes).** The page quotes baryons alone over 100 to 400 pc as
  "211.2 to 280.8" from MPD3's RESULT; the file the page names (`mpd3_models.json`) holds 189.6 to 280.8 over all 25
  counts (the smallest is the "low" row on McKee's count, whole galaxy, 189.6; MPD3's RESULT range matches the own-count
  rows). The program prints the file's range, as section 5 says. It enters no word.
- No line of the page was changed after a number of the new sample was seen. The mocks passed as frozen (no
  estimator change), and all three sabotages bit as frozen.
- **D3 (POST_HOC, information only, written after the data run; it cannot turn a word).** The word hangs on the
  north / south term. Without it, sigma_tot would be 29.7 (Seg) and 38.4 (Full), and n would be +3.34 / +3.99 (Seg,
  canonical / alt) and +2.98 / +3.54 (Full). The page adds the larger half's shift (37.0 and 38.2) in quadrature, as
  MPD3 did; the base already uses both hemispheres. The north half alone gives 270.8 (Seg) and 291.4 (Full), the
  south half 205.5 and 223.7: the same north-south gap of 65 to 70 that MPD3 found with |b| >= 20 deg, now in a
  sample that reaches the plane with about 8,500 stars per 25-pc slice. So the gap is not a sampling artefact of
  MPD3's geometry; it reads as a real north-south asymmetry of the disc near the Sun (the vertical wave known from
  Gaia), which a one-dimensional equilibrium Jeans analysis cannot remove. This reading is stated, not scored.
