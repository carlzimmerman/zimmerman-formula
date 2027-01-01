# MPD4 departures

Frozen page: 547ac18a2d (sha256 a1e1ce8542cb740df363ed206be9b78eedb74bb5658f7d309603f7a344b71ebd).

- **D1 (seen after the run; no number changed).** K4's two grid f = 2 solves stopped at the solver's iteration cap (400)
  with a last relative change of 1.4e-7 (canonical) and 6.3e-7 (alt), above the solver's 1e-7 tolerance, as in MPD2's D1.
  Every f = 1 solve met the tolerance. The largest f = 1 to f = 2 change over every scored model quantity is 0.34 %
  (canonical) and 0.33 % (alt), nine times inside the 3 % line, so no sigma was added.
- **D2 (note, POST_HOC reading, cannot turn a word).** The counts on which no team is in tension are all on the two
  lightest rows of MWC1's bracket (low, middle1) or on McKee-rescaled rows. On those counts the baryons alone give a column
  within 1.1 kpc of 38 to 43 Msun/pc^2 (ST), below McKee et al. 2015's own census column of 47 +- 3 (as quoted by Horta
  et al. 2024, sec. 5.3). Rescaling a row to McKee's MIDPLANE value does not reproduce McKee's COLUMN. The page fixed
  MPD2's counts and this is reported, not acted on.
- **D3 (note).** The page's tension is one-sided (model above). The record's predicted halos on the low and middle1 rows
  fall BELOW the 1-kpc measurements by up to 22 sigma (Bienayme 2014) and 20 sigma (Guo 2020); this is printed in
  `mpd4.out` and does not enter any word, since the rivals are information only.
- **D4 (note).** The full run's screen output went to a scratch log; `mpd4.out` is the program's own log of the same run.
