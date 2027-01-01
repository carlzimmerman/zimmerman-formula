# MPD2 departures

Frozen page: bddf3f30ad.

- **D1 (seen after the run; no number changed).** K4's two grid f = 2 solves stopped at the solver's iteration cap (400)
  with a last relative change of 3.9e-7 (canonical) and 2.3e-7 (alt), above the solver's 1e-7 tolerance, as in MPD1's D2.
  Every f = 1 solve met the tolerance (15 to 74 iterations). The f = 1 to f = 2 change in Phi400 is 0.15 %, twenty times
  inside K4's 3 % line, so no model sigma was added.
- **D2 (note).** The full run's screen output was discarded; `mpd2.out` is the program's own log of the same run.
