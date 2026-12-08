# HSB1 addendum A1 frozen criteria (2026-12-08): a record-only (1 - b) set and a fixed grid

Committed alone, before any A1 job runs. The main run had started. When this was written it had printed only
form B's injection-off Z (+4.408 / +4.074, LFX1's own) and no LCDM number. Not blind to LFX1.

**Why.** After the main criteria were pushed (5529ae08db), the session that started this lane asked for a HOLD on new
web fetches. A standing rule says no new fetch without a GO line typed by Carl. The main criteria's set D was compiled
by a subagent that had already opened arXiv abstract pages and two full texts, Mahdavi+13 and Ettori+19, before the
hold arrived. That is disclosed here and in the result.

**Record-only set.** It uses only values on the record before HSB1, from
`opus_48_extended_research/reviews/WL_VS_HYDRO_ETA_2026-06-20.md`:
- Smith+2016: beta 0.90-0.95, midpoint 0.925;
- Eckert+2019, X-COP non-thermal: about 7 % at R500, 0.93;
- X-COP hydrostatic vs weak lensing: HSE 10-15 % below WL, midpoint 0.875.

The median is **0.925** and the range **0.85-0.95**.

Kept out of the set:
- Applegate+16 is at r2500.
- Hoekstra+15 is Planck-SZ, 0.76.

Both stay information, as in the main criteria.

**Grid.** RC at (1 - b) = 1.0, 0.9, 0.85, 0.8 and 0.7, plus 0.925. Form B carries no hydrostatic input, so its Z is the
same at every grid point.

**Words.** The same rule as the main criteria, applied to the record-only central value and range. If Carl's GO line
does not arrive, the record-only word is the graded word, and the fetched set D's word is information. If it does
arrive, set D stays the frozen primary and the record-only word is information.

**By hand.**
- 0.925 is at the line, about -2.0 / -2.2: FAILS at h0686, PASSES or FAILS at h0672 by hundredths.
- The range straddles the line, so the word is **CANNOT BE DECIDED WITH DATA IN HAND**.
- Grid:
  - 0.9 about -2.4;
  - 0.8 about -4.0;
  - 0.7 about -5.6.

Controls: unchanged. kappa = 1/2 and 5.41 are FITTED. Information only. Adopts nothing. Changes no gate word.
