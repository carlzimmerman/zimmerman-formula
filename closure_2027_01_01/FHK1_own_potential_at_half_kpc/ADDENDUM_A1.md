# FHK1 addendum A1: program P is NOT SOUND for this lane by the frozen sabotage line; an information-only data run of program P, frozen before it runs

2027-01-02. Committed alone, after program P's gate and sabotages and after program J's data run, before program P
reads any Gaia velocity. **Cannot turn any word.** Information only; adopts nothing; no gate word moves; kappa = 1/2,
5.41 and L* FITTED; footings never pooled.

## What happened (numbers seen before this addendum)

- Program P's gate mocks PASS (L +3.3 %, H +3.1 %, Lns +3.9 %; seed sd 1.2 to 1.7 %; spiral seen in all; H - L = 75.5;
  floor 3.85 %).
- **Sabotage S1 (w -> -w, the spiral winding the wrong way) DOES NOT BITE**: L 357.7 (-4.9 %), H 438.6 (-2.5 %), both
  within the 7 % line and the spiral still "seen". By the page (section 3) program P is therefore **NOT SOUND for this
  lane**: it gives no word, and the headline rule makes every headline CANNOT TELL (one program). The committed program
  refuses to read the data in this case, as PSP1's did.
- Noted, not a rescue (POST_HOC, cannot turn the word): both S1 fits end on the time bound t = 0.1 Gyr, so on data
  such a fit would be flagged NOT EVALUABLE by the page's own evaluability rule; the bite line, as frozen, does not count
  a bound. What S1 shows is that at 0.5 kpc this estimator takes most of its potential information from the shape of the
  phase-space density in energy (the bumps in z_max and the bulk), not from the sense of the winding.
- Program J's data run has been read (its words come from the grading script).

## The information run (frozen now)

`fhk1_psp_info.py` imports `fhk1_psp.py` unchanged and, on the page's base window, runs: the base fit with its 20
Poisson resamples (stat); MPD6's giants and the five same-size random subsamples (seeds 21 to 25), giving the
noise-separated term (i); the inner and outer cells, giving (k). The other variants (a to j) are not run (compute).
Printed: Phi500 +- stat, the raw giants shift, s_sub, (i), the two cells and (k), the edge flags, and a partial total
sqrt(stat^2 + a^2 + i^2 + k^2 + floor^2) labelled PARTIAL. n against LW and WC and against the candidate are printed as
information with that partial total. **No word of section 5 is formed from program P.** Output: `fhk1_psp_info.out`,
`fhk1_psp_info.json`.
