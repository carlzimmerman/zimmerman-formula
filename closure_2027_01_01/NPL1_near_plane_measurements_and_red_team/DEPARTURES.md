# NPL1 departures

Frozen page: 8a15b2a3cc (sha256 1c21c57a4adeeb79ad9b1c527ea5b189f1bd2940a16ca31de203daca65eeb980). Entries: de24558678.

- **D1 (R2's fractions, set before the run).** The page left s (R2) to part B. Part B was read before the program ran;
  the fractions put in `npl1.py` were PS 10 % (the largest phase-spiral error documented, Paper I late times; Paper IV's
  7 to 8 %) and DF 50 % (the factor 1.5 of Haines et al. 2019 and Sivertsson et al. 2022, applied symmetrically as the
  page says, although its documented sign is an overestimate). A second reading R2s (DF 10 %, only the size documented
  in the direction that would help ODF1, Banik et al. 2017) was added before the run. Both are information; neither can
  turn a word. The margin at 400 pc was known before part B (page section 0).
- **D2 (Li & Widrow 2022 left out as a global model).** Its Table 4 values at 0.5 kpc (Sigma_1D 48.8 +- 0.4, Sigma_true
  47.6 +- 0.4) come from an axisymmetric 3D potential model fitted to the same Gaia DR2 giants as Li & Widrow 2021. The
  page's clause on global fitted models and "one entry per team per data set" both point to Li & Widrow 2021 as the team's
  entry. Recorded in ENTRIES.md before any run; printed as information (n +22 to +74).
- **D3 (seen after the run; note, POST_HOC, cannot turn a word).** Li & Widrow 2021's psi(0.5) = 376.1 +- 4.6 is tight
  and sits BELOW McMillan's baryons alone (436.1) by 13 sigma; the rivals range from -19 to +24 sigma against it over the
  25 counts. Its own parameters give psi(0.4) of about 258 (ENTRIES.md source), well below Widmark's 301.8. So the two
  teams do not agree with each other within their printed errors; Li & Widrow themselves report that the cold and hot
  halves of their sample give different psi(z) (the 1D approximation strains). The entry still excludes ODF1 by +33 to
  +55 sigma, and by +4.0 (canonical) and +4.8 (alt) at the least even with a 10 % systematic (R2s), because ODF1's cold
  part adds 190 to 250 km^2/s^2 at 0.5 kpc; the word does not hang on its small error.
- **D4 (seen after the run; note).** K5's two grid f = 2 solves stopped at the solver's iteration cap (400) with a last
  change of 3.9e-7 and 2.3e-7, as in MPD2's and MPD4's D1. The largest f = 1 to f = 2 change of any scored quantity is
  0.24 % on both footings, far inside the 3 % line. No sigma was added.
- **D5 (note).** ENTRIES.md cites Bienayme+2014's K_z at 0.35 kpc as sec. 3.4 (the sentence as found in the arXiv text);
  MPD4 cited sec. 4.1. Same value, same sentence.
