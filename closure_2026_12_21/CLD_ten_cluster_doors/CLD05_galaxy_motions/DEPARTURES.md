# CLD05 departures from PLAN.md
1. BEFORE any data number: for the 26 pointed clusters the mock level is taken from the fit without a slope (as the data run does); a slope on so narrow a mass range is not measurable.
2. AFTER: two more sky shifts (+5 and -4 deg), because the frozen one (+3 deg) missed my own 5 % line (6.0 %). They give 2.4 % and 2.0 %. The frozen line stays FAIL in `cld05_words.out`.
3. AFTER: `cld05_after.py` lists the pointed clusters one by one. It changes nothing.
4. The trend ordered by X-ray luminosity uses the mock slope without gas noise (-0.088, stored as `e2e/*nonoise.json`), as PLAN section 7 implies; a mock ordered by luminosity was not made.
5. NOT DONE, on the lead's budget request: split by lensing survey, colour, window and tracer sweeps, a binning quantity with no X-ray photons in it, and a second simulation.
6. `cld05_um_*.out` (the simulation alone) were made just before the estimator got separate lower and upper velocity limits for its background band (11,000 then, 11,500 km/s in the mocks). Only the satellites' own dispersions are quoted from them, and those do not use the band.
