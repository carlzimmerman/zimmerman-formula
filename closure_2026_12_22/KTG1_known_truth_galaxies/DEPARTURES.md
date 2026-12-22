# KTG1 departures

All five were made while running the checks on my own disc and on the settled model galaxy (agama), before any speed, step or pull of h277 or m12i was read. Of those two only the mean motion of the stars at their centres had been printed (D2), and m12i's published pull tables.

- **D1 (KA4).** m12i's table for gas and stars holds the potential only, no slopes. The slope check of KA4 is done on the dark part; for gas and stars the check is that other ways of reading the table (two other spline scales, the finer angular fit) move the step of the true curve by less than 1 km/s and the pull by less than 2 per cent.
- **D2 (frame).** Demanding that the stars within 1 kpc of the centre stand still is biased: the catalogue stops at brightness 21, so the near side of the turning bulge is over-sampled. It gave (13.2, 243.8, 8.0) for agama, off by 1.8 km/s forward. The authors' own solar velocities are used instead:
  (12.9, 245.6, 7.8) for h277 and agama, (-17.2, 235.2, -11.5) for m12i. KA3 now asks that the central mean agrees with them to 5 km/s.
- **D3 (young stars in agama).** The model's ages were painted on by a network trained on h277, so its "young" stars are not a settled population: over the whole ring they read 219 km/s where the red stars read 240 and the model has 242. They cannot test the method. KA2 is therefore asked of the red stars only.
  For the young stars the known answer is a cold disc of my own (KA1b): twelve windows with as many stars as h277 has, V within 2 km/s, step rms at most 2 km/s after noise.
- **D4 (more stars).** Two thousand stars per place left 13 per cent of noise in the pull. Now 10 chunks per galaxy instead of 3 or 4, and for test 2 all settled stars (logTe < 3.88, M_G < 4.5, complete at that ring) instead of red ones only.
- **D5 (bias of the fits).** Fitting the logarithm of binned counts reads the pull 18 per cent low when bins hold few stars (40 random subsets of agama's ring against the whole ring). Densities are now fitted by maximum likelihood without bins, same shapes and ranges as frozen; the spread sigma_z^2 by a straight line through the single stars; the radial spread by its own likelihood.

Later:
- **D6 (running).** The first main run was cut off by a two-minute limit inside test 2, after test 1's words were on the screen. `ktg1.py` was then split so the two tests run apart; nothing else changed, and test 1 came back the same. `ktg1_after.py` and `ktg1_redteam.py` were written after test 1's words were read and carry no frozen word.
- **D7 (red team).** The first patterns chosen to test the streaming terms were useless (two gave no step to correct, one sat on a resonance). They were replaced by three away from resonances; both choices are named in the file.
- **D8 (addendum A, a file name).** The first run of `ktg1_addA.py` stopped before any number: my file of snapshot stars had a name the mock loader picks up. Moved to its own folder; nothing else changed.
- **D9 (addendum A, KB4).** Written for old stars; run on all star mass against the mock's bright red stars. It fails, and stays FAIL. Its purpose, that the frames agree, is met by the direction-by-direction match of the false steps (0.98), found afterwards.
- **D10 (addendum A, A3).** The frozen spread s_K treats an error that is the same all round as if it were scatter. h277's 35.5 per cent is nearly all of that kind and belongs to my reading; the words are kept and marked not to be quoted. `ktg1_addA_after.py`, `ktg1_addA_bars.py` and `ktg1_addA_fixed.py` were written after A1 to A3 were read and carry no word.
