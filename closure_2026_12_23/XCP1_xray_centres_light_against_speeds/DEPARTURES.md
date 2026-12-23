# XCP1 departures and notes

- **D1 (before the reading).** The light's limits are met by whole rings inside them: "0.2 to 1.5 R200X" is 0.25 to 1.48, "from 0.35" is from 0.45, "to 1.0" is to 0.81. The forecast on the frozen page was made with the same rings.
- **D2 (after the first reading, before the new sky).** `xcp1_sky.py`, `xcp1_box.py` and `xcp1_data.py` were given the new sky as a further choice; what they do for the first sky is unchanged.
- **D3 (found after both readings).** The correction for missing redshifts near a centre was the table RBC1 made for lone galaxies (0.76 at 34 kpc). In clusters it is far too mild: 0.44 of the outer share inside 0.1 R200X, 0.70 at 0.3 (`xcp1_after3.out`). The frozen numbers keep the mild table. With the measured share the first reading goes from +0.129 to +0.22 or +0.24.
- **D4 (found after both readings).** The jackknife error of the new sky (0.245) is mostly one loose number of the fit, the width of the speed mixture. Held at the twins' value it is 0.110 (`xcp1_after.out`). The frozen numbers keep the loose fit.
