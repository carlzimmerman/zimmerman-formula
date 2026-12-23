# PRH1 amendment A1, before any light signal was read

Check 2 asked the signal round random points to stay below a third of the light's error in every ring. With 5 random points per host their own noise is already 0.45 of that error, so the check would fail by chance alone. Found while writing the reading program; no signal had been printed.

Now: 25 random points per host (own noise 0.2 of the light's error), and the check is: root mean square of the random signal over all rings used, in units of the light's error, below one third. Nothing else changes.
