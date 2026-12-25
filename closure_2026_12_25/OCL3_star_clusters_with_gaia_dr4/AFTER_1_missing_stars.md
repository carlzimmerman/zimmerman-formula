# OCL3, check after the reading: are the fast stars missing from the member lists?

Written after the first program's reading and before any star of this check was asked for. **It cannot change word 1.** It says how to read it.

**Why.** Word 1 asks for a guard (slope with size) that the fresh clusters did not pass. The guard stands for one question: could the lists have lost the fast stars of clusters that do follow the law? That can be counted.

**What the law would need.** A soft loss that turns a law spread s into the read spread r keeps the share (r/s)^2 of the stars. With the middle values read, 0.272 against 0.680 km/s, that is 0.16: **about 5 missing stars for each listed one.** With only a quarter of the mass, still about 2. They must be in Gaia, at the cluster's place and distance, within 2.5 km/s of its motion.

**Count.** 150 of the fresh small clusters, drawn by a fixed seed. All Gaia DR4 stars (`gaiadr4.gaia_source`), listed or not, with RUWE below 1.4, speed error below 0.15 km/s, G brighter than the cluster's faintest star used, parallax within 3 errors (0.03 mas added) of the cluster's. Inside the half-star radius, against a ring at 1.5 to 2.5 tidal radii, scaled by area. Speed = distance from the listed members' middle motion on the sky.
- **X = stars above the field, not listed, below 2.5 km/s, per listed star** in the same place with the same cuts. Error from clusters drawn again. Doubles and stray streams count as missing, which favours the law.
- **Control:** the same between 3 and 5 km/s, per listed star and scaled to the same area of motion: should be near 0.

**Lines.**
- **THE MISSING STARS ARE NOT THERE:** X plus 3 errors below 1.
- **THEY MAY BE THERE:** X above 2.
- **CANNOT TELL:** else, or if the control is more than 0.3 from 0.

Guess: X about 0.3.
