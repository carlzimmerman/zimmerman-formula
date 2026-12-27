# The look at AGC 113949 in one Apertif cube: rules, written before the cube is fetched

2026-12-27. Carl's decision (2026-12-27): fetch one public cube. Information only; adopts nothing; no gate word moves.

- Cube: night 200301001, beam 14, cube 2 (`HI_image_cube2.fits`, 2,128,688,640 bytes), Apertif DR1, ASTRON. Chosen before any look for the lowest noise (1.86 mJy per beam) among the seven nights whose beam 8 or 14 lies 0.22 degrees away; all seven carry the archive's flag G.
- Place 27.4108, +30.6808; cz 7381 km/s, line width 48 km/s, both from ALFALFA. The header says which frame its frequencies are in; the shift to the Sun's frame is taken off if it is not already.
- Read: the sum over cz +- 32 km/s, at the cube's own beam, highest value within 30 arcsec of the place. Its noise: the same number (highest within 30 arcsec) at 500 or more places without a known source inside 0.35 degrees of the beam's centre, same channels.
- **SEEN** if fewer than 1 in 500 blank places reach it and the sum is at least 5 times the noise per beam; **HINT** if fewer than 1 in 50; else **NOT SEEN**. Expected before the look, if the flux of ALFALFA (0.44 Jy km/s) falls in one or two beams: 4 to 7 times the noise.
- A tilt is not read from this cube, whatever it shows: at the beam's length it cannot be. Velocity shift across the galaxy may be described, with no number for the law.
