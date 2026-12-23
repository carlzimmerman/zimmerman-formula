# SBL1 departures, and choices the criteria leave open (first program)

## Before the count (22 December, 21:33 to 21:55), no Simba signal beside the data yet

1. **Seen by the writer before the count:** WFI7's result, forecast and rows; the title of THQ1's main count (commit 284b94f507: halos nearer, Simba itself beyond its 99 per cent limit); and, through control 3, Simba's mean halo mass at 10^11 star masses. No line or choice was changed after these.
2. **Lengths and masses.** Simba's catalogue gives comoving kpc and solar masses with h 0.68 put in. As WFI7 does for its own box, both are brought to H0 = 70 (factor 0.68 / 0.70, or 0.013 dex). Star masses are taken as they come, also as the point in the middle.
3. **Halo mass and shape.** WFI7's profile (NFW, smoothly cut at 2.6 virial radii) plus the central galaxy's stars as a point. It is laid through M200c exactly; its scale radius is the least-squares fit to ln M500c and ln M2500c. Mass and radius are then the virial ones of Bryan and Norman, the definition of UniverseMachine's halos. All matter counts, gas too. Halos below 3 x 10^11 have too few particles for this: published concentration.
4. **Satellites.** The catalogue has no halo of their own for satellites. Each gets 0.30 of the halo mass of the central next to it in star mass, UniverseMachine's middle value (0.28 to 0.34 up to log star mass 11.4), at most half its host. They are 4 to 6 per cent of the lone galaxies.
5. **Left out:** 8 centrals above 10^10.6 (one of them above 10^11.2) for which the catalogue gives no M200c.
6. **Joining the skies.** a_c is taken for each sky with that sky's star-mass weights and ring errors, then joined by WFI7's own errors, each scaled to Simba's signal.
7. **Box error.** Eight octants left out in turn; the full 3 by 3 covariance is used. Chi-square with the classes' box errors taken as independent is printed beside it.
8. **Rows.** r3, r6 and r8 use WFI7's own errors of the same rows. For r6 WFI7 prints no rings, only amplitudes against UniverseMachine; these are carried over with UniverseMachine's signal under the same stricter rule. The step is tried on the main case and printed. r4 is Dutton and Maccio 2014, without scatter. r5 is the total mass of the friends-of-friends halo, with the radius grown to match and the same concentration. r7 is the mean of four blurrings.
9. **Control 4** (the criteria give no number): the signal must rise by a factor of more than 1.25 from class to class.
10. **Colours, no vote:** bluest by star formation per star mass, at the sky's blue share in each class.
11. The published numbers of control 3 are formulas written from memory.


## After the count (22 December, 21:51 to 22:10)

12. `sbl1_after.py` was written after count and rows: other random draws, other shifts of the star masses, reading N with the published concentration. No vote.
13. Nothing in `sbl1.py`, and no choice above, was changed after the first count.

Termination line: SBL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
