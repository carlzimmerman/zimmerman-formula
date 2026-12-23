# Choices of the blind second program, written before any light bending of the made sky was read (2026-12-22)

Only `FROZEN_CRITERIA.md` of this lane was read.

- **Sky:** 24 light cones (8 for each of three directions) of about 90 square degrees, z 0.04 to 0.56, through the box; each length of box moved sideways at random. Distances with H0 70 and the list's matter density. Box lengths and masses divided by 0.7. The box stays at its own epoch, lengths there are proper.
- **Star masses:** the box's star mass with 0.10 dex of scatter, ranked, set to the number per volume of KiDS-bright on V8's scale (0.056 added). Below the mass where the catalogue is complete at z 0.1 the shape of a published count is used.
- **Brightness:** a galaxy is kept with the chance that a real one of its mass and redshift is brighter than r 20. This is the only use brightness has in the rule.
- **Photometric errors:** drawn from 414,897 KiDS-bright galaxies with DESI redshifts, nearest in mass and redshift. The star mass moves with the wrong distance.
- **Rule:** as V8: proper distance under 3 Mpc between photometric places, star mass above a tenth. Lenses near a cone's edge are not used.
- **Lenses' redshifts:** made lenses are weighted to the real numbers in cells of mass and redshift, ALL to ALL and list to list, and with the lensing weight of their redshift. Shares passing are weighted to the real candidates.
- **Wrong distance:** a made lens is read at the wrong radius and with the wrong strength, as in the sky.
- **Halos:** NFW with NWT31R's soft edge, the box's virial mass exactly inside the virial radius, mean concentration of Duffy et al. 2008 (virial). Every host above 1e10 Msun/h within 40 Mpc/h along the line of sight, by exact circles over its projected profile.
- **Satellites:** halo of the largest mass they ever had, cut where the mass inside is their present mass. Their host acts with that mass taken off. Other satellites' subhalos are not separate lumps, they are part of their host.
- **Stars:** a point of the galaxy's star mass at the centre; the halo carries the rest.
- **Matter outside halos:** NWT31R's way: hosts of 1e10 to 1e11 Msun/h stand for all missing clustered matter. The factor is counted again, because soft edges already hold a part: 6.4.
- **Section 5, check 3:** ratio = amplitude of the made sky that fits the sky best, over rings and bins, inverse shape-noise variance. Rings by their mean radius: 0.4 to 1.1 = rings 9 to 12, 1.1 to 2.6 = rings 13 to 15, 0.05 to 0.4 = rings 3 to 8. Check 2 uses the lensing weight.
- **Factor A:** fitted on rings 9 to 15 of ALL, on the surroundings (other halos, hosts, matter outside halos), own terms as they are.
- **Section 6:** mean difference in Msun/pc^2 over rings and bins, inverse variance of the measured list. Errors: leave-one-out over 52 sky patches (ALL and list together) and over the 24 cones.
- **Random points** are not taken off the sky (method F). A row with them taken off is information.

## Changes, with the time they were made
- 20:42, before any light bending of the made sky was read: control 1 failed at first (up to 2.6 per cent for the lone halo, up to 12 per cent half a megaparsec off). Two causes. The reading between rings used straight lines on a steep curve: now a cubic. The off-centre check compared one single distance, while the program keeps distances in steps of 11 per cent: it now compares twelve distances over three steps. Limit unchanged, 2 per cent.
- 20:50, still before any light bending of the made sky was read: control 2 missed its line beyond 1.1 Mpc (-0.015 +- 0.006). Found: the steps in distance leave a small remainder, alternating from ring to ring, that even lenses would see (`b3_kernel_zero.py`). It is worked out without any lens and taken off everywhere.
