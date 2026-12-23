# ENV3 main program: choices the criteria leave open, and departures

2026-12-22. D1 to D17 were made between 19:35 and 20:05, **before any made profile was compared with any measured one** and before the measured ALL stack was looked at.

- **D1 Catalogue.** Read again from the raw file, because the reduced files of NWT31R have no link from a satellite to its host. Hosts above 1e10 Msun/h, galaxies above 10^8.3 suns. Units checked: masses Msun/h (the virial density comes out at 84.9 against 84.9 asked).
- **D2 Star masses.** 0.10 dex is added to the catalogue's true star mass, then galaxies are ranked and given masses by the number per volume ENV2 measured (DESI, list's scale). So the scatter does not change the counts. Below 10^8.52 the count is carried on along its slope.
- **D3 Lens redshifts.** A lens is a real unmasked galaxy with 0.1 < photometric z < 0.5 and a DESI redshift; it lends its listed mass, photometric and real redshift. They are weighted so that listed mass and photometric redshift follow all 736,188. 40,000 per mass bin and viewing direction. Those that pass the rule are weighted to the real list's own mass and photometric redshift.
- **D4 The rule.** Ball of 3 Mpc round the photometric place, as the list; neighbours brighter than r 20 and with photometric z below 0.5. ENV2's version took the change of place with redshift at z 0.19 for all; here it is taken at the lens's own redshift, in ten steps.
- **D5 Halo profile.** NWT31R's soft edge (NFW times (1+(r/rt)^4)^-2). Catalogue masses are virial, so they are turned into M200 first. Concentration: Duffy et al. 2008, the record's "usual" one, no scatter. The whole matter of the halo follows this profile; the galaxy's stars are taken out of it and put at the centre. For neighbours the stars are not put at their centres.
- **D6 Edge beyond the virial radius.** The soft-edged halo holds more than its catalogue mass in all. This is not taken off again.
- **D7 Matter outside resolved halos:** light hosts (1e10 to 1e11 Msun/h) count 10.87 times (NWT31R's number). Row "left out": they count once.
- **D8 Subhalos.** A host's catalogue mass includes its satellites' mass. So other satellites are not added again; the lens's own subhalo is added when the lens is a satellite.
- **D9 Tidal radius:** rt = d (m(rt) / (2 M_host(d)))^(1/3), the usual one for a circular orbit in a halo with a flat rotation curve, with the real distance d in the box.
- **D10 Depth.** The whole box (357 Mpc) is projected, not a window of 107 Mpc as in ENV2, because the photometric rule also removes lenses with galaxies far in front or behind.
- **D11 Lengths.** The box is kept in comoving lengths and each lens is seen at its own redshift.
- **D12 Photometric distances.** The measured stack uses photometric distances for ring and strength. The made one does the same: ring and strength are changed lens by lens for the difference between real and photometric redshift.
- **D13 Pairs.** Sum over lens and halo with a table of the ring-mean signal of a halo seen off-centre (own code, control 1).
- **D14 Lens weights** by photometric redshift and ring, the mean pair weight of the real galaxies.
- **D15 Errors of the made sky:** scatter over four quarters of the box, divided by 2, averaged over the three directions. The three directions are not counted as independent.
- **D16 Factor A:** least squares with inverse-variance weights over bins and rings from 0.4 to 2.6 Mpc of (measured ALL less own halo) against surroundings. Hosts of satellites are part of the surroundings.
- **D17 Joined ratio:** ratio of the two weighted means over bins and rings, weights from the counted noise of the measured ALL.
- **D18 Table's inner end.** One lens in 400 has a real redshift so much lower than its photometric one that its first ring falls inside the table (0.02 Mpc); its rings are then kept at the table's start.
