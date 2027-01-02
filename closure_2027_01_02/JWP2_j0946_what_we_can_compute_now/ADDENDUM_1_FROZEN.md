# JWP2 addendum 1, FROZEN before any number: NIRCam magnitudes of the stars the law needs (criteria C, now with a population model)

Date: 2027-01-02. Committed alone before the script. Information only; no word, no gate; the sealed CFG667 rules stay the scoring lines. kappa = 1/2 FITTED;
footings never pooled.

Model: python-fsps 0.5.0 on FSPS commit 9351fac (MIST isochrones, C3K spectra), local build in `_external_data/fsps_sps/` (not committed). Single bursts,
no dust, no nebular lines. Ages 5, 8, 10 Gyr (the universe is 11.0 Gyr old at z = 0.222, Planck15); metallicity log Z/Z_sun = -1.0, -0.5, 0.0; IMF Chabrier
(shown first) and Salpeter. FSPS's apparent magnitudes use its own cosmology (H0 72, Om 0.27); its distance modulus is replaced by Planck15's (He et al.'s).
Filters: GO 12088's six (F070W, F115W, F200W, F277W, F356W, F444W) and HST F814W. AB.

Stellar masses converted (from jwp2.json, He et al.'s median M(<1 kpc) = 10^8.9, n = 1 not needed: masses, not light):
- inside 1 kpc with the host (r = R): law's M_b from the ALIGNED and TOTAL readings; stars = M_b (no gas) down to M_b / 1.25 (gas 20 %);
- inside 1 kpc, isolated law: the same;
- inside 0.3 kpc (Vegetti's 5.8e8): isolated and with the host.
Also shown: the F814W magnitude FSPS gives for He et al.'s light read as each population (M_* = Upsilon L is not needed: their F814W flux is compared through
the model's F814W magnitude of the needed mass), and the model's rest-frame SDSS i and r mass-to-light ratios, against JWP2's stated band 1.5 to 3.5 (no re-scoring
of JWP2's words).

Checks: K1 FSPS's distance modulus recomputed with astropy (H0 72, Om 0.27) matches the one it applies to 0.02 mag (from two redshifts); K2 magnitudes scale
as -2.5 log10(mass); MUTATE: mass x 10 must move every magnitude by -2.5 exactly.
