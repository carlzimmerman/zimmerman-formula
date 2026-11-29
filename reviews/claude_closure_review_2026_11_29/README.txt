Theory and comparison audit, 29 November 2026

REVIEW.txt documents the dated incidents. LCDM_ASSUMPTIONS.txt identifies
which comparisons used assumptions about the background cosmology, inferred
masses, halo profiles or fitted parameters. OBSERVED_SHEAR.txt traces the
group-profile choice through the measured lensing comparisons. CLOSURE_AUDIT.txt,
KAPPA_ORIGINS.txt and ABUNDANCE_ORIGINS.txt describe the remaining physics.

EVIDENCE_INDEX.json lists 31 original conversation records by file, line,
date, role and digest. The full excerpt collection is held by the owner.
SOURCE_MANIFEST.json identifies the project evidence by path and checksum.

all_baryon_halo/run_002 contains the completed conservation and shear run.
The earlier run_001 in that directory records an unsuccessful check.
all_baryon_halo/group_core_results.json contains the subsequent direct run
of group_core.py with 49 canonical and 54 alternate group interiors at z=0.
The manifest in group_core_run describes an earlier failed solver run. The
direct run has no separate execution manifest. To reproduce its table, run
the following from this directory with Python, NumPy and SciPy installed.

  python3 -B all_baryon_halo/group_core.py /tmp/group_core_results.json

Survey inputs for repeating the fits

KiDS-1000. The repository's campaign_fresh_gravity/CFG592_cosmic_shear_likelihood/FETCH_LOG.md
gives the release, redshift-covariance and DES scale-cut URLs with SHA-256
digests. From the KiDS release, take the data_fits/xipm_KIDS1000_*.fits
member whose digest matches the FITS entry in rule6/kids1000_replay.json.
Save it as rule6/kids1000_inputs/xipm_KIDS1000.fits and place the standalone
SOM_cov_multiplied.asc covariance from the fetch log in that same directory.

DES Year 3. Save des-y3-scale-cuts.ini under rule6/des_inputs/. Obtain the
MagLim FITS from the address in rule6/des_polished.json. Pass the FITS and
cuts paths as positional arguments to rule6/des_polished.py along with
--foot canonical or --foot alt. Its saved JSON
gives the expected digests of both inputs.

KiDS-Legacy. The release URL and input digests appear in rule6/legacy_shear.json.
Extract the release directory under ../_external_data/kl1_kids_legacy_2026_11_10/
relative to the repository root, as expected by rule6/legacy_shear.py.
