# Zenodo deposit metadata (copy-paste)

**Title**
Discovery of a co-moving companion to the wide binary BD+17 3346 from Gaia DR4 all-source astrometry (Zimmerman 1 C = Gaia DR4 4550945633151517952)

**Creators**
Zimmerman, Carl (Briar Creek Tech) — independent researcher

**Resource type**
Publication / Note (or Dataset if only tables are uploaded). Recommended: upload
`NOTE.pdf` + `NOTE.md` + the four data files below as one record.

**Description (HTML/text)**
We report the identification of a previously uncatalogued co-moving companion to the wide
binary BD+17 3346 (Gaia DR4 4550945628856274560 = BD+17 3346, TYC 1556-2034-1, TIC 44394706;
Gaia DR4 4550945560137440000 is the known wide companion at 48.36 arcsec) from the Gaia DR4
all-source astrometry neighbourhood cones of the 8,769 wide-binary candidates of the Zimmerman
DR4 build. The new companion is Gaia DR4 4550945633151517952 (G = 16.41, BP-RP = 2.10,
parallax 7.0965 +/- 0.0660 mas, proper motion (0.7276 +/- 0.0244, 10.8876 +/- 0.0279) mas/yr),
5.305 arcsec (757 AU in projection, PA 169.4 deg) from BD+17 3346, nearly collinear with the
known wide companion B (48.36 arcsec, PA 178.0 deg). It passes the orbit-aware third-star
criterion (dpar < 3 sigma; dmu < orbital bound + 2 sigma_dmu) with v_rel = 0.872 km/s against an
escape speed of 2.257 km/s (v_rel/v_esc = 0.39), and its photometric mass is ~0.30 Msun. Gaia
DR4 carries a 5.9-sigma astrometric acceleration solution for it (nss_acceleration_astro,
JerkColour), which cannot be produced by the 1.43 Msun primary at 757 AU (expected ~7e-4
mas/yr^2 vs measured 0.240 mas/yr^2) and indicates an unresolved inner companion, hence a
hierarchical quadruple candidate. The system is absent from WDS, SUPERWIDE, El-Badry et al.
2021, Tian et al. 2020 (which lists only A-B), Chae's catalogue, NESSI 2025, Gaia DR3/DR4 NSS
tables, and SIMBAD (only BD+17 3346 is named). A search of the same cones finds seven
reliable bound co-moving companions, six of which are already known multiple stars; this is the
only uncatalogued one. Independent cross-checks: Gaia DR2/DR3 positions follow the DR4 proper
motion across the reference-epoch differences (residuals <= 0.25 mas); Pan-STARRS DR2 detects the
companion (9 detections, 2012.54, i=15.75, z=14.84, y=14.36); the only Gaia DR4 RVS value
(-555.9 +/- 16.1 km/s) is flagged invalid (radial_velocity_single_is_valid=false, outlier
probability 0.92), so no radial velocity exists yet. The note includes the full star table,
separation/velocity/bound analysis, chance-alignment controls, kill conditions and predictions,
the scan script and tables.

**Keywords**
wide binaries; Gaia DR4; stellar multiplicity; hierarchical triples; co-moving stars;
BD+17 3346; Zimmerman 1; discovery

**License**
CC BY 4.0

**Files to include**
- NOTE.pdf (rendered note)
- NOTE.md (source)
- WBC1_seven_systems.csv (the seven reliable bound candidates + derived quantities)
- WBC1_flagged28.csv (all 28 flagged candidate rows: literal/orbit flag, reliability, bound, in-final)
- third_asa_flags.csv (DR4 all_source_astrometry reliability flags for the 28 candidates)
- WBC1_epoch_check.csv (DR2/DR3/DR4 reference-epoch position consistency for A, B, C)
- WBC1_ps1_check.csv (Pan-STARRS DR2 cross-check for A, B, C)
- WBC1_figure.png (sky offsets + bound-ratio/separation diagram)
- WBC1_search.py (reproduction script)

**After upload**: Zenodo mints the DOI; add it to NOTE.md/NOTE.pdf and the repo README.
