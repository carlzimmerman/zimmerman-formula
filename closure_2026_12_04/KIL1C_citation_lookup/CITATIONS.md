# KIL1C: checked reference list for the KIL1 draft note (2026-12-04)

> **PROVISIONAL.** Every field below was read through a web summariser (a small model that answers questions about a
> fetched HTML page), not copied by a person from the source. Summarisers can drop, reorder or re-type characters,
> and can mis-state journal fields. Every entry must be checked by a person against the publisher, arXiv or ADS page
> before publication. Nothing here was filled from memory; a field not seen on a page is left out.
> No file was downloaded (HTML pages only); no account, log-in, form or terms.

Scope: the datasets, catalogues, codes and papers that `KIL1_note_body.tex` names or relies on (B21; KiDS DR4.1 and
its SOM-gold sources; the KiDS-bright lenses, their photometric redshifts and LePhare stellar masses; DESI DR1; the
DESI BGS; the DESI DR1 BGS group catalogue "bgs-groups v1.0" and its group finder; the LOGMSTAR estimator that KSI1's
veto uses), plus the references asked for in `REVIEW_INDEPENDENT.md` finding 17.

Count by status: **READ ON THE PAGE 11, PARTLY READ 6, NOT FOUND 1** (18 entries).

---

## 1. The B21 trust-radius quotation

Source read: ar5iv HTML rendering of arXiv 2106.11677 (the arXiv version, not the A&A typeset version; the A&A
HTML page returned HTTP 403). URL: https://ar5iv.labs.arxiv.org/html/2106.11677. Typography (h70, minus signs,
R<) as rendered by the summariser; check exact symbols against the source.

The sentences in which B21 state out to what radius they use / trust the isolated KiDS-bright signal:

- Appendix A, "Isolated galaxy selection and validation" (main text, discussion of the offset isolated MICE sample
  and Fig. A.3):
  > "When testing these models, we can only use the ESD profile of isolated KiDS-bright lenses within R<0.3 h70−1 Mpc."
  ("these models" are the analytical models, MOND, EG and N17, per the summariser's description of the same
  paragraph; the same paragraph is said to give g_gal > 7.56e-14 m s^-2 for the sample's mean galaxy mass and to
  report that the offset MICE sample's ESD at large radii is about 30 % higher than the truly isolated sample's.
  These paragraph details were summarised, not quoted.)
- Appendix A, caption of Fig. A.3:
  > "We therefore take extra care with KiDS-bright results at R>0.3 h70−1 Mpc (light blue shaded region)."
- Section 5.4, "The RAR for early- and late-type KiDS galaxies" (fragment only, the summariser gave no full sentence):
  > "even at the scales where isolation is certain (corresponding to R<0.3 h70⁻¹ Mpc)"
- Section 5.5, "The RAR as a function of stellar mass" (fragments only): Fig. 9 caption
  "at scales larger than R>0.3 h70⁻¹ Mpc (light blue shaded region) this could be caused by false positives";
  main text "using only the data within R<0.3 h70⁻¹ Mpc".

Related sentences (same source):
- Section 3.3, "Selecting isolated lens galaxies with accurate redshifts and stellar masses": isolated lenses have no
  satellite with more than a fraction f_M* = 0.1 of their stellar mass within a spherical radius r_sat = 3 h70^-1 Mpc,
  "which is equal to the maximum projected radius of our measurement." (Appendix A repeats the definition. The
  summariser split the definition sentence, so it is not quoted whole here.)
- Section 3.3, the accuracy statement the note cites as "about 80 %":
  > "our sample is accurate to ∼80%, in spite of it being flux-limited."
- Appendix A: "We find that increasing the value of r_sat does not yield any decrease in the 'two-halo term': the GGL
  signal at larger scales (>0.3 h70−1 Mpc) corresponding to the contribution of satellites." (as rendered; the
  summariser noted it split this sentence, so check it whole.)

Reading for the note: B21's own words are "within R<0.3 h70^-1 Mpc" (h70^-1 Mpc, which is Mpc for h = 0.7) and
"extra care ... at R>0.3 h70^-1 Mpc". The note's phrase "trust that isolation only to about 0.3 Mpc" matches the
substance; the note may quote the Appendix A sentence directly. The abstract (arXiv abs page) does not state a
trusted radius.

---

## 2. Entries

### E1. B21 (Brouwer et al. 2021)
- Authors: Margot M. Brouwer, Kyle A. Oman, Edwin A. Valentijn, Maciej Bilicki, Catherine Heymans, Henk Hoekstra,
  Nicola R. Napolitano, Nivya Roy, Crescenzo Tortora, Angus H. Wright, Marika Asgari, Jan Luca van den Busch,
  Andrej Dvornik, Thomas Erben, Benjamin Giblin, Alister W. Graham, Hendrik Hildebrandt, Andrew M. Hopkins,
  Arun Kannawadi, Konrad Kuijken, Jochen Liske, HuanYuan Shan, Tilman Tröster, Erik Verlinde, Manus Visser
- Title: The Weak Lensing Radial Acceleration Relation: Constraining Modified Gravity and Cold Dark Matter theories
  with KiDS-1000
- Journal: A&A 650 (2021), article A113
- DOI: 10.1051/0004-6361/202040108
- arXiv: 2106.11677
- Pages read: https://arxiv.org/abs/2106.11677 ; https://ar5iv.labs.arxiv.org/html/2106.11677
- Backs: the isolated-lens sample, its isolation rule (3 h70^-1 Mpc sphere, 0.1 of the stellar mass), the 15 radial
  bins and covariance used as the data form, the ~80 % accuracy, and the 0.3 Mpc trust radius (Section 1 above).
- Status: **READ ON THE PAGE**

### E2. KiDS DR4 (Kuijken et al. 2019)
- Authors: K. Kuijken et al. (53 authors per the arXiv page)
- Title: The fourth data release of the Kilo-Degree Survey: ugri imaging and nine-band optical-IR photometry over
  1000 square degrees
- Journal: A&A 625, A2 (2019)
- DOI: 10.1051/0004-6361/201834918
- arXiv: 1902.11265
- Page read: https://arxiv.org/abs/1902.11265 (also listed as a required citation on
  https://kids.strw.leidenuniv.nl/DR4/KiDS-1000_shearcatalogue.php and https://kids.strw.leidenuniv.nl/DR4/lensing.php)
- Backs: "KiDS DR4.1" imaging and photometry (sources and the bright lens sample are drawn from DR4).
- Status: **READ ON THE PAGE**

### E3. KiDS-1000 shear catalogue (Giblin et al. 2021)
- Authors: Benjamin Giblin et al.
- Title: KiDS-1000 catalogue: Weak gravitational lensing shear measurements
- Journal: A&A 645, A105 (2021)
- DOI: 10.1051/0004-6361/202038850
- arXiv: 2007.01845
- Page read: https://arxiv.org/abs/2007.01845
- Backs: the source shears (the ESD estimator's ellipticities and weights w), "KiDS DR4.1 SOM-gold sources".
- Status: **READ ON THE PAGE**

### E4. SOM redshift calibration method (Wright et al. 2020)
- Authors: Angus H. Wright et al.
- Title: Photometric Redshift Calibration with Self Organising Maps
- Journal: A&A 637, A100 (2020)
- DOI: 10.1051/0004-6361/201936782
- arXiv: 1909.09632
- Page read: https://arxiv.org/abs/1909.09632 (abstract: the SOM is used to "define a 100% represented `gold' cosmic
  shear sample, per tomographic bin")
- Backs: the "SOM-gold" source selection.
- Status: **READ ON THE PAGE**

### E5. KiDS-1000 redshift distributions (Hildebrandt et al. 2021)
- Authors: H. Hildebrandt et al.
- Title: KiDS-1000 catalogue: Redshift distributions and their calibration
- Journal: A&A 647, A124 (2021)
- DOI: 10.1051/0004-6361/202039018
- arXiv: 2007.15635
- Page read: https://arxiv.org/abs/2007.15635 (abstract names the SOM re-weighting and the "gold" selection)
- Backs: the SOM-gold source redshift calibration behind Sigma_crit.
- Status: **READ ON THE PAGE**

### E6. KiDS-1000 weak lensing SOM-gold catalogue (data product)
- Name on the page: "Weak lensing SOM-gold catalogue"; file `KiDS_DR4.1_ugriZYJHKs_SOM_gold_WL_cat.fits`
  (the only place "DR4.1" appears on the KiDS pages read)
- The page asks users to cite Kuijken et al. 2019 (E2), Wright et al. 2020 (E4), Hildebrandt et al. 2021 (E5),
  Giblin et al. 2021 (E3), and, for cosmology, Asgari et al. 2021 (arXiv 2007.15633), Heymans et al. 2021
  (arXiv 2007.15632), Tröster et al. 2021 (arXiv 2010.16416), Joachimi et al. 2021 (arXiv 2007.01844); the last four
  are cosmology papers and were not looked up (not needed for a lensing-measurement note unless the owner wants the
  full KiDS list). It also gives a required ESO / KiDS acknowledgement (programme IDs 177.A-3016, 177.A-3017,
  177.A-3018 and 179.A-2004; text on https://kids.strw.leidenuniv.nl/DR4/lensing.php, to be copied from the page by
  a person).
- Pages read: https://kids.strw.leidenuniv.nl/DR4/KiDS-1000_shearcatalogue.php ; https://kids.strw.leidenuniv.nl/DR4/lensing.php
- Backs: "KiDS DR4.1 SOM-gold sources" (what "DR4.1" refers to).
- Status: **PARTLY READ** (no author, year, version number or DOI for the data product itself seen; cite it through E2-E5)

### E7. KiDS-bright lens sample (Bilicki et al. 2021)
- Authors: M. Bilicki et al.
- Title: Bright galaxy sample in the Kilo-Degree Survey Data Release 4: selection, photometric redshifts, and physical
  properties
- Journal: A&A 653, A82 (2021)
- DOI: 10.1051/0004-6361/202140352
- arXiv: 2101.06010
- Pages read: https://arxiv.org/abs/2101.06010 ; https://kids.strw.leidenuniv.nl/DR4/brightsample.php (asks users to
  cite this paper and to include the KiDS DR4 acknowledgements)
- Backs: the lens sample (r < 19.5 bright galaxies), their ANNz2 photometric redshifts (abstract) and stellar masses.
- Status: **READ ON THE PAGE**

### E8. KiDS DR4 bright galaxy catalogue, LePhare file (data product)
- Name on the page: "KiDS DR4 bright galaxy catalog"; files `KiDS_DR4_brightsample.fits` and
  `KiDS_DR4_brightsample_LePhare.fits` (the latter is the file the analyses open)
- The page says the physical properties were "derived with LePhare (Arnouts et al. 1999; Ilbert et al. 2006)",
  stellar mass = MASS_BEST after a fluxscale correction (its Note 4), redshifts for the fits = ANNz2 photo-z
  (Sadeh et al. 2016, not looked up).
- Page read: https://kids.strw.leidenuniv.nl/DR4/brightsample.php
- Backs: "Stellar masses are LePhare's"; the code attribution for E9 / E10. (The note's +0.15 dex offset is the
  record's choice, not stated on this page.)
- Status: **PARTLY READ** (no version or DOI for the data product seen; cite through E7)

### E9. LePhare, first reference (Arnouts et al. 1999)
- Authors: Stephane Arnouts et al.
- Title: Measuring and Modelling the Redshift Evolution of Clustering: the Hubble Deep Field North
- Journal: MNRAS 310 (1999) 540-556
- DOI: 10.1046/j.1365-8711.1999.02978.x
- arXiv: astro-ph/9902290
- Page read: https://arxiv.org/abs/astro-ph/9902290 (cited as the LePhare reference by the KiDS bright page, E8)
- Backs: the stellar-mass code the note names (LePhare).
- Status: **READ ON THE PAGE**

### E10. LePhare, second reference (Ilbert et al. 2006)
- Authors: O. Ilbert et al.
- Title: Accurate photometric redshifts for the CFHT Legacy Survey calibrated using the VIMOS VLT Deep Survey
- Journal: A&A 457, 841-856 (2006)
- DOI: 10.1051/0004-6361:20065138
- arXiv: astro-ph/0603217
- Page read: https://arxiv.org/abs/astro-ph/0603217
- Backs: as E9.
- Status: **READ ON THE PAGE**

### E11. DESI DR1 (DESI Collaboration 2026)
- Authors: DESI Collaboration (arXiv lists "DESI Collaboration", then M. Abdul Karim and 308 others)
- Title: Data Release 1 of the Dark Energy Spectroscopic Instrument
- Journal: The Astronomical Journal 171, issue 5, article 285 (published 13 Apr 2026)
- DOI: 10.3847/1538-3881/ae4c43
- arXiv: 2503.14745
- Pages read: https://arxiv.org/abs/2503.14745 ; https://www.research.ed.ac.uk/en/publications/data-release-1-of-the-dark-energy-spectroscopic-instrument/
  (journal fields and DOI from the Edinburgh research-portal page); https://data.desi.lbl.gov/doc/releases/dr1/
  (names this paper as the DR1 citation, ADS bibcode 2026AJ....171..285D, and says use of DESI data requires the
  citation and acknowledgement text on DESI's Data License and Acknowledgments page, which was not read)
- Backs: "DESI DR1" spectroscopic redshifts in KSI1.
- Status: **READ ON THE PAGE** (journal fields seen on a university research portal, not on the publisher's page;
  check against IOP)

### E12. DESI Bright Galaxy Survey (Hahn et al. 2023)
- Authors: ChangHoon Hahn et al.
- Title: The DESI Bright Galaxy Survey: Final Target Selection, Design, and Validation (arXiv title omits "The")
- Journal: The Astronomical Journal 165, issue 6 (2023)
- DOI: 10.3847/1538-3881/accff8
- arXiv: 2208.08512
- Pages read: https://arxiv.org/abs/2208.08512 ; https://www.osti.gov/biblio/1991112
- Backs: "BGS", the parent spectroscopic sample of the group catalogue.
- Status: **PARTLY READ** (article number not seen on a page read; a search-engine summary gave 253, not used)

### E13. DESI DR1 BGS Galaxy Group Catalog (the note's "bgs-groups v1.0")
- Official title on the page: "DESI DR1 BGS Galaxy Group Catalog" (listed on the DR1 release page as "BGS Galaxy
  Groups Catalog", doc path `vac/bgs-groups/`)
- Version: file `bgs-groups-dr1-v1.0.fits` (single table, extension GALAXIES); group-finding code tagged v1.0
- Made by: Ian Williams and Jeremy Tinker (contacts named on the page)
- Group finder: the "Self Calibrated Group Finder", "a public halo-based group finder" (code on GitHub, repository
  SelfCalGroupFinder)
- How it asks to be cited: the page lists Williams et al. (2026) arXiv 2610.20919 (E14), Tinker et al. (2022) AJ
  163, 126 "Algorithm and Tests" (E15) and Tinker et al. (2021) ApJ 923, 154 SDSS group catalogue (E16), as ADS
  links; no explicit citation or acknowledgement wording and no DOI for the catalogue.
- Columns (as the page describes them): IS_SAT true for a satellite, set when P_SAT > 0.5, one central per group;
  Z_ASSIGNED_FLAG 0 = DESI spectrum, -1 = SDSS spectrum, -2 = random redshift, 3 = photometric redshift, n > 0 =
  redshift taken from the n-th nearest observed BGS neighbour; LOGMSTAR = stellar mass from the FastSpecFit VAC,
  units listed as log Lsun/h^2 (as the summariser read it; check, since the note treats it as a stellar mass).
- Page read: https://data.desi.lbl.gov/doc/releases/dr1/vac/bgs-groups/
- Backs: the KSI1 sets M, C, S_sat (IS_SAT), the spectroscopic-redshift rule (Z_ASSIGNED_FLAG 0 or -1) and the veto
  masses (LOGMSTAR).
- Status: **READ ON THE PAGE** (for the fields above; no DOI or author list exists on the page)

### E14. The BGS group catalogue paper (Williams et al. 2026)
- Authors: I. Williams, J. Tinker, K. Wang, et al. (48 authors)
- Title: Self Calibrated Galaxy Groups from the DESI DR1 Bright Galaxy Survey
- Journal: none yet (arXiv comments: submitted to ApJ)
- DOI: 10.48550/arXiv.2610.20919 (arXiv-issued)
- arXiv: 2610.20919 (v1 14 Oct 2026)
- Pages read: https://arxiv.org/abs/2610.20919 ; https://ar5iv.labs.arxiv.org/html/2610.20919 (stellar masses from
  the FastSpecFit VAC, Section 2; for fibre-collided "lost" galaxies M* copied from NYU-VAGC or assigned by a
  nearest-neighbour lookup, Section 2.3)
- Backs: the group finder and catalogue behind KSI1; how its satellite flags and masses are made.
- Status: **READ ON THE PAGE**

### E15. Self-calibrated group finder, algorithm (Tinker 2022)
- Authors: Jeremy L. Tinker
- Title: A Self-Calibrating Halo-Based Galaxy Group Finder: Algorithm and Tests
- arXiv: 2007.12200
- Journal: AJ 163, 126 (2022), per the bgs-groups page's ADS link only (summariser: "inferred from the ADS bibcode");
  the arXiv page shows no journal reference ("submitted to ApJ")
- DOI: not seen
- Pages read: https://arxiv.org/abs/2007.12200 ; https://data.desi.lbl.gov/doc/releases/dr1/vac/bgs-groups/
  (ADS abstract page returned no content to the fetcher)
- Backs: the group finder named by E13.
- Status: **PARTLY READ** (journal, volume, article number and year not seen on an abstract page; DOI not seen)

### E16. Self-calibrated group finder, SDSS application (Tinker 2021)
- Authors: Jeremy L. Tinker
- Title: A Self-Calibrating Halo-Based Group Finder: Application to SDSS
- arXiv: 2010.02946
- DOI: 10.3847/1538-4357/ac2aaa (the arXiv page's related DOI)
- Journal: ApJ 923, 154 (2021), per the bgs-groups page's ADS link only; not on the arXiv page
- Pages read: https://arxiv.org/abs/2010.02946 ; https://data.desi.lbl.gov/doc/releases/dr1/vac/bgs-groups/
- Backs: as E15 (cited by E13).
- Status: **PARTLY READ** (journal, volume, article number, year not seen on an abstract page)

### E17. FastSpecFit (the LOGMSTAR estimator)
- The DESI DR1 FastSpecFit VAC page (https://data.desi.lbl.gov/doc/releases/dr1/vac/fastspecfit/; DR1 = "Iron")
  points to https://fastspecfit.readthedocs.io/en/latest/acknowledgments.html, which asks for:
  - Paper: Moustakas et al. (2026), "FastSpecFit: Spectrophotometric Modeling of 38 Million Extragalactic Targets
    from the Dark Energy Spectroscopic Instrument Second Data Release", arXiv 2611.22914, submitted to AJ;
  - Software: Moustakas, Buhler, Scholte, Dey, Khederlarian (2023), "FastSpecFit: Fast spectral synthesis and
    emission-line fitting of DESI spectra", ascl:2308.005;
  - and the DESI acknowledgement text verbatim (not read).
- Backs: "both from the catalogue's one estimator" (the veto's stellar masses, via E13's LOGMSTAR).
- Status: **PARTLY READ** (read only on the acknowledgements page, not on the arXiv or ASCL abstract pages; no DOI
  seen; the title was given by the summariser in two pieces, check it whole)

### E18. A KiDS "DR4.1" release paper
- Looked for a paper or release note defining "DR4.1". None found: on the KiDS pages read, "DR4.1" appears only in
  the SOM-gold catalogue's file name (E6); the KiDS lensing page does not mention it.
- Backs: the note's "KiDS DR4.1".
- Status: **NOT FOUND** (suggest the note write "the KiDS-1000 (DR4) SOM-gold weak lensing catalogue (file
  KiDS_DR4.1_...)" and cite E2-E5)

---

## 3. BibTeX (only fields with status READ ON THE PAGE)

```bibtex
@article{Brouwer2021,
  author  = {Brouwer, Margot M. and Oman, Kyle A. and Valentijn, Edwin A. and Bilicki, Maciej and Heymans, Catherine and Hoekstra, Henk and Napolitano, Nicola R. and Roy, Nivya and Tortora, Crescenzo and Wright, Angus H. and Asgari, Marika and van den Busch, Jan Luca and Dvornik, Andrej and Erben, Thomas and Giblin, Benjamin and Graham, Alister W. and Hildebrandt, Hendrik and Hopkins, Andrew M. and Kannawadi, Arun and Kuijken, Konrad and Liske, Jochen and Shan, HuanYuan and Tr{\"o}ster, Tilman and Verlinde, Erik and Visser, Manus},
  title   = {The Weak Lensing Radial Acceleration Relation: Constraining Modified Gravity and Cold Dark Matter theories with {KiDS}-1000},
  journal = {A\&A},
  volume  = {650},
  pages   = {A113},
  year    = {2021},
  doi     = {10.1051/0004-6361/202040108},
  eprint  = {2106.11677},
  archivePrefix = {arXiv}
}

% incomplete: only the first author was read; full author list not recorded
@article{Kuijken2019,
  author  = {Kuijken, K. and others},
  title   = {The fourth data release of the Kilo-Degree Survey: ugri imaging and nine-band optical-IR photometry over 1000 square degrees},
  journal = {A\&A},
  volume  = {625},
  pages   = {A2},
  year    = {2019},
  doi     = {10.1051/0004-6361/201834918},
  eprint  = {1902.11265},
  archivePrefix = {arXiv}
}

% incomplete: only the first author was read
@article{Giblin2021,
  author  = {Giblin, Benjamin and others},
  title   = {{KiDS}-1000 catalogue: Weak gravitational lensing shear measurements},
  journal = {A\&A},
  volume  = {645},
  pages   = {A105},
  year    = {2021},
  doi     = {10.1051/0004-6361/202038850},
  eprint  = {2007.01845},
  archivePrefix = {arXiv}
}

% incomplete: only the first author was read
@article{Wright2020,
  author  = {Wright, Angus H. and others},
  title   = {Photometric Redshift Calibration with Self Organising Maps},
  journal = {A\&A},
  volume  = {637},
  pages   = {A100},
  year    = {2020},
  doi     = {10.1051/0004-6361/201936782},
  eprint  = {1909.09632},
  archivePrefix = {arXiv}
}

% incomplete: only the first author was read
@article{Hildebrandt2021,
  author  = {Hildebrandt, H. and others},
  title   = {{KiDS}-1000 catalogue: Redshift distributions and their calibration},
  journal = {A\&A},
  volume  = {647},
  pages   = {A124},
  year    = {2021},
  doi     = {10.1051/0004-6361/202039018},
  eprint  = {2007.15635},
  archivePrefix = {arXiv}
}

% incomplete: only the first author was read
@article{Bilicki2021,
  author  = {Bilicki, M. and others},
  title   = {Bright galaxy sample in the Kilo-Degree Survey Data Release 4: selection, photometric redshifts, and physical properties},
  journal = {A\&A},
  volume  = {653},
  pages   = {A82},
  year    = {2021},
  doi     = {10.1051/0004-6361/202140352},
  eprint  = {2101.06010},
  archivePrefix = {arXiv}
}

% incomplete: only the first author was read
@article{Arnouts1999,
  author  = {Arnouts, Stephane and others},
  title   = {Measuring and Modelling the Redshift Evolution of Clustering: the Hubble Deep Field North},
  journal = {MNRAS},
  volume  = {310},
  pages   = {540--556},
  year    = {1999},
  doi     = {10.1046/j.1365-8711.1999.02978.x},
  eprint  = {astro-ph/9902290},
  archivePrefix = {arXiv}
}

% incomplete: only the first author was read
@article{Ilbert2006,
  author  = {Ilbert, O. and others},
  title   = {Accurate photometric redshifts for the CFHT Legacy Survey calibrated using the VIMOS VLT Deep Survey},
  journal = {A\&A},
  volume  = {457},
  pages   = {841--856},
  year    = {2006},
  doi     = {10.1051/0004-6361:20065138},
  eprint  = {astro-ph/0603217},
  archivePrefix = {arXiv}
}

% journal fields read on a university research portal, not on the publisher's page; check against IOP
@article{DESI2026DR1,
  author  = {{DESI Collaboration}},
  title   = {Data Release 1 of the Dark Energy Spectroscopic Instrument},
  journal = {AJ},
  volume  = {171},
  number  = {5},
  pages   = {285},
  year    = {2026},
  doi     = {10.3847/1538-3881/ae4c43},
  eprint  = {2503.14745},
  archivePrefix = {arXiv}
}

% incomplete: only the first three authors were recorded; unpublished (submitted to ApJ)
@misc{Williams2026,
  author  = {Williams, I. and Tinker, J. and Wang, K. and others},
  title   = {Self Calibrated Galaxy Groups from the {DESI} {DR1} Bright Galaxy Survey},
  year    = {2026},
  eprint  = {2610.20919},
  archivePrefix = {arXiv}
}

% data product: no author list or DOI on the page; makers named there are I. Williams and J. Tinker
@misc{DESIDR1BGSGroups,
  title   = {{DESI DR1 BGS Galaxy Group Catalog}, version 1.0 (bgs-groups-dr1-v1.0)},
  howpublished = {\url{https://data.desi.lbl.gov/doc/releases/dr1/vac/bgs-groups/}}
}

% NOT emitted (PARTLY READ, fields missing): Hahn2023 (article number), Tinker2022 (journal fields, DOI),
% Tinker2021 (journal fields), FastSpecFit (abstract pages not read), the KiDS SOM-gold and bright data products.
```

---

## 4. What was not found

- **A&A HTML of B21** returned HTTP 403; the trust-radius sentences were read on the ar5iv rendering of the arXiv
  version, which may differ in wording or numbering from the journal version. Check against the A&A text.
- **A KiDS "DR4.1" paper or definition**: not found; "DR4.1" occurs only in the SOM-gold file name (E18).
- **Tinker (2022) and Tinker (2021) journal fields** on an abstract page: ADS abstract pages returned no content to
  the fetcher; journal volumes/pages known only from the DESI page's ADS links. Tinker (2022) DOI not seen.
- **Hahn et al. (2023) article number** not seen on a page read (search summary said 253; not used).
- **Satellite purity / completeness of the Self Calibrated Group Finder on the DESI DR1 BGS** (review finding 17):
  not found in the first 200,000 characters of the ar5iv text of arXiv 2610.20919 (the summariser saw none; the last
  ~46,000 characters, and Tinker 2022's own mock tests, were not read). This number is still open for Lead 3 and C.
- **DESI Data License and Acknowledgments page** (required acknowledgement text) and the **FastSpecFit** arXiv /
  ASCL abstract pages: not read.
- **LePhare's own acknowledgement page** (cfht.hawaii.edu ~arnouts LEPHARE acknowledgement and lephare pages)
  returned 404; the LePhare references were taken from the KiDS bright page's attribution (E8) and checked on arXiv.
- **Not looked up** (named on pages read, not by the note): ANNz2 (Sadeh et al. 2016), the KiDS cosmology papers
  (Asgari, Heymans, Tröster, Joachimi 2021), NYU-VAGC, MICE.
- **LOGMSTAR units**: the bgs-groups page was read as listing them as "log Lsun/h^2"; whether this is a stellar mass
  in Msun/h^2 or a typo on the page was not settled; a person should check before the note says "stellar mass".
- **Text addressed to an automated reader**: none seen on any page read.
