PROVISIONAL web scan, information only. Every look-up went through a web page summariser (WebFetch / WebSearch / arXiv API / Zenodo API). No PDF was opened and no data file was read. Every number below is as the authors state it in an abstract or record description, and is provisional until read in the source. Nothing here adopts anything or changes any gate word.

# DR4LIT5: post-release literature scan, day six (Gaia DR4, released 2026-12-02)

- Scan time: 2026-12-08, about 16:00 to 16:45 UTC. Opened on Carl's words "please do a deep search for new publications related to gaia dr4 that are useful to getting our theory completed".
- Builds on DR4LIT1-4. The 56 arXiv IDs read there are skipped, except where a new version appeared.
- Four parallel searches (Opus subagents):
  1. the arXiv listings dated Mon 7 Dec and Tue 8 Dec 2026, in astro-ph.GA, SR, EP, CO and IM and in gr-qc, each read to its footer;
  2. wide binaries, hidden companions and parallax / RV systematics, on arXiv and Zenodo;
  3. Milky Way dynamics (rotation curve, K_z, external field, globulars, dSphs, streams, Oort cloud);
  4. an inventory of the Gaia Collaboration / DPAC DR4 papers and ESA's known-issues pages.
- The lead author re-read four Zenodo records directly from the Zenodo API: 24904470, 24962853, 24964774 and 24764616. Their headline numbers match the subagents' reports.
- Records authored by this programme are excluded.

## 1. Bearing on G2 / G15 (wide binaries): the main finding

Independent DR4 wide-binary analyses have appeared, all on Zenodo. None is on arXiv and none is peer reviewed; several are single-author and AI-assisted by their own statement. Their common thread: **once DR4's own multiplicity tables are used to remove hidden companions, the low-acceleration excess shrinks to near Newton**. This is the same direction as the record's own DR4 lanes (excess tracks RUWE / proper-motion change; DR4XA1, DR4PMA1).

1. **Zenodo 24904470** (2026-12-06), P. P. Devine, "Newtonian Gravity Confirmed at Low Accelerations with Gaia DR4 66-Month Wide Binaries" (record read directly). Companion record 24904827 covers the parallax bias.
   - Sample: 57,874 pairs, d < 200 pc, 200-30,000 AU, chance contamination 0.362 %. Cross-matched to 19 DR4 multiplicity tables, finding 12,816 hidden inner companions and 6,261 resolved triples.
   - Tier 0 (RUWE < 1.4, N 33,548): f_triple 18.2 +- 0.7 %, alpha_grav +0.367 +- 0.055 (DR3-like excess).
   - Tier 1 (DR4 multiplicity applied, N 17,229): f_triple 5.0 +- 0.4 %, alpha_grav +0.076 +- 0.055. Newton is preferred over simple-nu QUMOND with EFE at a stated 14.7 sigma.
   - Tier 3 (N 4,881): +0.128 +- 0.100. Tier 4 (N 755): +0.037 +- 0.289.
   - Companion record: raw DR4 parallax bias -56 to -65 microarcsec, checked against DPAC's tentative_parallax_bias to <= 2.8 microarcsec.
2. **Zenodo 24962853** (2026-12-08, v2.0.2), C. Kupferberg, "Testing Weak-Field Gravity with Gaia DR4 Wide Binaries: Six-Model Orbit Inference and a DR3-to-DR4 Multiplicity Audit". Code is on GitHub.
   - Design: frozen protocol, calibrated on DR3 and evaluated blind on DR4. Sample: 10,476 pairs within 200 pc and 14,991 within 250 pc, 0.5-30 kAU.
   - Low-acceleration gamma_g 1.103 (+0.030 / -0.036). The high-acceleration control is also above 1: 1.035 (+0.015 / -0.017).
   - alpha_grav +0.138 (+0.070 / -0.060). With tentative_parallax_bias subtracted it is +0.050 (+0.068 / -0.053).
   - EFE-screened MOND (+16-19 %) is excluded at 10.4-14.8 sigma (record read directly).
   - Audit: 49.6 % of the DR3 high-velocity tail carries DR4 vetoes. Removing the NSS vetoes raises alpha_grav to +0.275.
3. **Zenodo 24881251 and 24964774** (2026-12-06 / 08), R. Kadlec.
   - 24881251 is a replication package for a DR3-to-DR4 tail audit (112,252 pairs within 200 pc plus a 200-250 pc held-out shell). It states no gamma.
   - 24964774 (v3, not peer reviewed): two-body QUMOND + EFE orbit integrations on DR4 pairs are "disfavoured at about 3.0-3.9 sigma". Sample size not stated.
4. **Zenodo 24928899 / 24933877** (2026-12-07), D. and A. Margetts: a 300-500 pc hold-out, OSF-registered. NO VERDICT: the null test and the power gate failed (131 test pairs).
5. Other records, for completeness:
   - Zenodo 24832333 (Olivier): "undecided".
   - 24950799 (Lanciano) and 24914100 (Pavliuk): theory-framework scores; Pavliuk states +2.5 sigma, Newton not excluded.
   - 24718433 (Maggio): pre-registration only.
6. **arXiv 2610.28220 v2** (revised 2026-11-28), Pasquini, Saglia et al. (11 authors). RV-based orbits for 64 wide binaries, 27 of them at low acceleration. Result: 0.93 < gamma < 1.03 (1 sigma), consistent with Newton.
7. Nothing new in the window from Chae, Banik, Hernandez, Cookson, Kroupa or Zhao. Pittordis & Sutherland: only 2612.01848, already read.

**What this means for the record (lead author's reading; information only):**
- G2 FAILS because form B is Newtonian at 20 kAU while Arm A's band asks for a boost. The independent DR4 analyses lean Newtonian once companions are purged. If that holds, it is the band, not form B, that is in tension with DR4.
- It does not change G2's word: the band is frozen, and changing it would be Carl's decision on a graded lane.
- It does bear on G15's deciding data. Devine's Tier 1 error, 0.055 in alpha_grav, is about the sigma_b the record says is needed.
- ~~A lane that re-runs the registered estimator with the DR4 NSS / multiplicity tables as the veto is the obvious follow-up.~~ **CORRECTION, same day:** that lane is already on record. TWV1 (`closure_2026_12_02/TWV1_hidden_triple_veto_variant/RESULT.md`) applied the union of 19 DR4 multiple-star tables to the registered 7,416 pairs. It removed 222 pairs (3.0 %) and moved gamma-hat by -0.00 / -0.10 sigma_fit. The registered cut 12 already counts every table of solutions (decisions 2026-12-02 and 12-02b). DR4PZ1 already propagated the parallax zero point. TWV1's closest copy of a public stack, the IPD cut plus RUWE < 1.15 plus the 19 tables, gives 1.0850 / 1.1150 on 4,136 pairs. So the open difference from Devine and Kupferberg lies in base selection and estimator, not in the table veto. The like-for-like follow-up would be to run the frozen estimator on Devine's published pair catalogue (Zenodo 24903799, a 28 MB zip). That is a download, which needs Carl's GO.

## 2. DR4 systematics that feed every wide-binary lane

- **ESA known issues** (cosmos.esa.int/web/gaia/dr4-known-issues): 35-41 entries, all dated 2 Dec 2026. Nothing posted after release day and no erratum. Entries that matter:
  - About 3.0 M NSS sources (JerkColour, OrbitalPoorlyConstrained, AstroSpectroSB2) have no parallax or proper motion in gaia_source; their values are only in the NSS tables. This bears directly on pair catalogues built from gaia_source alone.
  - has_epoch_rv is true for 296 M sources but only about 40 M have epoch RVs. Filter on external_apparent_grvs < 14.
  - rvs_two_body_orbit: 638,966 rows, of which 527,603 should be retained.
  - Source-environment secondaries have underestimated, correlated errors.
  - 118,920 gaia_source pairs are closer than 120 mas.
- **Astrometry documentation, sec. 4.6** (release 1.0):
  - Quasar median parallax is -46 microarcsec (DR3 -20). tentative_parallax_bias is stored per source and is about 20-30 microarcsec more negative than the DR3 recipe.
  - New close-pair "proximity bias" below about 4 arcsec, up to about 13 microarcsec under 1 arcsec, possibly absent at G* < 13.
  - Formal errors are underestimated by 1.05-1.3. No proper-motion-specific factor and no DR4 RUWE definition were found.
  - The recipe paper (Lindegren et al. 2026) is not on arXiv.
- **Zenodo 24764616** (Ding, Liao, Lattanzi et al., 2026-12-03; read directly): quasar parallax shift from DR3 to DR4 about -27 microarcsec; model-based samples -25 to -33. "Wide binaries confirm improved differential parallax consistency." Magnitude, colour and position dependence remain.
- **arXiv 2612.07386** (Damerdji et al., DPAC): 350,915 SB1, 77,586 TrendSB1, 263,193 combined astrometric-spectroscopic solutions, 1,028 SB1SB1 triples.
- **arXiv 2612.04042** (Blomme et al., DPAC): 1.3 billion epoch RVs to G_RVS 14, nearly half flagged invalid. The RV zero-point / validation paper is "Expected 2027".
- **arXiv 2612.07955** (Li, Wang): DR4 single-transit excess-noise floor of 0.065 mas. Companions near the hydrogen-burning limit hide below goodness-of-fit cuts.
- **arXiv 2612.01029** (An): among RUWE < 1.4 stars, about 12-25 % are still likely binaries with q >= 0.4.
- **arXiv 2612.07907** (Mora et al.) and **2612.03612** (Riva et al.): basic-angle monitoring, the root of the parallax zero point. The abstracts give no numbers.

## 3. Bearing on G12 / G16 / the external field (Milky Way)

- **arXiv 2612.01379** (Wang, Huang, Wang, Li, Fan, 2026-12-01).
  - A coherent outer-disc structure at R 14.5-25 kpc, moving inward and rotating slowly beyond 18 kpc, biases the outer curve.
  - Correcting for it turns the curve "from steeply declining to nearly flat", raising the circular speed by up to 20 km/s.
  - Bears on: ODS1 / MWD1's outer distance scale and the G12 LFL1 comparison, and on the Milky Way's actual field at the Sun, which enters SWE1's crossing e* of about 0.0140 against 0.0127 / 0.0105.
- **arXiv 2612.00171** (DESI, Valluri et al.): M(< 80 kpc) = 6.41 (+0.59 / -0.53) e11 Msun and M_200c = 1.49 (+0.35 / -0.30) e12 Msun, from about 8,800 halo stars.
- **arXiv 2612.00209** (Chiu, Chandra, Rix, Hogg, Frankel): living stellar mass 2.1 (+1.1 / -0.4) e10 Msun and disc scale length 2.55 (+0.20 / -0.07) kpc. About 30 % of the stellar mass is on inner orbits that optical Gaia cannot see. Bears on: MWS1 / MWH1's baryon census and RKZ5's scale length.
- **arXiv 2611.36839 v2** (Wan, Fan): vertical breathing in the bar region from DR4. No K_z near the Sun.
- **M31's DR4 proper motion, two papers in conflict:**
  - 2612.07969 (Sawala et al., v2 7 Dec): transverse speed 181 km/s; Local Group timing mass 1.1e13 Msun.
  - 2612.10982 (Wu, Huang, Zhang): transverse speed 19.4 +- 7.8 km/s from 3,005 supergiants.
  - Bears on: the Local Group external field only indirectly.
- **arXiv 2612.06165** (already read): the Sun's acceleration from the quasar glide, 2.69 +- 0.06 e-10 m/s^2. The DR4 documentation adds that removing the expected Galactic acceleration lowers the quasar proper-motion RMS from 3.5 to 2.8 microarcsec/yr. arXiv 2612.07042 finds no securely detected individual quasar acceleration.
- Nothing new found on:
  - K_z or disc surface density near the Sun;
  - pulsar line-of-sight accelerations;
  - escape speed;
  - Pal 4, Pal 14, NGC 2419 or Pal 5 tails;
  - open-cluster tail asymmetry;
  - dSph internal proper-motion dispersions;
  - Oort-cloud original orbits.
- DR4's first comet orbits (314 cometary objects, 123 orbits from Gaia alone) are in the release. No paper on them yet.

## 4. Other gates (not Gaia)

- **G11 (galaxy-galaxy lensing):** arXiv 2612.06413 (Euclid DR1) finds halo flattening f_h = 0.145 +- 0.015 for early types (9.9 sigma), from galaxy-galaxy lensing.
- **G13a (cluster lensing):** arXiv 2612.08208 (CHEX-MATE, 33 clusters) studies WL-X-ray miscentring against dynamical state. No hydrostatic-bias number in the abstract, so nothing for HSB1's (1 - b) line.

## 5. Not covered

- No PDFs were read.
- The Lindegren et al. parallax-bias recipe and the Gaia-CRF4 paper are not on arXiv; the RV-validation paper is "Expected 2027".
- The Monday gr-qc entries were screened on title only.
- Zenodo searches covered only the newest 14-25 records per query; quoted "Gaia DR4" queries hit HTTP 400.
- NASA ADS was not used (it needs a token).
- "Paliwal 2026" (cited by Devine) was not found.
- The arXiv API look-up of 2612.01379 / 07969 / 10982 by the lead author returned no entries (probably rate-limited). Those three rest on the subagents' reads of their abstract pages.
