PROVISIONAL web scan, information only. Every look-up passed through a web page summariser (WebFetch / WebSearch). No number here has been checked against a primary data file or a PDF; every number quoted from the web is provisional until read in the source PDF.

# DR4LIT4: post-release literature scan, day three (Gaia DR4, released 2026-12-02)

- Scan time: 2026-12-04, about 09:30 to 10:45 UTC.
- Builds on DR4LIT3 (`closure_2026_12_03/DR4LIT3_post_release_scan_day_two/SCAN.md`) and, before it, DR4LIT2 and DR4LIT1.
  Items listed there are not repeated except as status changes or follow-ups.
- Main target, now reached: the arXiv daily listing dated **Friday, 4 December 2026** (announced the evening of Thursday
  3 December, US Eastern). This is the only listing in the window: arXiv makes no announcement on Friday evening, so the
  next listing will be dated Monday 7 December.
- "Opened" = the abstract or record page itself was read through the summariser; "listing" = only the arXiv daily-list
  text (title and abstract) was read; "title only" = only a title was seen.
- Each outside result is given as its authors state it. Nothing here confirms, supports, rules out or closes anything.
- Records from this repository's own Zenodo deposits are excluded.

## Queries run

Web search (generic wording only): Gaia DR4 wide binaries gravity test result December 2026 (extended); Gaia DR4 Milky
Way rotation curve circular velocity escape speed new; weak lensing isolated galaxies spectroscopic isolation KiDS DESI
2026 (extended); Gaia DR4 solar system acceleration quasars galactocentric acceleration.

Pages read:
- arXiv "new" listings dated Fri 4 Dec 2026, every part to the page footer: astro-ph.GA (62 entries: 35 new, 13
  cross-lists, 14 replacements), astro-ph.SR (47), astro-ph.CO (44: 12 new, 15 cross, 17 repl.), astro-ph.EP (21),
  astro-ph.IM (40), gr-qc (75: 30 new, 16 cross, 29 repl.). Each page was read in two or three parts; the summariser
  states every part ended cleanly at the footer except where noted in "what was not covered".
- arXiv searches (newest first): "Gaia DR4" all fields (174 results, up from 147 in DR4LIT3; first ~56 read); "wide
  binaries" (newest 25); MOND (newest 25); "parallax bias" OR "parallax zero point" (newest 15); "Oort cloud" (newest
  10); isolated galaxies lensing (newest 15); "radial acceleration relation" lensing (newest 10); "galaxy-galaxy
  lensing" (newest 20).
- arXiv abstract pages: 2612.06165, 2612.05719, 2612.06191, 2612.04623, 2612.03167, 2612.03621, 2612.01848.
- Zenodo API (newest first): "DR4" AND "wide binaries" (first part); "Gaia DR4" (newest 15; 457 hits in all);
  "DR4" AND (MOND OR modified gravity OR rotation curve OR Oort cloud OR external field OR globular) (first part).
  Version lists: 24791930, 24797495, 24764616. Record page: 24764738.

## 1. Items

### 1a. New on day three: bearing on one of the 17 measurements or on their inputs

1. **arXiv 2612.06165**, submitted 2026-12-03, Gaia Collaboration (Klioner, Gerlach, Lindegren, Mignard, Geyer et al.,
   452 authors), "Gaia Data Release 4: Global patterns in the quasar proper motions" (opened). Defines Gaia-CRF4
   (2,827,696 quasars) and fits large-scale proper-motion patterns. Headline as stated: Solar System barycentre
   acceleration relative to the quasar rest frame (2.69 +- 0.06) x 10^-10 m s^-2, towards RA 268.5 +- 2.3 deg, Dec
   -32.2 +- 1.6 deg; proper-motion amplitude 5.83 +- 0.14 microarcsec/yr; cosmological proper motions below sensitivity
   and stated not to bias the acceleration; 95 % limits on the response-weighted GW energy density 0.0028 (single
   source) and 0.0073 (stochastic background), frequencies up to about 6 nHz. The abstract gives no comparison with a
   Galactic model or with the EDR3 value. This is DR4LIT3 item 24 (then title only), now on arXiv.
   **Bears on: QAC1** (Sun's acceleration from the DR4 quasar glide).
2. **Zenodo 10.5281/zenodo.24764738**, created 2026-12-03, Ding, Liao, Lattanzi, Xu, Wu, Zhu, Qi, "An Independent Test of
   the Gaia DR4 Parallax Bias at Bright Magnitudes" (opened; not seen in DR4LIT1-3). Compares DR3, DR4 and bias-corrected
   DR4 parallaxes with 138 orbital binaries, 89 VLBI sources and 63 HST sources. Uncorrected DR4 minus external:
   -14.63 +- 6.77 (binaries), -73.17 +- 7.13 (VLBI), -57.79 +- 13.12 (HST) microarcsec; with the catalogue bias
   correction: +45.05 +- 6.78, -13.20 +- 7.13, +0.39 +- 13.13 microarcsec; 40 good-solution binaries +26.67 +- 9.90, the
   32 of them with G < 8 +34.32 +- 13.04. The authors write that a positive residual remains for bright orbital binaries,
   that sample differences and orbital contamination mean it cannot be attributed to the correction alone, and they ask
   for further validation of the bright-end parallax scale. **Bears on:** parallax inputs of every wide-binary lane
   (outside the 17; same group as DR4LIT3 item 4).
3. **arXiv 2612.05719**, submitted 2026-12-03, Dsilva, Jorissen, Sadowski, Siopis, Sahlmann et al. (13 authors), "Gaia
   DR4: Astrometric processing of resolved pairs" (opened). Joint astrometric fits of pairs up to 4 arcsec; 170.7 million
   candidates tested against six kinematic models (fixed relative motion up to differential acceleration and jerk) by
   BIC plus plausibility checks; 22.8 million physical pairs published (nss_resolved_pair and _supp), 9.9 million in
   optical_pairs; about 4.1 % of published pairs are candidate hierarchical triples; the abstract notes curved relative
   motion can come from a hidden third body, and that pairs sharing a component were processed independently (a known
   limitation). The arXiv search snippet adds that pair parallax uncertainties are not on the AGIS error scale (snippet
   only). **Bears on: RPC1** (this is the source paper of the table RPC1 reads; no Newtonian velocity test in the
   abstract) and **TWV1** (resolved-pair and triple flags).
4. **arXiv 2612.04623**, submitted 2026-12-02 (announced 4 Dec), Arenou, Panuzzo, Leclerc et al. (27 authors), "Gaia
   DR4: Astrometric Binary Processing" (opened). Epoch-astrometry search for unresolved binaries: more than 3.6 million
   orbital solutions, about 0.5 million orbital candidate solutions, 3.3 million acceleration or jerk solutions; sample
   chosen to be as complete as possible; no false-positive rate in the abstract. **Bears on: BMS1 / TWV1** (the NSS
   tables used as vetoes); not a veto study.
5. **arXiv 2612.03167**, submitted 2026-12-02, Hernández, Lindegren, Klioner, Bastian, Bombrun et al., "Gaia Data
   Release 4: The astrometric solution" (opened; DR4LIT1-3 had the title only). Full astrometry for 1855 million sources
   (1835 million high-confidence); median formal parallax uncertainty about 0.01 mas at G = 9-14 and 0.4 mas at G = 20;
   proper motion about 0.005 and 0.2 mas/yr; epoch astrometry and epoch images published for every source with an
   astrometric solution. The abstract states no zero point, no error-inflation factor and no small-scale systematics.
   **Bears on:** the parallax and proper-motion error inputs of every wide-binary lane (outside the 17).
6. **arXiv 2612.06191**, submitted 2026-12-03, Gaia Collaboration (Brown, Vallenari, Sahlmann, de Bruijne, Prusti et
   al.), "Gaia Data Release 4. Content and Properties" (opened). 2.8 billion sources (2 billion curated); astrometric and
   photometric formal uncertainties "compatible with pre-launch predictions"; 250 million RVs (85 million reliable);
   33 million non-single-star entries. No zero point or inflation factor in the abstract. **Bears on:** inputs only.
7. **arXiv 2612.03621**, submitted 2026-12-02, Akhmetov, Crosta, Lattanzi, Bucciarelli, Filipello, Beordo, Abbas,
   "Low-frequency stochastic gravitational-wave background searches with Gaia DR4: astrometric systematics and
   sensitivity" (opened; listed in the "Gaia DR4" search, not on day-three listings). 1.59 million quasars; VSH and
   Hellings-Downs analyses; the abstract says the VSH rotation and glide estimates are "consistent with earlier
   determinations" but gives no glide number; a large-scale quadrupole with characteristic strain about 1.2 x 10^-11
   (HDC), 0.5 x 10^-11 (VSH pixelised), 1.3 x 10^-11 (VSH individual). **Bears on: QAC1** context only (no number).
8. **arXiv 2612.04723**, submitted 2026-12-02, Xu, Liao, Wu, "Testing the Gaia DR3 and DR4 Celestial Reference Frame at
   Bright and Faint Magnitudes with Radio Astrometry" (listing). Fitted bright-frame spin drops from 50 to 24
   microarcsec/yr and the J2016.0 orientation offset from 0.42 to 0.17 mas (54 radio stars, G < 13); median optical-radio
   separation 0.516 to 0.461 mas. And **arXiv 2612.04810**, Wu, Liao, Xu, "Testing the temporal stability of the
   optical-radio celestial reference frame tie with Gaia DR4 and VLBI time series" (listing): 3112 quasars, annual ties
   with 11-18 microarcsec precision, no significant instability, spin <= 19 microarcsec/yr (95 %). **Bears on: QAC1**
   context (frame rotation, not the glide).
9. **arXiv 2612.06011**, submitted 2026-12-03, Ripepi, Catanzaro, Clementini et al., "C-MetaLL XI: metallicity
   dependence of period-Wesenheit relations based on Gaia DR4 parallaxes" (listing). 326 Cepheids; gamma = -0.382 +-
   0.059 mag/dex; a residual Gaia zero-point term of a few microarcsec (+- about 2); H0 shifts by -0.53 % to 72.65 km/s/Mpc.
   **Bears on:** DR4 parallax zero point (outside the 17).
10. **arXiv 2612.04724**, submitted 2026-12-02, Wen, Liao, Lattanzi et al., "Revisiting the Orbit and Companion Mass of
    LB-1 with Gaia DR4 Epoch Astrometry" (listing). Dark companion 7.22 +- 0.40 Msun, q = 4.7 +- 0.4; the zero-point
    correction lowers the mass by 3.5 %; ignoring the orbit shifts the parallax by a predicted 0.052 mas against 0.046 mas
    observed. **Bears on:** epoch astrometry and how an unresolved companion moves a parallax (no lane of the 17).

### 1b. New on day three: DR4 or topic-adjacent, no bearing on the 17 found

11. **arXiv 2612.06135**, Shipp, Ferguson, Arora et al., "Beas: A Stellar Stream Discovered in Gaia DR4" (listing).
    About 55 deg long, about 17 kpc away, about 1300 summed members, stellar mass about 2 x 10^4 Msun, pericentre about 14
    and apocentre about 21 kpc, progenitor about 10^7 Msun. No potential or rotation-curve number in the abstract.
12. **arXiv 2612.06229**, Funakoshi, Kawata, Thorsbro, "The vertex deviation of young giants with Gaia DR4" (listing).
    12,899 young giants; sign of the vertex deviation changes at R about 7-9.5 kpc, not beyond about 10 kpc. Disc
    kinematics; no circular-velocity curve.
13. **arXiv 2612.05283** (hep-ph, cross-list to GA), Hilgenberg, Jaeckel, Kulkarni, "Reconstructing the Milky Way's dark
    matter halo from local dark matter experiments" (listing). Several halo solutions differing in enclosed mass and
    circular speed; no Gaia DR4 data and no headline number.
14. **arXiv 2612.04488**, Segovia, Valluri, Chen, "Did a parent dwarf galaxy produce the spur and cocoon in the accreted
    globular cluster stream GD-1?" (listing). GC-dwarf interactions can produce GD-1-like spur, gaps and a hot cocoon.
    Globular-cluster tails; DR4 not stated.
15. **arXiv 2612.05975**, Hénault-Brunet, Hayduk, Thompson, "The mass and position of the intermediate-mass black hole in
    omega Centauri from orbit modeling of fast-moving stars" (listing). IMBH about 4.5 (+1.2/-0.7) x 10^4 Msun, 99 % lower
    limit 3.2 x 10^4 Msun. Cluster core, not outskirts.
16. **arXiv 2612.06171**, Gaia Collaboration, Ségransan, Delisle, Sahlmann, "Exploring the brown-dwarf desert and the
    architectures of multiple systems" (listing; DR4LIT3 item 25, title only, now on arXiv). 150,059 astrometric orbital
    solutions; gold sample of 1800 companions incl. 566 giant planets; 730 robust two-Keplerian solutions.
17. Other DR4 papers on the 4 December listings, none bearing on the 17: 2612.04802 (astrophysical parameters),
    2612.05093 (RVS products), 2612.06128 (RVS deblending), 2612.05683 (lensed-quasar search, 63 high-confidence
    candidates), 2612.05281 (RR Lyrae classifier), 2612.05304 (synthetic photometry), 2612.06074 (long-period variables),
    2612.06096 (emission-line stars), 2612.05842 (variability detection), 2612.04578 / 2612.04628 / 2612.05482 (solar
    system objects; 718 binary-asteroid candidates), 2612.06217 (microlensing black holes), 2612.04725 (AS 386 dark
    companion), 2612.05617 (Gaia BH27, El-Badry), 2612.06266 and 2612.06296 (giant-planet coplanarity).
18. Replacements on the 4 December listings touching wide binaries: **arXiv 2512.13773 v2**, Grishin, Winter,
    Alvarado-Montes: wide binaries (>= 10^3 AU) perturbed by the Galactic tide give 1.8 +- 0.14 times more hot Jupiters,
    26-40 % of the observed population. **arXiv 2609.20941 v2**, Pham, Majeski, Ryu: white-dwarf natal kicks from Gaia
    DR2/DR3 wide WD binaries, cumulative RMS kick about 0.7 km/s. Neither is a gravity test or uses DR4.
19. New Zenodo records with DR4 data, none on wide-binary gravity or the Galactic potential: 24805011 (Kadlec, six
    main-sequence binaries with candidate dark companions of about 1.3-2.1 Msun), 24778122 (Juenemann, "First 24 Hours of
    Gaia DR4": eclipsing binaries, hierarchical triples, 72 compact-companion candidates, all unconfirmed), 24768686 and
    24768327 (Wen, Liao: 14 proposed BH binaries; LB-1), 24765677 (Jarmund, 15 joint astrometric-RV orbits), 24783628
    (Gagné, Montréal hackday data incl. a 200 pc clean-parallax catalogue of about 2.0 million sources), 24807017 (a
    719-day white-dwarf dark-remnant candidate), 24801732 (restricted-access neighbour fields; no public files, not opened).
20. Zenodo 24810432 and 24810429 (created 2026-12-04, same author as DR4LIT3 item 1): theory records with no DR4 numbers.

Searched again and found nothing post-release: a DR4 Milky Way rotation or circular-velocity curve, a DR4 escape-speed
curve, DR4 K_z or local dark-matter density, a DR4 RR Lyrae or Cepheid rotation curve, a DR4 Oort-cloud or comet study
(newest "Oort cloud" arXiv item is 24 Nov), a DR4 globular-cluster outskirts or dispersion-profile study, any new arXiv
DR4 wide-binary paper (newest "wide binaries" item is still 2612.01848), any arXiv paper testing MOND or the external
field effect with DR4.

### 1c. Follow-ups on DR4LIT3's four outside items

21. **Zenodo 10.5281/zenodo.24791930** (167,301-pair wide-binary record, log-likelihoods): still a single version
    (version string 3.14, revision 5), created 2026-12-03 17:42 UTC; metadata updated 2026-12-04 02:59 UTC. Numbers as
    stated now: Delta logL vs Newton on DR4 +18.16 (T_max), +14.44 (K5c), +14.16 (chain, a0 = cH0/6), +11.13 (local
    reading); stated DR3 values +11.08, +5.31, +7.64, +11.01; 16,579 pairs excluded for missing values; low-acceleration
    band 913 (DR3) to 1,739 (DR4) pairs. No comment or reply by another party found.
22. **Zenodo 10.5281/zenodo.24797495** (wide-binary pre-registration beyond 250 pc): still v1 (revision 3), unchanged
    since 2026-12-03 20:31 UTC. States that a v2 with frozen code will be deposited before any 250-800 pc data are
    downloaded; the 1,223-pair statistic D = -0.033, range [-0.190, +0.165], stays below its registered minimum (20,000
    pairs), so no decision. Forecasts in the record (about 13,000 test-zone pairs; G_eff/G about 1.15 above 10,000 AU) are
    predictions, not results.
23. **Zenodo 10.5281/zenodo.24764616** (quasar-parallax zero point, multi-benchmark): still one version (revision 4), no
    change since 2026-12-03 00:03 UTC. Its companion record 24764738 is item 2 above.
24. **arXiv 2612.01848** (Shepherd, Sutherland, Pittordis, triples): still v1 (1 Dec); comments field "Latex, 17 pages,
    18 figures. Submitting to Open Journal of Astrophysics"; no journal reference; no reply or comment paper found.

## 2. The 17 DR4FIRST1 measurements: counterpart status (changes marked CHANGED)

"Counterpart found" = a public posting reports a comparable DR4 measurement; it says nothing about agreement.

| lane | what | counterpart (DR4LIT3) | counterpart (DR4LIT4) |
|---|---|---|---|
| QAC1 | Sun's acceleration from the DR4 quasar glide | unclear | **CHANGED: counterpart found**: arXiv 2612.06165, (2.69 +- 0.06) x 10^-10 m s^-2 towards RA 268.5, Dec -32.2 deg (item 1); context items 7, 8 |
| KZD1 | vertical force K_z | none found | none found |
| OCR1 | RR Lyrae outer halo slope, Cepheid disc curve | unclear (2612.03531) | unclear (no new item) |
| BMS1 | DR4 binary mass scale; nss_multiplicity veto | unclear (2612.03650) | unclear; add 2612.04623 (NSS processing, item 4), not a veto study |
| RPC1 | Newtonian control on resolved close pairs | none found | **CHANGED: unclear**: 2612.05719 is the source paper of nss_resolved_pair (item 3); no Newtonian velocity test in its abstract |
| DR4UG1 | one combined gamma with an empirical error | unclear (Zenodo 24791930, Delta logL, no gamma) | unclear (unchanged; item 21) |
| DR4ML1 | mass scale by mass class | none found | none found |
| WMC1 | DR4 mass calibration vs the low-mass excess | unclear (2612.03650) | unclear (no new item) |
| DR4UX2 | far pool 30-100 kAU, chance-alignment cut | none found | none found |
| DR4SC1 | scatter of gamma-hat between sub-samples | none found | none found |
| DR4NF1 | shell near and far halves | none found | none found |
| DR4AN2 | frame-consistent direction split | counterpart found (Zenodo 24797495, 24791930) | counterpart found (unchanged; items 21, 22) |
| DR4EST1 | anatomy of gamma-hat and r_b | none found | none found |
| DR4KN1 | acceleration vs orbital-speed scaling | none found | none found |
| DR4RV1 | radial-velocity check of the offset | none found | none found |
| DR4VAR1 | registration's sample variants | none found | none found |
| TWV1 | veto variants: 19 multiple-star tables, RUWE, IPD | unclear (social-media analysis only) | unclear; add 2612.05719 and 2612.04623 (source papers of the veto tables, items 3, 4); no veto study found |

Tally: DR4LIT3 had 1 counterpart found, 6 unclear, 10 none found. DR4LIT4: **2 counterpart found, 6 unclear, 9 none
found** (QAC1 unclear -> found; RPC1 none -> unclear).

Outside the 17, bearing on every wide-binary lane's parallax inputs: Zenodo 24764738 (bright-end parallax bias, item 2),
arXiv 2612.03167 (astrometric solution, item 5), arXiv 2612.06011 (Cepheid residual zero point, item 9), and
DR4LIT3's Zenodo 24764616.

## 3. Weak lensing around "isolated" galaxies with a spectroscopic isolation test (last two weeks)

Nothing found in the window (about 20 November to 4 December 2026) that tests an isolated-lens selection with
spectroscopic redshifts. Closest items:
- **arXiv 2506.21677** (replacement on the 4 Dec astro-ph.CO listing), Heydenreich, Leauthaud, Blake et al., "Lensing
  Without Borders: Measurements of galaxy-galaxy lensing and projected galaxy clustering in DESI DR1" (listing). DESI
  lenses with HSC, KiDS, SDSS and DES sources; the abstract says excess scatter between surveys is driven mainly by
  r <= 1 Mpc/h, with larger scales agreeing at the 2 sigma level. No isolated-lens selection in the abstract.
- **arXiv 2611.31281**, Alard, submitted 19 Nov 2026, "Strong-lensing tests of angular structure in the radial
  acceleration relation" (search snippet only). Strong lensing, not weak lensing around isolated galaxies.
- Outside the window, for orientation only: arXiv 2609.14085 (Meduri and Desai, circular-velocity profiles from KiDS
  weak lensing of isolated galaxies, photometric isolation; abstract via search snippet), and a DESI DR1 dwarf
  spectroscopic lensing paper (combined S/N about 12; not isolation-selected; search snippet).

## 4. What was not covered

- The arXiv "Gaia DR4" search beyond about entry 56 of 174 (older entries were read by DR4LIT2/3).
- astro-ph.HE and hep-ph listings (only their cross-lists into the six categories were seen); physics.gen-ph not read.
- The first part of the astro-ph.GA listing was summarised by topic match, not entry by entry; a DR4 item with an
  unusual abstract could have been missed. The astro-ph.SR replacement entry [44] had malformed LaTeX in the page text
  (the summariser reports no match there).
- Full texts: every item is abstract, listing or record-page level. In particular the glide paper's (item 1) Galactic
  decomposition, any model comparison, and the systematics section were not read.
- ESA SharePoint-hosted DR4 papers (not opened; several are now on arXiv).
- ADS (needs a token); social-media platforms directly (generic web search indexed no DR4 wide-binary thread, as on day
  two); authors' personal pages.
- Zenodo: one query was rate-limited (HTTP 400, retried with a smaller page and succeeded); the "DR4 AND wide binaries"
  and the MOND / rotation curve / Oort / globular queries were read in their first part only (newest records first, so
  any newer matching record would have appeared there). 24801732 is restricted-access and was not opened.
- No page encountered contained text addressed to the reader as instructions.
- The web search summariser stated twice that Gaia DR4 "has not yet been released"; that is the summariser's model
  text, not a page statement, and was disregarded.
