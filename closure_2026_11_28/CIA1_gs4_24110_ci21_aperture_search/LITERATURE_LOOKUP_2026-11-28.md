# CIA1 look-up record, 2026-11-28: what was already published about GS4_24110 and its class

Made for amendment A5 (80708c006a). Each entry says where the value was read, how, and how many times. A value read
through a web fetch tool is that tool's reading of a page and is labelled PROVISIONAL; a value read from a paper's own PDF
text, or from a file in this repository, is labelled so. No file named here is redistributed.

**Question asked.** Did anyone else register a prediction for this disc (GS4_24110 = ASPECS 1mm.C10 = RC100 GS3 15675)?
**Answer of the search.** None was found. Searches on the galaxy's names with "rotation curve", "dark matter fraction" and
"gas mass", and on the ALMA programme code, returned no page with a prediction for this object. That is the absence of a
find in a short search, not proof that none exists.

## 1. The gas of this disc, measured from dust: Aravena et al. 2020 (ApJ 901, 79; arXiv:2006.04284)

Read twice through a fetch tool from the ar5iv HTML rendering of the arXiv source. The first read asked for the row by the
source's ID. The second asked for every row of the properties table with redshift between 1.85 and 2.15, without naming
the source. Both returned the same row.

- Table 1 (detections): `C10 | 03:32:40.07 | -27:47:55.8 | S/N 13.8 | f 1.0 | S_1.2mm 342 +- 34 uJy | S_3mm < 20.0 uJy | CO ID: none | OIR: Y | redshift code M (MUSE)`
- Table 2 (properties): `C10 | z 1.997 | m160 21.6 | SFR 109 (-11/+11) Msun/yr | M_stars 12.6 (-1.3/+1.3) e10 Msun | Delta_MS -0.20 +- 0.10 | T_d 48 +- 2 K | L_IR 26.9 e11 Lsun | M_Mol,SED 3.2 (-1.0/+0.8) e10 Msun | M_Mol,RJ 4.8 +- 0.5 e10 Msun | M_Mol,CO 2.0 +- 0.3 e10 Msun`
- Table notes: M_Mol,SED is the SED dust mass times a gas-to-dust ratio of 200; M_Mol,RJ is from the 1.2 mm flux with the
  calibrations of Scoville et al.; M_Mol,CO is from CO lines in the 3 mm spectroscopy with alpha_CO = 3.6.

Cross-checks against files in this repository:
- Boogaard et al. 2020 (TeX source in `data_assembly/gs4_24110_lit/b20/`) lists 1mm.C10 at z 1.997 with
  log M_star 11.1 +- 0.1, log SFR 2.04 +- 0.10 and S(1.2 mm) 342 +- 34 uJy: the same source, the same flux, and the same
  stellar mass and star-formation rate to rounding.
- CFG572's dust route, computed in this record on 2026-10-09 from Boogaard's rest-frame 850 micron luminosity, gives
  log M_gas 10.68 with the Scoville calibration unscaled, which is log10(4.8e10), and 10.51 rescaled to alpha_CO 4.36.

Conflict, not resolved: the CO-based value is printed for C10 although Table 1 gives it no CO identification and
Boogaard et al. state that this source has no Band 3 CO coverage. The CO-based value is not used anywhere in this lane.

Status: **PROVISIONAL** (two fetch-tool reads of an HTML rendering; the PDF exceeds the tool's size limit and was not
read), with the two dust values corroborated by the cross-checks above.

## 2. The empirical gas scaling relation: Tacconi et al. 2018 (ApJ 853, 179; arXiv:1702.01140)

Read from the paper's own PDF text (the fetch tool saved the PDF; its text was extracted and read directly).

- Table 3a, equation as printed: `log tdepl (Gyr) = At + Bt*log(1+z) + Ct*log(sSFR/sSFR(MS,z,M*)) + Dt*(logM*-10.7) + Et*log(Re/Re0(z,M*))`
- Row "best (with bootstrap errors)", main sequence of Speagle et al. 2014: `At +0.09 +- 0.05 | Bt -0.62 +- 0.13 | Ct -0.44 +- 0.04 | Dt +0.09 +- 0.05 | Et +0.11 +- 0.12`
- Its gas masses are on a Milky-Way conversion of 4.36 with a metallicity term (its equation 2).

Status: **read from the PDF text.**

## 3. MOND on six discs of the same class: Milgrom 2017 (arXiv:1703.06110v3, 25 Apr 2017)

Read from the paper's own PDF text, and once before that through a fetch tool from the ar5iv HTML; the two agree.

- Abstract: the six discs of Genzel et al. (z ~ 0.9 to 2.4) have "g(R1/2) = (3 - 11)a0"; MOND gives phantom fractions
  at the half-light radius of "at most a few tens of percents"; the findings "all but exclude a value of the MOND constant
  of ~ 4a0 at z ~ 2", excluding for example a0 proportional to (1+z)^(3/2).
- Table I (galaxy, z, x_1/2, MOND fraction with interpolating function a, with function b; in brackets the fraction of
  Genzel et al.): `COS4 01351 0.854 2.8 0.26 0.22 (0.21 +- 0.1)`; `D3a 6397 1.500 3.5 0.22 0.18 (0.17, < 0.38)`;
  `GS4 43501 1.613 3.6 0.22 0.17 (0.19 +- 0.09)`; `zC 406690 2.196 4.4 0.18 0.14 (0, < 0.08)`;
  `zC 400569 2.242 10.8 0.08 0.04 (0, < 0.07)`; `D3a 15504 2.383 4.0 0.20 0.16 (0.12, < 0.26)`.
- GS4_24110 is not among the six. The analysis was made after the rotation curves were published.

Status: **read from the PDF text.**

## 4. LCDM simulation comparison: Uebler et al. 2021 (MNRAS 500, 4597; arXiv:2008.05486)

Abstract page read once through a fetch tool, in agreement with a search summary of the same abstract: the central dark
fractions of TNG50 galaxies at z = 2 are about 0.32 +- 0.10, and "at fixed R_e the TNG50 dark matter fractions are too
high by a factor of ~2."

Status: **PROVISIONAL.**

## 5. The kinematic sample's own fits: Nestor Shachar et al. 2023 (ApJ 944, 78; arXiv:2209.12199)

Abstract page read once through a fetch tool, in agreement with a search summary: "At z~1 (z~2) the median DM fraction is
0.38 +- 0.23 (0.27 +- 0.18)". The row for this disc (dark fraction 0.56, baryons 10^10.76, R_e 7.39 kpc, V_c 206 km/s) is in
this repository's corrected copy of the paper's table and is what the seal registers.

Status: abstract **PROVISIONAL**; the row is from a file in this repository.

## 6. The ALMA programme

From this record's own archive query (CFG570): 2025.1.01377.L, "HIDING in the HUDF: High-definition Dust Imaging of Normal
Galaxies in ...", PI Boogaard. A dust-imaging programme. No public page describing it was found in the search.

## Files the fetch tool saved

The fetch tool saved three PDF files in the session's own results folder, outside this repository: two identical copies of
arXiv:1702.01140 (2,641,241 bytes each, sha256 1fc965c0f48c78333a37cbad7c93d6ceca0bbda00ca21410cea3d4db2bbae3d9) and one of
arXiv:1703.06110v3 (108,734 bytes, sha256 b54a04f50f03fd3b7fb3e08e349d90308140d338451367f21441c6a32c407bb9). Their text was
read with a text extractor. They are not in the repository and not in any archive.
