# TTA1 inputs: published Gaia tail counts and their reading level

Written 2026-12-07 from a literature read by an Opus subagent (full texts converted from the arXiv PDFs; section and
table labels from that text), after the word rules in `FROZEN_CRITERIA.md` were written and before any TTA1 number.
Disclosure: the lead read these counts before choosing which catalogue is primary and which is the C-SEL second.
Reading level: FULL = the arXiv full text was read by the subagent; ABSTRACT = abstract only (PROVISIONAL). No number
below was read off a figure.

## Open-cluster class (stage 2 primary data)

Primary: Pflamm-Altenburg et al. 2023, A&A 671, A88, arXiv 2301.02251, **Table 1 (FULL)**: whole-tail counts from
Gaia eDR3 with the compact convergent point (CCP) method, the same catalogues as Kroupa et al. 2022 (MNRAS 517, 3613,
arXiv 2210.13472, Table 1, FULL). eps = (n_l - n_t)/(n_l + n_t).

| cluster | n_l | n_t | n | eps_obs (paper) | r_t (pc) | M (Msun, K22 T1) | r_h (pc, K22 T1) | age (Myr, P23) | d (pc) |
|---|---|---|---|---|---|---|---|---|---|
| Hyades | 351 | 190 | 541 | 0.298 | 9.0 | 275 | 4.1 | 680 | 47.5 |
| Coma Ber | 348 | 292 | 640 | 0.088 | 6.9 | 112 | 3.5 | 750 | 85.9 |
| Praesepe | 384 | 449 | 833 | -0.078 | 10.8 | 311 | 4.8 | 770 | 186.5 |
| NGC 752 | 163 | 135 | 298 | 0.094 | 9.4 | 379 | 5.3 | 1750 | 438 |

- P23 Table 2: the Newtonian test-particle spread of eps is Gaussian with sigma about 1/sqrt(n) (Hyades 0.042-0.046;
  Sec. 5's binomial theory 0.043), i.e. the binomial counting spread itself. So sigma_mod = 0 is used and the binomial
  sigma carries it (no double count). P23's significances: Hyades 6.7-7.3 sigma, Praesepe -1.7, Coma Ber 2.4, NGC 752
  1.6.
- Catalogue status: Praesepe and Coma Ber are "Jerabkova et al. in prep." in K22 (called preliminary there); NGC 752
  from Boffin et al. 2022.
- U-lit (printed beside, never in the word): K22 Sec. 5.3: Milgromian (QUMOND, Phantom of RAMSES) q_50-200 oscillates
  between 0.6 and 2.5 with orbital phase; Newtonian models stay within 0.6 < q < 1.4 after 400 Myr. No per-cluster
  Milgromian q is printed there.

**C-SEL second catalogue (an independent selection or team, chosen now):**

| cluster | second catalogue | n_l / n_t | eps | level |
|---|---|---|---|---|
| Hyades | Thomas et al. 2023, A&A 678, A180 (arXiv 2309.05733), Table 4, barless, Pmem > 0.5, 50-200 pc | 86 / 57 | 0.203 | FULL |
| Praesepe | Roeser & Schilbach 2019, via Kroupa et al. 2024 (arXiv 2405.09609) Table 1, inner tails | 214 / 124 | 0.266 | FULL (K24) |
| Coma Ber | Fuernkranz et al. 2019, via K24 Table 1, inner tails | 44 / 21 | 0.354 | FULL (K24) |
| NGC 752 | none | - | - | sigma_sel = 0.05 default |

The second catalogues cover other windows (inner tails, 50-200 pc) and other selections; their eps difference from the
primary is used as sigma_sel only (C-SEL), never as data.

**C-AGE:** drift of order 1 pc/Myr times ages 680-1750 Myr gives several hundred pc; the CCP tails reach up to about
1 kpc (Hyades, Jerabkova et al. 2021, ABSTRACT). No window is flagged as longer than the age allows.
**C-EXT:** none of the primary papers names extinction as limiting the open-cluster counts (Thomas et al. 2023 warn
that the extinction map choice and contamination could alter their Hyades conclusion: printed, cluster kept).
**C-GMC / BAR:** Thomas et al. 2023 Sec. 4.2.5: a bar does not produce the Hyades asymmetry (q about 1). Zhou et al.
2026 (arXiv 2603.29360, FULL in part): bar + spirals give "some degree of asymmetry" but not the near-loss of one tail;
GMC encounters cited. Jerabkova et al. 2021 proposes a massive-lump encounter (ABSTRACT).

## Halo class (stage 2)

- **Pal 5:** Ibata et al. 2017 (arXiv 1708.06360, FULL) Sec. 5.7: leading / trailing matched-filter count ratio 0.60 +-
  0.04, 0.72 +- 0.04 corrected for missing area (primary: the corrected value). eps = (q - 1)/(q + 1).
  U-lit: Thomas et al. 2018 (arXiv 1709.01934, FULL) MOND models give a leading arm less populated by 0.7-0.82.
- **NGC 5466, NGC 288:** no published leading/trailing counts found (Jensen et al. 2021 abstract shows none; Kaderali,
  Sollima not found). UNVERIFIED -> not usable.
- So the halo class has 1 usable cluster: the criteria's rule gives NOT EVALUABLE (NO DATA); Pal 5's line is printed as
  information.

## Stage-1 inputs per open cluster

Each open cluster is run at its published r_t (table above) at the solar circle on the primary Galaxy, M from r_t as
the grid does (the published M and r_h printed beside), a = r_t / 4, so it is the same machinery as the r_t grid.

## Not read / UNVERIFIED

Bonaca 2020, Starkman 2020, Ibata 2024, Kuzma (Pal 5 counts); Risbud, Jadhav & Kroupa 2025 per-cluster asymmetries;
Pang et al. 3D morphology. Jadhav et al. 2025 (arXiv 2508.15056, FULL in part): 38:31 catalogues leading-richer of 69
gold/silver, about 0.8 sigma binomial; printed as context only. Kroupa et al. 2024's combined 8.99 sigma counts the
Hyades and Coma Ber stars twice (two teams each); printed as context only.
