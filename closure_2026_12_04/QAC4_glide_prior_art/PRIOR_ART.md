PROVISIONAL web reading, information only. Every page below was read through a web page summariser (WebFetch) or seen
only as a search-engine result; no PDF, data file or archive was downloaded. Every number is provisional until a person
reads it in the source. Numbers marked "lane arithmetic" are this lane's own sums on those provisional inputs.

# QAC4: prior art on the Solar System's Galactocentric acceleration (secular aberration drift, "glide")

- Lane: QAC4, a look-up lane, 2026-12-04. Web reading only (HTML pages). Nothing is graded and nothing is adopted.
- Question: what the literature already says about the measured acceleration (VLBI and Gaia), the value expected from
  Galactic dynamics, and whether the measured value is already stated in print to be higher than that expectation.
- Record context: QAC1 `RED_TEAM.md` (from-memory literature values), QAC3 `READ.md` (the Gaia DR4 paper),
  MWD1 `RESULT.md` section 5 (V_c(R0) = 229.81 +- 0.20 stat +- 3.44 syst km/s at 8.178 kpc).
- Unit conversion used throughout (stated on the Gaia EDR3 page): 1 microarcsec/yr = 4.60566e-11 m/s^2 = 1.45343
  km/s/Myr. 1 km/s/Myr = 3.16881e-11 m/s^2 (QAC3).

## A. Measurements of the glide / Solar System acceleration

Amplitudes in microarcsec/yr (uas/yr) unless stated. "Page" = where the number was read.

| # | Paper | Data | Amplitude | Direction | Page (status) |
|---|---|---|---|---|---|
| 1 | Titov, Lambert & Gontier 2011, A&A 529, A91 | geodetic VLBI 1990-2010, 555 sources | 6.4 +- 1.5 | (alpha, delta) = (263, -20) deg; errors 11 / 12 deg as quoted in Titov & Krasna 2018 Table 1 | arXiv abs 1009.3698 (READ) |
| 2 | Xu, Wang & Zhao 2012 | geodetic VLBI | 5.82 +- 0.32 (as quoted by Gaia EDR3 paper) / 5.8 +- 0.4 (as quoted by Titov & Krasna 2018) | (243 +- 4, -11 +- 4) deg (TK18); "strong component perpendicular to the Galactic plane" (EDR3) | secondary only (PARTLY READ); the two secondary quotes differ in the error |
| 3 | Titov & Lambert 2013, A&A 559, A95 | VLBI 1979-2013 | 6.4 +- 1.1 (TK18, EDR3) / 6.3 +- 1.1 (Nguyen & Murray 2026) | (266 +- 7, -26 +- 7) deg (TK18); "towards the Galactic center within 7 deg" (own abstract) | own abstract has no amplitude (PARTLY READ); secondary quotes differ by 0.1 |
| 4 | MacMillan 2014 | VLBI | 5.6 +- 0.4 | (267 +- 3, -11 +- 3) deg | TK18 Table 1 only (PARTLY READ) |
| 5 | Titov & Lambert 2016 | VLBI | 5.9 +- 1.0 | (273 +- 13, -56 +- 9) deg | TK18 Table 1 only (PARTLY READ) |
| 6 | Truebenbach & Darling 2017 (arXiv 1710.02099) | VLBA Extragalactic Proper Motion Catalog, 713 sources | spheroidal dipole: sqrt(power) 4.89 +- 0.77, "amplitude" 1.69 +- 0.27 (6.3 sigma) | apex (275.2 +- 10.0, -29.4 +- 8.8) deg | arXiv abs (READ) |
| 7 | Titov & Krasna 2018 (arXiv 1802.05347; A&A, accepted 30 Nov 2017) | VLBI 1979.7-2016.5, 5,825 sessions, Earth scale-factor method | 5.2 +- 0.2 (sources with > 50 obs.); range 4.6-8.2 by observation threshold; global solutions 6.1 +- 0.2 (1979.7-2016.5) and 5.4 +- 0.4 (1993.0-2016.5) | (281 +- 3, -35 +- 3) deg headline | arXiv HTML (READ) |
| 8 | MacMillan et al. 2019 (IVS WG8), A&A 630, A93 | geodetic VLBI, members' solutions | range 5.1-6.4; recommended 5.8 (global solution, ICRF3 data set 1979-May 2018); non-galactocentric part < 0.8 | assumed towards GC | abstract via a NASA publication page (READ); A&A page refused (403) |
| 9 | Charlot et al. 2020, ICRF3, A&A 644, A159 | S/X VLBI, about 40 yr | 5.83 +- 0.23, "detected at the 25 sigma level"; **5.8 adopted** for ICRF3 (0.0058 mas/yr in the abstract) | fitted (270.2 +- 2.3, -20.2 +- 3.6) deg; ICRF3 assumes the GC direction (266.4, -29.0) | arXiv abs + HTML Sect. 3.2 (READ) |
| 10 | Gaia Collaboration (Klioner et al.) 2021, EDR3, A&A 649, A9 | Gaia EDR3 quasars | 5.05 +- 0.35; (2.32 +- 0.16) e-10 m/s^2 = 7.33 +- 0.51 km/s/Myr | (269.1 +- 5.4, -31.6 +- 4.1) deg | arXiv abs + HTML (READ) |
| 11 | Kouvelis, Heinesen, Shalgar, Korzynski 2025 (arXiv 2508.02810) | Gaia DR3 CRF | no number in the abstract; dipole "in mild tension, at the level of 2-3 sigma, with the constant-in-redshift signature" | - | arXiv abs (PARTLY READ) |
| 12 | Nguyen & Murray 2026, A&A 714, A263 (arXiv 2605.30367) | Gaia EDR3 quasars | 4.94 +0.33/-0.31 (model 1, l <= 3); 5.28 +- 0.43 (model 2, l = 4-10 power marginalised) | model 2 (274.33 +7.7/-7.5, -29.83 +5.3/-4.8) deg | arXiv abs + HTML (READ) |
| 13 | Nguyen & Murray 2026 (same paper) | Quaia catalogue | 5.55 +0.54/-0.53 | (l, b) = (11.71 +7.0/-6.8, -9.01 +7.0/-6.9) deg; (alpha, delta) = (281.39, -22.93) deg | arXiv abs (READ) |
| 14 | Gaia Collaboration (Klioner et al.) 2026, DR4 (arXiv 2612.06165) | Gaia DR4, G* <= 20.5, 1,677,317 quasars, l_max 10 | 5.83 +- 0.14; (2.69 +- 0.06) e-10 m/s^2; a_X (towards GC) 8.46 +- 0.20 km/s/Myr | (268.5 +- 2.3, -32.2 +- 1.6) deg; (l, b) = (358.2 +- 1.7, -3.2 +- 1.9) deg | arXiv abs (READ) + QAC3 (HTML) |
| 15 | Akhmetov, Crosta, Lattanzi et al. 2026 (arXiv 2612.03621, submitted 2026-12-02) | Gaia DR4, 1,590,581 quasars, l_max 20 | individual sources 5.776 +- 0.189 (equatorial) / 5.737 +- 0.180 (Galactic); pixelised NSIDE 64: 5.800 +- 0.108 (equatorial) / 5.595 +- 0.105 (Galactic; 5.594 +- 0.110 in Sect. 4.2); acceleration (2.577 +- 0.051) e-10 m/s^2 | pixelised Galactic (l, b) = (355.414 +- 1.109, -4.470 +- 1.341) deg, "about 6.4 deg" from the GC | arXiv abs + HTML Table 2 (READ) |

Count: 15 entries; 14 with a number (11 is a tension statement without a number on the page read). Entries 2-5 are
known here only from other papers' tables.

## B. What the papers say about the EXPECTED value, and whether the measured value is higher

Strictly as the pages showed them (through the summariser). Short quotes only.

1. **Titov, Lambert & Gontier 2011** (abstract): the dipole agrees "with the predicted estimate to be 4-6 micro
   arcseconds per year" towards (266, -29) deg; "Within the error bars, the magnitude and the direction of the dipole
   component agree with predictions." No circular speed or R0 on the abstract page.
2. **Titov & Krasna 2018** (HTML): with the IAU values V = 220 km/s, R = 8.5 kpc the expected magnitude is 3.8 uas/yr;
   with Reid et al. (2009) R = 8.4 +- 0.6 kpc, V = 254 +- 16 km/s it is 5.1 uas/yr; de Grijs & Bono (2016) give an
   expected range 4.3-5.7 uas/yr. Their 6.1 +- 0.2 global value is above 3.8 but the page did not show them flagging it
   as too high. Their 14 deg RA offset is attributed to astrometrically unstable sources: "The bias can be explained by
   the apparent proper motion of astrometrically unstable radio sources."
3. **Truebenbach & Darling 2017** (abstract): detection "at a lower amplitude than expected or previously measured";
   explanation offered: "The full aberration drift may be partially removed by the no-net-rotation constraint."
4. **MacMillan et al. 2019** (abstract, NASA page): the VLBI estimates 5.1-6.4 are described as close to independent
   estimates of 4.8-5.4 uas/yr from maser proper motions and parallaxes. The IVS WG8 web page says VLBI estimates (5-7)
   "are close to independent estimates derived from parallax measurements" (5-5.5) and that VLBI vector components are
   "not directed toward the galactic center at the 20-30% level".
5. **Charlot et al. 2020, ICRF3** (HTML Sect. 3.2): A_G = V0^2 / (R0 c) with the IAU R0 = 8.5 kpc, V0 = 220 km/s gives
   about 4 uas/yr; the page notes recent R0, V0 deviate from the 1985 IAU values. Maser-based estimates "point to
   somewhat lower values, from 4.8 to 5.4" uas/yr, against their 5.83 +- 0.23. No explanation of the difference was
   shown.
6. **Gaia EDR3 2021** (HTML Sects. 3.1-3.5, 7): expected centripetal term from R0 = 8.178 +- 0.013 (stat) +- 0.022 (syst)
   kpc (GRAVITY 2019), the Sgr A* proper motion -6.411 +- 0.008 mas/yr along the plane (Reid & Brunthaler 2020) and the
   Schoenrich et al. (2010) correction 12.24 +- 2 km/s: **-6.98 +- 0.12 km/s/Myr = 4.80 +- 0.08 uas/yr**. The page states
   no circular speed; lane arithmetic: 4.74047 x 6.411 x 8.178 - 12.24 = 236.3 km/s, and 236.3^2 / 8.178 kpc gives the
   stated 6.98. Expected total (Sect. 3.5), components (X, Y, Z) from (+6.89, -0.20, -0.20) to (+7.17, -0.48, -0.40)
   km/s/Myr. Verdict as printed: "our estimate of the solar system acceleration agrees with the theoretical expectations
   from galactic dynamics" (7.33 +- 0.51 measured).
7. **Bovy 2020/2021** (arXiv 2012.02169, HTML): uses the EDR3 5.05 +- 0.35 (a0 = -7.34 +- 0.51 km/s/Myr) as "a direct
   measurement of the centripetal acceleration at the Sun" with R0 = 8.275 +- 0.034 kpc: **V0 = 244 +- 8 km/s** (239 km/s
   with R0 = 7.95), Omega0 = 29.4 +- 1.0 km/s/kpc, Oort A = 13.8 +- 4.7, B = -15.6 +- 4.7 km/s/kpc, V0' = 2 +- 9
   km/s/kpc, V_sun = 8.0 +- 8.4 km/s. On the expectation: "Suffice it to say that the observed value of a~ is at the high
   end of that implied by previous measurements of V0"; Gaia DR1 Oort constants imply about 4 to 4.3 uas/yr. The
   "discrepancy, if real" sentence ("perturbed away from a circular orbit by non-axisymmetric forces, at the level of
   about 10 km/s") is about local (V_sun about 12) against large-scale (about 25 km/s) solar peculiar velocity, not about
   the acceleration itself. Non-axisymmetric contributions to the acceleration: "too small to be detected" (no number);
   the LMC "only at the few percent level" and nearly perpendicular.
8. **Review "Milky Way dynamics in light of Gaia"** (arXiv 2501.04075, authors not returned by the summariser): the EDR3
   acceleration implies "a circular velocity of about 242 +- 8 km/s", "in good agreement with other methods"; the
   y-component of v_LSR about 235 +- 5 km/s "is a good proxy for the circular velocity"; GRAVITY R0 values differ by
   about 0.15 kpc, well above their quoted errors.
9. **Nguyen & Murray 2026** (HTML): expected about 2.2e-10 m/s^2 (about 230 km/s, Reid et al. 2019, at about 8.2 kpc,
   GRAVITY 2019); expected drift "about 4" uas/yr (Bastian 1995; Kovalevsky 2003). Direction "in good agreement with a
   Galactic centre-dominated acceleration". The page did not compare their amplitude with the expectation in sigma.
10. **Gaia DR4 2026** (HTML, characters 100,000-200,000, re-read here): the DR4 glide is "close to the value assumed by
    the ICRF3" "but significantly higher than expected from the theoretical considerations in Sect. 4 of" Gaia
    Collaboration et al. (2021). **No number for the expectation, no sigma, and no explanation** in that paragraph; the
    only explanation nearby concerns the EDR3 difference ("some unaccounted systematic errors in the astrometry affect
    the estimates of the glide and/or its uncertainties"). Direction departs from Galactic-potential models "in the
    general direction of the LMC and SMC systems".
11. **Akhmetov et al. 2026** (DR4, HTML): amplitude "consistent with previous determinations"; the 6.4 deg offset from
    the GC is attributed to the non-axisymmetric Galactic potential, citing EDR3's estimate that the LMC's direct pull
    exceeds the bar, spiral and off-plane terms. No comparison of the amplitude with a dynamical expectation was shown.
12. **Gaia DR4 astrometric solution** (arXiv 2612.03167): a search-engine excerpt (not reached through the page) says
    that subtracting "the expected effect of the Galactic acceleration (5 uas/yr towards the Galactic centre)" lowers
    an RMS residual from 3.5 to 2.8 uas at 5 deg smoothing (NOT READ ON THE PAGE).

Lane arithmetic on these provisional numbers (no model graded): DR4 a_X = 8.46 +- 0.20 against EDR3's expected 6.98 +-
0.12 km/s/Myr is **+21.2 %, 6.3 sigma** (errors of the two pages only, no floor); against the EDR3 expected X range
6.89-7.17 it is +18.0 % to +22.8 %. ICRF3's 5.83 +- 0.23 against 4.80 +- 0.08 is +21.5 %, 4.2 sigma. Akhmetov's
pixelised Galactic 5.595 +- 0.105 against 4.80 +- 0.08 is +16.6 %, 6.0 sigma. Titov & Krasna's 5.2 +- 0.2 is +8.3 %, 1.9
sigma. Read as a circular speed, DR4 a_X gives 259.2 / 260.1 / 261.6 km/s at R0 = 8.122 / 8.178 / 8.275 kpc.

## C. Inputs for the expectation, beside the record's from-memory values (QAC1 RED_TEAM.md)

| Input | Record (from memory) | Page value | Status |
|---|---|---|---|
| Eilers et al. 2019 v_c(R_sun) | 229.0 km/s | 229.0 +- 0.2 km/s (formal) | CONFIRMED ON A PAGE |
| Eilers et al. 2019 systematic | 2 % | abstract: "systematic uncertainties at the ~2-5% level"; text: "At the location of the Sun we estimate a systematic uncertainty of <~3%" (budget: scale length ~2 %, profile form 2-3 %, cross term ~1 %, wedges ~2.02 km/s, R0 <~1 %, Sgr A* <~1 %) | DIFFERS (record 2 %; page 2-5 % abstract, <~3 % at the Sun) |
| Eilers R0 | 8.122 kpc | 8.122 +- 0.031 kpc (GRAVITY 2018), on the Eilers page | CONFIRMED ON A PAGE |
| GRAVITY R0 = 8.122 | 8.122 kpc | 8122 +- 31 pc (statistical only), via the Eilers page and a search excerpt of GRAVITY 2019; the GRAVITY 2018 abstract page (A&A 615, L15) gives no R0 | CONFIRMED ON A PAGE (secondary) |
| GRAVITY R0 = 8.178 | 8.178 kpc | 8178 +- 13 (stat) +- 22 (sys) pc, A&A 625, L10 (2019) | CONFIRMED ON A PAGE |
| GRAVITY later R0 | (8.275 used in MWD1) | 8.275 +- 0.034 kpc (GRAVITY 2021, as quoted by Bovy); 8277 +- 9 pc stat, syst about 30 pc (arXiv 2112.07478 HTML); arXiv 2101.12098 abstract gives no number | CONFIRMED ON A PAGE (8.275 via Bovy) |
| Sgr A* proper motion | (implicit in 234.8 / 236.3) | -6.411 +- 0.008 mas/yr along the plane; -0.219 +- 0.007 mas/yr towards the NGP; Sgr A* residual -0.58 +- 2.23 km/s (rotation), -0.85 +- 0.75 km/s (NGP) (Reid & Brunthaler 2020) | CONFIRMED ON A PAGE |
| Angular speed of the Sun | (implicit) | (Theta0 + V_sun)/R0 = 30.32 +- 0.27 km/s/kpc (Reid et al. 2019 masers; also quoted in Reid & Brunthaler 2020). Lane arithmetic from -6.411 mas/yr: 30.39 km/s/kpc | CONFIRMED ON A PAGE |
| Sun's peculiar motion | (12.24 implicit) | U = 11.1 +- 0.74, V = 12.24 +- 0.47, W = 7.25 +- 0.37 km/s, plus systematics (1, 2, 0.5) km/s (Schoenrich, Binney & Dehnen 2010 abstract as summarised; any asymmetric errors were not shown) | CONFIRMED ON A PAGE (V = 12.24) |
| "GRAVITY R0 + Sgr A*" V_c at 8.122 | 234.8 +- 2.5 km/s | not printed on any page; lane arithmetic from the page inputs: 4.74047 x 6.411 x 8.122 - 12.24 = 234.6 km/s | DIFFERS (234.8 against 234.6; 0.2 km/s) |
| Same at 8.178 | 236.3 +- 2.5 km/s | not printed; lane arithmetic 236.3 km/s, which reproduces EDR3's stated 6.98 km/s/Myr | CONFIRMED ON A PAGE (by the EDR3 expected acceleration, not as a speed) |
| Error +- 2.5 on those V_c | +- 2.5 | not printed; lane propagation of the page errors (V_sun 2 syst, 0.47 stat, R0) gives 2.2-2.3 km/s | NOT FOUND (as a printed number) |
| Reid et al. 2019 masers | - | R0 = 8.15 +- 0.15 kpc; Theta0 = 236 +- 7 km/s; Theta0 + V_sun = 247 +- 4 km/s | READ ON THE PAGE (not in the record) |
| Recent V_c(R0) | - | Poder et al. 2023 (A&A 676, A134): 233 +- 7; Fedorov et al. 2025 (MNRAS 2026): 229.63 +- 0.30; Feng et al. 2025 (Cepheids): 236.8 +- 0.8; Zavada & Piska 2026 (Galaxies 14, 101): 234 +- 4 km/s; R0 not stated in any of these abstracts | READ ON THE PAGE (abstracts) |
| V_c from the measured acceleration | - | Bovy: 244 +- 8 km/s (EDR3, R0 8.275); review 2501.04075: about 242 +- 8 km/s | READ ON THE PAGE |

## D. Uses of the measured acceleration as a constraint; papers since the DR4 release

- **Bovy (arXiv 2012.02169)**: combines the EDR3 absolute acceleration with pulsar relative accelerations to measure
  V0, Omega0, Oort A and B, V0' and V_sun (numbers in B.7) using only "the general theory of relativity"; says the
  observed acceleration is at the high end of earlier V0 measurements. It is the only paper found that turns the
  measured acceleration into a Galactic-parameter constraint.
- **Review arXiv 2501.04075**: calls the quasar measurement potentially "the most accurate and most direct method for
  constraining the Galactic force field, albeit at only one location".
- **Dark matter near the Sun, modified gravity**: no paper found that uses the measured glide as a constraint on local
  dark matter or on any modified-gravity law (two searches; NOT FOUND).
- **Since the DR4 release (2026-12-02)**: Gaia Collaboration (Klioner et al.) arXiv 2612.06165 ("significantly higher
  than expected", B.10) and Akhmetov et al. arXiv 2612.03621 (amplitude "consistent with previous determinations";
  offset from the GC attributed to non-axisymmetry, B.11). No other post-release paper discussing the DR4 value against
  Galactic models was found.

## E. Size of the non-axisymmetric and external terms

Source: Gaia EDR3 paper, Sects. 3.2-3.5 (HTML, READ), unless stated. Percentages are lane arithmetic against EDR3's
expected 6.98 km/s/Myr; m/s^2 by lane conversion.

| Term | Page value (km/s/Myr) | m/s^2 | % of 6.98 | Direction on the page | Record (RED_TEAM, from memory) | Status of record value |
|---|---|---|---|---|---|---|
| Galactic bar | about 0.04 (most models); 0.09 (Perez-Villegas et al. 2017), via Hunt et al. 2019 | 1.3e-12 / 2.9e-12 | 0.6 % / 1.3 % | -phi (azimuthal) | 1-2 % of the radial force | DIFFERS (page: 0.6-1.3 %, and azimuthal, not radial) |
| Spiral arms | 0.10, syst about +- 0.05 (Eilers et al. 2020) | 3.2e-12 | 1.4 % | opposite to the bar (azimuthal) | 1-3 % | magnitude inside the record's range; page gives it as azimuthal |
| Vertical (disc) | 0.15 +- 0.03 (McMillan 2017); 0.13 +- 0.02 (McMillan 2011); about 0.02 if pointed at the GC | 4.8e-12 | 2.1 % | Z | not listed | - |
| LMC | 0.18 to 0.45 for (1-2.5) e11 Msun at 49.5 kpc | 5.7e-12 to 1.4e-11 | 2.6-6.4 % (total, not projected) | towards the LMC | about 8e-12 total, about 1e-12 on the GC direction | total CONFIRMED ON A PAGE (inside the range); projection NOT FOUND |
| SMC | 0.005 to 0.037 | up to 1.2e-12 | up to 0.5 % | - | not listed | - |
| M31 | 0.005 to 0.016 | up to 5.1e-13 | 0.07-0.23 % | - | < 0.1 % (with large-scale flow) | DIFFERS (page upper end 0.23 %) |
| Sagittarius dwarf | <~ 0.003 | - | <~ 0.04 % | - | - | - |
| Virgo cluster | 0.002 to 0.010; larger-scale structure qualitative only | up to 3.2e-13 | up to 0.14 % | - | < 0.1 % | within / near |
| alpha Cen AB; GMCs | about 0.004; GMCs "comparable or smaller" | - | about 0.06 % | - | - | - |
| **All together (EDR3 Sect. 3.5)** | expected vector from (+6.89, -0.20, -0.20) to (+7.17, -0.48, -0.40) | - | X component -1.3 % to +2.7 % about 6.98 | - | "a few percent, at most about 5 %" | consistent in size with the page's X range |

Other pages: Bovy says plausible non-axisymmetric contributions are "too small to be detected" and the LMC is "only at
the few percent level", nearly perpendicular; Eilers et al. 2020 abstract gives a spiral surface-density amplitude about
5.5 Msun/pc^2 at the Sun (about +-10 % arm/inter-arm contrast), pitch about 12 deg, no acceleration; the 2501.04075 review
gives no number. Search excerpts (pages not reached) mention spiral radial forces of 0.5-1 % and of about 10 % of the
axisymmetric force in different models; those were NOT READ ON A PAGE. The MacMillan WG8 bound on the
non-galactocentric VLBI component is 0.8 uas/yr (about 3.7e-11 m/s^2, 14 % of 5.8).

## What is already known and what would be new

Already in print (as the pages show):
- The DR4 Gaia paper itself says the DR4 glide is "significantly higher than expected from the theoretical
  considerations" of the EDR3 paper. It gives no expected number, no sigma, and no explanation for that excess.
- The expected number it points to is on the EDR3 page: 4.80 +- 0.08 uas/yr = 6.98 +- 0.12 km/s/Myr (R0 8.178, Sgr A*
  proper motion, V_sun 12.24), i.e. a circular speed of about 236 km/s by lane arithmetic.
- VLBI values above the dynamical expectation were already visible: ICRF3 adopted 5.8 (measured 5.83 +- 0.23) and notes
  that maser-based estimates "point to somewhat lower values, from 4.8 to 5.4"; MacMillan et al. 2019 call 5.1-6.4
  "close to" 4.8-5.4. Bovy wrote that EDR3's 5.05 was "at the high end" of what earlier V0 measurements implied and turned
  it into V0 = 244 +- 8 km/s.
- Non-axisymmetric and external terms were budgeted in the EDR3 paper (above table): together they move the radial
  component by about -1 % to +3 %, the LMC being the largest (up to about 6 % of the total in magnitude, mostly off the
  GC direction).

Not found in print (what would be new, if a person confirms it in the sources):
- A quantified statement of the DR4 excess over the dynamical expectation: about +21 % and about 6 sigma against EDR3's
  own expected value with page errors only (lane arithmetic), +18 % to +23 % against the full EDR3 expected range.
- A direct comparison of the DR4 glide with rotation-curve V_c(R0) values (229-237 km/s on the pages read), i.e. the
  glide read as a circular speed (about 259-262 km/s) against those curves.
- Any explanation of the excess: none was found in the DR4 paper or elsewhere. Explanations in print relate to other
  differences (EDR3 vs DR4: astrometric systematics; VLBI direction offsets: unstable sources; VLBA low amplitude:
  the no-net-rotation constraint; DR4 direction offset: LMC / non-axisymmetry).
- Any use of the glide as a constraint on local dark matter or modified gravity.

## Per-entry status and URLs

| Entry | Status | URL |
|---|---|---|
| Titov, Lambert & Gontier 2011 | READ ON THE PAGE (abstract) | https://arxiv.org/abs/1009.3698 |
| Titov & Lambert 2013 | PARTLY READ (abstract has no amplitude) | https://arxiv.org/abs/1310.2723 |
| Titov & Krasna 2018 | READ ON THE PAGE (HTML) | https://arxiv.org/html/1802.05347 |
| Xu et al. 2012; MacMillan 2014; Titov & Lambert 2016 | PARTLY READ (secondary tables only) | via the TK18 and EDR3 pages |
| Truebenbach & Darling 2017 | READ ON THE PAGE (abstract) | https://arxiv.org/abs/1710.02099 |
| MacMillan et al. 2019 (WG8) | READ ON THE PAGE (abstract on a NASA publication listing) | https://airbornescience.nasa.gov/sunsat/node/75648 ; https://ivscc.gsfc.nasa.gov/about/wg/wg8/index.html |
| Charlot et al. 2020 (ICRF3) | READ ON THE PAGE (abstract + HTML Sect. 3.2) | https://arxiv.org/abs/2010.13625 ; https://arxiv.org/html/2010.13625 |
| Gaia EDR3 2021 | READ ON THE PAGE (abstract + HTML chars 0-200,000) | https://arxiv.org/abs/2012.02036 ; https://arxiv.org/html/2012.02036 |
| Bovy 2020/2021 | READ ON THE PAGE (abstract + HTML) | https://arxiv.org/abs/2012.02169 ; https://arxiv.org/html/2012.02169 |
| Review 2501.04075 | PARTLY READ (first 100,000 of 414,701 characters) | https://arxiv.org/html/2501.04075v1 |
| Kouvelis et al. 2025 | PARTLY READ (abstract) | https://arxiv.org/abs/2508.02810 |
| Nguyen & Murray 2026 | READ ON THE PAGE (abstract + HTML first 100,000 chars) | https://arxiv.org/abs/2605.30367 ; https://arxiv.org/html/2605.30367 |
| Gaia DR4 (Klioner et al.) 2026 | READ ON THE PAGE (abstract + HTML chars 100,000-200,000; rest in QAC3) | https://arxiv.org/abs/2612.06165 ; https://arxiv.org/html/2612.06165v1 |
| Akhmetov et al. 2026 | READ ON THE PAGE (abstract + HTML first 100,000 chars) | https://arxiv.org/abs/2612.03621 ; https://arxiv.org/html/2612.03621 |
| Gaia DR4 astrometric solution | NOT FOUND on the page (search excerpt only) | https://arxiv.org/html/2612.03167 |
| GRAVITY 2019 (R0 8.178) | READ ON THE PAGE (abstract) | https://arxiv.org/abs/1904.05721 |
| GRAVITY 2018 (R0 8.122) | PARTLY READ (abstract has no R0; value via Eilers page and a search excerpt) | https://arxiv.org/abs/1807.09409 |
| GRAVITY 2021/2022 (R0 8.275 / 8.277) | PARTLY READ | https://arxiv.org/abs/2101.12098 ; https://arxiv.org/html/2112.07478 |
| Reid & Brunthaler 2020 | READ ON THE PAGE (abstract + HTML) | https://arxiv.org/abs/2001.04386 ; https://arxiv.org/html/2001.04386 |
| Reid et al. 2019 | READ ON THE PAGE (abstract) | https://arxiv.org/abs/1910.03357 |
| Eilers et al. 2019 | READ ON THE PAGE (abstract + HTML) | https://arxiv.org/abs/1810.09466 ; https://arxiv.org/html/1810.09466 |
| Schoenrich et al. 2010 | READ ON THE PAGE (abstract) | https://arxiv.org/abs/0912.3693 |
| Poder et al. 2023; Fedorov et al. 2025; Feng et al. 2025; Zavada & Piska 2026 | READ ON THE PAGE (abstracts) | https://arxiv.org/abs/2309.02895 ; https://arxiv.org/abs/2511.22295v1 ; https://arxiv.org/abs/2512.21780v1 ; https://arxiv.org/abs/2611.21042 |
| Eilers et al. 2020 (spirals) | READ ON THE PAGE (abstract) | https://arxiv.org/abs/2003.01132v2 |

## What was not found / not read

- A&A full-text and abstract pages (aanda.org) refused the summariser (HTTP 403): Titov 2011, Titov & Krasna 2018
  (journal page), MacMillan 2019. ADS returned an empty page.
- Xu, Wang & Zhao 2012 and MacMillan 2014, Titov & Lambert 2016: own pages not found; values only as others quote them,
  and two secondary sources disagree on Xu's error (0.32 vs 0.4) and on Titov & Lambert 2013's amplitude (6.4 vs 6.3).
- MacMillan et al. 2019 body (whether it compares 5.8 with a dynamical expectation in sigma): not read.
- Gaia EDR3 HTML beyond character 200,000; Charlot 2020 HTML beyond 100,000; review 2501.04075 beyond 100,000;
  DR4 astrometric-solution paper Sect. 7.5 (not reachable, as in QAC3).
- Kouvelis et al. 2025 dipole numbers (HTML not read).
- Any paper using the glide against local dark matter or a modified-gravity law: none found.
- Any explanation in print of the DR4 excess over the dynamical expectation: none found.
- The "0.5-1 %" and "about 10 %" spiral radial-force fractions: search excerpts only; the abstract pages tried
  (arXiv 1803.06995, 1201.0370) did not carry them, so their source paper is not identified.
- No page contained text addressed to an AI reader (the summariser reported none where asked).
- JPL progress report 42-246B on Galactic aberration drift is a PDF and was not opened.

Nothing here confirms, supports, rules out or closes anything. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. Adopts nothing.
