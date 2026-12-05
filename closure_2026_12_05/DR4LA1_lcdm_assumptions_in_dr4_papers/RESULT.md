# DR4LA1 RESULT: LCDM and dynamical assumptions inside published Gaia DR4 numbers

**PROVISIONAL.** Every page was read through a web page summariser, HTML or abstract pages only, on 2026-12-05.
Every number is provisional until a person reads it in the source. This lane grades nothing, changes no row or
gate word of the record, adopts nothing, and does not say the data favour any model. Details per paper: TABLE.md.
Classes: L (LCDM-specific), N (Newtonian / GR dynamics with a mass or kinematic model), A (calibration), R (raw).

## 0. Counts

- PAPERS.md: 107 arXiv ids in the record's eight scans. Part A (posted since the release): 50, class 1 = 13,
  class 2 = 20, class 3 = 17. Part B (pre-DR4 prior art): 57, not read except one abstract (D1).
- Read in this lane: class 1 with DR4 data, 8 of 8 in HTML (each in parts; see TABLE.md headers for the character
  ranges actually reached); class 1 without stated DR4 data, 5 of 5 ABSTRACT ONLY; class 2, 7 opened (2612.05719,
  2612.03650, 2612.03167, 2612.02792, 2612.03434 in HTML part; 2612.06011 abstract; 2612.04623 not re-opened, from the
  record's scan only), the other 13 class 2 and all 17 class 3 NOT READ (titles from the scans). Two DR4 Zenodo
  wide-binary record pages read (D1).
- New since the last scan (one arXiv listing search per topic): 2612.03559 (Cepheid sample processing, class 2) and
  2612.04329 (slowly pulsating B stars, class 3); neither opened. No new DR4 rotation-curve, vertical-force,
  escape-speed, halo-mass or wide-binary arXiv paper.
- Items recorded: L = 3, N = 16 (of which 4 are "interpretation only" and do not sit inside a number).
- Tabulation was done by hand; there is **no script and therefore no planted-error twin**.

## 1. Matrix: topic against class (DR4 papers; a paper can sit under two topics)

| topic | papers | DR4 numbers that are R or A only | DR4 numbers that are N | DR4 numbers that are L |
|---|---|---|---|---|
| Rotation curve, V_c at the Sun | 3 (2612.03531, 2612.06229, 2612.04025 for external discs) | RR Lyrae v_phi gradient about +62 +- 12 km/s/dex and mean rotation about 180 km/s at 7-9 kpc (A: solar parameters, PW distances); vertex-deviation maps (A) | Omega_p < 26 km/s/kpc (flat curve, V_c = 239 km/s); LMC / M31 / M33 rotation amplitudes 76, 221, 108 km/s (kinematic disc model; M31/M33 shape fixed) | none |
| Vertical force, local DM density | 0 | no DR4 paper | - | - |
| Escape speed, halo mass | 0 | no DR4 paper | - | - |
| Outer halo, streams, LMC | 3 (2612.03531, 2612.06135, 2612.04025) | RR Lyrae density slopes -2.93 +- 0.05, -4.4 +- 0.3, -10.2 +- 0.4 (A: distances; no selection function stated); Beas distance 17.2 +- 0.3 kpc, length, M* (A); LMC systemic proper motion (A) | Beas pericentre 13.7 kpc, apocentre 20.5 kpc, progenitor mass 1.4e7 Msun (McMillan17 potential, LMC as truncated NFW 1.5e11 Msun, particle spray) | none recorded; Beas LMC halo becomes L only if its scale radius comes from a concentration-mass rule (NOT READ) |
| Quasar glide | 2 (2612.06165, 2612.03621) | glide 5.83 +- 0.14 uas/yr, 2.69 +- 0.06 e-10 m/s^2, a_X 8.46 +- 0.20 km/s/Myr; Akhmetov 5.595 +- 0.105 uas/yr, 2.577 +- 0.051 e-10 m/s^2 (R + A) | none inside the glide; the "higher than expected" and "LMC / non-axisymmetry" statements are N interpretation only | GW energy-density limits in both papers (h70 units) |
| Wide binaries | arXiv 4 touching inputs (2612.05719, 2612.03650, 2612.03619, 2612.02792) + 2 Zenodo records | wide-binary parallax test after bias correction (A); GBMS multiplicity catalogue (A, Galaxy-model distance prior via Bailer-Jones 2021) | resolved-pair physical/optical cut (Kepler bound, M1+M2 > 100 Msun rejected); NSS and resolved-pair dynamical masses (Keplerian); nearest-star total masses (Keplerian); Zenodo Delta logL scores (Newtonian forward simulations, a Galaxy-set T_max); Zenodo D statistic (projected Galactic acceleration direction) | Zenodo chain score: H0 inside the alternative hypothesis (67.4 and 73.04 both given) |
| Globular clusters | 1 DR4 (2612.03738) + 1 abstract (2612.05975, DR4 not stated) | GC memberships, mean RVs, variable census (A only) | omega Cen IMBH mass (Kepler around a point mass; abstract; DR4 use not stated) | none |
| Other (astrometry, catalogue, zero point) | 2612.03167, 2612.02792, 2612.06011, 2612.03434 | parallax bias about -60 uas, error-inflation factors, Cepheid zero-point term (A); a Galaxy-model prior only for sources without a usable parallax (A) | none | none |

## 2. "LCDM inside the number"

The DR4 numbers read here carry very little LCDM machinery. The only L items found:

- **2612.06165, GW limits h70^2 Omega_gw <= 0.0028 / 0.0073 (Sect. 6.3):** H0 normalisation inside the energy
  density unit. Remove by quoting the H0-free amplitude (the paper's VSH power) or by rescaling h70. The glide is
  unaffected.
- **2612.03621, Omega_gw in 10^-3 h70^-2 (Table 3):** same unit convention; the strain h_c, also quoted, is H0-free.
- **Zenodo 24791930, chain score +14.16 (a0 = cH0/6):** H0 sits inside one alternative hypothesis's prediction,
  not inside the data reduction; both H0 values were run and reported.

Conditional, would become L if the cited source shows it (NOT READ here):
- **2612.06135 Beas orbit and progenitor mass:** LMC as a truncated NFW (1.5e11 Msun, scale radius 10.8 kpc, from
  Vasiliev, Belokurov & Erkal 2021). If that scale radius was set by a concentration-mass relation, the peri/apocentre
  carry an L item. Remove: refit with the LMC mass and profile free, or without the LMC (not reported).
- **2612.03531 GSE energy-angular momentum clump and 2612.06135 orbit:** McMillan 2017 potential, whose halo is
  NFW in form with parameters fitted to data in that paper (LCDM-shaped form, parameters free). Kept as N.
- **2612.04488 (GD-1, abstract only, DR4 use not stated):** a parent dwarf's dark-matter halo; its mass and profile
  source is NOT READ.

No DR4 paper read here uses a concentration-mass relation, abundance-matching halo-mass prior, LCDM mock catalogue
for calibration, or a cosmology inside a distance or a selection function. The Galaxy-model mocks met (Gaia
Object Generator in 2612.04025 and 2612.02792; the Bailer-Jones 2021 prior in 2612.03434; Michalik 2015 prior in
2612.03167) are Galaxy models of stars, recorded as A.

## 3. "Stated as a test of dark matter, LCDM or modified gravity"

No arXiv DR4 paper read here frames its conclusion as evidence for or against dark matter, a halo property or
modified gravity. Items with such framing, both directions, each with what it rests on:

- Towards a non-Newtonian reading: **Zenodo 24791930** (not peer reviewed) reports four pre-registered
  modified-dynamics readings above Newton on DR4 wide binaries (Delta logL +11.1 to +18.2). Rests on: Newtonian
  forward simulations as the reference (N14), a T_max ceiling set "from the Galaxy" (N15), non-single stars not
  removed, and mass, eccentricity, triple and distance treatments not stated on the record page (NOT READ).
- Towards a standard reading: **2612.01848** (abstract; DR3 samples, no DR4 data) argues that triples left after
  cleaning (about 18 % and 10 % in two published samples) mimic a low-acceleration boost while matching Newton at
  high acceleration. Rests on: simulated triple populations and detectability models; the gravity law of the
  simulated triples is NOT READ on the abstract page.
- Inside a dark-matter picture, against one dark-matter inference: **2612.04488** (abstract; DR4 not stated) says
  GD-1 spur and gaps could come from a cluster-parent-dwarf history rather than compact dark subhaloes. Rests on: a
  static Milky-Way-like potential plus a parent dwarf dark-matter halo (source NOT READ).
- Near-test statements, not framed as tests: **2612.06165** calls the DR4 glide "significantly higher than expected"
  from the EDR3 paper's theoretical considerations, with no number, no sigma and no explanation (N1, interpretation
  only); **2612.03621** says the glide's offset from the Galactic centre "may reflect" a non-axisymmetric potential,
  with the LMC named via EDR3 (N2). The expectation they point to is a circular-orbit centripetal value (R0, Sgr A*
  proper motion, V_sun), i.e. N.
- **Zenodo 24797495** (orientation test of modified inertia) disclosed D = -0.033 [-0.190, +0.165] on 1,223 pairs and
  made no decision (below its registered minimum).

## 4. DR4 numbers the record uses that carry an N or L item it should know about

1. **The DR4 glide (2612.06165; record QAC1, QAC3-5, GLN1).** The measured value is R + A: no potential, halo or
   cosmology inside it. The N enters only on the expectation side: the paper's "higher than expected" points to the
   EDR3 circular-orbit value, and the record's own comparison values (Eilers 2019 v_c 229.0 from the Jeans equation in
   an axisymmetric potential; GRAVITY R0 + Sgr A* + V_sun) are N or A. Akhmetov's 2.577 e-10 m/s^2 is likewise R + A,
   lower by about 4 % with a different l_max and pixelisation.
2. **The DR4 multiple-star tables used as vetoes and mass inputs (TWV1, RPC1, BMS1, WMC1).** The resolved-pair
   physical/optical split uses a Newtonian Kepler bound (rejects pairs implying M1+M2 > 100 Msun; App. C.1 of
   2612.05719), and the NSS / resolved-pair masses (2612.03650, nss_masses) are Keplerian. These are N; they act at
   au-scale separations (high internal acceleration), and the 100 Msun cap is loose. The GBMS multiplicity flags rest
   on a Galaxy-model distance prior (A).
3. **The Clementini RR Lyrae / Cepheid products (2612.03531; OCR1).** Distances and the halo density slopes are A
   (PW relations, parallax-bias recipe, LMC distance for Miras); no selection function or completeness correction is
   stated for the slopes; the McMillan 2017 potential (N, NFW-form halo) enters only the orbital integrals used to
   pick out GSE. Galactocentric velocities use R0 = 8.122 kpc and v_sun = (12.9, 245.6, 7.78) km/s.

## 5. Second pass

Ten of the 19 L and N items, drawn with `random.Random(20261205).sample` over TABLE.md order: N1, N2, N5, N6, N8, N9,
N12, N15, L3, N16. Re-opened on the page: **10 matched, 0 differed, 0 not found again.** One note: N5's shape radii
appear in degrees on the page (0.5 deg for M31, 0.1 deg for M33) and in kpc in the first read; at the fixed
distances they are the same (6.85 and 1.47 kpc); TABLE.md now says so. A separate check outside the draw: the
"10 au/yr^2" acceleration cap of 2612.05719 was seen once and not found on the second read, so TABLE.md keeps it as
NOT FOUND.

## 6. Could not read, and what a person should check on the page

- 2612.04025 Sect. 7 (whether binned rotation curves are released) and the source of the fixed M31/M33 shape.
- 2612.06135: how Vasiliev, Belokurov & Erkal 2021 set the LMC scale radius (decides N7 between N and L).
- 2612.03531: characters 280k-317k (legacy tables), whether the McMillan potential enters the eccentricities of
  Figs. 19-21, and any selection function for the density slopes.
- 2612.06165: Appendix B.4.2 onward and Appendix C; any full VSH coefficient table.
- 2612.03167 Sect. 7.5 (the 5 uas/yr expected Galactic acceleration used for validation maps): not reachable in HTML
  here; known only from the record's QAC5 PDF read.
- 2612.05719: the physical acceleration cap value; how many pairs the 100 Msun cut removes.
- 2612.03619 Table 6: whether the "astrophysical radial accelerations" are corrected for a Galactic model.
- 2612.03434: the multiplicity flag criteria (Sect. 6) and the exact Bailer-Jones prior.
- 2612.04623 (Keplerian NSS processing) not re-opened; 13 class 2 and 17 class 3 papers NOT READ beyond the scans'
  titles; the five class 1 papers without stated DR4 data read at ABSTRACT ONLY level.
- Zenodo 24791930: masses, eccentricities, triples, chance alignments and distances are in its archive (not opened).
- All Part B pre-DR4 papers except one abstract.

This lane grades nothing and adopts nothing.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
