# MPD4 frozen criteria: do OTHER published measurements of the vertical force near the Sun (below about 1.2 kpc) confirm or contradict MPD2's exclusion of ODF1's flattened cold shape, which rests on one team (Widmark et al. 2021)?

2027-01-01. Committed alone, before any program of this lane is written and before any model number of this lane is
computed. **INFORMATION ONLY.** Every measurement below is public and seen; this lane moves no gate word. G16 is graded
only on blind data under G16-P. kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical
(a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), every number printed on each, never pooled. Cold dark energy,
never a particle.

## 0. Why this lane, and what was seen before this page (declared)

MPD2 (frozen bddf3f30ad, result in its folder) found that Widmark et al. 2021's Phi(400 pc) excludes ODF1's flattened
cold shape on all 25 star-and-gas counts, both footings. That is one team and one method (phase spiral). This lane asks
whether other teams and methods, measuring the total vertical force K_z(z), the total surface density Sigma(<z), or the
potential, at the Sun, at |z| <= 1.2 kpc, agree.

Seen before this page:
- MPD1's printed numbers: ODF1's cold column at the Sun, Sigma_cold(<200 pc) 16.9 to 29.6 and Sigma_cold(<1.1 kpc) 37.0
  to 50.0 Msun/pc^2 (rows, footings, grid f = 2), and its Phi400 and midplane numbers; MPD2's Phi400 on every count
  (cold share of Phi400 falls by only 3 to 15 % on McKee's count). From these, the rough size of ODF1's K_z at 1.1 kpc
  can be guessed (baryons plus 37 to 50) before any solve of this lane. So this lane's outcome is partly predictable, and
  it is declared here. No K_z(z) or Sigma(<z) of any rescaled count has been computed.
- The measurements below, read from the papers' own text (arXiv versions, fetched 2027-01-01) while choosing them. The
  choice was made by the rules of section 2, not by any model number of this lane.

## 1. The quantities (model side)

On the solved field g = (g_R, g_z) in (km/s)^2/kpc at R0 = 8.122 kpc (ODF1's Sun; each paper's own R0 differs, 8.0 to
8.5 kpc, but each measures at the Sun, so the model is read at its Sun):
- **KZ(Z)** = |g_z(R0, Z)| / (2 pi G), in Msun/pc^2 ("K_z form"; what most papers call Sigma under a flat rotation curve).
- **ST(Z)** = the true column, integral of rho from -Z to Z, from Gauss's law on the field:
  ST(Z) = [ -2 g_z(R0, Z) - integral_{-Z}^{Z} (1/R) d(R g_R)/dR dz ] / (4 pi G), derivative by central differences
  (dR = 0.05 kpc), the integral on 401 points. (For a modified-gravity field this is the dynamical density -div g / 4 pi G,
  which is what kinematics measure.)
- **P(Z)** = Phi(R0, Z) - Phi(R0, 0) = integral_0^Z -g_z dz (MPD2's phi400 for Z = 0.4 kpc).
Rule for a measurement whose definition is a column density that involves a rotation-curve term or a flat-curve
assumption (marked "Sigma rule" below): the model is scored with both KZ and ST and the one with the smaller n (more
generous to the model) is used. Measurements defined explicitly as K_z / 2 pi G use KZ only.

## 2. Scored measurements (quoted, with places) and teams

Choosing rules: total force, column or potential at the Sun (not a dark density under an assumed halo, not a global fitted
model mass), |Z| <= 1.2 kpc, an error printed in the text. Papers sharing data and group are one team.

| id | team | paper (arXiv) | quantity | Z (kpc) | value (Msun/pc^2 or km^2/s^2) | sigma (model above / below) | place |
|---|---|---|---|---|---|---|---|
| W-A | TW Widmark phase spiral | Widmark+2021 (2105.14030) | P | 0.4 | 301.8 | 6.0 / 6.0 | sec. 6, eqs. 29-30 |
| W-B | TW | same | P | 0.4 | 312.9 | 11.2 / 11.2 | eq. 31 |
| KG | T1 Kuijken & Gilmore | KG 1991, ApJ 367, L9 (not on arXiv; ADS scan) | KZ (their abs K_z(1.1)/2 pi G) | 1.1 | 71 | 6 / 6 | abstract; eqs. 3, 4 |
| HF8 | T2 Holmberg & Flynn | HF 2004 (astro-ph/0405155) | Sigma rule ("Kz" within 0.8 kpc, disc + halo) | 0.8 | 65 | 6 / 6 | sec. 4 last paragraph; sec. 5 |
| HF11 | T2 | same | Sigma rule | 1.1 | 74 | 6 / 6 | abstract; sec. 4 |
| ZH | T3 SEGUE (Rix group) | Zhang+2013 (1209.0256) | KZ (Sigma_tot,abs z<1.0 from K_z, flat curve) | 1.0 | 67 | 6 / 6 | abstract; sec. 4.3 |
| BR | T3 | Bovy & Rix 2013 (1309.0809) | Sigma rule (Sigma_1.1(R0), flat curve assumed) | 1.1 | 68 | 4 / 4 | abstract; sec. 5.2 |
| BI35 | T4 Besancon | Bienayme+2014 (1406.6896) | KZ | 0.35 | 44.2 | 2.3 / 2.9 | sec. 4.1 |
| BI10 | T4 | same | KZ | 1.0 | 68.5 | 1.0 / 1.0 | abstract; sec. 4.1 |
| XI | T5 LAMOST (Liu and Mao group) | Xia+2016 (1510.06810) | KZ (eq. 19, -K_z/2 pi G) | 1.0 | 78.7 | 3.9 / 4.7 | abstract; sec. 4 |
| GU | T5 | Guo+2020 (2005.12018) | KZ (eq. 3) | 1.0 | 74.7 | 1.4 / 1.4 | sec. 4.1; conclusions |
| HO | T6 Orbital Torus Imaging | Horta+2024 (2312.07664) | Sigma rule (eq. 19, with a curve term) | 1.1 | 72 | 6 / 9 | abstract; sec. 5.3 |

"sigma (model above / below)": the side facing the model is used (the first when the model is above the value). Where a
paper prints an asymmetric error the upper side is the one facing a model above.

Left out, information only (printed beside, never scored), with the reason:
- Widmark & Naik 2024 (2401.04571): P(0.4) 277 to 297 by magnitude bin, no error printed (and Widmark lead author).
- Guo+2024 (2310.10225) phase-spiral P(z): points only in a figure; Guo+2020's P(0.4) can only be derived from printed
  parameters (about 349). Derived numbers are not quoted measurements.
- Bienayme+2024 (2406.08158): KZ 45.4 (0.5 kpc), 63.6 (1.1 kpc), no error on K_z (its 5 % is on the baryon split).
  Printed as information with n computed at a nominal 5 %, not scored.
- Nitschai+2021 (2106.05286): a global fitted model's mass within 1.1 kpc (55.5, or 64.1 flared); model-shaped.
- Hagen & Helmi 2018 (1802.09291): values printed only at 1.5 kpc (outside 1.2 kpc).
- Binney & Vasiliev 2023: a model, no error. Salomon+2020, Cheng+2024: figures only. Sivertsson+2022: mocks only.
- Korchagin+2003 (42 +- 6 at 0.35 kpc): quoted by others, not read here.
- Every local dark density under an assumed halo or baryon model: not like for like with a flattened cold shape.
- MPD3 (our own DR4 Jeans): not a published other team.

## 3. The star-and-gas counts (way S, as MPD2)

MPD2's 25 counts per footing: five ODF1 rows (McMillan 2017, low, middle1, middle2, high) x {own, McKee 0.084 S-glob,
McKee S-loc, Holmberg-Flynn 0.095 S-glob, HF S-loc}. The baryons come from MPD2's program imported unchanged
(`mpd2.rescaled()`, `mpd2.RHO`), ODF1's solver `S.solve` on grid f = 1, eps as in ODF1. Baryons alone (Newton) are solved
on the same 25 counts and printed (information). Way A of MPD2 is not repeated (it needs a potential-only count).

## 4. Score and words

n = (model - value) / sigma (side facing the model). A measurement is in tension when n > 3.
A **team is in tension on a count** when every one of its scored measurements is in tension (most generous to the model).
Teams counted for the words: T1 to T6 (Widmark's TW is scored and printed, not counted).

Words for ODF1's flattened shape, per footing:
- **FLATTENED SHAPE EXCLUDED BY INDEPENDENT TEAMS**: on every one of the 25 counts, at least 2 of T1 to T6 are in tension.
- **CONSISTENT**: on at least one count, none of T1 to T6 is in tension.
- **CANNOT TELL**: anything else.
Printed beside (information): the number of teams in tension on each count; the count most generous to the model
(fewest teams in tension, then smallest largest n) with every n; baryons alone on every count; the round reading RM-v on
McMillan (MPD1's `rmv_odf1` construction) and the record's predicted halos (MPD1's `H_M085` to `H_M138` on the four
census rows, round pull added to the Newtonian table as in MPD1's `round_model`), each scored against every measurement.

## 5. Known answers, convergence, sabotage

- **K1** ODF1 on McMillan's own count, f = 1: P(0.4) = MPD2's 460.0 (canonical) and 482.9 (alt) to 0.5 %; Newton on it
  308.0 to 0.5 %.
- **K2** Gauss's law: for Newton on McMillan's own count, ST(Z) equals the direct integral of the baryon density from -Z
  to Z at Z = 0.35, 0.8, 1.1 kpc to 2 %.
- **K3** units: 2 pi G x 1 Msun/pc^2 = 27.02 (km/s)^2/kpc to 0.1 %, and Bienayme's own printed pair (68.5 Msun/pc^2 =
  1852 km^2/s^2/kpc) agrees to 0.3 %.
- **K4 convergence**: the most generous count on each footing is re-solved on grid f = 2; if any scored model quantity
  changes by more than 3 %, the difference is added in quadrature to every sigma of that footing and the words are read
  again.
- **Sabotages (must bite):** S1 a0 doubled in the ODF1 solve (K1 must fail); S2 the radial term of ST dropped (K2 must fail
  at 1.1 kpc, since McMillan's baryons alone carry a curve term there); S3 2 G used instead of 2 pi G (K3 must fail). One
  that does not bite makes the lane word NOT SOUND (numbers still printed). If S2 does not bite because the curve term is
  below 2 % there, S2 is reported as NOT BITING and the Sigma rule falls back to KZ only (recorded as a departure).

## 6. Tags

COMPUTED (scripts + sha256), FITTED (kappa, 5.41, L*), quoted (measurements, with places). No theorem is claimed; no
Lean file. Departures go in DEPARTURES.md; a line changed after a number is seen is POST_HOC and cannot turn a word.
