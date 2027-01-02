# NPL1 entries (part A), committed alone before any model number at a new height is computed

2027-01-01. Frozen page 8a15b2a3cc (sha256 1c21c57a4adeeb79ad9b1c527ea5b189f1bd2940a16ca31de203daca65eeb980). Papers read
from their arXiv PDFs (text extracted and searched; numbers checked in the text for every counted entry). 24 papers were
read for part A. After this file is committed no entry is added, dropped or changed (page section 1).

Units: 2 pi G x 1 Msun/pc^2 = 27.02 (km/s)^2/kpc. Every potential below is Phi(R0, z) - Phi(R0, 0).

## Counted entries (one per team per data set; z <= 0.6 kpc; printed error)

| id | team | paper (arXiv) | data, method | quantity (page kind) | z (kpc) | value | sigma (model above / below) | place | choice rule |
|---|---|---|---|---|---|---|---|---|---|
| WID | Widmark (phase spiral) | Widmark, Laporte, de Salas, Monari 2021 (2105.14030), A&A 653, A86 | Gaia EDR3 + older radial velocities; phase spiral | P | 0.4 | 301.8 km^2/s^2 | 6.0 / 6.0 | sec. 6, eqs. 29-30 | the paper's joint value (MPD2's W-A) |
| LWI | Li & Widrow (Queen's) | Li & Widrow 2021 (2101.07080), MNRAS | Gaia DR2 radial-velocity giants; 1D equilibrium fit of the z-v_z distribution function (RLDF) | P (their psi, eq. 3; psi is the potential: F_z = d psi / dz, and Sigma(0.5) = (F_z + 2(B^2 - A^2) z) / 2 pi G checks to 44.6) | 0.5 | 376.1 km^2/s^2 | 4.6 / 4.6 | Table 2 | no value in the abstract; first-listed full-sample value of Table 2 (psi, then F_z, then Sigma), at the only height <= 0.6 kpc |
| BI35 | Bienayme / Robin (Besancon) | Bienayme, Famaey, Siebert et al. 2014 (1406.6896) | RAVE red clump (+ Hipparcos, Elodie near the plane); distribution-function fit | KZ | 0.35 | 44.2 Msun/pc^2 | 2.3 / 2.9 | sec. 3.4 (MPD4 cited sec. 4.1; same sentence) | included by name (page section 2) |

Independence (page section 2): the three differ in method (phase spiral; 1D equilibrium DF; 3-integral DF with a
Kapteyn-type model) and in data set (Gaia EDR3; Gaia DR2 RV giants; RAVE). No author is shared between the three papers.
So they are three independent teams.

Team members with no counted entry (merged under the rule; their values below are information):
- Widmark team: Widmark+2022 Paper III (2111.13707, figures against radius only, no value at R0); Widmark & Naik 2024
  (2401.04571, Gaia DR3 Jeans, figure only); Widmark 2019 (1811.07911, a surplus over a baryon model only); Sivertsson+2022
  (mocks). Widmark+2021 Paper I (2102.08955) is simulations only.
- Li & Widrow team: Li & Widrow 2022 (2207.03516) is a global axisymmetric potential model (excluded as a global fitted
  model, page section 2); Horta+2024 (2312.07664, Widrow co-author) prints Sigma only at 1.1 kpc (MPD4's T6).
- Bienayme team: Bienayme+2024 (2406.08158, Gaia DR3) prints K_z/2 pi G = 45.4 at 0.5 kpc WITHOUT an error on K_z:
  information only (nominal 5 %). Salomon+2020 (2009.04495), Robin+2022 (2208.13827): figures only.

## Information only (printed beside, never counted), with the reason

| id | paper | quantity | z | value | nominal sigma | reason |
|---|---|---|---|---|---|---|
| I-BI24 | Bienayme+2024 (2406.08158) sec. 3.3 | KZ | 0.5 | 45.4 | 5 % | no error on K_z |
| I-LW22 | Li & Widrow 2022 (2207.03516) Table 4, ES model | KZ (Sigma_1D = F_z / 2 pi G) | 0.5 | 48.8 | 0.4 (printed) | global fitted model |
| I-LW22T | same, Sigma_true, ES | ST | 0.5 | 47.6 | 0.4 (printed) | global fitted model |
| I-GUO24 | Guo, Li, Shen, Mao, Liu 2024 (2310.10225), sec. 4.4.1 eq. 8, parameters Sigma* 33.1, z_h 0.612, rho_dm 0.0150, gas 13.2 | P / KZ from the printed profile | 0.4 / 0.5 | about 303 / 46.7 | 5 % | derived from parameters, no derived error printed; points in figures only |
| I-GUO20 | Guo, Liu, Mao et al. 2020 (2005.12018) Table 2 parameters | P / KZ | 0.4 / 0.4 | about 349 / 47.7 | 5 % | derived from parameters |
| I-XIA16 | Xia, Liu, Mao et al. 2016 (1510.06810) Table 1 parameters | P / KZ | 0.4 / 0.4 | about 332 / 45.9 | 5 % | derived from parameters |
| I-W2B | Widmark+2021 eq. 31, spatial-cut sample | P | 0.4 | 312.9 | 11.2 (printed) | same team and data set as WID (MPD2's W-B) |
| I-KOR | Korchagin+2003 (quoted by Bienayme+2014) | KZ | 0.35 | 42 | 6 | before 2015, not read |
| I-MPD6 | ours (MPD6), DR4 Jeans | P | 0.4 | 262.0 | 54.2 | our own |

Derived values (I-GUO24, I-GUO20, I-XIA16) use the papers' model K_z/2 pi G = Sigma*(1 - exp(-z/z_h)) + Sigma_gas +
2 rho_dm z with Sigma_gas = 13.2 Msun/pc^2, central values only (the Guo 2020 form reproduces its own 74.7 at 1 kpc).

## Read, no usable total at z <= 0.6 kpc (no entry)

Cheng+2024 (2309.17405, figures); Nitschai+2021 (2106.05286, model mass at 0.9 and 1.1 kpc); Nitschai+2020
(1909.05269); Hagen & Helmi 2018 (1802.09291, 1.5 kpc only); Sivertsson+2018 (1708.07836), Buch, Leung & Fan 2019
(1808.05603), Schutz+2018 (1711.03103): dark density or dark-disc limits only; Kalda & Green 2025 (2507.03742): midplane
density only. Antoja+2023, Darragh-Ford+2023, Alinder+2023/2024 do not measure the potential.
