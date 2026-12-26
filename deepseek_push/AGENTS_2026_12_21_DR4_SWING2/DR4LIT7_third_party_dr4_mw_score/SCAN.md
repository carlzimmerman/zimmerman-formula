# DR4LIT7: scan of 2026-12-08 … 2026-12-20 for third-party Gaia DR4 Milky Way analyses

Lane `deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score`. Information only; nothing is
adopted. Charter: `FROZEN_CRITERIA.md` (inherited verbatim from DR4LIT6, committed alone here first). Window
2026-12-08 to 2026-12-20 inclusive (charter §1). The scan grades nothing; the qualification of §2 is applied
per paper and per row and is recorded below.

## 1. Queries run (2026-12-20, arXiv API, `export.arxiv.org/api/query`, window `submittedDate:[202612080000 TO 202612202359]`)

Broad query first, then one query per charter topic:

| topic | query string | hits | ids |
|---|---|---|---|
| broad scan (all fields) | `all:"Gaia DR4"` | 71 | see table A below |
| rotation curve / circular velocity | `abs:"Gaia DR4" AND abs:"rotation curve" AND submittedDate:[202612080000 TO 202612202359]` | 2 | 2612.26826, 2612.23194 |
| halo / enclosed mass / mass of the Milky Way | `abs:"Gaia DR4" AND (abs:"enclosed mass" OR abs:"mass of the Milky Way" OR abs:"virial mass") AND submittedDate:[202612080000 TO 202612202359]` | 2 | 2612.24486, 2612.23194 |
| vertical force / K_z / surface density / local dark matter density | `abs:"Gaia DR4" AND (abs:"surface density" OR abs:"vertical force" OR abs:"dark matter density") AND submittedDate:[202612080000 TO 202612202359]` | 1 | 2612.26826 |
| velocity dispersion sigma_z | `abs:"Gaia DR4" AND (abs:"velocity dispersion" OR abs:"vertical velocity dispersion") AND submittedDate:[202612080000 TO 202612202359]` | 3 | 2612.27403, 2612.15890, 2612.13680 |
| Oort constants | `abs:"Gaia DR4" AND abs:"Oort" AND submittedDate:[202612080000 TO 202612202359]` | 0 | — |
| wide binaries / gravity test | `abs:"Gaia DR4" AND (abs:"wide binary" OR abs:"wide binaries") AND submittedDate:[202612080000 TO 202612202359]` | 1 | 2612.12310 |
| stellar streams / potential | `abs:"Gaia DR4" AND (abs:"stellar stream" OR abs:"streams") AND submittedDate:[202612080000 TO 202612202359]` | 4 | 2612.28773, 2612.24818, 2612.23194, 2612.18714 |
| halo flattening / shape | `abs:"Gaia DR4" AND (abs:"halo shape" OR abs:"flattening" OR abs:"axis ratio") AND submittedDate:[202612080000 TO 202612202359]` | 3 | 2612.24634, 2612.21716, 2612.13680 |



## 2. Table A — every paper the broad query returned in the window (71)

Q1 uses released DR4 data; Q2 public preprint after 2026-12-02; Q3 not built by the record; Q4 reports a
registered row quantity as its own result; Q5 the value is at a radius the tracers reach; Q6 halo-tracer analysis
(P5 only). `–` = not reached (the paper reports no registered row quantity). Rows: P1 = K_z(1.1 kpc)/2πG near R₀;
P2 = V_c(R₀), V_c(20 kpc), the two 15–22 / 15–27.5 kpc slopes, the V_c(R) vector; P3 = local dark density and the
Σ/ρ columns; P4 = σ_z(thin, R₀); P5 = V_c(30–60 kpc) and the 30–60 kpc mean.

| arXiv | submitted | first author | subj | Q1 Q2 Q3 Q4 Q5 Q6 | rows it could feed | result | note |
|---|---|---|---|---|---|---|---|
| 2612.29414 | 2026-12-17 | Tianqing Zhang | GA | Y Y Y N N – | none | out of scope | parallax zero point beyond the Local Group |
| 2612.29369 | 2026-12-17 | Tatiana Mouzykantskii | GA | Y Y Y N N – | none | out of scope | black-hole candidates |
| 2612.29260 | 2026-12-17 | Sabrina Marcelo | GA | Y Y Y N N – | none | out of scope | high-z little red dots |
| 2612.29102 | 2026-12-17 | Tetsuro Asano | GA | Y Y Y N N – | none | no registered row | breathing velocities in the bar region; no K_z, Σ1.1, ρ_DM or σ_z(R0) value quoted (PDF text checked) |
| 2612.29017 | 2026-12-17 | Chao Xu | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.28773 | 2026-12-17 | Sarah G. Kane | GA | Y Y Y N N – | none | out of scope | cluster/stream detection |
| 2612.28484 | 2026-12-17 | Dwaipayan Dubey | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.28167 | 2026-12-17 | Yaguang Li | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.27753 | 2026-12-17 | Alekzander Kosakowski | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.27749 | 2026-12-17 | Marvin Morgan | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.27485 | 2026-12-16 | Tiger Lu | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.27403 | 2026-12-16 | Richard A. N. Brooks | GA | Y Y Y N N – | none | no registered row | MW/LMC masses and reflex motion; no V_c at a registered radius |
| 2612.27197 | 2026-12-16 | Kaiming Cui | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.27051 | 2026-12-16 | Varun Mathur | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.27324 | 2026-12-16 | Victor Ramirez Delgado | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.26826 | 2026-12-16 | Sergey Khoperskov | GA | Y Y Y Y Y – | P3_rho_dark, P1_Kz11_R0, P2_Vc_R0 | **QUALIFIES** — 3 rows scored | orbit-superposition fit to DR4 astrometry+RV; R_ref=8.2 kpc, spherical Einasto halo (q=1); tracers to ≈9.2 kpc |
| 2612.26445 | 2026-12-16 | Tobias Buck | GA | Y Y Y N N – | none | out of scope | star-cluster/halo-candidate census |
| 2612.25937 | 2026-12-16 | Bo Zhang | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.25917 | 2026-12-16 | Pavadol Yamsiri | GA | Y Y Y N N – | none | no registered row | phase-spiral geometry; no potential value |
| 2612.25759 | 2026-12-16 | Haozhu Fu | GA | Y Y Y N N – | none | out of scope | hypervelocity stars |
| 2612.25297 | 2026-12-15 | Adam M. Dillamore | GA | Y Y Y Y Y – | P2_V20 | **QUALIFIES** — 1 row scored | bar resonances in DR4 halo stars; V_c constrained at R≈15–20 kpc |
| 2612.25090 | 2026-12-15 | Paul Gontard | GA | Y Y Y N N – | none | out of scope | AGN properties from XP spectra |
| 2612.24882 | 2026-12-15 | Alexander Laroche | GA | Y Y Y N N – | none | out of scope | OB-star catalogue (DR3 XP) |
| 2612.24818 | 2026-12-15 | E. Poggio | GA | Y Y Y N N – | none | no registered row | V_φ streaming-motion maps; no absolute V_c(R) or density value |
| 2612.24634 | 2026-12-15 | Ó. Jiménez-Arranz | GA | Y Y Y N N – | none | out of scope | LMC, not the Milky Way |
| 2612.24486 | 2026-12-15 | Danny Horta | GA | Y Y Y N N – | none | out of scope | LMC, not the Milky Way |
| 2612.24397 | 2026-12-15 | J. Moldón | HE | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.23196 | 2026-12-14 |  Zhuofu | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.23194 | 2026-12-14 | Andrey Kravtsov | GA | Y Y Y N N N | none (P5 needs V_c, not M200c) | no registered row | virial mass from satellite kinematics; no V_c(30–60 kpc) quoted |
| 2612.23146 | 2026-12-14 | Khyati Malhan | GA | N Y Y N N – | none | out of scope | mock DR4 catalogue (Q1 fails: no released data) |
| 2612.22891 | 2026-12-14 | Xian-Yu Wang | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.22823 | 2026-12-14 | Sabina Sagynbayeva | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.22381 | 2026-12-14 | Gijs Nelemans | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.21965 | 2026-12-14 | Federico Velardo | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.21716 | 2026-12-14 | Junxing Zhou | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.21534 | 2026-12-14 | Dejian Liu | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.21476 | 2026-12-14 | Joshua Wolk | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.21116 | 2026-12-13 | Varun Mathur | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.21015 | 2026-12-13 | Md Rashadul Islam | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.20959 | 2026-12-13 | Kevin B. Burdge | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.23084 | 2026-12-13 | Yuan-Sen Ting | IM | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.20889 | 2026-12-13 | Xianjin Shen | HE | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.20585 | 2026-12-13 | Brendan P. Bowler | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.20262 | 2026-12-12 | Cheyanne Shariat | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.19351 | 2026-12-11 | Michela Mapelli | HE | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.19289 | 2026-12-11 | Vandana G. Kaushik | GA | Y Y Y N N – | none | no registered row | phase-spiral geometry; no potential value |
| 2612.19019 | 2026-12-11 | Jasmine Vrancken | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.18714 | 2026-12-11 | Vedant Chandra | GA | Y Y Y N N – | none | out of scope | Ursa Major III membership |
| 2612.18684 | 2026-12-11 | Jesus Salgado | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.18653 | 2026-12-11 | Arda Tuğsat | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.17811 | 2026-12-11 | Carl Ziegler | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.17300 | 2026-12-10 | Risa H. Wechsler | GA | Y Y Y N N – | none | out of scope | satellite-candidate confirmation |
| 2612.17249 | 2026-12-10 | Jacob Nibauer | GA | Y Y Y N N – | none | no registered row | shell apocentres at 13/23 kpc; no V_c or density value |
| 2612.16695 | 2026-12-10 | Hajime Kawahara | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.16140 | 2026-12-10 | D. M. Rowan | GA | Y Y Y N N – | none | out of scope | black-hole companion demographics |
| 2612.15890 | 2026-12-09 | S. Shahaf | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.15775 | 2026-12-09 |  Gaia Collaboration | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.15654 | 2026-12-09 | Piotr A. Kołaczek-Szymański | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.15636 | 2026-12-09 | Kiyan Tavangar | GA | Y Y Y N N – | none | out of scope | stream feature |
| 2612.15481 | 2026-12-09 | Caleb Lammers | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.15447 | 2026-12-09 | P. Gandhi | HE | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.15394 | 2026-12-09 | Kamil K. Kalinowski | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.15148 | 2026-12-09 | Qing-Cang Shui | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.14928 | 2026-12-09 | Marc Hon | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.13932 | 2026-12-08 |  ClearPotential Collaboration | GA | N Y Y N N – | none | out of scope | synthetic DR4 catalogues from simulations (Q1 fails) |
| 2612.13831 | 2026-12-08 | Jack Lubin | EP | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.13680 | 2026-12-08 | Andrés del Pino | GA | Y Y Y N N – | none | out of scope | Local Group dwarf proper motions |
| 2612.13669 | 2026-12-08 | S. Janssens | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.13050 | 2026-12-08 | Jelle Vandersnickt | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.12685 | 2026-12-08 | Xinlin Zhao | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |
| 2612.12310 | 2026-12-08 | Rekha Mahadevan | SR | Y Y Y N N – | none | out of scope | stellar / exoplanet / compact-object / instrumentation |

Table A reading: 71 papers mention "Gaia DR4" in the window; 24 are astro-ph.GA and the rest are stellar,
exoplanet, compact-object or instrumentation papers. Of the 24, ten are Milky Way dynamics papers whose text was
checked for a registered row quantity (Table B); the remaining GA papers are catalogues, object confirmations,
distance-scale or AGN work with no Milky Way potential quantity.

## 3. Table B — qualification per paper and per row (charter §2)

Only a paper that reports one of the registered quantities can qualify. "no value" means the paper's text and
tables were searched and no verbatim value of that row's quantity exists.

### Khoperskov, Kordopatis, van de Ven & Steinmetz, arXiv:2612.26826 (2026-12-16), A&A submitted

| row | Q1 DR4 data | Q2 after 12-02 | Q3 not record-built | Q4 own result | Q5 within reach | Q6 halo tracer | result |
|---|---|---|---|---|---|---|---|
| P3_rho_dark | Y (273M stars, `gaia_source`) | Y | Y | Y — ρ_DM(R_ref), abstract + Table C.1 | Y — R_ref = 8.2 kpc, tracers to 9.2 kpc | – | **QUALIFIES** |
| P1_Kz11_R0 | Y | Y | Y | Y — Σ1.1 = Kz(1.1)/2πG, Table C.1 | Y | – | **QUALIFIES** |
| P2_Vc_R0 | Y | Y | Y | Y — v_c(R_ref) = 236.8 ± 2.1 | Y | – | **QUALIFIES** |
| P2_V20 | Y | Y | Y | Y — 224–226 km s−1 in App. D | **N** — model curve at 20 kpc, sample stops at 9.2 kpc | – | excluded by Q5 |
| P2_slope_15_22, 15_27.5 | Y | Y | Y | N — only dvc/dR = −0.14 at R_ref | N — window outside the sample | – | excluded |
| P2 vector (V_c(R)) | Y | Y | Y | N — curve shown, not tabulated; 232–237 km s−1 at 6–12 kpc | N | – | excluded |
| P4_sigz_thin_R0 | Y | Y | Y | N — no σz value quoted (Fig. D.1 only) | – | – | no value |
| P5_V30…V60, mean | Y | Y | Y | N — M(<40 kpc) only | **N** — extrapolation | N | excluded |
| P3_Sigma11_dark / _true / rho_tot_mid | Y | Y | Y | N — total Σ1.1 only (P1); ρ(z=0) quoted with no error | – | – | no value |

### Dillamore, Davies & Hunt, arXiv:2612.25297 (2026-12-15), MNRAS submitted

| row | Q1 | Q2 | Q3 | Q4 | Q5 | Q6 | result |
|---|---|---|---|---|---|---|---|
| P2_V20 | Y (DR4 halo stars, 14.96M) | Y | Y | Y — v_c(20 kpc) = 214.9 (+3.4/−3.6), Table 2, §5.1 | Y — "best constrained at R ≈ 15−20 kpc" | – | **QUALIFIES** |
| P2_Vc_R0 | Y | Y | Y | **N** — "our method is unable to constrain the local circular speed"; posterior ≈ prior (234 ± 6) | – | – | excluded by Q4 |
| P2_slope_15_22, 15_27.5 | Y | Y | Y | N — no tabulated curve | N — poorly constrained beyond ≈ 20 kpc | – | excluded |
| P2 vector | Y | Y | Y | N — curve in Fig. 7 only | N | – | excluded |
| P1, P3, P4 | Y | Y | Y | N — no K_z, Σ1.1, ρ_DM or σz value in the paper | – | – | no value |
| P5_V30…V60 | Y | Y | Y | N | **N** — "an extrapolation of the model beyond the maximum apocentre" | N | excluded |
| M(<20 kpc) = (2.06 ± 0.07)e11 | Y | Y | Y | Y | Y | – | not a registered row — not scored |

### The other Milky Way dynamics papers in the window (checked, no registered row)

| paper | what it reports | why no row |
|---|---|---|
| Asano, Kawata, Funakoshi & Antoja, 2612.29102 (12-17) | bar vertical breathing from a DR4 phase-space sample | breathing velocities; no K_z, Σ1.1, ρ_DM or σz(R0) value anywhere in the PDF text |
| Brooks et al., 2612.27403 (12-16) | MW–LMC reflex motion and masses (SBI) | no V_c at a registered radius |
| Kravtsov, 2612.23194 (12-14) | M_200c = 1.24 ± 0.16 × 10^12 M⊙ from 48 satellites | P5 needs V_c(30–60 kpc); no V_c quoted |
| Poggio et al., 2612.24818 (12-15) | V_φ streaming-motion maps, ±5 km s−1 features | no absolute V_c(R), no local density |
| Yamsiri et al., 2612.25917 (12-16); Kaushik et al., 2612.19289 (12-11) | phase-spiral geometry | no potential value |
| Nibauer & Chandra, 2612.17249 (12-10) | GSE shells at apocentres 13 and 23 kpc | no V_c or density value |
| Horta & Jiménez-Arranz, 2612.24486 (12-15); Jiménez-Arranz & Horta, 2612.24634 (12-15) | LMC circular velocity / LMC structure | not the Milky Way |

Two papers produce mock or synthetic DR4 catalogues (2612.23146, 2612.13932) and fail Q1 by construction.

## 4. Outcome

Two papers qualify: **arXiv:2612.26826** (three rows) and **arXiv:2612.25297** (one row). Both use released Gaia
DR4 data, both are public preprints inside the window, neither is built by the record. The extent of the scan is
the arXiv API's `all:"Gaia DR4"` index for the window plus the eight charter topic queries; a paper that never
mentions "Gaia DR4" in its metadata would be missed, and nothing here claims the scan is complete beyond that.
