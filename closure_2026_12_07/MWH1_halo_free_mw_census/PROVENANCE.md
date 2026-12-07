# MWH1 Stage 1: provenance audit of every Milky Way stellar-census component (no grade)

Written 2026-12-07, before any MWH1 G12 or a0 number. Committed together with `MWH1_CRITERIA.md`, alone.

**How the audit was done.**
- The record's own labels came first: MWS1 criteria §2, MWS2 criteria §1 and MWC1 criteria §2.
- Each disputed statement was then re-read in the primary arXiv full text by three Opus readers on 2026-12-07 (pdftotext of the arXiv PDFs).
- Quotes are verbatim and under 15 words, with section, equation or table.
- "NOT STATED" means the text is silent.

**Labels.**
- **HALO-FREE**: no dark halo, total-potential or rotation-curve fit, dynamical M/L, or prior from a halo-fitted model at any step of the number.
- **HALO-DEPENDENT**: such a step feeds the number.
- **UNCLEAR**: a step feeding the number comes from a model whose dark-matter content the source does not state.

Raw-data rule (owner 10-10 / 10-25, memory `feedback_raw_data_framework_native`): LCDM-calibrated inputs (abundance matching, halo-fitted mass models) may not enter a verdict. The rule does not exclude star counts multiplied by a measured mass function, which are survey calibrations.

## A. Local stellar column Σ_sun (stars + remnants [+ brown dwarfs], all z)

| source | value (Msun/pc²) | content | label | decisive text |
|---|---|---|---|---|
| McKee, Parravano & Hollenbach 2015, 1509.05334 | 33.4 ± 3 (Eq. 35; Table 1) | visible 27.0, WD 4.9, BD 1.2, NS 0.2, BH 0.1; thick disc distributed in; halo stars below 3 kpc in | **HALO-FREE** | column "Σ∗,M = 2ρ∗,M,0 hm,M" (Eq. 5), with M-dwarf h ≈ 400 pc from Z01 star-count fits (§2.2). Other visible stars use F06 heights rescaled "a factor 400/464 = 0.86" (§4). The WD height comes from an age–σ_W heating relation (kinematic, no potential fit). Dark matter enters only in §7, as a separate step. The ±3 is built from stated fractional errors (§4.4). Caveat: part of the visible-star heights is inherited from F06 (row below), rescaled to Z01 counts. |
| Flynn et al. 2006, astro-ph/0608193 | 35.5 (§2.1; Table 2) | thin 28.5 + thick 7.0, incl. remnants 5.4 and BD 1.8 | **UNCLEAR** | scale heights below the turn-off are "mainly constrained by self-consistency with the mass model". That is a Poisson–Boltzmann disc model whose dark-matter content F06 does not state (NOT STATED). No error on 35.5 is printed. |
| Lian et al. 2025, 2508.13665 (Gaia) | 31.563 ± 2.813 (syst) (§3.1, Table 1) | living stars 25.07 + WD 4.31 + NS 0.66 + BH 1.51; **no brown dwarfs** (Kroupa IMF "within 0.1 to 100 M⊙", §2.1) | **HALO-FREE** | the paper's own count of 3 million Gaia stars (cylinder r 0.3 kpc, \|z\| < 3 kpc), corrected for selection: "we adopt the asymmetric exponential model to estimate the local surface mass density" (§3.1). Remnants from Maraston 2005 mass ratios. McKee and Flynn appear only as comparisons. |
| Lian et al. 2025 (APOGEE) | 43.218 at R0 | as above | **HALO-FREE, DISPUTED by its own authors** | "The reason for the discrepancy is still unknown" (§3.2). The authors "recalibrate the surface mass density profile obtained with APOGEE data" to Gaia, so APOGEE is not their adopted value. |
| Bovy & Rix 2013, 1309.0809 | 38 ± 4 | stars + remnants | **HALO-DEPENDENT** | the model has "a spherical power-law dark halo" (§3.2). The data "disentangle the stellar and dark-halo contributions" (§5.2.1). It also uses Zhang+2013's 42 ± 5 as an input (§5.1). |
| Bovy 2017, 1704.05063 | 23.0 ± 1.5 (thin sech² only) | thin disc only; ignores "about 7" in the thick component | HALO-FREE but **PARTIAL** | not a total column, so it cannot fill the slot. A sum of its parts (≈ 35) would be our sum, not the paper's. |
| Gaia CNS 2021, 2012.02061 | none | volume densities only | n/a | no surface density printed |

## B. Disc radial shape (inside about 3.5 kpc and outward)

| shape | label | decisive text |
|---|---|---|
| **L**: Lian+2025 measured non-parametric profile (1 kpc annuli, R = 0–17 kpc) | **HALO-FREE** | §1 rejects forward modelling because it "relies on the preassumed density model". "The intrinsic density of stars is simply derived by dividing" the observed density by the selection function (§2.2). The only halo step is the after-the-fact rotation-curve fit of Fig. 3 / Eqs. 3–5, which does not feed back: "The bulge stellar mass is assumed to be the value derived in this work." Inside 4 kpc the disc is the paper's extrapolation; the measured quantity there is the annulus total. The paper gives no inner-Galaxy completeness statement (NOT STATED), only an extinction-map systematic "for the bulge". |
| **E**: single exponential, R_d = 2.64 ± 0.13 kpc (Licquia & Newman 2016, 1607.05281) | **HALO-FREE** | meta-analysis of "29 different (15 visible and 14 infrared) photometric measurements"; "we have excluded dynamical estimates" (§1); data "strictly limited to measurements of starlight" (§2.1). Its "H" input components are stellar haloes in star-count models, not dark matter. |
| **F**: flat inner disc (0 inside 3.5 kpc, flat to 7.5, exponential R_d 2.64 outside) | **no measuring source** | Neon's construction (MWC1 §2). The empty region inside 3.5 kpc is not a measurement in any source audited here. |
| **X**: McMillan 2017 thin + thick exponentials | **HALO-DEPENDENT** | scale lengths fitted together with an NFW halo, and M* carries a Moster+2013 abundance-matching prior (MWS1 criteria §2: "We take as a prior the relationship between the total stellar mass"…"and the virial mass"). |

## C. Bulge / bar

| source | mass (1e10 Msun) | definition | label | decisive text |
|---|---|---|---|---|
| **Valenti et al. 2016**, 1510.07425 | 2.0 ± 0.3 | \|l\| < 10°, \|b\| < 9.5°, whole line of sight ("our sampled volume is not limited along the line of sight", §4); **disc subtracted**: counts "reduced by this quantity", a uniform 18 % within ±1.5 mag of the red clump (§3) | **HALO-FREE** | "570 × 609 × 58624 = 2.0 × 10^10 M☉ in VVV" (§3.2), from the Zoccali+2000 NICMOS mass function scaled by counts. "the first fully empirical estimate of the mass in stars and remnants" (Abstract). Remnants are included; brown dwarfs are included through "slope α = −0.3 in the substellar regime". The ±15 % covers disc contamination, IMF extrapolation, remnants and population gradients. |
| **Lian et al. 2025** | 0.673 (no error printed) | "the sum of the surface mass density profile up to R = 4 kpc after subtracting the disk contribution that is extrapolated from a linear fit to the disk profile between 4 and 7 kpc" (§3.2) | **HALO-FREE** | the same pipeline as the profile. The Gaia rescaling is one global factor (inferred: 2.607 / 3.55 = 0.734 ≈ 31.563 / 43.218 = 0.730), so it also applies to the bulge. No brown dwarfs. Comparison to Valenti or Portail: NOT STATED. |
| Portail et al. 2017, 1608.07954 | 1.34 bulge + 0.54 long bar (+ 1.29 inner disc) | M2M model components | **HALO-DEPENDENT** | an Einasto halo is fitted in the same model ("we therefore require dark matter within the framework of Newtonian dynamics", §3.4). The mass-to-clump ratio has "flat priors … in the range 900 − 1100" inside that fit (§8.1). The model splits components, with errors from "variation models" that include the dark-matter flattening (§9.1). |
| Bland-Hawthorn & Gerhard 2016, 1602.07702 | 1.4–1.7 (VVV box) | from Portail 2015 dynamical models | **HALO-DEPENDENT** | "Portail et al. (2015) then predict a total stellar mass in this region" (§4.2.4), "including stars in the inner disk, and a dark matter fraction of 10-25%". Its total of 5 ± 1 comes from models "with bulge, long bar, disk, and dark halo". |

**The two halo-free bulge numbers measure the same kind of quantity** (stars above a disc estimate in the inner Galaxy), but they disagree:
- Valenti: 2.0 ± 0.3, above a uniform 18 % disc.
- Lian: 0.673, above an extrapolated disc.
- The difference is about 4 combined σ. Neither paper addresses the other. Lian gives no inner-Galaxy completeness statement; Valenti's IMF field is a single NICMOS pointing at (0, −6°).

## D. Bookkeeping slots

- **Remnants.** Every halo-free source counts white dwarfs, neutron stars and black holes (McKee Table 1; Lian Table 2; Valenti through the Zoccali initial–final mass relation).
- **Brown dwarfs.** McKee and Valenti count them; Lian does not (Kroupa IMF from 0.1 Msun). McKee's own fraction is BD / (Σ − BD) = 1.2 / 32.2 = 3.73 %.
- **Bar / disc double counting.** Valenti's disc subtraction is its own uniform 18 %. A composite census that also carries a model disc through Valenti's region counts the difference twice. The difference is (model disc in the region) − (Valenti's subtracted disc, about 18/82 × 2.0 = 0.44e10). The 0.44 assumes the same mass per counted star in disc and bulge, which is our inference, not Valenti's number.
- **Gas** is McMillan 2017 HI + H2 (CFG514) throughout, as in MWS1, MWS2 and MWC1. It is not part of this audit; this is stated as a limitation.

## E. What changes against the record's earlier labels

1. **Flynn 2006: HALO-FREE in MWC1 → UNCLEAR here.** Its low-mass scale heights come from a Poisson–Boltzmann self-consistent mass model whose dark-matter content is not stated.
2. **Valenti's 2.0 is already disc-subtracted.** MWC1 additionally subtracted the disc inside a cylinder R < 1.4 kpc (0.11–0.15e10 on shape L). Under MWH1's frozen overlap rule (criteria §2.5) the correction is instead the model disc in Valenti's own region minus Valenti's own subtraction.
3. **Lian's bulge excludes brown dwarfs**, and so does Lian's Gaia Σ_sun. Both are put on the common content basis (criteria §2.6).
4. Lian's abstract stochastic error (±0.085) disagrees with its body (±0.148) and with its Table 2 (±0.11). This affects no number used here; MWC1's 14.7 % relative error is kept.
