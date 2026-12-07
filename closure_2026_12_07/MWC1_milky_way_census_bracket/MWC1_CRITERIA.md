# MWC1 CRITERIA (FROZEN): the Milky Way census bracket for G12

Committed alone, before any MWC1 grade, row word or flip number. The owner's 2026-12-07 go ("Both") was relayed by the
parent session. Lane id MWC1 was checked free (`ls`, `git log --all`, grep) on 2026-12-07.
- kappa = 1/2 and 5.41 are FITTED.
- Footings are never pooled.
- Rule 6 and P9 stay ADOPTED.
- No dark-matter particle. LCDM is graded prediction against prediction (LFL1's predicted, contracted halo on the same
  baryons).
- **Adopts nothing.** The record's Milky Way word (GTL1 G12 PASSES) changes only by the owner's dated decision.

## 1. Question

**Where does G12 flip between MWS2 L2 and MWS1 N3, and which published census choices land on which side, per footing?**
- MWS2 L2 is Lian's APOGEE normalisation, 3.62e10. On it, G12 alt passes by 0.54 and canonical fails, Δ −12.06.
- MWS1 N3 is the local anchor, 3.85e10. On it, G12 canonical passes by 0.19 (Δ −8.81).

**Fact fixed before the grade.** G12's LFL1 vector minimises form B's chi2 over the census band, as does MWB1's
`chi2_min` over `sg`. Both L2 and N3 took form B at the top of their band (s+ = 0.764 and 0.772). So a band census's word
is set mainly by M + σ, not by M. That is why the flip is scanned in the point convention (section 3a), and each census row
is graded in G12's own band convention (section 3b).

## 2. Census rows: published components, verified at the source

The components were checked against the primary texts (arXiv full text) by an Opus subagent on 2026-12-07.
- **halo-free** = no dark halo fitted to a rotation curve or potential, and no LCDM / abundance-matching prior.
- A row is **halo-free** only if all three of its components are.

**Local stellar column Σ_sun** (stars + remnants, Msun/pc²), assigned at the record's R0 = 8.122:

| key | value ± 1σ | halo-free | source |
|---|---|---|---|
| Lian | 31.712 ± 14.7 % | yes | Lian+2025 (2508.13665), Gaia-recalibrated profile at 8.2 (MWS2's read). The error is the paper's on M* (0.388 / 2.640). |
| McK | 33.4 ± 3.0 | yes | McKee+2015 (1509.05334): stars 27.0 + white dwarfs 4.9 + brown dwarfs 1.2 |
| Fly | 35.5 ± 9 % | yes | Flynn+2006 (astro-ph/0608193) Table 2 (includes white dwarfs 5.4, brown dwarfs 1.8, thick disc 7.0). No error is printed; McKee's 9 % is adopted. |
| BR13 | 38 ± 4 | **no** | Bovy & Rix 2013 (1309.0809): distribution-function fit, potential includes a dark halo |
| APO | 43.43 ± 14.7 % | yes, disputed | Lian+2025 APOGEE normalisation (MWS2's read). The paper calls the APOGEE/Gaia gap unexplained. |

**Disc shape** (unit Σ at R0):

| key | shape | halo-free | source |
|---|---|---|---|
| L | Lian's measured radial profile (MWS2 `sigma_disc`); Lian Table 1 vertical | yes | Lian+2025 |
| F | flat inner disc: 0 inside 3.5 kpc, flat at Σ(7.5) on 3.5–7.5 kpc, exponential outside with R_d = 2.64; Lian vertical | yes | R_d: Licquia & Newman 2016 (1607.05281). Neon's construction; its parts are published. |
| X | inward exponential: McMillan 2017 thin + thick, own vertical | **no** | scale lengths fitted with an NFW halo |

**Bulge / bar**, in the record's Binney & McMillan bulge shape:

| key | mass ± 1σ (1e10) | kind | halo-free | source |
|---|---|---|---|---|
| Lia | 0.673 ± 0 | bulge only | yes | Lian+2025 (no error printed) |
| Val | 2.0 ± 0.3 | everything in the region \|b\| < 9.5°, \|l\| < 10° | yes | Valenti+2016 (1510.07425): VVV red clump + NICMOS IMF, stars + remnants |
| BHG | 1.55 ± 0.15 | everything in the VVV box (1.4–1.7) | **no** | Bland-Hawthorn & Gerhard 2016 (1602.07702) |
| Por | 1.88 ± 0.12 | bulge 1.34 + long bar 0.54, no inner disc | **no** | Portail+2017 (1608.07954), made-to-measure (M2M) model with a dark halo |
| PorD | 3.17 ± 0.17 | Por + Portail's inner disc 1.29 | **no** | Portail+2017. Used with the F shape only, whose disc is empty in the bar region. |

**Assembly rules:**
- **Overlap.** For the "region" masses (Val, BHG) on shapes X and L, whose discs extend to R = 0, the disc's own mass inside
  a cylinder R < 1.4 kpc is subtracted from the region mass. Shape F is empty there, so nothing is subtracted.
- **Census mass.**
  - M = analytic disc mass + bulge.
  - 1σ = hypot(M_disc σ_Σ / Σ, σ_bulge).
  - s = M / 5.43e10, MWS1's convention: the grid's stars equal s × McMillan's grid stars.
- **Gas** is McMillan 2017's HI + H2 (CFG514) in every row, unchanged. Its range is not varied here; this is stated as a
  limitation.
- **Rows.** 5 Σ × 3 shapes × 4 bulges = 60 rows, plus PorD on F = 5 rows, **65 rows** in all. They are listed with masses
  in `run/mwc1_inputs.json`, which is built by `run/mwc1_inputs.py` and committed with the result.
- **Halo-free rows** are Σ ∈ {Lian, McK, Fly, APO} × shape ∈ {L, F} × bulge ∈ {Lia, Val}: 16 rows, 4 of them on the
  disputed APO normalisation.
- **Neon's reading**, checked as arithmetic (information only, not a gate). Neon said Lian's 2.61e10 needs Σ_sun of about
  22–25. On MWS2's read, Lian's Σ at 8.2 kpc is 31.7, and the low total comes from Lian's bulge (0.673e10) rather than a
  low local column. Lian's disc (1.98e10) plus Valenti's bulge gives about 3.8e10.

## 3. Method

The code path is MWS2's: CFG553's sealed predictions, then MWS1's `mws1_rows.py` G12 block (MWB1 rows + LFL1 vector).
- MWS1's committed drivers are executed read-only with `mwc1_common` standing in for `mws1_common`.
- The stellar-density hook generalises MWS2's to composite censuses.
- KDR4, FTG1 and MWR1 are not graded here; the `mws1_rows.py` source is cut at its KDR4 block (the cut is asserted once).

**(a) Flip scan.**
- Point census: σ = 0.001 M.
- M = 2.40, 2.45, ..., 6.00e10 (73 points), for two shapes: `mcm` (McMillan's) and `lian` (MWS2's).
- For each footing and shape: **M*_flip** is where LFL1's Δ = chi2_L,best − chi2_F crosses −9, by linear interpolation
  between the bracketing grid points. Every crossing is reported if there is more than one.
- The full G12 word (MWB1 exclusions included) is reported at every point.
- Because the band is narrow, MWB1 rows can read EXCLUDED more easily than under a census band. Any point where MWB1, not
  LFL1, sets the word is named.

**(b) Census rows.**
- Each row is graded in G12's own band convention, with its own σ: **the headline word**.
- Its point word (σ = 0.001 M) is reported beside it.
- The label for each row says on which side of the flip the row lands: its band word, plus its point word against the
  flip of the nearest shape scanned.

## 4. Controls (all must pass before any word is read)

| id | check |
|---|---|
| C0 | tag `mcm` reproduces MWS1's `tab_mcm.json` (predictions and baryon variants equal) and MWS1's mcm G12 numbers: chi2_F, chi2_L list, Δ, word, both footings, exactly |
| C1 | `N1` and `N3` (McMillan shape) reproduce MWS1's tab predictions and G12 numbers exactly: N1 Δ −19.81 / −13.98, N3 −8.81 / −5.64 |
| C2 | `L1` and `L2` (Lian shape) reproduce MWS2's tab predictions and G12 numbers exactly: L1 −19.80 / −13.87, L2 −12.06 / −8.46 |
| K0 | the copied McMillan discs plus the record's bulge shape at RHO0_B equal CFG514's `rho_stars_only` to 1e-10 relative, on a sample grid |
| K1 | through the composite path: McMillan's own discs (Σ at R0 = 47.21) + McMillan's bulge, on the mcm census, give mcm's G12 numbers to 1e-6 |
| K2 | through the composite path: shape L at Lian's Σ(8.122) + bulge 0.673e10, on the L1 census, gives L1's G12 numbers to 1e-6 |
| K3 (the density was really used) | for every comp row, the tab's Σ11_baryon(R0) at s1 equals s1 · norm · Σ11(comp) + gas11, computed from the density functions directly, to 1e-4 relative; and differs from the McMillan-shape value by more than 1 % (a row where the two coincide within 1 % is named and does not fail K3) |
| K6 | MWS1's own census check, inside every run |
| MUTATE | `C_MUTATE` = row R_McK_F_Val with the hook skipped. K3 must FAIL on it: DETECTED. |
| Lean | `MWC1.lean`: the words as `decide` theorems over integer-scaled Δ (× 100), exit 0. `MWC1_MUTATE.lean` claims one failing halo-free row passes, and must fail (exit ≠ 0). |

## 5. By-hand expectations (written before the run)

| quantity | expected |
|---|---|
| mcm-shape canonical M*_flip | about 4.0–4.2e10 (N3's band top of 4.19 passes by 0.19) |
| mcm-shape alt M*_flip | about 3.5–3.9e10 |
| lian-shape canonical M*_flip | above 4.15e10 (L2's top 4.15 fails at −12.06), about 4.4–4.9 |
| lian-shape alt M*_flip | about 4.0–4.15 (L2 passes by 0.54 at its top) |
| X rows | mostly PASS |
| F rows | mostly FAIL, except PorD |
| L + Val / Por rows | near the edge |
| halo-free rows | most FAIL on canonical; L + Val (band tops 4.2–4.4) are candidates to pass alt |

These are expectations, not gates.

## 6. Words

- **M*_flip** per footing and shape (point convention).
- **Per census row:** G12 **PASSES / FAILS** per footing (band convention, headline) and the point word beside it.
- **Two summary words, per footing:**
  - **ANY HALO-FREE ROW PASSES: YES / NO**, with the rows named.
  - **A HALO-FREE ROW BUILT ONLY FROM UNDISPUTED COMPONENTS (APO excluded) PASSES: YES / NO.**
- The record's G12 stays PASSES (GTL1) until the owner decides. MWC1 adopts nothing.
