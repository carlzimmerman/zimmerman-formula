# MWH1 CRITERIA (FROZEN): one halo-free Milky Way stellar census, graded

Committed alone, with `PROVENANCE.md` (Stage 1), before any MWH1 census mass, G12 number or a0 number.
- Lane id MWH1 was checked free on 2026-12-07: `ls closure_2026_12_0*/`, `git log --all`, grep.
- Opened from the FTG2 follow-up: FTG2 found the footings LEVEL and named a halo-free Milky Way census as what decides it.
- kappa = 1/2 and 5.41 are FITTED. Footings are never pooled (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s²). Form B,
  rule 6 and P9 stay ADOPTED. No dark-matter particle.
- The LCDM rival is LFL1's predicted, contracted halo on the same baryons, graded prediction against prediction.
- **Adopts nothing.** GTL1's G12 word and FTG2's footing word change only by the owner's dated decision.
- **Harness check before freezing.** The runner `run/mwh1_run.py` was written before this file. It was not executed on any
  tag before this commit.

## 1. Question

Build, as far as the published record allows, ONE Milky Way stellar census with no halo fit anywhere in its chain.
- Grade G12 on it, per footing.
- Read the direct a0 (CFG493 + KDR4, FTG1's recipe) on it.
- Say whether it settles the footing question or brackets the G12 flip.

## 2. The census rule (frozen; applied to the labels of `PROVENANCE.md`)

**2.1 Candidate set.** A slot's candidates are the sources labelled **HALO-FREE** that give the slot's whole quantity
(not a partial component) and that their own authors adopt.
- UNCLEAR, HALO-DEPENDENT, PARTIAL and author-disputed values are not candidates.
- Some of these are graded beside as named sensitivity rows (§3.3); those rows enter no word.

**2.2 Empty slot.** If a slot has no candidate, the slot is NOT EVALUABLE, and so is the census and every word.

**2.3 Two or more candidates.**
- **Consistent:** every pair satisfies |a − b| < 2 · hypot(σ_a, σ_b). The slot is then the inverse-variance mean, with
  σ = (Σ w)^−1/2 × max(1, sqrt(χ²/dof)).
- **Inconsistent:** otherwise. The slot is a **BRACKET**, and each candidate is a separate end, carrying its own value and
  error.
- **Shapes** (functions, not numbers) are never averaged. Two halo-free shapes form a BRACKET.

**2.4 Pairing.** A bulge defined as an excess over a stated disc goes only with that disc. So Lian's bulge pairs with
Lian's shape L only. Valenti's bulge pairs with any shape, through the overlap rule §2.5.

**2.5 Bar / disc overlap (Valenti only).** Valenti's 2.0e10 has already had its own uniform 18 % disc removed.
- **The region.** Viewed from the Sun at the record's R0 = 8.122 kpc: |l| < 10°, |b| < 9.5°, heliocentric distance
  d ∈ [R0/2, 2 R0]. The distance window is the ±1.5 mag red-clump window. It is our inference, stated, since Valenti
  counts the whole line of sight.
- **D** = the model disc's mass in that region, for the census's own shape and Σ_sun.
- **Valenti's own subtracted disc** is 0.18 / 0.82 × 2.0e10 = 0.4390e10 (inference: equal mass per counted star).
- **Mb_eff** = 2.0e10 − (D − 0.4390e10). This is negative-safe: if D < 0.439e10, the difference is added back.
- **σ_ov** = 0.5 |D − 0.4390e10|.
- Lian's bulge gets no correction, because its subtraction is its own disc's extrapolation.

**2.6 Content basis: stars + remnants + brown dwarfs.**
- Lian's numbers (Σ_sun and bulge) exclude brown dwarfs. They are multiplied by 1 + f_BD, with f_BD = 1.2 / 32.2 = 0.03727
  (McKee's own BD / non-BD ratio).
- The BD term carries McKee's 30 % error, added in quadrature.
- McKee and Valenti already count brown dwarfs and remnants, so they are unchanged.

**2.7 What §2.1–2.6 give on the audited labels** (fixed here; the numbers are computed in Stage 3):

| slot | candidates | rule outcome |
|---|---|---|
| Σ_sun | McKee 33.4 ± 3; Lian-Gaia 31.563 × 1.03727, σ = hypot(2.813 × 1.03727, 0.3 × 0.03727 × 31.563) | the §2.3 test decides (expected: consistent, so IVW) |
| shape | L (Lian measured), E (single exponential, R_d 2.64 ± 0.13, Licquia & Newman 2016; Lian Table 1 vertical, as F and L in MWC1) | BRACKET (shapes) |
| bulge | Valenti 2.0 ± 0.3 (on L and E, via §2.5); Lian 0.673 × 1.03727, σ = hypot(0.147 × value, BD term) | the §2.3 test decides on (Valenti's Mb_eff on L) vs Lian. If consistent: IVW on L, Valenti alone on E. If inconsistent: BRACKET. |
| F shape | no measuring source | not a candidate; sensitivity row only |
| APOGEE Σ (43.218 × 1.03727) | disputed by its authors | not a candidate; sensitivity row only |
| Flynn 35.5 | UNCLEAR | not a candidate; sensitivity row only |
| Bovy & Rix 38, Portail, BHG, McMillan X | HALO-DEPENDENT | excluded (MWC1 already graded them) |

**2.8 Corners.** The census is graded at every combination of the bracketed slots that §2.4 allows.
- If both shape and bulge are bracketed:
  - **H1** = (L, Lian bulge)
  - **H2** = (L, Valenti)
  - **H3** = (E, Valenti)
- (E, Lian) is not allowed by §2.4.
- If the bulge is consistent, the corners are (L, IVW bulge) and (E, Valenti).

**2.9 Mass and error.**
- **M** = analytic disc mass (R = 0 to 60 kpc, as MWC1) + Mb_eff. The census enters as s = M / 5.43e10 (MWS1's convention).
  Gas is McMillan's HI + H2, unchanged.
- **Independent part:** σ_ind = hypot(M_disc · σ_Σ / Σ, σ_bulge, σ_ov, σ_Rd).
  - σ_Rd applies to E only: half the difference of M_disc at R_d = 2.64 ± 0.13, carried through D and Mb_eff.
- **Correlated systematic:** σ_corr = 0.04 M. This is a coherent mass-function low-end and remnant (initial–final mass)
  term that every count-based source shares (Kroupa/Maraston in Lian, Zoccali in Valenti, McKee's fractional errors). It is
  added linearly across components, so it is 4 % of the total.
- **Total:** σ = hypot(σ_ind, σ_corr).

## 3. Grades

**3.1 G12, through MWC1's machinery unchanged.**
- MWC1's `mwc1_common` density hook is imported read-only. The E shape is added in `run/mwh1_shapes.py` as a
  unit-Σ-at-R0 exponential with Lian's vertical, the same construction as MWC1's L and F.
- MWS1's `mws1_tab.py` and `mws1_rows.py` are executed read-only.
- **Headline:** G12's band convention (σ of §2.9). **Beside it:** the point word (σ = 0.001 M).
- **Word per corner and footing:**
  - **FAILS** if any MWB1 row is EXCLUDED.
  - Otherwise, from LFL1's Δ = chi2_halo − chi2_formB:
    - **ON THE KNIFE EDGE** if |Δ + 9| < 1.0, i.e. Δ in (−10, −8). That is roughly ±0.2e10 in M at MWC1's band slope.
    - **PASSES** if Δ ≥ −8.
    - **FAILS** if Δ ≤ −10.
- **Census G12 word per footing:**
  - **G12 ON THE HALO-FREE CENSUS PASSES / FAILS / ON THE KNIFE EDGE** if every corner gives that word.
  - Otherwise **BRACKETS THE FLIP**, with the corners named.

**3.2 Direct a0, by FTG1's recipe.**
- `mws1_rows.py` is run through its FTG1(iii) block, cut before MWR1.
- Per corner and scan: KDR4 log a0, then the CFG493 combination.
- On FTG2's convention (the canonical scan), z is taken against log10 of each footing's a0, from `ftg2.py`'s LA via
  `ftg2.json`. The alt scan is printed beside.
- **Per corner:** the nearer footing.
- **Census direct-a0 word:** **<footing> NEARER AT EVERY CORNER**, or **SPLIT**.

**3.3 Sensitivity rows** (G12 only, beside, in no word):
- S1 = (L, Valenti, APOGEE Σ);
- S2 = (L, Valenti, Flynn Σ 35.5, ± 9 % as MWC1);
- S3 = (F, Valenti, slot Σ).

**3.4 The footing word.**
- **SETTLES: <f>** if the census G12 word is PASSES on f and FAILS on the other footing, AND the direct a0 is f-nearer at
  every corner.
- **BRACKETS THE FLIP** if the census G12 word on either footing is BRACKETS THE FLIP.
- **DOES NOT DISCRIMINATE** otherwise. The case is named: both pass, both fail, a knife edge, or G12 and direct a0 disagree.
- One plain sentence in RESULT says which of these it is.

## 4. Controls (all must pass before any word is read)

| id | check |
|---|---|
| C0 | `run/tab_mcm.json` is byte-identical (sha256) to MWC1's `run/tab_mcm.json` |
| C1 | MWC1's four flips are reproduced through MWH1's runner. Rerun the bracketing point tags P_mcm_4.15/4.20, P_mcm_3.65/3.70, P_lian_4.60/4.65, P_lian_4.00/4.05 (MWC1 specs, g12 step). Each Δ must equal MWC1's `out/<tag>/rows.json` to 1e-9. The crossings, recomputed by MWC1's linear interpolation from the rerun Δ's, must equal 4.1647 / 3.6921 / 4.6043 / 4.0326e10 to 1e6 Msun. |
| C2 | MWC1 rows R_McK_L_Val and R_Lian_L_Lia (MWC1 specs, band) are rerun: Δ equals MWC1's to 1e-9 and the words are equal, both footings |
| C3 | FTG2's N3 direct-a0 line: tag N3 (McMillan shape, MWS1 census 3.845e10) on the rows step. Its two `FTG1(iii)` lines must be byte-identical to MWS1 `run/N3/rows.out`, which gives canonical combined log a0 −9.9480 ± 0.0611, a0 1.127e-10. |
| K3 | every composite tag's tab Σ11_baryon(R0) at s1 equals its own density, computed directly, to 1e-4 relative (MWC1's K3 formula) |
| KE | the E shape's numeric disc mass equals 2π Σ0 R_d² e^(R0/R_d) to 1e-5 relative |
| K6 | MWS1's census check passes inside every run |
| MUTATE | tag `M_H2` = corner H2 (or the first corner if H2 does not exist) with the hook skipped. K3 must FAIL on it: DETECTED. |
| Lean | `MWH1.lean`: every corner word as `decide` over integer Δ × 100 and the census and footing words, exit 0. `MWH1_MUTATE.lean` claims corner H1 (the lowest-mass corner) canonical PASSES, and must exit ≠ 0. |

## 5. By-hand expectations (written before any number; not gates)

| item | expected |
|---|---|
| Σ_sun slot | consistent; IVW about 33.0 ± 2.1 |
| bulge test | inconsistent (Valenti's Mb_eff about 1.8–2.0 against Lian about 0.70 ± 0.10, about 4σ), so BRACKET |
| H1 (L, Lian) | M about 2.7e10, close to MWC1's R_McK_L_Lia (2.68): G12 FAILS on both footings (Δ about −21 / −15) |
| H2 (L, Valenti) | M about 3.8–4.1e10: alt PASSES; canonical FAILS or ON THE KNIFE EDGE (MWC1's L+Val rows: −10.5 to −9.0) |
| H3 (E, Valenti) | M about 4.6–5.2e10 with an inner-heavy disc (like X, which passed everywhere): PASSES on both |
| census G12 | BRACKETS THE FLIP on both footings |
| direct a0 | H1 about 1.3e-10 (alt nearer), H2 about 1.13e-10 (alt), H3 about 1.0e-10 (possibly canonical nearer), so likely SPLIT |
| footing word | **BRACKETS THE FLIP**: the published halo-free record cannot pick between Lian's and Valenti's inner Galaxy |

## 6. Files (Stage 3)

- `run/mwh1_shapes.py`: E shape added to MWC1's hook.
- `run/mwh1_census.py`: the §2 rule, written to `mwh1_inputs.json`.
- `run/mwh1_run.py`: the runner.
- `run/run_all.sh`
- `run/mwh1_grade.py/.json/.out`
- `MWH1.lean`, `MWH1_MUTATE.lean` and their `.out` files
- `README.md`, `RESULT.md`
- Any departure is committed alone, dated, before the number it touches.
