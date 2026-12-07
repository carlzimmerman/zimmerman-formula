# MWH1 RESULT: one halo-free Milky Way stellar census, graded

- Criteria: `MWH1_CRITERIA.md` with the Stage 1 audit `PROVENANCE.md`, committed alone first (local 7f1de02be1 / origin
  90c978ef7c). One run per tag, 22 tags, no departures.
- kappa = 1/2 and 5.41 are FITTED. Footings are never pooled (canonical a0 9.362e-11, alt 1.131e-10 m/s²). Form B, rule 6
  and P9 stay ADOPTED. No dark-matter particle.
- **Adopts nothing.** GTL1's G12 word and FTG2's footing word change only by the owner's dated decision.

## Verdict

**FOOTING WORD: BRACKETS THE FLIP.** The published halo-free record does not settle the footing.
- It holds two inner-Galaxy masses 4.1σ apart: Lian+2025's 0.70e10 and Valenti+2016's 2.0e10.
- On Lian's, G12 FAILS on both footings.
- On Valenti's, G12 PASSES on alt and sits ON THE KNIFE EDGE on canonical (L shape); it PASSES on both in the E shape.
- The direct a0 lands nearer alt on every halo-free corner (1.05–1.38e-10). By the frozen rule that does not settle the
  footing, because G12 brackets.

| word | canonical | alt |
|---|---|---|
| G12 on the halo-free census | **BRACKETS THE FLIP** (H1 FAILS, H2 ON THE KNIFE EDGE, H3 PASSES) | **BRACKETS THE FLIP** (H1 FAILS, H2 PASSES, H3 PASSES) |
| direct a0 (CFG493 + KDR4, FTG2's canonical-scan convention) | not nearer at any corner | **ALT NEARER AT EVERY CORNER** |

## 1. The census (criteria §2 applied to `PROVENANCE.md`)

| slot | candidates (halo-free, adopted by their authors) | rule outcome | value used |
|---|---|---|---|
| Σ_sun (stars + remnants + BD, all z) | McKee+2015 33.4 ± 3.0 (HALO-FREE); Lian+2025 Gaia 31.563 × 1.03727 (BD added) = 32.74 ± 2.94 (HALO-FREE) | 0.16σ apart, CONSISTENT, so IVW (χ² 0.025) | **33.06 ± 2.10 Msun/pc²** |
| disc shape | L: Lian+2025 measured, non-parametric (HALO-FREE); E: exponential R_d 2.64 ± 0.13, Licquia & Newman 2016 (HALO-FREE, photometric only) | two shapes, so BRACKET | L, E |
| bulge / bar | Valenti+2016 2.0 ± 0.3 (HALO-FREE, already disc-subtracted); Lian+2025 0.673 × 1.03727 = 0.698 ± 0.103 (HALO-FREE) | Valenti on L, after overlap, is 2.011 ± 0.300 against Lian 0.698 ± 0.103: **4.14σ apart, INCONSISTENT, so BRACKET** | 0.698 (L only) / Valenti Mb_eff |
| bar / disc overlap (§2.5) | model disc in Valenti's region vs Valenti's own subtracted 0.439e10 | L: D 0.428e10, Mb_eff **2.011e10** (σ_ov 0.005); E: D 0.877e10, Mb_eff **1.562e10** (σ_ov 0.219) | |
| remnants / brown dwarfs | all sources count remnants; Lian's numbers lack BD | × (1 + 1.2/32.2) on Lian's Σ and bulge | |
| excluded | Flynn 35.5 (UNCLEAR), APOGEE 43.2 (disputed by its authors), F shape (no measuring source), Bovy & Rix 38, Portail, BHG, McMillan (HALO-DEPENDENT) | sensitivity rows S1–S3 only | |

**Corners** (M = analytic disc + Mb_eff; σ = hypot(σ_ind, 4 % correlated)):

| corner | shape + bulge | M_disc | bulge | **M* ± σ (1e10 Msun)** | σ parts (Σ / bulge / overlap / R_d / correlated, 1e10) |
|---|---|---|---|---|---|
| **H1** | L + Lian | 1.988 | 0.698 | **2.686 ± 0.195** | 0.126 / 0.103 / 0 / 0 / 0.107 |
| **H2** | L + Valenti | 1.988 | 2.011 | **3.999 ± 0.363** | 0.126 / 0.300 / 0.005 / 0 / 0.160 |
| **H3** | E + Valenti | 3.139 | 1.562 | **4.701 ± 0.468** | 0.199 / 0.300 / 0.219 / 0.075 / 0.188 |

The census is therefore **M* = 2.69–4.70e10 Msun**, a bracket set by the inner Galaxy. The local column is settled (33.06 ±
2.10). The bulge is not.

## 2. G12 (MWC1's machinery; band convention headline, point word beside)

| corner | footing | Δ (band) | MWB1 | word | point Δ / word |
|---|---|---|---|---|---|
| H1 | canonical | −20.96 | EXCLUDED P2_V20, P2_Vc_R0 | **FAILS** | −22.46 FAILS |
| H1 | alt | −14.69 | EXCLUDED P2_Vc_R0 | **FAILS** | −15.76 FAILS |
| H2 | canonical | **−8.97** | none | **ON THE KNIFE EDGE** (passes the −9 line by 0.03) | −12.52 FAILS |
| H2 | alt | −5.04 | none | **PASSES** | −7.91 PASSES |
| H3 | canonical | −1.38 | none | **PASSES** | −4.22 PASSES |
| H3 | alt | +0.44 | none | **PASSES** | −1.54 PASSES |

- **Where the flip sits.** On both footings the flip lies between H1 and H2, inside the bulge bracket. In Lian's shape the
  point flips are 4.60e10 (canonical) and 4.03e10 (alt), from MWC1, reproduced here.
- **H2 against MWC1's R_McK_L_Val.** H2 is MWC1's R_McK_L_Val rebuilt under MWH1's rules (Δ −10.12 there, −8.97 here):
  - Σ is 33.06 against 33.4.
  - The overlap correction is Valenti's own region, not a cylinder: +0.12e10.
  - Lian's BD is added.
  - The frozen 4 % correlated term raises the band top, from 4.25 to 4.36e10.

  The knife edge is therefore the error budget's to decide, not the central mass's: the point word is FAILS (−12.52).
- **Sensitivities** (no word):
  - S1 (APOGEE Σ, 4.56e10): PASSES, −5.04 / −2.70.
  - S2 (Flynn Σ 35.5, 4.11e10): PASSES, −7.62 / −4.03.
  - S3 (flat inner disc, 3.62e10): FAILS, −32.0 / −31.2.

## 3. Direct a0 (FTG1's recipe: KDR4 on the census, combined with CFG493)

| corner | KDR4 log a0 | combined log a0 | **a0 (m/s²)** | z vs canonical | z vs alt | nearer | kappa_can / kappa_alt |
|---|---|---|---|---|---|---|---|
| H1 | −9.7191 ± 0.0749 | −9.8613 ± 0.0596 | **1.376e-10** | +2.81 | +1.43 | alt | 0.735 / 0.609 |
| H2 | −9.8301 ± 0.0760 | −9.9335 ± 0.0602 | **1.165e-10** | +1.58 | +0.22 | alt | 0.622 / 0.517 |
| H3 | −9.9016 ± 0.0763 | −9.9787 ± 0.0603 | **1.050e-10** | +0.83 | −0.54 | alt | 0.561 / 0.465 |

- Canonical-scan values are shown; the alt scan agrees to 0.0014 dex (`run/mwh1_grade.out`).
- For comparison (FTG2): McMillan's halo-fitted census gives 9.64e-11 (canonical nearer), and N3 gives 1.127e-10.
- **On every halo-free corner the direct a0 is nearer alt.** The canonical lean of the direct a0 appears only on the
  halo-fitted McMillan census, as FTG2 found. At H1, canonical sits 2.8σ away.

## 4. Controls (`run/mwh1_grade.out`): 9 / 9 pass

| check | result |
|---|---|
| C0 | `tab_mcm.json` sha256 equals MWC1's |
| C1 | MWC1's flips reproduced exactly: 4.1647 / 3.6921 (McMillan shape), 4.6043 / 4.0326e10 (Lian shape); 8 point tags, Δ to 1e-9 |
| C2 | R_McK_L_Val (−10.1225 / −6.0310) and R_Lian_L_Lia (−21.1306 / −14.8121) reproduced exactly |
| C3 | N3's FTG1(iii) lines byte-identical to MWS1: −9.9480 ± 0.0611, which is FTG2's N3 line, 1.127e-10 |
| K3 | all 11 composite tabs carry their own density at R0 (1e-4). H2 / QH2 are named as within 1 % of McMillan's shape at R0, as MWC1 names such rows. |
| KE | E disc mass numeric = analytic (−1.2e-10) |
| K6 | every run |
| MUTATE | `M_H2` (hook skipped): tab Σ11 43.81 against the expected 43.55, so K3 is **DETECTED**. Stated plainly: the margin is 0.6 %, because H2's Σ at R0 sits close to McMillan's. |
| Lean | `MWH1.lean`: 12 `decide` theorems (6 corner words, 2 census brackets, 3 direct-a0 orderings, controls), exit 0. `MWH1_MUTATE.lean` claims H1 canonical PASSES, exit 1. |

**By-hand expectations (criteria §5) against the result:**

| expectation | result |
|---|---|
| Σ consistent, about 33.0 ± 2.1 | 33.06 ± 2.10 ✓ |
| bulge about 4σ, BRACKET | 4.14σ ✓ |
| H1 FAILS both, about −21 / −15 | −20.96 / −14.69 ✓ |
| H2 alt PASSES; canonical FAILS or knife edge | PASSES / KNIFE EDGE ✓ |
| H3 PASSES both | ✓ |
| census BRACKETS on both footings | ✓ |
| direct a0 likely SPLIT, H3 canonical-nearer | **✗: alt nearer at every corner** (H3 1.05e-10, z +0.83 / −0.54) |

## 5. What would settle it

The open slot is the inner-Galaxy stellar mass above the disc: Lian's 0.70e10 against Valenti's 2.0e10.
- They are two halo-free star-count measurements, each with a stated disc subtraction. Neither paper addresses the other.
- Lian gives no inner-4-kpc completeness statement.
- Valenti's mass function is one NICMOS field at (0, −6°).
- **A third halo-free inner-Galaxy count would decide it.** For example, a red-clump or Mira census with its own mass
  function, or APOGEE / Gaia inner annuli with a stated completeness. Anything at or above about 1.8e10 makes G12 pass alt;
  canonical additionally needs the knife edge resolved.
- The local column is no longer the issue.

## Limitations (stated)

- **Gas** is McMillan 2017 HI + H2 throughout (CFG514), not varied.
- **Bulge shape.** The bulge sits in the record's Binney & McMillan shape; the bar is not modelled as a bar.
- **Valenti region.** The distance window [R0/2, 2R0] and the 0.439e10 own-disc figure are our inferences (criteria §2.5).
- **Σ_sun** is assigned at the record's R0 = 8.122.
- **Only G12 and the direct a0 are graded.** KZD1, MWR1 and FTG2's tally are not re-run.
- **The 4 % correlated term** is a frozen choice, and it decides H2's canonical knife edge.

## Files

- `MWH1_CRITERIA.md`, `PROVENANCE.md`
- `MWH1.lean` / `MWH1_lean.out`, `MWH1_MUTATE.lean` / `MWH1_MUTATE_lean.out`
- `run/`:
  - `mwh1_shapes.py`: shape E plus the Valenti-region integral
  - `mwh1_census.py/.out`, `mwh1_inputs.json`
  - `mwh1_run.py`: MWC1's hook read-only, MWS1's drivers read-only
  - `run_all.sh`
  - `mwh1_grade.py/.json/.out`
  - `out/<tag>/rows.json|rows.out`
  - `tab_<tag>.json|.out` (22 tags), `tab_sha256_manifest.txt`
  - `logs.tar.gz`
