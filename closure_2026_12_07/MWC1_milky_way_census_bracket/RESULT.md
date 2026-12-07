# MWC1 RESULT: the Milky Way census bracket for G12

- Criteria: `MWC1_CRITERIA.md`, committed alone first (local 607b2fd6c4). One run per tag, 284 tags, no departures.
- kappa = 1/2 and 5.41 are FITTED. Footings are never pooled. Rule 6 and P9 stay ADOPTED. No dark-matter particle.
- **Adopts nothing.** GTL1's G12 word stays PASSES until the owner decides.

## Verdict

**1. Where G12 flips.** Point census (σ = 0.001 M); LFL1's Δ = chi2_halo − chi2_formB crosses −9 at:

| shape | canonical M*_flip | alt M*_flip |
|---|---|---|
| McMillan's | **4.165e10** | **3.692e10** |
| Lian's (MWS2) | **4.604e10** | **4.033e10** |

- Below these masses the predicted LCDM halo is preferred, so G12 FAILS. Above them, G12 PASSES.
- Under the point convention, MWB1 rows are excluded only below about 3.75e10 (McMillan's shape) and 3.35e10 (Lian's).
  That is well below every flip, so LFL1 alone sets the flip.
- Δ is close to linear in M: about +9 per 1e10 in McMillan's shape and +6.5 per 1e10 in Lian's.

**2. Why L2 fails and N3 passes.** Under G12's band convention, form B takes the top of the census band, so a band census
reads like a point census at M + σ.
- L2: band top 4.146e10, in **Lian's shape**. That is below Lian's canonical flip of 4.60, so it FAILS (−12.06), and above
  Lian's alt flip of 4.03, so alt passes.
- N3: band top 4.19e10, in **McMillan's shape**. That is just above McMillan's canonical flip of 4.165, so it passes by 0.19.
- **The gap between the two is mostly shape, not mass.** At the same mass, Lian's flatter-then-steeper disc costs canonical
  about 0.44e10 of extra stars before it passes.

**3. Census rows (65; band word is the headline).**
- Canonical: **25 / 65 pass**. Alt: **32 / 65 pass**.
- Every McMillan-shape (X) row passes on both footings, including X + Lian's bulge (3.74–4.87e10).
- Every flat-inner-disc (F) row fails on both footings, by a wide margin: Δ −38 to −80, and −18 to −23 even with
  Portail's inner disc added (4.40–4.85e10).
- Lian-shape (L) rows split by bulge:
  - Lian's own bulge (0.673e10) fails everywhere;
  - Valenti or Portail bulges pass alt;
  - canonical passes only from Σ_sun ≥ 35.5 with Valenti, or from Σ_sun ≥ 38 with Portail.

**4. Halo-free rows** (Σ_sun and bulge from star counts, shape L or F: 16 rows, 4 on the disputed APOGEE normalisation).

| footing | ANY HALO-FREE ROW PASSES | rows | UNDISPUTED (APO excluded) |
|---|---|---|---|
| canonical | **YES** | R_Fly_L_Val, R_APO_L_Val | **YES, but on a knife edge:** R_Fly_L_Val (Flynn 35.5 + Lian shape + Valenti 2.0), Δ −8.96, i.e. passes by **0.04**; its point word is FAILS (−12.27) |
| alt | **YES** | R_Lian_L_Val, R_McK_L_Val, R_Fly_L_Val, R_APO_L_Val | **YES:** Lian / McKee / Flynn + Lian shape + Valenti, margins 2.73 / 2.97 / 3.85 |

- **Plainly:**
  - On alt, the Milky Way G12 pass survives on a census built only from halo-free published parts: Lian's measured shape, a
    star-count local column and Valenti's star-count bulge, about 3.8–4.0e10.
  - On canonical it does not, except for one row that clears the gap by 0.04 in chi2. That is about 6e7 Msun of stars, far
    inside every bookkeeping uncertainty below.
  - The halo-inclusive census parts are what carry canonical: McMillan's disc scale lengths, Portail's bar, and Bovy & Rix's
    38.

## Neon's reading, checked

- **"Star counts (5.27e10) are pushed up by an inward exponential; Lian's 2.61e10 is pulled down by a low giant-calibrated
  Σ_sun; reaching 2.61 needs Σ_sun ~22–25": NOT SUPPORTED.**
  - Lian's own Σ at 8.2 kpc is 31.7, within 5 % of McKee's 33.4.
  - Lian's low total comes from Lian's bulge (0.673e10 against Valenti's 2.0e10) and its steep outer disc (h 2.1 kpc), not
    from a low local column.
  - The L-shape rows show it: L + Lian's bulge gives 2.58 (Lian Σ) to 2.81e10 (Flynn Σ). L + Valenti gives 3.80–4.02e10.
- **Neon's own bracket, 3.13–3.41e10** (flat inner disc + exponential R_d 2.6, normalised to 33.4 or 35.5, bar 1.8 or
  2.0e10): reproduced by the F rows, 3.11–3.38e10. **Every such row FAILS on both footings**, Δ −38 to −44. The reason is the
  empty disc inside 3.5 kpc, not the total mass: F rows fail at every mass in the bracket, and at 4.4–4.85e10 too (PorD rows,
  −18 to −23). The "side of flip" label printed for F rows against the Lian-shape flip therefore does not apply to them; the
  F shape has no flip inside 2.4–6.0e10.
- **Neon's bookkeeping checks** arrived after the freeze, so they are information here:
  - **(1) Remnants and brown dwarfs.**
    - McKee 33.4 includes white dwarfs 4.9 + brown dwarfs 1.2.
    - Flynn 35.5 includes white dwarfs 5.4 + brown dwarfs 1.8.
    - Lian's Fig. 2 totals are living stars + remnants.
    - Bovy & Rix 38 is a dynamical column (everything).
    - Valenti 2.0 is stars + remnants.

    So every Σ_sun and bulge used here counts remnants. None is a giant-only conversion; Lian's is giant-calibrated and then
    converted to a total including remnants by the paper itself.
  - **(2) Bar/bulge overlap with an inward disc.**
    - Valenti and BHG on shapes X and L already had the disc inside 1.4 kpc subtracted: 0.11–0.15e10 (L), 0.31–0.43e10 (X).
    - The disc's mass inside 3.5 kpc is 0.50–0.56e10 (L) and 1.19–1.33e10 (X).
    - So at most a further 0.4e10 (L) or 0.9e10 (X) could be double counted if a bulge mass also covered 1.4–3.5 kpc.
      Valenti's region does not (|l| < 10°); Portail's 1.88e10 excludes its own inner disc but includes the long bar (0.54).
    - Sensitivity, from the band-convention slope of about 5 in Δ per 1e10:
      - the halo-free alt passes (margins 2.7–3.9) survive removing even the full 0.4e10;
      - the canonical knife-edge row does not survive any such correction.
    - Not re-run; this is arithmetic on the graded slope.

## Controls (`run/mwc1_grade.out`): 12 / 12 pass

| check | result |
|---|---|
| C0 | mcm reproduces MWS1's `tab_mcm.json` and G12 numbers exactly |
| C1 | N1 (−19.81 / −13.98) and N3 (−8.81 / −5.64) reproduce MWS1 exactly |
| C2 | L1 (−19.80 / −13.87) and L2 (−12.06 / −8.46) reproduce MWS2 exactly |
| K0 | copied McMillan discs + bulge = CFG514 `rho_stars_only`, max relative difference 2.2e-16 |
| K1, K2 | the composite path with McMillan's own and Lian's own components gives mcm's and L1's G12 numbers (1e-6) |
| K3 | all 132 composite tabs carry their own density at R0 (Σ11 to 1e-4) |
| K6 | passes in every run |
| MUTATE | `C_MUTATE` (hook skipped) gives 38.28 against an expected 43.92, so K3 catches it: **DETECTED** |
| Lean | `MWC1.lean`: 135 `decide` theorems (130 row words, 4 flip brackets, controls), exit 0. `MWC1_MUTATE.lean` claims halo-free R_Lian_L_Lia canonical PASSES and fails, exit 1. |

K3 names 5 rows (each with its point twin, plus K1) whose Σ11 at R0 lies within 1 % of McMillan's shape; as frozen, they are
named and do not fail K3.

**By-hand expectations (criteria §5) against the result:**

| expectation | result |
|---|---|
| McMillan canonical flip 4.0–4.2e10 | 4.165 ✓ |
| McMillan alt flip 3.5–3.9e10 | 3.692 ✓ |
| Lian canonical flip 4.4–4.9e10 | 4.604 ✓ |
| Lian alt flip 4.0–4.15e10 | 4.033 ✓ |
| X rows mostly pass | all pass ✓ |
| F rows mostly fail, except PorD | **all fail, PorD included** ✗ |
| halo-free L + Val pass alt | ✓ |

## Limitations (stated)

- **Gas** is McMillan 2017's HI + H2 in every row, not varied.
- **Bulge shape.** Every bulge sits in the record's Binney & McMillan shape (r_cut 2.1 kpc). The long bar is not modelled as
  a bar.
- **Σ_sun** is assigned at the record's R0 = 8.122. Lian's paper uses 8.2, so R_Lian_L_Lia (2.58e10) sits 2 % below MWS2 L1
  (2.64e10).
- **Flynn's** 35.5 has no printed error; McKee's 9 % was adopted as frozen. Lian's bulge has no printed error (0).
- **Only G12 is graded.** KDR4, FTG1, KZD1 and MWR1 are not re-run on these rows.
- **Not committed:** the 284 tab files (about 94 MB). Their sha256 values are in `run/tab_sha256_manifest.txt`, and the
  controls' tabs are committed. `./run_all.sh` rebuilds all of them in about 25 minutes. Every graded number is in
  `run/out/<tag>/rows.json` and `run/mwc1_grade.json`.

## Files

- `MWC1_CRITERIA.md`
- `MWC1.lean` / `MWC1_lean.out`, `MWC1_MUTATE.lean` / `MWC1_MUTATE_lean.out`
- `run/`:
  - `mwc1_common.py`: the density hook. It generalises MWS2's hook and imports MWS2's `lian_profile.py` read-only.
  - `mwc1_inputs.py/.json`: the census table, sources and halo-free flags.
  - `mwc1_run.py`: it executes MWS1's `mws1_tab.py` and `mws1_rows.py` (cut at its KDR4 block) read-only.
  - `run_all.sh`
  - `mwc1_grade.py/.json/.out`
  - `out/<tag>/rows.json|rows.out`
  - control tabs `tab_{mcm,N1,N3,L1,L2,K1_X_mcm,K2_L_lian,C_MUTATE}.json`
  - `tab_sha256_manifest.txt`
  - `logs.tar.gz`
