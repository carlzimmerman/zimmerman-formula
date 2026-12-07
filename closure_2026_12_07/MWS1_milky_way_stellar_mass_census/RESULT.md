# MWS1 RESULT: the Milky Way rows on a halo-free stellar census

Criteria `MWS1_CRITERIA.md` (committed alone: local bd7ae6c169, origin bf4c6bb122). One run per census; departure D1
(POST-RESULT, information only) in `MWS1_DEPARTURE_D1_POST_RESULT.md`. kappa = 1/2 and 5.41 FITTED; footings never
pooled; Rule 6 and P9 stay ADOPTED. **Adopts nothing.** No registered label or gate word changes here; GTL1's G12 word
stays PASSES until the owner decides otherwise.

## Verdict

**The Milky Way words depend on the stellar mass, and the halo-free censuses disagree with each other by a factor of two.**
- **Star-count components, N2 (5.27e10):** every row HOLDS except MWR1 reading A.
- **Lian+2025 total, N1 (2.61e10):** every row FLIPS except FTG1 alt and MWR1's kernel row. G12 then FAILS on both
  footings: the LCDM halo, predicted in advance on the same lighter baryons, is preferred by Delta chi2 -19.8
  (canonical) and -14.0 (alt).
- **Local anchor, N3 (3.85e10):** G12 holds, but canonical sits 0.19 short of the -9 gap. KDR4 canonical flips.

## 1. McMillan 2017 is not a halo-free census

- His disc normalisations are fitted jointly with an NFW halo.
- He uses a Moster, Naab & White 2013 abundance-matching prior on M* given the virial mass (quote: "We take as a prior
  the relationship between the total stellar mass" ... "and the virial mass").
- His model puts Sigma*(R0) at 47.2 Msun/pc^2 in the record's density functions. Star counts give 31.6 to 35.5.
- **DR4LA1 filed McMillan 2017 as N; it is L** (an LCDM abundance-matching prior enters M*). DR4LA1 is not edited here.

## 2. Controls (`run/mws1_grade.out`): 7 / 7 pass

- **C0:** CFG553 re-run at McMillan's list equals the sealed JSON exactly.
- **K1-K5:** every row's committed number at McMillan's mass is reproduced:
  - LFL1: 7.72 / 7.24 / -0.48 and 7.01 / 7.24 / +0.23;
  - KDR4: 0.5800 / 0.4825, with identical envelopes;
  - FTG1: kappa 0.5148 / 0.4281;
  - KZD1: predictions sha256 11ff66f7..., byte-identical, with all labels and K_z = 72.00;
  - MWR1: words and medians.
- **K6:** each census tab carries its own s list and stellar mass.
- **MUTATE 1** (census substitution skipped): K6 fails, exit 1, **DETECTED**.
- **Lean:** `MWS1.lean` 47 `decide` theorems, exit 0. `MWS1_MUTATE.lean` (G12 canonical PASSES on N1, -1981 > -900) exit 1.

## 3. The rows

Censuses N1 / N2 / N3 have s centres 0.480 / 0.970 / 0.708 in units of McMillan's stars. McMillan's shape is kept.

| row | committed | N1 Lian+2025 2.61e10 | N2 components 5.27e10 | N3 local anchor 3.85e10 | MWS1 word |
|---|---|---|---|---|---|
| G12 canonical | PASSES | **FAILS**: LFL1 form B 47.44 vs halo 27.63 (1.01e12), Delta -19.81 PREDICTED HALO PREFERRED; MWB1 P2_slope_15_27.5 and P2_Vc_R0 FRAMEWORK-EXCLUDED | PASSES, Delta -0.56 | PASSES, Delta -8.81 (gap -9) | DEPENDS (flips on N1) |
| G12 alt | PASSES | **FAILS**: 41.61 vs 27.63, Delta -13.98; same two MWB1 rows EXCLUDED | PASSES, +0.14 | PASSES, -5.64 | DEPENDS (N1) |
| KDR4 canonical | 1/2 INSIDE | **OUTSIDE**: kappa_best 1.045, envelope 0.790-1.388 | INSIDE: 0.5925, 0.480-0.740 | **OUTSIDE**: 0.7575, 0.598-0.960 | DEPENDS (N1, N3) |
| KDR4 alt | 1/2 INSIDE | **OUTSIDE**: 0.865, 0.655-1.150 | INSIDE: 0.4925, 0.398-0.613 | INSIDE: 0.6275, 0.495-0.795 | DEPENDS (N1) |
| FTG1 (iii) canonical | within 2 sigma (+0.21) | **OUTSIDE**: kappa 0.694, +2.17 sigma | 0.524, +0.34 | 0.602, +1.32 | DEPENDS (N1) |
| FTG1 (iii) alt | within 2 sigma (-1.14) | 0.576, +0.94 | 0.435, -1.04 | 0.499, -0.02 | **HOLDS** |
| KZD1 canonical | NO VERDICT / LEVEL on every row | **MW12 vector NOT DIAGNOSTIC (tracer dependent)**: bright tracer reads EXCLUDED (vertical) / PREDICTED HALO PREFERRED, faint reads NO VERDICT / LEVEL; RM-v chi2 15.9 vs halo 7.6-8.8 (9 cells). Scalars and H unchanged | all labels as committed | all labels as committed | DEPENDS (N1) |
| KZD1 alt | as canonical | the same vector flip (RM-v 14.5) | as committed | as committed | DEPENDS (N1) |
| MWR1 a0 reading A | DOES NOT SEPARATE | both footings outside 3 sigma (a0 3.8e-10, D1 wide grid) | **SEPARATES (canonical outside 3 sigma)**: 1.51e-10, z -3.49 / -2.11 | both outside 3 sigma (2.4e-10) | **FLIPS** |
| MWR1 a0 reading B | DOES NOT SEPARATE | both outside 3 sigma (3.3e-10) | holds: 1.21e-10, z -1.58 / -0.43 | both outside 3 sigma (2.0e-10) | DEPENDS (N1, N3) |
| MWR1 kernel alt | ALLOWS A t* DEPARTURE | holds | holds | holds | **HOLDS** |
| MWR1 kernel canonical | NO WORD (calibration) | not regraded (calibration carried) | | | not regraded |

**MWR1 reading A flips even on the heaviest halo-free census.** McMillan's band already put reading A's a0 at 1.43e-10
(canonical z -2.77). N2's centre of 0.97 adds enough to cross 3 sigma. Reading A is the galaxy kernel, read pointwise.

## 4. Read plainly

- **The record's Milky Way passes lean on McMillan's mass, and that mass is the heavy end.** It was fitted with an NFW
  halo under an LCDM abundance-matching prior.
- **A star-count disc extrapolated as one exponential (N2) keeps every DR4 Milky Way word except MWR1 reading A.**
- **Lian+2025's direct inner-profile measurement (N1) turns G12 into FAILS on both footings.** The LCDM halo predicted in
  advance, contracted on the same 2.6e10 stars, is preferred: the light baryons cost form B about 40 in chi2 and the
  halo about 20. N1 also pushes the kappa scan to about 1 (canonical) and 0.87 (alt), far from 1/2.
- **Limitation, stated in the criteria before the run:** N1 is Lian's total poured into McMillan's shape. That puts
  Sigma*(R0) at 22.6, below Lian's own 31.6. Lian's actual profile (flat inside 7.5 kpc, so less mass inside R0 and more
  near it) is not graded. N1 is the light bound of a normalisation-only test, not Lian's galaxy.
- **The local anchor (N3), which matches the counted Sigma* at R0, keeps G12 by 0.19 in chi2.** It flips the canonical
  kappa scan and both MWR1 a0 words.
- **This reverses the record's old "heavy disc" pressure.** CFG532 said RM-phi needs 6.3-7.2e10. Every halo-free census
  is at or below McMillan, so that need moves further out of reach.
- **KESC1** (information): in the escape-speed route kappa and M* trade along a -0.96 correlation. The census moves
  kappa along that kind of line, which is what the KDR4 rows show here.

## 5. Not done (follow-ups)

- Lian+2025's own density profile in CFG514's grid: the decisive N1-type test.
- FTG1's tally word, whose block B comes from DR4MJ1, not re-run.
- MWR1's calibration at the census bands.
- DR4LA1's McMillan line (N to L), which this lane records but does not edit.

## Files

- `MWS1_CRITERIA.md`, `MWS1_DEPARTURE_D1_POST_RESULT.md`
- `MWS1.lean` / `MWS1_lean.out`, `MWS1_MUTATE.lean` / `MWS1_MUTATE_lean.out`
- `run/`:
  - `mws1_inputs.py/.json`
  - `mws1_common.py`, `mws1_tab.py`, `tab_*.json/.out`
  - `mws1_rows.py`, `mws1_kzd1.py`, `mws1_mwr1_wide.py`
  - `mws1_grade.py/.json/.out`
  - per-census folders `mcm/`, `N1/`, `N2/`, `N3/` and `N1_MUTATE1/` (rows, KZD1 predictions and DR4 run, MWR1 run)
- Raw DR4 rows are read from `_external_data/kzd1_dr4/`, outside git, as KZD1 did.
