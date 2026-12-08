# MWK3 RESULT: the rotation curve and the vertical rows want different discs, for form B and for the halo alike

**In one line:** along MWH1's shape E at a fixed local column, G12's curve wants a longer disc than RKZ5's vertical-force
rows, for both models.

| | rotation curve | vertical rows |
|---|---|---|
| form B (RM-v) | R_d 2.64 ± 0.14 (bulge V) and 2.41 ± 0.11 (bulge Li), canonical; 2.60 and 2.39 alt | 2.03–2.16 |
| predicted halo | 2.81 ± 0.18 and 2.43 ± 0.12 | 2.22 and 2.08 |

- **Form B's lane words:**
  - canonical V: DIFFERENT DISC (z +3.66);
  - canonical Li: DIFFERENT DISC (+3.37);
  - alt V: DIFFERENT DISC (+3.00, on the line);
  - alt Li: TENSION (+2.90).
- **The halo shows the same gap:** z +3.09 for bulge V and +2.92 for bulge Li.
- **G12 PASSES at every vertical disc:** Delta +0.27 / −6.64 / +4.51 / −0.74.
- The rotation discs sit on the star counts (2.64 ± 0.13).
- The disagreement is between the two data sets, or the modelling they share. It is not between the two models.

Run 2026-12-08, about 01:15 UTC.
- Criteria `FROZEN_CRITERIA.md`: commit 89ebe61f43, sha256 938ff308….
- Code `mwk3.py`: commit fb29537186, sha256 0f20495ce1d45009. It uses MWK2's route with form B's law.
- Curve: SB1 (G12's own). Data on disk only; no fetch.
- The lane was offered by the coordinating session after RKZ5 (origin b3fe6004c9) and claimed here.

kappa = 1/2 and 5.41 are FITTED. Footings are never pooled. Rule 6 and P9 stay ADOPTED. Self-built curve, point convention.
Nothing here says the data favour either model. **Adopts nothing; no gate word changes.**

## 1. Lane words (`mwk3.out`; E1, like for like: LFL1's RM-v against RKZ5's RM-v)

| footing, bulge | form B rotation disc | RKZ5 RM-v vertical | z | **word** | G12 at the vertical disc | G12 PASSES window |
|---|---|---|---|---|---|---|
| canonical, V | 2.641 ± 0.139 (chi2 min 12.4) | 2.10 ± 0.05 | +3.66 | **DIFFERENT DISC** | PASSES (Delta +0.27) | 1.9–2.9 |
| canonical, Li | 2.410 ± 0.109 (16.9) | 2.03 ± 0.03 | +3.37 | **DIFFERENT DISC** | PASSES (−6.64) | 1.9–2.4 |
| alt, V | 2.605 ± 0.140 (9.4) | 2.16 ± 0.05 | +3.0011 | **DIFFERENT DISC** (on the line) | PASSES (+4.51) | 2.0–3.0 |
| alt, Li | 2.388 ± 0.109 (12.2) | 2.06 ± 0.03 | +2.90 | **TENSION** | PASSES (−0.74) | 1.9–2.7 |

**Beside (no word).**

| | canonical V | canonical Li | alt V | alt Li |
|---|---|---|---|---|
| halo's rotation disc | 2.810 ± 0.184 | 2.433 ± 0.117 | 2.810 | 2.433 |
| RKZ5's halo | 2.22 ± 0.05 | 2.08 ± 0.03 | 2.22 | 2.08 |
| z | +3.09 | +2.92 | +3.09 | +2.92 |
| form B against star counts, z | +0.00 | −1.36 | −0.18 | −1.49 |
| form B against RKZ5's E2, z | +3.53 | +3.28 | +2.93 | +2.82 |

**With RKZ5's unrounded discs** (`rkz5_stage2.json`; information, the criteria froze the rounded values), z for form B:

| | canonical V | canonical Li | alt V | alt Li |
|---|---|---|---|---|
| E1 | 3.64 | 3.34 | **3.01** | 2.93 |
| E2 | 3.50 | 3.25 | 2.90 | 2.86 |

The halo's unrounded z is 3.12 / 2.95 (E1) and 3.06 / 2.91 (E2). Alt V is DIFFERENT DISC at E1 either way and TENSION at E2.

**G12 along the family.** Every row is in `mwk3.out`.
- Below about 1.9 kpc (masses above 7e10) an MWB1 row is EXCLUDED and G12 FAILS: form B's curve is too fast.
- At long discs the predicted halo wins: Delta ≤ −10 from 3.1 kpc (V, canonical) and from 2.7 kpc (Li, canonical).
- R_d 2.64 reproduces MWK2's point word for H3 exactly (canonical −3.57, alt −0.74).

## 2. Controls, twins, MUTATE: all pass

| check | result |
|---|---|
| C1: (V, 2.64) equals MWK2's law QH3 | table and Delta dev 0 |
| C2: masses against RKZ5 (8 points) | max dev 0.0045e10, e.g. V 2.0 → 6.384, Li 2.4 → 4.227 |
| C3: column held | ratio 1.00460–1.00469, so the grid column sits 0.46 % above 33.06, as RKZ5's 33.21 |
| C4: Vc(R0) falls strictly with R_d | PASS |
| twin T-R (form B truth from (V, 2.2)) | R_rot 2.206 ± 0.096 / 0.098: PASS |
| twin T-H (halo truth, information) | 2.206 ± 0.105: PASS |
| MUTATE (R_d override skipped) | column ratio 1.364 at 2.0, 0.933 at 3.0, so C3 FAILS: **bites** |

Lean: `MWK3.lean` exits 0. It certifies the four disc words and the four G12 words at the vertical discs.
`MWK3_MUTATE.lean` (alt V z 30011 → 29989) exits 1.

**Departure D1 (Lean units, after the run).** The criteria said z × 100. Rounding alt V's z of 3.0011 to 300 would state
TENSION for a DIFFERENT DISC word. So the certificate uses z × 10,000. The word rule itself is unchanged.

## 3. Information: MWD1's design-B curve (its distance gates failed: no word)

| | form B rotation disc | halo rotation disc | G12 rule at the vertical disc |
|---|---|---|---|
| canonical V | 2.588 ± 0.089 | 2.793 ± 0.116 | FAILS (an MWB1 row excluded at 2.1; Delta +7.07) |
| canonical Li | 2.350 ± 0.062 | 2.419 ± 0.070 | FAILS (−12.96) |
| alt V | 2.578 ± 0.088 | 2.793 | PASSES (+14.72) |
| alt Li | 2.350 ± 0.061 | 2.419 | PASSES (+0.70) |

MWD1's larger curve gives the same rotation discs with smaller errors, so the gap to the vertical rows widens.

## 4. Read plainly

- **The gap is not form B's.** The rotation curve asks for a disc near the star counts (2.4–2.8 kpc) under both form B and
  the halo. The vertical rows, under the same fixed local column, ask for 2.0–2.2 under both. The gap is about 3σ for each
  model, so it says nothing about which model is right. RKZ5 already noted that Newton alone fits the vertical rows at
  1.8 kpc.
- **G12 does not suffer from taking the vertical disc.** Form B passes G12 at every vertical disc, and passes it across
  2.0–2.4 kpc on both bulges and both footings.
- **What could close the gap is shared by both models:**
  - the fixed local column (33.06);
  - Lian's vertical profile;
  - the bulge held at a fixed mass (below);
  - the published K_z rows' own potential family and formal errors (RKZ4 / RKZ5 state these limits).

## 5. Limits, stated

- **The bulge is held fixed.** Bulge V is H3's Mb (1.562e10) at every R_d, as in RKZ5. MWH1's Valenti rule would make
  the bulge mass depend on R_d through the disc mass inside Valenti's region; that is not computed here (the coordinating
  session's caveat). A shorter disc would then carry a lighter bulge.
- (E, Li) is not an MWH1 corner. At R_d 2.64 it is not H1, whose disc is shape L.
- **Point convention only.** The band convention was more lenient by about +2 in Delta at H3.
- The curve is self-built. The vertical discs are RKZ5's, taken as published; this lane did not re-run them.

## Files

- Code: `mwk3.py`, `mwk3_lean.py`.
- Outputs: `mwk3.out`, `mwk3.json`, `mwk3_MUTATE.out`.
- Lean: `MWK3.lean`, `MWK3_MUTATE.lean`, `MWK3_lean.out`, `MWK3_MUTATE_lean.out`.
- Tables: `build/`, gitignored. Each is rebuilt in about 5 s, and its sha256 is in `mwk3.out`.
