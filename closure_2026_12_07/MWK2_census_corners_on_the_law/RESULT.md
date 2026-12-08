# MWK2 RESULT: on form B's own law, no halo-free census corner of G12 moves

**In one line:** with the record's law ν = 1/2 + √(1/4 + 1/y) in place of CFG553's `nu_mono` (McGaugh's function), every
G12 corner word on MWH1's halo-free census HOLDS, on both footings, so the census word is unchanged.
- **canonical:** BRACKETS THE FLIP (H1 FAILS, H2 ON THE KNIFE EDGE, H3 PASSES). H2 moves from −8.97 to −8.01, which is
  0.01 short of PASSES.
- **alt:** BRACKETS THE FLIP (H1 FAILS, H2 PASSES, H3 PASSES).

The law raises form B's curve by 1.4–2.4 km/s at R0 and lowers the point-census flip masses by 0.05–0.42e10
(extrapolated). That makes G12 a little easier to pass, but it is not enough to move a corner.

Run 2026-12-08, about 00:20 UTC.
- Criteria `FROZEN_CRITERIA.md`: commit fdb3a8d607, sha256 bc3425a5…
- Code `mwk2.py`: commit 1229de1175, sha256 7a621e592081956a.
- Data on disk only, no fetch. Curve: SB1 (G12's own; sha256 d0a4780b5c06ea0a).

kappa = 1/2 and 5.41 are FITTED. Footings are never pooled. Rule 6 and P9 stay ADOPTED. Self-built curve. Nothing here says
the data favour either model. **Adopts nothing.** GTL1's G12 word and MWH1's census word change only by the owner's dated
decision.

## 1. Words (`mwk2.out`)

| footing | corner | law: Delta (word) | nu_mono: Delta (word) | corner | point convention (QH), law / mono |
|---|---|---|---|---|---|
| canonical | H1 (L, Lian bulge, 2.69e10) | −18.05 FAILS (P2_Vc_R0 EXCLUDED) | −20.96 FAILS (P2_V20, P2_Vc_R0) | HOLDS | −19.39 / −22.46 FAILS |
| canonical | H2 (L, Valenti, 4.00e10) | **−8.01 ON THE KNIFE EDGE** | −8.97 ON THE KNIFE EDGE | HOLDS | −10.92 / −12.52 FAILS |
| canonical | H3 (E, Valenti, 4.70e10) | −1.66 PASSES | −1.38 PASSES | HOLDS | −3.57 / −4.22 PASSES |
| alt | H1 | −11.95 FAILS (P2_Vc_R0 EXCLUDED) | −14.69 FAILS | HOLDS | −12.88 / −15.76 FAILS |
| alt | H2 | −3.95 PASSES | −5.04 PASSES | HOLDS | −6.26 / −7.91 PASSES |
| alt | H3 | +0.41 PASSES | +0.44 PASSES | HOLDS | −0.74 / −1.54 PASSES |

**Lane word:**
- canonical: G12 ON THE HALO-FREE CENSUS WITH FORM B'S LAW: BRACKETS THE FLIP (H1 FAILS, H2 ON THE KNIFE EDGE, H3 PASSES);
- alt: G12 ON THE HALO-FREE CENSUS WITH FORM B'S LAW: BRACKETS THE FLIP (H1 FAILS, H2 PASSES, H3 PASSES).
- Both are the same as MWH1's word on nu_mono.

## 2. Controls, twins, MUTATE: all pass

| check | result |
|---|---|
| K0 the law as substituted | ν(1) = golden ratio exactly; ν_law ≥ nu_mono at all 300 y (min gap 1.0e-4); equal to MWK1's `nu_simple` (dev 0) |
| K1 mono builds = MWH1's committed tables (15 tags) | max rel dev 0 |
| K2 mono Deltas and words = MWH1's (H1–H3, QH1–QH3) | max dev 0; words equal |
| K3 the kernel touches form B only | NFW predictions, baryon variants, LFL1's predicted-halo table: dev 0 |
| K4 the kernel really changed | RM-v Vc(R0) rises by at least 1.277 km/s in every variant, footing and tag |
| K5 against MWK1 | mcm law build on SB1 reproduces MWK1's `nu_simple` numbers exactly (Delta −1.1923 / +0.1551) |
| twin T-F (truth = law RM-v at s1, H2) | Delta +1.23 / +0.89, nothing excluded: PASS |
| twin T-L (truth = predicted halo 1.01e12, H2) | Delta −1.61 / −1.27: PASS |
| MUTATE (substitution skipped, H1–H3) | law build = mono (+0.000 km/s), so K4 FAILS: **bites** |

Lean: `MWK2.lean` exits 0. It certifies all 12 corner words (law and mono, Delta × 100 as in MWH1), the four
census BRACKETS words and the six HOLDS identities. `MWK2_MUTATE.lean` (H2 canonical law −801 → −799) exits 1 with two
theorems false.

## 3. Information (no word)

**Kernel size.** RM-v at B1_s1, law minus nu_mono:

| corner | Vc(R0) canonical / alt | V20 canonical / alt |
|---|---|---|
| H1 | +1.52 / +1.37 km/s | +0.42 / +0.37 km/s |
| H2 | +2.18 / +1.98 km/s | +0.58 / +0.51 km/s |
| H3 | +2.44 / +2.23 km/s | +0.68 / +0.60 km/s |

The rise is largest at small radii, where y is large, so the curve declines a little more steeply. That is why alt H3
moves the wrong way (+0.44 → +0.41) while every other corner moves toward form B.

**Flip masses** (point census; Delta = −9 crossing; the nu_mono column reproduces MWC1 exactly):

| shape | footing | nu_mono | law | shift |
|---|---|---|---|---|
| McMillan | canonical | 4.165e10 | 3.933e10 | −0.23e10 |
| McMillan | alt | 3.692e10 | 3.275e10 | −0.42e10 |
| Lian | canonical | 4.604e10 | 4.556e10 | −0.05e10 |
| Lian | alt | 4.033e10 | 3.640e10 | −0.39e10 |

All law flips are EXTRAPOLATED: both of MWC1's pair tags already sit above −9 on the law, so the crossing is a linear
extrapolation from the pair's slope.

**MWD1's design-B curve** (its distance gates failed, so this is information only):

| corner | canonical, law (mono) | alt, law (mono) |
|---|---|---|
| H1 | −64.89 (−74.70) FAILS | −40.65 (−49.50) FAILS |
| H2 | −25.64 (−29.28) FAILS | −11.45 (−14.83) FAILS |
| H3 | −5.01 (−4.94) PASSES | +1.54 (+1.60) PASSES |

With its 570k stars and smaller errors, MWD1's curve separates the corners far more sharply than SB1. On it, only H3
leaves form B standing.

## 4. Post-result context (not part of any word)

**RKZ4** (the coordinating session's lane, origin b39feafff0, `closure_2026_12_08/RKZ4_vertical_force_radial_profile/`) is
a peer report.
- Its 43 published K_z(R, 1.1 kpc) rows exclude every reading of form B's vertical bracket, and the predicted halo too, on
  both L-shape corners (H1, H2), on both footings, at p < 0.0027.
- On H3 something is left standing.
- RKZ4 states its limits: these are the source's equilibrium estimates with formal errors, and the readings are hand shapes.

If H3 is the corner the vertical rows leave, then:
- **on SB1**, G12 PASSES there on the law on both footings (−1.66 / +0.41), as it does on nu_mono;
- **on MWD1's curve**, H3 also passes (−5.01 / +1.54).

None of this changes a frozen word. Admitting one corner is the owner's decision.

## 5. Read plainly

- The kernel defect MWK1 found (every Milky Way row built on McGaugh's function) does not change the census word. The
  corrections are of order 1–3 in Delta.
- The census question is still the inner Galaxy: Lian's light bulge and flat inner disc against Valenti's bulge with an
  exponential disc. The kernel is not what decides it.
- The census lanes' numbers (MWS1, MWS2, MWC1, MWH1) were all on nu_mono. Their law values are in `mwk2.json` for the
  tags rebuilt here. Nothing in those lanes is edited.

## Files

- Code: `mwk2.py`, `mwk2_lean.py`.
- Outputs: `mwk2.out`, `mwk2.json`, `mwk2_MUTATE.out`.
- Lean: `MWK2.lean`, `MWK2_MUTATE.lean`, `MWK2_lean.out`, `MWK2_MUTATE_lean.out`.
- Rebuilt tables: `mono/`, `law/`, `law_MUTATE/`. These are gitignored, each about 5 s to rebuild, with the sha256 of each table printed in `mwk2.out`.
