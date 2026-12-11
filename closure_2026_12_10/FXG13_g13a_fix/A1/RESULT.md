# FXG13 A1: does the held-charge constraint derive v*?

**Verdict: NO DERIVED v\* on both footings.** Information only: this adopts nothing and changes no gate word.
- The card stays at 10 PASSES / 4 FAILS / 2 NOT DECIDED / 1 NO-GO.
- kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.
- Frozen criteria: `FROZEN_CRITERIA.md`, committed alone before any A1 code or number.
- Departures D1-D3 are in `DEPARTURES.md`. D2 and D3 were written after numbers had been seen, and both are disclosed there.
- Carl's decision (2026-12-10): fix the gates, the frozen data tests decide, and Lean certifies.

## The question

Action (A)'s cold equations are: the charge N = rho + P_x is conserved, rule 5 is counted once, and SHELL1's constraint
is rho Phi + K rho^2 / (2 m) = const. Do they force systems faster than v* into a concentrated layout (about 0.75 of
the share inside 0.2 r_ta, and about 1.4 times the mean out to r_ta) while groups keep theirs? Is there a derived
threshold that plays the role of v*?

## 1. The algebra (Lean: `FXG13A1.lean`, exit 0, standard axioms, zero sorry)

- **T1, the window.** Scale SHELL1's discriminant by (m_L / (K rho))^2. It becomes u^2 - 2u + m_L/m_E, with
  u = m_L |Phi| / (K rho) and K = 4 pi G (`disc_scaled`).
  - There is no static root iff 1 - sqrt(1 - r) < u < 1 + sqrt(1 - r), with r = m_L/m_E (`window`).
  - Above the window the root returns (`deep_root`).
  - Canonical (mu_L 0.912, mu_E 17.02): u in (0.001437, 1.998563).
  - Alt (mu_L 0.759): u in (0.000995, 1.999005).
- **T2, the SIS.** For a truncated singular isothermal sphere, u = mu_L^2 r^2 (1 + ln(r_t / r)) (`sis_u`).
  sigma cancels, so the key does not depend on the speed.
- **T3, scaling.** At a fixed lambda = r / r_t, u rises strictly with r_t (`u_rises_with_size`).
  - The key is a length, 1/mu_L, not a speed.
  - Large systems hold their charge further in. Small systems are unheld almost to r_ta.
  - So no velocity threshold comes out of the constraint, and the separation it does give runs the wrong way:
    groups are unheld more than clusters.

## 2. The numbers (`fxg13a1.json`, `run_main.txt`, fourth run, 11/11 checks pass)

### Controls

- SHELL1's bin-1 no-root charge reproduces to 1e-3: 50.07197896 of 59.49.
- The planted SIS matches T2 to 6.3e-4 (frozen tolerance 1e-3; D3).
- The G11a base reproduces 199.1118 / 195.8267 exactly.
- The chain base reproduces canonical G-OUT-M3 +4.408134 / +4.073681 to 1e-6, and X-COP +0.0129 / 0.0750.
- Counted-once conservation holds to 2e-16.

### Unheld fraction (median share of the cold charge inside r_ta that has no static root)

| hosts | canonical | alt | r_* / r_ta | r_ta median |
|---|---|---|---|---|
| G11a groups (600 layouts) | **0.786** | **0.799** | 0.997 | 0.65 Mpc |
| KiDS clusters (652) | 0.410 | 0.458 | 0.148 / 0.178 | 5.97 Mpc |
| X-COP (7) | 0.240 | 0.274 | 0.073 / 0.084 | 13.7 Mpc |

The fraction falls with system size, as T3 says (Lean: `wrong_direction_canonical`, `wrong_direction_alt`).

### Bracket C: unheld charge falls to a uniform core of radius 0.01 r_ta (0.05 as a sensitivity; D2)

ZN4's own chain gives these G-OUT-M3 Z values (h 0.672 / 0.686). Record F: +4.408 / +4.074.

| f* | canonical | alt | keys over 2 |
|---|---|---|---|
| 0.034 | +4.447 / +4.116 | +4.454 / +4.117 | G-OUT-M3, G-OUT-Mall, G-IN-Mall (-12.3 / -14.6), G-IN-all |
| 0.0615 | +4.202 / +3.886 | +4.177 / +3.868 | the same four |
| 0.034, r_c 0.05 r_ta | +4.399 / +4.069 | +4.402 / +4.066 | canonical: 2 OUT keys; alt: also both IN keys |

- **G13a is not passed in any cell.** Collapsing the inner unheld charge leaves M(< R) at the outer bins
  unchanged, so the outer shear barely moves: at f* 0.034, dZ is +0.039 / +0.042 canonical and +0.047 / +0.047 alt against the base. The inner shear overshoots instead.
- **X-COP fails.** At 0.034: mean -0.501 / -0.568, rms 0.646 / 0.701. With r_c 0.05: +0.243 / +0.189. Pass needs
  |mean| <= 0.05 and rms <= 0.10.
- **G11a gets much worse.** W1 chi2 is 13228 / 15714 against the record 199.1 / 195.8, and 13239 / 15726 at
  r_c 0.05. About 0.79 of each group's charge leaves the radial range the ESD bins see.

### Words, per footing

| condition | canonical | alt |
|---|---|---|
| Clusters' unheld fraction > groups' | no (0.410 < 0.786) | no (0.458 < 0.799) |
| G13a passes under (C) | no | no |
| G11a not worse | no | no |
| X-COP passes | no | no |
| **Word** | **NO DERIVED v\*** | **NO DERIVED v\*** |

### NEEDS A FITTED THRESHOLD: no, not even with a fitted threshold

- Restricting (C) by hand to clusters (groups left at F) would keep G11a. It would not pass G13a: the cluster rows
  above already read +4.45 / +4.12 at G-OUT-M3, and X-COP fails.
- A fitted v* alone cannot close the gate, because the held-charge constraint only ever moves charge inward.
- G13a needs the outer-bin shear about 25-27% higher (FXG13: L_req 1.273 / 1.247 at f* 0.034).
- That is an outer excess, which an inward collapse cannot supply. A pass would need a fitted outer layout
  (FXG13's LP) as well as a fitted hot/cold cut.

## 3. MUTATE

- **M1, window inverted** (`fxg13a1_MUTATE.*`, 6/6 checks). The fractions change: groups 0.213 / 0.200, KiDS
  0.581 / 0.529, X-COP 0.759 / 0.725 (r_* ≈ r_ta). G-OUT-M3 becomes -3.49 / -3.25, X-COP mean -1.05, and G11a
  503 / 268. The word stays NO DERIVED v*. The mutation bites.
- **M2, Lean twin** (`FXG13A1_MUTATE.lean`, T1's lower edge flipped to 1 + sqrt(1 - r)). The `window` proof fails;
  exit 1.

## 4. Second arm: CMB lensing on disk. NOT GRADABLE ON DISK

The only CMB-lensing line on disk is JLS1's G14: one linear-scale amplitude, 0.993 ± 0.024 at k = 0.05/Mpc. It has no
split by halo mass. Grading a slip that only hot systems feel would need:
- a halo-model C_L^phiphi (mass function, cold-plus-baryon profiles, Limber with the GL1 n = 4 kernel);
- with a mass cut at the v* mass;
- and a measured C_L^phiphi at L ≳ 1000, where one-halo terms from clusters dominate.

None of these is on disk.

## 5. Files and how to rerun

- `fxg13a1.py`: run as `nice -n 15 python3 -I -B fxg13a1.py`, or with `MUTATE`. Outputs: `fxg13a1.json`,
  `fxg13a1.out`, `run_main.txt`, `fxg13a1_MUTATE.*`, `run_mutate.txt`.
  - Peak RSS is 1.7 GB; it takes about 320 s.
  - It reads G11R1's harness, OTA1's driver (ZN4's chain), VG13's record and SHELL1's model, all read-only.
- `fxg13a1_make_lean.py` writes `FXG13A1.lean` and `FXG13A1_MUTATE.lean`. Build with `lake env lean <path>` from
  `fable_independent_2026/lean_2026`; this needs no lakefile change. Logs are `FXG13A1_lean.out` (exit 0) and
  `FXG13A1_MUTATE_lean.out` (exit 1).

## 6. What stays open

The held-charge constraint is a length key, 1/mu_L. It cannot tell hot systems from cold ones, and it moves charge
inward. A derived v* would need a different ingredient: one that scales with sigma or with |Phi|/c^2, not with
mu_L r, and that adds cold charge near r_ta rather than removing it from the inside.
