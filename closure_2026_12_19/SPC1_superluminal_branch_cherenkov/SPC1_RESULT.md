# SPC1 — result: CONE1's superluminal causal branch against gravitational Cherenkov radiation

Charter `FROZEN_CRITERIA.md` (30efc8e6b3). Addenda:
- A1 (eaf7aa8d80);
- A2 (12a502d794): numerical repairs after a stopped run;
- A3 (e465f2c069): one exception path after a crashed run.

Scripts:
- `spc1_branch.py`, final 9599f75b6a;
- `spc1_heavy.py`, 28b146470c;
- `spc1_pft1.py`, ad8f602ba3.

`spc1_front_info.py` is information, written after the graded run. Information only. Frozen v3s κ = 1/2 FITTED; canonical and
alt footings computed separately, never pooled; no gate word moves. Nothing here is for or against string theory.

## Word

**SPC1-BRANCH-OPEN (by Carl's decision of 2026-12-20, `CARLS_DECISION_2026-12-20_SPC1_S2_HIGH_K.md`, commit 658cef429b),
with the z = 3 completion conditional on Λ_HL ≲ 2.6 eV.**

This word rests on a **post-hoc reading** of S2, made after the graded numbers were seen. At y = 1e8, S2 is read from the
high-k fronts of `spc1_front_info.py` (< 1e-15 from kL★ ≥ 1e18) instead of the frozen kL★ = 1e5/1e6 recipe, which is
dominated there by field-induced terms. Everywhere else the frozen recipe is kept and passes to 8.1e-13.

Under this reading the S6 window is η/γ_L ∈ {0.99, 0.9, 0.5, 0.25, 0.1}. The three η closest to γ_L are excluded only by
PFT1's O3 selector, and 0.8 by one UNRESOLVED strength.

**As graded on the frozen recipe, before that decision, no charter word was reached.** At the candidate (β = 1e-3, η = 0.99 γ_L) four checks pass:
- S1 health;
- S3 Cherenkov;
- S4 the z = 3 completion;
- S5 preferred-frame bounds.

**S2 FAILS on its frozen recipe.** The failure is at the cosmic ray's own field y = 1e8 only (12 of 168 points).
- BRANCH-OPEN needs S2, so it is not reached.
- BRANCH-CLOSED needs S3 or S5 to fail at every η, or S1 to fail at every η. Neither happens.
- NOT EVALUABLE is defined for unrunnable machinery or an UNRESOLVED S3 at the candidate. Neither happens.

**Disclosure.** The script's printed partial word `SPC1-BRANCH-CLOSED` is a coding error against the charter: it took an
empty S6 window as "closed". The window is empty only because S2 fails at y = 1e8 at every η. The charter's definition
governs.

**Information (post-run, not graded).** `spc1_front_info.py` reads S2 at higher k:
- At y = 1e8 the kL★ = 1e5 and 1e6 speeds are dominated by field-induced terms (relative deviation 2e6 and 2e4).
- From kL★ ≥ 1e18 every front matches CONE1's closed form to < 1e-15, at η/γ_L = 0.99, 1 − 1e-12 and 0.1, both
  footings, three backgrounds and three angles. No point failed.

If S2 were read there, every check would pass and the word would be **SPC1-BRANCH-OPEN**, with the z = 3 completion
conditional on Λ_HL ≲ 2.6 eV (S4). That reading is not adopted here. It is Carl's decision.

## Checks

| Check | Result |
|---|---|
| C0 control (A2) | PASS. CHER1's S∞/(a0L★/c²)² = 2.66666661 (8/3 to 2.0e-8) with the rebound null-vector routine, both footings |
| S1 health | PASS. 168 points (2 footings × 12 backgrounds incl. y = 1e8 × 7 angles) × 23 k from 2.4e-9 to k_L(1e20 eV) = 3.75e44, plus crossover points: 0 unhealthy, all at dps 120 |
| S2 causality (frozen recipe) | FAIL. All 156 points with y ≤ 999 agree with the closed form to 8.1e-13. The 12 points at y = 1e8 fail (see Word). All fronts are finite: scalar sup v² = 1.0183 (recipe value) and vector v² = 1/0.99 = 1.0101 |
| S3 Cherenkov | PASS, through the loss route, not the speed route (see below) |
| S4 z = 3 completion | PASS. Λ_HL = 5.11e-3 eV and 1 eV survive all four (energy, path) cases on both footings; 1e3 eV and above do not |
| S5 PFT1 at η = 0.99 | PASS. O1–O4 all pass |
| S6 window | Graded: empty, because S2 fails at y = 1e8 for every η |

S6 per η, with every other check as graded:

| η/γ_L | S1 | S3 | S5 |
|---|---|---|---|
| 1 − 1e-12, 1 − 1e-6, 1 − 1e-3 | pass | pass | fails on O3 only (PFT1's selector, below) |
| 0.99, 0.9, 0.5, 0.25, 0.1 | pass | pass | pass |
| 0.8 | pass | UNRESOLVED at one (point, k) (below) | pass |

### S3 in detail: the branch is not "every mode faster than light"

**A slow scalar exists at long wavelength on the superluminal branch.**
- At y = 0 it is the k⁴ scalar: ω ∝ k², with v = 3.79e-11 at kL★ = 2.4e-9.
- In a field it is v ≈ 0.029 (y = 1).
- It crosses the 1e20 eV proton's speed at kL★ ≤ 633, i.e. wavelengths ≳ 0.24 pc.

So the speed-only test fails (v_min = 3.8e-11) and the loss route decides.
- The strength of that mode is ≈ 0.0019–0.0020 (in CHER1's normalisation). All 1076 strengths at the candidate were
  validated at dps 300 to 1e-6.
- Taking the maximum over backgrounds and angles, not the mean, the loss distance is D = 2.37e77 m at 1e20 eV and
  2.37e78 m at 1e19 eV on both footings. That is against 3.1e20 m (10 kpc) and 3.1e24 m (100 Mpc): a margin of 53 orders
  of magnitude.
- Across the scan the smallest D is 3.8e76 m (η/γ_L = 1 − 1e-12).
- At short wavelength every non-tensor mode is faster than light: front v² ≥ γ_F/η.

**Tensors** in the field are faster than light by ~1e-20 at kL★ = 1e5, falling as 1/k² (post-run sign check, A3). So no
graviton emission occurs. The largest |c_T − 1| identified on the grid is 1.74e-20, against 1 − v_p(1e20 eV) = 4.40e-23;
its sign is positive (superluminal).

### S4 in detail: the heavy-mode trap does not occur on this branch

CUT1's committed machinery was run unedited with η = 0.99 γ_L (blob 45dd69eec9): 54 combinations, 35652 s.

Slowest-mode behaviour:
- At k ≥ 10 Λ the slowest mode **speeds up** as k² (the z = 3 term): d ln v/d ln k = +2.0.
- A1's analytic heavy-mode form, v ∝ Λ²/k³ (slope −3), was **not** seen as the slowest mode at any Λ.

What the completion adds instead:
- A slow band near Λ: v = 0.045 at k = Λ.
- That band crosses c at k ≈ 5.08 Λ.

Loss distance (minimum over footings, angles, energies):

| Λ_HL | min D |
|---|---|
| 5.11e-3 eV | 8.1e29 m |
| 1 eV | 2.1e25 m |
| 1e3 eV | 2.1e19 m |
| 1e6 eV | 2.1e13 m |
| 2.4e16 eV | 3.6e-8 m |

D ∝ Λ⁻² across the grid, so the survival edge for 100 Mpc is near Λ_HL ≈ 2.6 eV. This edge is inferred from the scaling,
not bisected: the charter asks only whether some Λ survives.

The surviving band 5.11e-3 eV ≤ Λ_HL ≲ 2.6 eV lies inside LVUV1's allowed range [5.11e-3 eV, 2.4e16 eV], at its low end.
That corresponds to length scales of roughly 0.1 μm to 39 μm.

### PFT1's O3 selector (A2 item 5)

PFT1 takes every root with |ω/k − 1| < 1e-3 as a tensor. For η/γ_L ≥ 0.999 the vector mode, at v ≈ 1 + (1 − η/γ_L)/2,
falls inside that window. O3 then reports c_T − 1 ≈ 5e-4. That is the vector's speed, not a tensor's.

SPC1's own tensor identification (|ω/k − 1| < 1e-15 at k ≥ 1e5) gives at most 2.7e-20 at every scanned η, positive
where checked. The graded S5 keeps PFT1's flag as frozen.

### η/γ_L = 0.8

One strength fell back under A3: alt footing, y = 1, θ = 0, kL★ = 2.4e-9. Its dps-300 and dps-800 values disagreed, so it
is UNRESOLVED and S3 cannot pass there. The resolved loss distance at that η is 3.7e77 m.

## Mutations (each bites; rerun on the final script)

- **M1** (η = 1.25 γ_L, CONE1's subluminal candidate): S3 FAILS, D = 6.5e6 m at 1e20 eV (CHER1's closure reproduced);
  exit 1.
- **M2** (η → −0.99 γ_L): S1 FAILS; exit 1.
- **M3** (α = 1e-2 on the branch): S5 FAILS, PFT1's O1 and O4 failing; exit 1.

## Lean (`SuperluminalBranch.lean`)

Build exit 0, standard axioms only (`propext`, `Classical.choice`, `Quot.sound`; see `SuperluminalBranch_axioms.out`).
Theorems:
- (a) `front_superluminal_iff`: 1 < γ/η ↔ η < γ;
- (b) `no_cherenkov_superluminal`: 0 < v_p < 1 ≤ v_ph ⇒ v_ph/v_p > 1, so no Cherenkov angle exists;
- (c) `massive_dispersion_fast`: ω² = m² + c²k² with c ≥ 1 gives ω²/k² ≥ 1;
- (d) `heavy_mode_trap`: Λ²/k³ < v_p for all large k.

The false twin `SuperluminalBranch_MUTATE.lean` fails with exactly three errors, exit 1.

## Process disclosures

- **First graded run** (ad8f602ba3) stopped by hand before any point finished. Side diagnostics showed two problems:
  - dps 300 broke C5's root finder on exactly repeated roots;
  - CHER1's unscaled null-vector threshold produced S = 4.7e582 and −7.5e593 at kL★ = 2.4e-9.

  A2 moved to C5's own dps 120 and rebound the null vectors to CUT1's committed congruence routine, with
  precision-tied constants and dps-300 validation of every strength.
- **Second graded run** (0f890b13b9) crashed at η = 0.8 on an uncaught SVD non-convergence. A3 lists every line it had
  printed and adds a symmetric dps-300/800 fallback. The whole run and all three mutations were then repeated.
- **Pre-commit smoke tests** (disclosed in the commit messages): repaired strengths of 0.0019–0.0020 at kL★ = 2.4e-9 to
  10, validated.
- **`spc1_front_info.py`** was written after the graded lines had been seen, and it is not graded.
- **A1 slip.** A1 sec. 2 said strengths are computed for v < v_p(1e19 eV). The script computes them for v < v_p(1e20 eV),
  a superset that a 1e20 eV proton needs. Nothing for 1e19 eV changes.
- **Machine sleep.** The host slept about 7 hours during the final run. The runtimes in the logs include it.

## What this means

- **The superluminal door is open at the level tested,** subject to the S2 reading above.
  - Healthy, with finite fronts.
  - The UHE cosmic rays survive by 53 orders of magnitude, even though a slow long-wavelength scalar exists.
  - The preferred-frame bounds pass.
- **In the z = 3 completion,** the door stays open only for Λ_HL between the lab end of LVUV1's range and ≈ 2.6 eV.
- **The cost, as the charter required:**
  - The branch reintroduces the superluminality CNG1 discussed, in the form khronometric theory accepts: the foliation
    is a global time, and each cone is inside the foliation's causal structure.
  - The Adams et al. positivity argument does not apply to a Lorentz-violating theory (LVUV1 Part P).
  - The new superluminal modes might decay into gravitons (vacuum Cherenkov of the new modes); that was not computed.
- **Literature** (A1 sec. 1): Moore & Nelson and Elliott–Moore–Stoica bound only subluminal modes. Elliott–Moore–Stoica
  exclude superluminal speeds by a separate causality assumption, which the khronon foliation answers. Jacobson's review
  asks for squared speeds ≥ 1.
- **CUT1** (the subluminal question) had no result at the time of writing, so there is no comparison yet.

The galaxy law, a0 and κ are untouched (CONE1 C6). Frozen v3s κ = 1/2 FITTED.
