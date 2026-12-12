# ELV1 addendum A5 — RESULT: Morawetz integration on a class with content

Criteria: `FROZEN_CRITERIA_A5.md` (committed alone before any A5 Lean, script or build). Carl's decision
(2026-12-11). Information only: this adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

## Verdict

**MORAWETZ PROVED (Minkowski, window class, WITNESSED).**

| id | word | theorem |
|---|---|---|
| A4 item 1 (record correction) | **WITHDRAWN**: PROVED ON A DEGENERATE CLASS (NVA1) | `morawetzIntegration_proved` (A4) stays in the library and is true, but its class is {0} (`NVA1.C.degenerate_MorawetzIntegration_class`, origin ec31830188, recompiled by the lead) |
| W-a window slice calculus | PROVED | `hasDerivAt_sliceIntI`, `sliceInt_pdi_succI`, `continuousOn_sliceIntI` (`Slice6`) |
| W-b energy conservation on a window | PROVED | `energy_conservedW`, `km1_energy_conservedW` |
| W-c restated integration step | PROVED, C = 2 max(2, 5A/B) | `morawetzIntegrationW_proved`, `morawetzW_bound` (`Window6`) |
| W-d A3's locally uniform class | PROVED, same constant | `morawetz_locallyUniform` |
| V-a non-zero witness | PROVED for every A, B > 0 | `witness_mem`, `witness_ne_zero`, `contDiff_psiW`, `psiW_wave` (`Witness6`) |
| V-b the bound is not trivial | PROVED | `witness_energy_pos`, `morawetzW_not_neg` |

In words:
- **What was wrong.** A3 stated the integration step for solutions whose spatial support sits in one compact set for
  every t in R. NVA1 proved that only psi = 0 does that. So A4's proof, though correct, said nothing about any wave.
- **The restated Prop.** `MorawetzIntegrationW` asks for psi C^2, the wave equation and a compact spatial support
  only for t in the open window (-1, T+1). The compact may depend on T, which is what finite propagation speed gives.
  The bound int_0^T int bulk <= C E(0) is proved with C = 2 max(2, 5A/B), the same constant and the same route as A4:
  - Neon's multiplier smoothed with s = sqrt(r^2 + eps^2);
  - bulk >= 0;
  - FTC on the slices, now inside the window;
  - time-boundary terms bounded by the energy;
  - energy conserved on the window;
  - eps -> 0 by Fatou.
- **A3's own energy class is covered.** That class allows one compact per unit time window, and a finite cover
  reaches it (`morawetz_locallyUniform`). Integrated local energy decay therefore holds for every solution
  `km1_energy_conserved` already covers.
- **Non-vacuity, in Lean.** For every A, B > 0 the incoming spherical wave psiW(t, x) = chi(t) G(c t + r)/r,
  c = sqrt(B/A), is in the class at T = 0:
  - it is C^2 on R^4, because it vanishes for r < c;
  - it solves A psi_tt = B Laplacian psi for t < 1, because Laplacian(G(ct+r)/r) = G''/r is proved off the axis;
  - its support for t in (-1, 1) lies in r <= 4c + 1;
  - it is not zero.

  Its energy is positive, so the bound fails at C = -1. The class does not make the inequality hold with every
  constant, which is what NVA1 found for A3's class.
- **Why NVA1's argument does not carry over** (lead's check, not a Lean statement). NVA1 needs one Ks for all T: it
  bounds the bulk below by c0(Ks) times the energy density and lets T grow. In the window class Ks grows with T and
  c0 shrinks, so no contradiction arises. The witness settles the point in Lean.

## Hygiene

- `lake build ELV1` exit 0; peak RSS 2,920,873,984 bytes (2.92 GB, limit 6 GB) (`elv1_a5_build.out`). Lean 4.34.0-rc2,
  Mathlib 85e3a25e006c. `lakefile.toml` not edited; the root `ELV1.lean` imports `ELV1.Witness6`.
- Axioms: 67 theorems in `Slice6`, `Window6`, `Witness6`, every one on [propext, Classical.choice, Quot.sound]
  (`elv1_a5_axioms.lean/.out`). `sorry`: 0.
- Twins: all 15 pairs AS PREDICTED (`elv1_mutate.out`). The two new ones:
  - M-W1: `morawetzW_bound` with the support window shrunk to the closed [0, T]. Mutant exit 1.
  - M-W2: `contDiff_psiW` without the cutoff chi. Mutant exit 1; the mutant claim is false, since G(ct + r)/r blows
    up at the axis wherever G(ct) != 0.

  File names `elv1_mw1_*` and `elv1_mw2_*` collide with no earlier twin on the case-insensitive disk.
- DRV1 files untouched; `ELV1_SPINE_PATCH_6.md` supersedes patch 5's integrated-decay line, not applied.

## Limits

- Minkowski operator and Neon's multiplier only.
- The class assumes compact support on the window. Finite propagation speed, which would give it for compactly
  supported data, is not proved.
- The witness is at T = 0; a witness for larger T is the same construction with G shifted out by c T.
- Uniform host and galaxy: as in A4. Integrated Morawetz for the host stays OPEN; a global weighted Hardy for the
  galaxy FAILS on R^3.
- A proof in Lean is not evidence about nature.

## Departures

D29-D32 in `DEPARTURES.md`.
