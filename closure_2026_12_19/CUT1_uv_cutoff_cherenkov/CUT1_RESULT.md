# CUT1 — result

**Graded word: CUT1-UV-SCALE-SAVES-WINDOW (checks 5/5).**

If the Hořava z = 3 UV of LVUV1 sits at Λ_HL between the lab bound 5.11e-3 eV and an edge between 2.371 and 2.943 eV, the gravitational Cherenkov loss that CHER1 found is switched off. The loss is evaluated for 1e19 and 1e20 eV protons over 10 kpc and 100 Mpc, on both footings, for all η, with no UNRESOLVED mode and no failed health point. In lengths, ħc/Λ_HL runs from about 67 to 84 nm (the edge) up to 38.6 μm (the lab bound). Above the edge the window stays closed, as CHER1 found.

**One registered mutation did not bite as registered (M3; see below).** Read the word with that disclosure.

Information only; adopts nothing; no gate word moves. The law, a₀ and κ are untouched; frozen v3s κ = ½ stays FITTED. The canonical and alt footings are computed separately and never pooled.

Run as frozen: charter 5944c6b3e3, addenda A1 (f001513c6f) and A2 (1ce4fe3835), script 54fd348bd7, all committed before the graded run. Graded run time 54 574 s. Output files: `cut1_cutoff.out` and `cut1_results.json`.

## Checks

| Check | Result |
|---|---|
| K0 control | PASS. S∞/(a₀L★)² = 2.66666661333 on both footings (8/3 to 2.0e-8). This is CHER1's saturated strength, reproduced without the UV block. |
| K1 crossover | PASS. In all 336 combos, no slow mode exists at k ≥ 10 Λ_HL. Every mode that is slow below Λ_HL crosses above v_p. Example (canonical, η = 1.25): emission edges at k/Λ = 0.1777, 0.7069 and 5.083–5.086; above 5.086 Λ nothing is emitted. |
| K2 heavy lapse mode | Information, as registered. The trap mode is slow from 0.178 Λ to 5.083 Λ, with v = 0.045 at Λ. Its strength is 5.0e-4 at Λ, 29 at 3Λ and 1999 at 5.083Λ, roughly 1e21 times the P-mode strength. At k ≥ 10Λ it is superluminal (v = 3.87 at 10Λ, growing as k²), so it does **not** reopen the channel. |
| K3 survival | PASS. Surviving range [5.112e-3 eV, edge in (2.371, 2.943) eV], bisected to 0.1 dex. |
| K4 static | PASS. (rΛ_min)⁻² = 6.7e-32 at 1 AU, 2.7e-45 at 24 pc, 1.6e-48 at 1 kpc (all < 1e-20). |
| K5 strong coupling | PASS (information). max p_sc/H = 3.3e-35, so strong coupling gives no cutoff (C5 H8 restated). |

The minimum loss distance D scales exactly as 1/Λ_HL² across the grid: 2.125e25 m at 1 eV, 2.125e19 m at 1 keV, 0.212 m at 1e13 eV, 3.6e-8 m at 2.4e16 eV. Survival over 100 Mpc then places the edge at √(2.125e25 / 3.086e24) ≈ 2.62 eV, inside the bisected bracket.

## Mutations

- **M1 bites** (exit 1). Dropping the P-sector z = 3 term makes K3 fail at every Λ_HL. At eight of the nine grid values the failure is UNRESOLVED: the slow P modes never cross, so the loss runs up to k = p unclosed.
- **M2 bites** (exit 1). Flipping the lapse sign flags every Λ_HL unhealthy. The A2 smoke test had seen no instability at k = Λ or 100Λ; the grid finds one.
- **M3 does not bite as registered** (exit 0). The registered test was "S × 1e6 shrinks the range by 3 dex at its upper edge, within 0.2". The graded edge sits only 2.67–2.76 dex above the lab floor (5.11e-3 eV), so a 3-dex shift moves it below the floor. Under M3 no Λ_HL survives, and the shift cannot be measured (the script's shift line raised on a missing edge). This is a design flaw of the frozen check, disclosed here; M3 is **not** counted as passing. Post hoc, the M3 run's D is exactly 1e-6 times the normal run's at all nine grid Λ_HL (8.129e29 → 8.129e23 m at the floor; 2.125e25 → 2.125e19 m at 1 eV). The loss depends on S exactly as registered, but that observation is post hoc and does not replace the frozen test.

## Lean

`CutoffCrossover.lean` builds with exit 0 and uses only the standard axioms (propext, Classical.choice, Quot.sound). Its six theorems:

| Theorem | Charter item |
|---|---|
| crossover_speed | (a) with addendum A1 |
| crossover_le | (a) with addendum A1 |
| above_crossover_fast | (a) with addendum A1 |
| survive_iff_kc | (b) |
| dloss_antitone_kc | (b) |
| slow_heavy_trap | (c) |

The false twin `CutoffCrossover_MUTATE.lean` fails to build (exit 1, four false statements). Both were built with the record's relative-path command.

## Disclosures

- **Quadrature.** Information check at Λ = 1 eV (η = 1.25, cos θ = ½): the graded trapezoid on the frozen k grid gives a band integral 2.476 times the dense 41-point value, on both footings. The graded loss is therefore overestimated in that band, and the graded edge is conservative. Taking the dense value would raise the edge to about √2.476 × 2.62 ≈ 4.1 eV. The graded word and edge stand as computed.
- **Scope.** The result is conditional on a Hořava z = 3 UV at Λ_HL in this range (LVUV1: no obstruction found), at β = 1e-3, γ_F = γ_L, μ_K = 0, L★ = 24 pc, y = 1e8 (saturated self-field), and on the cosmic-ray benchmarks above.
- **Prediction.** The range of about 0.07–39 μm (ħc/Λ_HL) is the reach of short-range gravity experiments. A Hořava scale above about 3 eV closes CONE1's subluminal window again.

## Pointer added 2026-12-20: the lab floor was re-graded by CUT2

Nothing above this line was changed. CUT1's word and its numbers stand as recorded.

- **The lower end of the range moves from 5.11 meV to 12.2 meV.** Lane CUT2
  ([result](../../closure_2026_12_20/CUT2_lab_floor_regrade/CUT2_RESULT.md), word CUT2-FLOOR-MOVES 7/7) computed the
  torque response of LVUV1's own static kernel against the Lee et al. data. The 5.11 meV floor read the z = 3 correction
  as a Yukawa term; the kernel has four complex poles and reaches about three times further.
- **12.2 meV is a sensitivity marker, not a confidence bound** (Δχ² = +4 in a simplified likelihood; bracket 11.1 to
  12.7 meV).
- **The window as it now reads:** Λ_HL from 12.2 meV to an edge between 2.371 and 2.943 eV, or about 0.07 to 16 μm in
  ħc/Λ_HL. It stays open. Survival at the new lower end follows from this lane's own entries at 0.0051121 eV and 1 eV
  (all surviving, resolved and healthy) and the 1/Λ² scaling of the loss distance. No new loss run and no new health
  test was made at 12.2 meV itself.
