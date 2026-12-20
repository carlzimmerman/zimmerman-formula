# SPC1 — FROZEN CRITERIA (written before any script, Lean file or number)

**Question.** CHER1 closed CONE1's subluminal window: slow P-sector modes let ultra-high-energy cosmic rays lose their
energy by gravitational Cherenkov emission, unless the coupling is cut off below about a TeV. The other door is CONE1's
mildly superluminal branch (η slightly below γ_L), where the scalar and vector fronts move faster than light. There,
Cherenkov emission should be kinematically forbidden, and the khronon foliation keeps the theory causal. Is that door
really open? On the branch:

- is the theory healthy and causal;
- is every mode's phase speed at or above the cosmic ray's speed, at every k up to the cosmic-ray momentum, every angle,
  and every background (including the cosmic ray's own field);
- does it still pass PFT1's preferred-frame bounds;
- and does a Hořava z = 3 completion (LVUV1) keep the channel closed, or does its heavy lapse mode reopen it?

Information only. No gate word moves. Frozen v3s κ = 1/2 stays FITTED; the law, a0 and κ are untouched (CONE1 C6: the
added terms vanish with their first variations on static configurations, so this holds for any η). Canonical
(9.360324825027975e-11 m s⁻²) and alt (1.1312035414413022e-10 m s⁻²) footings computed separately, never pooled.

## Record checked before freezing

- CONE1 (`closure_2026_12_19/CONE1_subluminal_khronon_window`): A33-covariant family T(β > 0, η > 0, γ_F = γ_L, μ_K = 0).
  Front speeds: tensor 1; scalar sup v² = (γ_L/η)(1 + 4ηu²/K); transverse γ_F/η. Health needs β > 2ηu0²/K. Its window
  lower edge η ≥ γ_L(1 + ~1e-18) is the **subluminality** condition, not a health condition; its Lean file proves the
  vector is superluminal below η = γ_L. Word CONE1-HEALTHY-CAUSAL-NOT-SUBLUMINAL is the branch named here.
- CHER1 (24fe523f67): the converged strength in the cosmic ray's own field saturates at S∞ = (8/3)(a0L★/c²)², independent
  of η; protons of 1e19 to 1e20 eV; paths 10 kpc and 100 Mpc. Its result note names this branch as "the other door".
- CUT1 (another session, charter 5944c6b3e3, addenda f001513c6f, 1ce4fe3835, script 54fd348bd7; no result at
  chartering): tests whether Λ_HL closes the **subluminal** window. Its trap: LVUV1's heavy sixth mode,
  ω² ≈ 2Λ⁴/(ηk⁴) below Λ, has phase speed falling like Λ²/k³ above Λ, so it is **slow** at k ≫ Λ in every branch. SPC1 does
  not duplicate CUT1's subluminal question; it asks the same heavy-mode question on the superluminal branch, and cites CUT1's
  result if it lands first, saying whether the two agree.
- LVUV1 (pushed): BPS-sign UV operators, Λ_HL range [5.11e-3 eV, 2.4e16 eV].
- PFT1 (pushed): preferred-frame checks O1–O4 at the subluminal candidate.
- Literature to read before numbers (identifiers checked on reading): Moore & Nelson 2001 (hep-ph/0106220); Elliott,
  Moore & Stoica 2005 (hep-ph/0505211: aether speeds must be ≥ c, superluminal allowed); Bruneton & Esposito-Farèse 2007
  (causality with several cones); Babichev, Mukhanov & Vikman 2008; Jacobson's aether reviews for the "all speeds ≥ c"
  window.

## Candidate and scan (fixed now)

- **Candidate:** β = 1e-3, η = 0.99 γ_L (front v² = 1/0.99 ≈ 1.0101 at u = 0), γ_F = γ_L, μ_K = 0, L★ = 24 pc.
- **Scan:** η/γ_L ∈ {1 − 1e-12, 1 − 1e-6, 1 − 1e-3, 0.99, 0.9, 0.8, 0.5, 0.25, 0.1}, β = 1e-3.

## Two readings

- **R-EFT:** the CONE1 action, no UV operators, valid up to the cosmic-ray momentum p.
- **R-UV:** with LVUV1's BPS-sign z = 3 operators at Λ_HL on CUT1's grid (5.11e-3, 1, 1e3, 1e6, 1e9, 1e11, 1e12, 1e13,
  2.4e16 eV).

## Checks

- **S1 health (R-EFT).** CONE1's machinery unedited (no ghost, no gradient instability, no ω = 0 root, 5 modes) at the
  candidate, both footings, u ∈ [0, 0.999 a0] (11 values), the cosmic ray's own field (y = 1e8 as CHER1), 7 angles,
  k from 2.4e-9/L★ to the neutron-star scale. PASS iff healthy everywhere.
- **S2 causality (R-EFT).** PASS iff every front speed is finite on the S1 grid (hyperbolic equations; the khronon
  slices are then Cauchy surfaces for every cone, Bruneton–Esposito-Farèse). In R-UV the z = 3 speeds are unbounded,
  so causality rests on the foliation alone; reported as fact.
- **S3 Cherenkov closure (R-EFT).** For every non-tensor mode, the minimum phase speed ω/k over k ∈ [2.4e-9/L★, p],
  the angles and backgrounds of S1. PASS iff that minimum is ≥ v_p = 1 − m_p²c⁴/(2E²) at E = 1e20 eV (protons) on both
  footings. If some mode dips below v_p with nonzero CHER1 strength, its loss length is computed with CHER1's routine
  unedited and S3 passes only if D exceeds both paths for both energies. Tensors: report c_T − 1 in the same backgrounds
  (PFT1 found ±2e-35) against 1 − v_p.
- **S4 the heavy mode (R-UV).** At each Λ_HL of the grid: the heavy mode's phase speed, its CHER1 strength at
  k/Λ_HL = 1 to 1e6 (while k ≤ p), and the loss length. Convergence before any extrapolation, as CUT1 rule 7 (slope of
  S k² stable to 1% over the last two decades and an analytic large-k form written before comparison), else UNRESOLVED.
  PASS iff some Λ_HL in LVUV1's range survives all four (energy, path) cases on both footings with nothing UNRESOLVED,
  or the heavy mode's strength is zero.
- **S5 preferred-frame bounds.** PFT1's O1–O4 at the candidate, PFT1's script unedited with η rebound. PASS iff all four
  pass.
- **S6 window (report).** Over the η scan: the range where S1, S2, S3 and S5 pass.

## Words

- **SPC1-BRANCH-OPEN**: S1, S2, S3, S5 pass at the candidate and S4 passes.
- **SPC1-BRANCH-OPEN-EFT-ONLY**: S1, S2, S3, S5 pass but S4 fails (the heavy mode reopens the channel in the z = 3
  completion); named.
- **SPC1-BRANCH-CLOSED**: S3 or S5 fails at the candidate and at every scanned η, or S1 fails at every scanned η; the
  blocking check named.
- **NOT EVALUABLE**: the committed machinery of CONE1, CHER1, LVUV1 or PFT1 cannot be run unedited, or S3 is UNRESOLVED.

Whatever the word, the note also states what superluminality costs: the Adams et al. criterion does not apply to a
Lorentz-violating theory (LVUV1 Part P), the new modes may themselves decay into gravitons above c (vacuum Cherenkov of
the new modes; information), and the branch reintroduces the superluminality CNG1 discussed, in the form khronometric
theory accepts. Nothing here is for or against string theory.

## Mutations (each writes `_MUTATE_` outputs, exit 1)

- **M1** η = 1.25 γ_L (CONE1's subluminal candidate): S3 must FAIL (front speed 0.894 < v_p).
- **M2** η → −η: S1 must FAIL.
- **M3** add α a_ia^i with α = 1e-2 (as PFT1 M1): S5 must FAIL.

## Lean (certificate and false twin)

`SuperluminalBranch.lean`: (a) for η, γ > 0, the front speed² γ/η exceeds 1 iff η < γ; (b) Cherenkov kinematics: a
particle of speed v_p ≤ 1 cannot emit a mode with phase speed ≥ 1 (cos θ_c = v_ph/v_p ≤ 1 fails unless equality);
(c) a massive dispersion ω² = m² + c²k² with c ≥ 1, m² ≥ 0 has ω/k ≥ 1 for every k > 0; (d) a phase speed falling as
Λ²/k³ drops below any v_p > 0 at large k (the heavy-mode trap). Build exit 0, standard axioms only. False twin: three
false claims, exactly three errors, exit 1.

## Addendum A1 (before any script or number)

Freezes the k grids, the background list, the exact rebinding of CONE1/CHER1/LVUV1/PFT1 names, the proton mass and v_p,
and the literature values read in full. Committed alone.
