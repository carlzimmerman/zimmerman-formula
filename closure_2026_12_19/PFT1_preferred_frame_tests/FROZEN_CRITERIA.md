# PFT1 — FROZEN CRITERIA (written before any script, Lean file or number)

**Question.** Carl's frozen theory has a preferred frame (khronon + P). CONE1 found its healthy subluminal window
(A33-covariant family, candidate β = 1e-3, η = 1.25 γ_L, γ_F = γ_L, μ_K = 0, L★ = 24 pc) and LVUV1 found a healthy
Hořava z = 3 extension of it. Do the measured bounds on preferred-frame effects (PPN α1 and α2, the tensor speed, the
cosmological vs local G, and binary-pulsar radiation) exclude that window, the candidate, or neither?

This is link 2 of the no-go chain discussed on 12-19: if the preferred frame dies, CNG1 and CNG2 apply to whatever
realisation is left. If it survives, the theory stands and the chain has no second link. Either outcome is reported.

Information only. No gate word moves. Frozen v3s κ = 1/2 stays FITTED; the law, a0 and κ are untouched. Canonical and
alt footings are computed separately and never pooled.

## Record checked before freezing

- CONE1 (`closure_2026_12_19/CONE1_subluminal_khronon_window/`): window and candidate above; its RESULT item 3 says
  "khronon PPN and BBN (G_cosmo/G_N) bounds on β were not checked". PFT1 is that check.
- LVUV1 (same folder date): BPS map M_P² = 1/(2K), λ_BPS = 1 + β, ξ = 1, α_BPS = 0 (residual 0). Tensor speed 1.
- PNX1 (`closure_2026_12_10/PNX1_pn_from_action/`): for form (A) (no khronon kinetic term) the screened free-clock
  regime gives γ = β_PPN = 1, α1 = α2 = 0, but the moving-source case with the clock held in the cosmic frame is
  INCONSISTENT; the missing piece is the P-sector's khronon current. The CONE1 action contains that sector
  ((η/2)E_iE^i, the P–lapse coupling, β θ²). PFT1 must solve the moving-source problem with it.
- C5 `bg()`: in the screened regime u0 = a0 y/(1+y) → a0 and M_T = a0/(a0 − u0) grows like y: P becomes heavy.
  CHER1 confirmed this screening is mass-like.
- CHER1 (another session's lane): the subluminal window is excluded by gravitational Cherenkov unless the new modes'
  matter coupling is cut off below about a TeV; CUT1 is testing that cutoff. **PFT1 does not address Cherenkov.**
- Pure khronometric formulas (calibration only): with L = (M_P²/2)[K_ijK^ij − λ_BPS K² + ξ R + α a_ia^i] and
  λ_kh = λ_BPS − 1, β_kh = 1 − ξ (Blas–Pujolàs–Sibiryakov 1007.3503; Blas–Sanctuary 1105.5149):
  α1 = 4(α − 2β_kh)/(β_kh − 1), α2 = (α − 2β_kh)(α − λ_kh − 3β_kh + ...)/(...) [exact form frozen in addendum A1],
  G_N = G/(1 − α/2), G_cos = G/(1 + (β_kh + 3λ_kh)/2). At α = β_kh = 0 the α1 and α2 formulas are 0/0 and the pure
  khronon speed diverges, so the CONE1 numbers must come from the P-inclusive action, not from these formulas.

## Observables and checks

All derived from the CONE1 action (C5 family T(β, η, γ_L, γ_F, μ_K = 0, W), A33 form) by linearising about the
screened background for g ≫ a0, with y = g/a0 on the grid {1e3, 1e6, 1e9, 5e10 (1 AU), 1e12, 1e15}.

- **C0 calibration (must pass for any other word to stand).** With P removed and α ≠ 0, the script reproduces the
  frozen khronometric α1, α2, G_cos/G_N formulas symbolically (residual 0) and at three numeric points to 1e-10.
- **O1 PPN α1, α2.** Field of a point mass moving at velocity w relative to the khronon frame, to O(w²) and first
  order in G M, read in the PPN gauge. Pass: |α1| and |α2| below the weak-field (solar-system / lunar-ranging) bounds
  AND below the strong-field pulsar bounds α̂1, α̂2 with compact-object sensitivities set to zero (weak-field transfer;
  stated as a caveat, not hidden). Graded at y = 5e10 and at the largest y; the full y grid is reported.
  If the moving-source system has no consistent solution at O(w²), O1 is **NOT EVALUABLE** and the reason is named.
- **O2 G_cos/G_N.** Ratio of the Friedmann-equation G (background with the cold-dark-energy and khronon sectors as in
  CONE1's de Sitter check) to the Newtonian G of O1. Pass: within the BBN bound frozen in A1.
- **O3 tensor speed.** c_T from the tensor block. Pass: within the GW170817 / GRB 170817A bound frozen in A1.
- **O4 binary-pulsar radiation (weak field).** Energy flux into the scalar and vector modes (speed² 0.8 at k ≪ Λ) from
  a Newtonian binary with zero sensitivities, as a fraction of the GR quadrupole flux, for the frozen system of A1.
  Pass: fraction below the measured Ṗ_b/Ṗ_b,GR uncertainty (2σ). Dipole radiation needs strong-field sensitivities:
  **reported NOT EVALUABLE** unless computed from the action; it does not block the word.
- **O5 window scan.** If the candidate fails any of O1–O4, scan β ∈ [1e-18, 1] (log, 37 points) and
  η/γ_L ∈ [1 + 1e-17, 2] (log in η/γ_L − 1, 17 points), keeping CONE1's health conditions, and report the surviving
  region (possibly empty).

## Words

- **PFT1-FRAME-SURVIVES**: C0 passes and the candidate passes O1, O2, O3, O4.
- **PFT1-CANDIDATE-EXCLUDED-WINDOW-SURVIVES**: C0 passes, the candidate fails one of O1–O4, O5 finds a non-empty
  region that passes all of them and CONE1's health conditions.
- **PFT1-FRAME-EXCLUDED**: C0 passes and O5's region is empty.
- **NOT EVALUABLE**: C0 fails, or O1 has no consistent solution. Then link 2 stays open; nothing else is claimed.

The word speaks only about preferred-frame bounds. It says nothing about Cherenkov (CHER1 / CUT1) or string theory.

## Mutations (each writes `_MUTATE_` outputs and exits 1; normal run exits 0 only if no mutation)

- **M1** add α_BPS a_ia^i with α = 1e-2 (P kept): O1 must fail (α1 near −4α is far above the bound).
- **M2** ξ = 1 − 1e-12 (tensor speed off light speed by ~5e-13): O3 must fail.
- **M3** β = 10: O2 must fail.

Bite lines one-sided, from computed values, with wide margins.

## Lean (certificate and false twin)

`PreferredFrame.lean`: (a) the khronometric α1 formula vanishes when α = 2β_kh, and is ≤ 4|α|/(1 − |β_kh|) in
magnitude for |β_kh| < 1; (b) G_cos/G_N = (2 − α)/(2 + β_kh + 3λ_kh), and at α = β_kh = 0 its distance from 1 is
≤ 3λ_kh/2 for λ_kh ≥ 0; (c) ξ = 1 gives c_T = 1; (d) conditional: if every graded observable is inside its bound,
the word is FRAME-SURVIVES (pure logic over the check list). Build exit 0, standard axioms only.
`PreferredFrame_MUTATE.lean`: three false claims (α1 vanishes for every α; G_cos = G_N for every λ_kh; the conditional
without one premise), exactly three errors, exit 1.

## Addendum A1 (before any script or number)

Freezes, from the primary papers: the exact α2 khronometric formula; weak-field α1 (lunar laser ranging) and α2
(solar spin axis) bounds; strong-field α̂1 (Shao & Wex 2012, arXiv:1209.4503) and α̂2 (Shao et al. 2013,
arXiv:1307.2552, |α̂2| < 1.6e-9 at 95%, with its convention factor); the GW170817 tensor-speed bound
(−3e-15 ≤ c_T − 1 ≤ 7e-16); the BBN bound on G_cos/G_N; the binary system and its Ṗ_b ratio for O4. If a value
cannot be verified from the primary source, the check using it is NOT EVALUABLE.

## Caveats frozen now

- Weak-field transfer of strong-field pulsar bounds assumes small khronon sensitivities; for this action they are not
  computed.
- Linear order in G M and O(w²) only; non-linear W(u) effects in the transition region y ~ 1 are outside the PPN
  regime and not tested.
- The solar system sits in the screened regime; the unscreened regime (PNX1 U) is not where these bounds live.
