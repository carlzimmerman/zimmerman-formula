# CUT2 — is the lab floor of CUT1's window (5.11 meV) superseded by the torque response of LVUV1's own static kernel?

Lane `closure_2026_12_20/CUT2_lab_floor_regrade`. Written **before** any script, Lean file or output of this lane, and
committed alone. Information only; adopts nothing; changes no gate word; **frozen v3s κ = 1/2 FITTED unchanged; canonical
(9.360324825027975e-11 m s⁻²) and alt (1.1312035414413022e-10 m s⁻²) footings computed separately, never pooled.** No
deposit, no edit of any published paper. No file of CUT1, LVUV1, C5 or `CHER_independent` is edited, except one dated
pointer section appended at the end of `CUT1_RESULT.md` after the graded run.

## Why this lane

- **CUT1** (`closure_2026_12_19/CUT1_uv_cutoff_cherenkov`, word CUT1-UV-SCALE-SAVES-WINDOW) reports a surviving Hořava
  scale range from a lab floor of 5.11e-3 eV up to an edge between 2.371 and 2.943 eV.
- **Where the floor came from.** LVUV1's addendum A1 froze it as ħc/(38.6 μm): the range above which Lee et al.
  (PRL 124, 101101; arXiv:2002.11761) exclude a gravitational-strength Yukawa term at 95% confidence. The addendum itself
  calls it an order-of-scale bound, because a z = 3 correction is not a Yukawa term.
- **What changed.** A separate calculation in the record (`closure_2026_12_20/CHER_independent/lab/RESULT.md`, commit
  cc76441429; called the lab note below) folds the four-pole static kernel of LVUV1's UV operators through the Lee et al.
  wedge patterns and compares with the 95 torque runs of Lee's dissertation. It reports Δχ² ≈ 1228 against Newton at
  5.1121 meV and says its Δχ² = +4 point first falls below 4 at 12.25 meV, as a sensitivity marker and not a calibrated
  bound. CUT1 was never re-graded with it (noted in `muse_glimmer_push/FINAL_SYNTHESIS.md`, route 11: unverified model
  output, used only as the prompt).
- **The question.** Does that calculation hold under an independent check, and if so what is the lower edge of CUT1's
  window?

## What was known before freezing (disclosure)

1. The lab note, its scripts and its recorded log were read in full, including every number quoted above, its variants
   (11.10 meV with doubled gap errors, 12.20 meV in the 52 to 3000 μm sample) and its Yukawa template uncertainties.
2. An exploratory reproduction was run in this session before freezing, with new code in SI units (own derivation of the
   torque formula, Gauss–Legendre radial quadrature; kept outside the repo, not committed). It gave: Newton χ² 278.516;
   amplitudes 0.84628, 0.88767, 0.88995; Δχ² = 1227.88 at 5.1121 meV, 73.61 at 8 meV, 12.09 at 10 meV, 4.507 at 12 meV,
   3.896 at 12.25 meV, 1.356 at 14 meV; the Δχ² = 4 root at 12.205 meV. These agree with the lab note.
3. The 2 × 2 static block was derived by hand from LVUV1's written operators (item 1 of the method below).
4. From the published paper (read on ar5iv): foil thicknesses 54 and 99 μm, pattern diameter 52 mm, 95 measurements of
   three torques between 52 μm and 3.0 mm, Newtonian fit χ² = 275.0 for ν = 285, the 38.6 μm limit, and the authors'
   likelihood (five floated nuisance parameters with penalties; gap error added to each point's variance through the
   model slope).
5. **Not run before freezing:** C1, C2, C3 and C4 below, variants V3 to V7, the three mutations, and the Lean file.
   Their thresholds are set here without their numbers.

Check C0 and variants V1 and V2 are therefore reproductions of numbers already seen. They are graded, but they are not
blind.

## Inputs, pinned by sha256 (the script refuses to run if one differs)

| File | sha256 |
|---|---|
| `closure_2026_12_20/CHER_independent/lab/Lee.txt` (95 runs; transcription of Lee's dissertation, Appendix A.1) | 1bf830d4df70973fc8d0d543181944a22d01f4f4b4903cb93b8c3ef2a144eb2b |
| `closure_2026_12_19/CUT1_uv_cutoff_cherenkov/cut1_results.json` | 1c51f9b704b9c07b1494ecd8cf38cf8148802d861ba817afdf6c161f78627eee |
| `closure_2026_12_19/LVUV1_lorentz_violating_uv/lvuv1_uv.py` | 012809922be7caaf2d947a5bee7b060cfd236ae4fc585f8ca3d511a6657a1af1 |
| `covariant_push_2026_10_22/C5_health/c5_health.py` | 41ee4792337db3154239e6f002a83aeebce2859607e80a13541115c3dcb0a5e4 |

The data file is read in place. The dissertation itself is **not** read in this lane: the transcription and the geometry
table below are taken from the lab note, which says it checked all 380 value and uncertainty pairs against the
university PDF. The result note repeats this limit.

Constants: G = 6.67430e-11 m³ kg⁻¹ s⁻²; ħc = 1.973269804e-7 eV m; old floor Λ_old = 5.1121e-3 eV; Lee limit 38.6 μm.

## Method (fixed now)

1. **Kernel.** LVUV1 adds −(∂ₖR_ij)²/(4Λ⁴) and +(Δ∂ᵢn)²/(4Λ⁴) to (R + K_ijK^ij − (1+β)θ²)/(4K). For a static scalar
   perturbation (lapse n, metric ζ) with wavenumber k and t = (ħck/Λ)⁴, the quadratic form is
   (k²/4)[t n² + 4nζ + (2 − 6t)ζ²], sourced by −ρn. The lapse response relative to Newton is

       F(q) = (1 − 3q⁴)/(1 − q⁴/2 + 3q⁸/2),   q = ħck/Λ.

   For the four roots q_j of the denominator in the upper half plane, z_j = −i q_j and w_j = 2(1 − 3q_j⁴)/(q_j D′(q_j)),
   the pair potential is V = −(G m₁m₂/r)[1 + Σ_j w_j exp(−z_j Λ r/ħc)].
2. **Extended bodies.** Two coaxial foils with N-fold wedge patterns (mass M, radii r_i to r_o, wedge angle β, thickness
   h), faces a distance s apart. For a term exp(−mr)/r the torque amplitude at harmonic n (n = N or an odd multiple) is

       T_n(s; m) = 2n G M₁M₂ ∫₀^∞ dk (k/p) e^{−ps} B(ph₁) B(ph₂) f₁(k) f₂(k),   p = √(k² + m²),
       B(x) = (1 − e^{−x})/x,   f(k) = sinc(nβ/2) · 2∫ r J_n(kr) dr /(r_o² − r_i²).

   The kernel torque is T_n(s; 0) + Σ_j w_j T_n(s; z_jΛ/ħc), real after the sum over conjugate poles.
3. **Geometry** (pendulum foil, then attractor foil; from the lab note's `lee.py`, which cites the dissertation's Tables
   4.1 to 4.5):

   | Pattern | Harmonics | M (g) | r_i (mm) | r_o (mm) | β (deg) | h (μm) |
   |---|---|---|---|---|---|---|
   | inner, 120-fold | 120 | 0.65749 / 1.19856 | 13.0032 / 13.0046 | 22.9971 / 22.9980 | 1.4915 / 1.4895 | 54.33 / 98.58 |
   | outer, 18-fold | 18, 54 | 0.22402 / 0.40955 | 23.5052 / 23.5062 | 25.9983 / 25.9997 | 9.9809 / 9.9837 | 54.13 / 98.62 |

4. **Quadrature.** Midpoint rule in k with step 10 m⁻¹ up to 1.0e5 m⁻¹. Radial integral by 16-point Gauss–Legendre
   panels: 80 panels on the inner annulus, 24 on the outer.
5. **Primary statistic P** (the lab note's, so that the comparison is like for like). One amplitude A_h ≥ 0 per harmonic,
   shared by all gaps. Per run, covariance diag(σ²) + δs² g gᵀ, with g the Newtonian slopes ∂T/∂s times the Newtonian
   amplitudes from a diagonal-weight fit; these weights are held fixed for every model. All 95 runs, 285 torques.
   Δχ²(Λ) = χ²(Λ) − χ²(Newton).
6. **Marker Λ₄.** Scan Λ from 1.00 to 30.00 meV in steps of 0.05 meV, then 40 log-spaced values to 100 meV. Λ₄ is the
   root of Δχ² = 4 between the highest scan value with Δχ² ≥ 4 and the next one (Brent, to 1e-7 eV). It is a
   **sensitivity marker of a simplified likelihood**, never called a confidence bound.
7. **Variants** (each gives Δχ²(Λ_old) and a marker):
   - V1: gap errors doubled.
   - V2: runs with 52 μm ≤ s ≤ 3000 μm only.
   - V3: self-consistent covariance. Slopes from the model under test with its own fitted amplitudes, iterated four
     times, for Newton and for each Λ.
   - V4: runs with s ≥ 60 μm only.
   - V5a: the 120ω torques only. V5b: the 18ω and 54ω torques only. Information only.
   - V6: threshold measured from the scan minimum: Δχ²(Λ) − min = 3.84.
   - V7+ and V7−: every gap shifted by +3 μm or −3 μm before the model is evaluated (Newton and Λ alike).
8. **Machinery for C1.** `lvuv1_uv.py` is executed unedited up to its line `# Lambda_HL range (addendum A1)`, with its
   output silenced and the command line hidden from it (so that this lane's `--mutate` flag cannot switch on LVUV1's own
   mutations). That gives C5's 10-field quadratic matrix plus LVUV1's UV block (`mats_uv`) and C5's background routine
   (`bg`).

## Checks

- **C0 — reproduction (seen before freezing).** PASS iff Newton χ² is within [278.50, 278.53], the three Newtonian
  amplitudes are within 1e-4 of 0.84628, 0.88767, 0.88995, Δχ²(Λ_old) is within 0.5 of 1227.88, and Λ₄ lies in
  [12.20, 12.25] meV (the lab note's bracketing scan cell).
- **C1 — the kernel from LVUV1's full matrix (blind).** Take the ω⁰ coefficient of the 10 × 10 matrix with the UV block,
  solve it for a unit source on n, and divide the n response by the same response without the UV block. Compare with
  F(q) at q ∈ {0.1, 0.5, 3^(−1/4), 0.9, 2, 5}, for Λ = 12.25 meV and Λ_old, on both footings, at the candidate
  (β = 1e-3, η = 1.25 γ_L, γ_F = γ_L, μ_K = 0, L★ = 24 pc), for backgrounds y ∈ {0, 1, 1e8, g_lab/a₀} with
  g_lab = 9.80665 m s⁻², and θ ∈ {0, 0.3, π/2}.
  - **PASS** iff max |ratio − F(q)| ≤ 1e-9 over all 288 points.
  - If the static matrix is singular at a point, the solve is restricted to the fields with a non-zero row, and this is
    stated. If the response without the UV block is zero or undefined there, the point is NOT EVALUABLE and C1 cannot
    pass.
- **C2 — extended bodies against a real-space integral (blind).** A toy pair with every scale comparable: N = 6 wedges;
  body 1 with r 0.30 to 0.50 mm, β = 28°, h = 54 μm; body 2 with r 0.31 to 0.52 mm, β = 25°, h = 99 μm; density
  21 450 kg m⁻³; gaps 100 and 250 μm. Kernels: Newton; four-pole at 12.25 meV and at Λ_old; real Yukawa with α = 1 and
  range 38.6 μm.
  - **Real space.** The energy U(φ₀) is summed directly over pairs of Gauss–Legendre nodes in (r, φ, z) of one wedge of
    body 1 against all of body 2, at 17 angles across half a period. A cosine transform gives the amplitudes at
    harmonics 6 and 18. Node counts per wedge (10, 12, 5), and (14, 18, 7) for convergence.
  - **Formula.** Item 2, same routine as for the real patterns, with k step 50 m⁻¹ up to 1.0e6 m⁻¹ and 24 panels.
  - **PASS** iff every formula value agrees with the refined real-space value to 1e-4 of the Newtonian amplitude at the
    same harmonic and gap (16 comparisons), **and** the two real-space node counts agree to 1e-5 of it. If the second
    part fails, C2 is NOT EVALUABLE.
- **C3 — calibration against the published limit (blind).** With statistic P and a real Yukawa term α exp(−r/λ), scan λ
  from 20 to 80 μm in steps of 0.5 μm. At each λ, profile χ² over α (bounded scalar minimisation on [−20, 20], amplitudes
  refitted at each α). λ_cal is the smallest λ above which both α = +1 and α = −1 lie more than Δχ² = 4 above that
  minimum at every scan value, refined by root finding on the binding sign.
  - **PASS** iff 0.85 ≤ λ_cal/38.6 μm ≤ 1.15.
  - r = λ_cal/38.6 μm is reported. The kernel's lengths scale as 1/Λ, so the calibration-scaled marker is Λ₄ × r.
- **C4 — numerical convergence (blind for the base grid).** Repeat P with k step 5 m⁻¹ up to 1.5e5 m⁻¹ and twice the
  panels. PASS iff Λ₄ moves by less than 0.005 meV and Δχ²(Λ_old) by less than 0.5.
- **C5 — is the old floor disfavoured?** PASS iff Δχ²(Λ_old) > 25 under P and under each of V1, V2, V3, V4, V6, V7+, V7−.
  V5a and V5b are reported and not graded.
- **C6 — the window.** From CUT1's pinned results:
  - at the two grid values that bracket Λ₄ (0.0051121 eV and 1 eV), all 32 survival entries per value are marked
    surviving, none unresolved, none unhealthy;
  - D·Λ² agrees between those two values to 1e-4 in every entry (CUT1's exact 1/Λ² scaling);
  - D(Λ₄) = D(1 eV)/Λ₄² exceeds 3.086e24 m in every entry;
  - Λ₄ < 2.371 eV.
  PASS iff all four hold. **No new Cherenkov-loss run is made**, and the health test is not repeated at Λ₄ itself: CUT1
  ran it at the two bracketing values only. The result note says so.

## Mutations (declared now; each must bite; each writes its own `_MUTATE_Mx` output files)

A mutation run executes only the block its bite refers to and what that block needs.

- **M1.** In the closed form used by C1, flip the sign of the lapse operator: F_mut = (1 − 3q⁴)/(1 + q⁴/2 − 3q⁸/2).
  C1 must FAIL; bite line: max |ratio − F_mut| > 1e-3.
- **M2.** In the formula used by C2, set the thickness factor B to 1 (thin sheets). C2 must FAIL; bite line: largest
  disagreement > 0.1 of the Newtonian amplitude.
- **M3.** Replace the four-pole kernel by one real Yukawa term with α = +1 and range ħc/Λ, the reading behind the old
  floor. C5 must FAIL; bite line: Δχ²(Λ_old) < 25 under P. Its marker is reported for information.

## Lean

`LabFloor.lean`, physics premises as hypotheses, no axiom declarations:

- (a) the static block: if (k²/4)(2t n + 4ζ) = ρ and 4n + 2(2 − 6t)ζ = 0, then k²(1 − t/2 + 3t²/2) n = −ρ(1 − 3t);
- (b) the denominator has no real zero: 1 − t/2 + 3t²/2 ≥ 23/24 for every real t;
- (c) the response changes sign at t = 1/3: for t > 1/3, (1 − 3t)/(1 − t/2 + 3t²/2) < 0;
- (d) the window is closed downward: if D(Λ) = c/Λ² with c > 0, 0 < Λ₁ ≤ Λ₂ and L < c/Λ₂², then L < c/Λ₁².

Numerical instances that use the run's numbers may be added after the run and are flagged as such. A false twin must
fail to build. Build with the record's relative-path command, so logs carry no home path.

## Verdict words

- **CUT2-FLOOR-MOVES**: C0, C1, C2, C3, C4, C5 and C6 pass. The lower edge of CUT1's window is re-graded to Λ₄ (primary
  statistic, quoted to 0.1 meV), stated as a Δχ² = +4 sensitivity marker with its bracket: the lowest and highest of the
  markers of P, V1, V2, V3, V4, V6, V7± and of the calibration-scaled marker Λ₄ × r. The window reads [Λ₄, edge between
  2.371 and 2.943 eV].
- **CUT2-FLOOR-STANDS**: C0 to C4 pass and Δχ²(Λ_old) < 4 under P.
- **CUT2-WINDOW-CLOSES**: as FLOOR-MOVES, but Λ₄ ≥ 2.371 eV.
- **CUT2-NOT-DECIDED**: anything else. The failing check is named.

Whatever the word: CUT1's graded word and files stand as recorded; the law, a₀ and κ are untouched; κ = 1/2 stays FITTED.
The floor is specific to LVUV1's operators with unit coefficients; another UV action needs its own kernel.
