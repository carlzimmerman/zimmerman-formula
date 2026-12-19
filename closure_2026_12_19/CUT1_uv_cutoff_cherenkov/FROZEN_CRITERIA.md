# CUT1 — does the record's own UV scale switch off the gravitational Cherenkov loss that closes CONE1's subluminal window?

Lane `closure_2026_12_19/CUT1_uv_cutoff_cherenkov`. Charter written **before** any script, Lean file, number or note of
this lane, and committed alone. Information only; adopts nothing; changes no gate word; **frozen v3s κ = 1/2 FITTED
unchanged; canonical (9.360324825027975e-11 m s⁻²) and alt (1.1312035414413022e-10 m s⁻²) footings computed separately,
never pooled; no existing or tracked file edited.**

## Why this lane

- **CONE1** (`closure_2026_12_19/CONE1_subluminal_khronon_window`) found a healthy window of the A33-covariant khronon + P
  family T(β > 0, η > 0, γ_F = γ_L, μ_K = 0) with every mode at or below c. Candidate: β = 1e-3, η = 1.25 γ_L, L★ = 24 pc.
  Front speeds: scalar and vector v² = 0.8; tensors exactly luminal.
- **CHER1** (`closure_2026_12_19/CHER1_gravitational_cherenkov_window`, result commit 24fe523f67) found that in the cosmic
  ray's own field the slow P-sector modes couple to matter with a strength flat in k that saturates at
  S∞ = (8/3)(a₀L★/c²)². If emission runs up to k = p, protons of 1e19 to 1e20 eV lose their energy within 2.5e7 to
  3.7e10 m. The window survives only if emission is cut off at k_c below about 0.3 to 1 TeV (100 Mpc path) or 30 to
  110 TeV (10 kpc path).
- **The record's own candidate cutoffs:**
  - **Strong coupling gives none.** C5 H8 (`covariant_push_2026_10_22/C5_health/README.md`) found the k⁴ scalar weakly
    coupled on every sub-Hubble scale. Its strong-coupling momenta (7.5e-112 eV, 2.5e-68 eV) lie below H. CUT1 restates
    this and does not reopen it.
  - **The Hořava UV scale Λ_HL might.** LVUV1 (`closure_2026_12_19/LVUV1_lorentz_violating_uv`, script at 792c821017)
    adds z = 3 operators at Λ_HL. Its addendum A1 (committed) fixes the allowed range from a lab lower end
    ħc/(38.6 μm) = 5.11e-3 eV to the matter-sector upper end π M_pl,red √(1e-23) ≈ 2.4e16 eV. That range reaches far below
    a TeV. Above Λ_HL a z = 3 term pushes ω/k up as k², so a slow mode becomes faster than light. A mode faster than the
    cosmic ray cannot be emitted as Cherenkov radiation.
- **Hence the question.** For Λ_HL inside LVUV1's allowed range, does every mode's Cherenkov channel close at a k_c low
  enough for UHE cosmic rays to survive? Or does some mode stay slow above Λ_HL and keep the channel open?
- **The trap to check.** LVUV1's own smoke tests found that the lapse operator adds a sixth, heavy mode with
  ω² ≈ 2Λ⁴/(η k⁴). Its phase speed falls as Λ²/k³, so at k ≫ Λ it is **slow**, not fast. Whether it couples to matter
  decides the lane.

## Record checked before freezing

- `CHER1_RESULT.md`, `cher1_converged.py`/`.out` (24fe523f67): S∞, the loss law and the survival cutoffs.
- `CHER1/SurvivalBound.lean`: D_loss = 2/(S G p k_c²) form, antitone in k_c.
- `LVUV1/FROZEN_CRITERIA.md`, `CHARTER_ADDENDUM_A1.md`, `lvuv1_uv.py` (792c821017): the operators and the Λ_HL range.
  LVUV1's graded outputs are **not committed** at chartering. CUT1 uses only LVUV1's committed operators and the range
  fixed in its committed addendum, and recomputes every health statement it needs. If LVUV1's result note lands, CUT1
  cites it and says whether the two agree.

## Method (fixed now)

1. **Machinery.**
   - `cut1_cutoff.py` executes LVUV1's committed `lvuv1_uv.py` source unedited up to the start of its grid (the matrices
     `mats_uv`, `modes_uv`, BPS-sign operators and footings).
   - It executes CHER1's committed strength routine unedited, from `cher1_cherenkov.py` / `cher1_converged.py`: the
     vertex ĵ, the per-mode strength R = v·⟨Σ|ĵ·e|²/(e†(M1+2ωM2)e)⟩ over 8 azimuths, and the slowed-tensor reference.
   - Output files are redirected so neither lane's records are touched.
2. **Background.** The cosmic ray's own field at saturation, as CHER1's converged run: y = 1e8, angle-averaged over
   CHER1's three cos θ values. Candidate β = 1e-3, η = 1.25 γ_L; also η/γ_L ∈ {1 + 1e-6, 2, 4}.
3. **Λ_HL grid** (eV): 5.11e-3 (lab end), 1, 1e3, 1e6, 1e9, 1e11, 1e12, 1e13, 2.4e16 (upper end), on each footing.
4. **k grid per Λ_HL:** k/Λ_HL = 1e-3, 1e-2, 0.1, 0.3, 1, 3, 10, 1e2, 1e3, 1e4, 1e5, 1e6, while k ≤ p. The particle is
   taken at v_p = 1 − 1/(2γ²), with p = 1e19 and 1e20 eV (proton).
5. **Emission rule per mode and k.** A mode can be emitted at k iff its phase speed ω/k < v_p and its strength R > 0.
   k_c(mode) is the largest k on the grid where it can be emitted. Bisection in log k between grid points gives k_c to
   relative 1e-3.
6. **Loss.** dE/dt = Σ_modes ∫₀^{k_c} S(k) G p² k dk, with S(k) the computed strength and the trapezoid in log k. On any
   range beyond the grid top where a mode stays emitting, apply rule 7. D = c p / (dE/dt).
7. **Convergence before any extrapolation** (lesson of CHER1). A mode that still emits at the grid top may be extrapolated
   to k = p only if:
   - its log-log slope of S·k² agrees to 1% over the last two grid decades, **and**
   - its analytic large-k form, written down in the result note **before** the comparison, matches the numeric value at
     the top two points to 1%.
   Otherwise its loss is reported as **UNRESOLVED**, and the word cannot be a pass for that Λ_HL.
8. **Health at each Λ_HL** (needed because CUT1's grid differs from LVUV1's). Use LVUV1's Krein-sign and ω² ≥ 0 tests,
   unedited, at every (Λ_HL, k) point of CUT1's grid. A point that fails is reported and that Λ_HL is not counted.

## Checks

- **K1 (crossover).** For each mode that is slow below Λ_HL, report k_x, the k where ω/k crosses v_p.
  - **PASS** iff k_x exists for every such mode at every grid Λ_HL.
  - Also report k_x/Λ_HL against the toy value (1 − v²)^{1/4} for ω² = v²k² + k⁶/Λ⁴ (information).
- **K2 (the heavy mode).** For LVUV1's sixth mode, report:
  - its phase speed;
  - its strength R at k/Λ_HL = 1 to 1e6;
  - whether it is emitted.
  If it is emitted with R > 0 at k ≫ Λ_HL, K2 records that it **reopens** the channel. K3 then includes it at its full,
  converged (rule 7) value.
- **K3 (survival).** At each grid Λ_HL, on each footing, for p = 1e19 and 1e20 eV and paths 10 kpc (3.086e20 m) and
  100 Mpc (3.086e24 m): **survive** iff D > path.
  - **PASS** iff some Λ_HL inside [5.11e-3 eV, 2.4e16 eV] survives all four (p, path) cases on both footings, with no
    UNRESOLVED mode and no failed health point.
  - Report the surviving Λ_HL range (bisected to 0.1 dex at its upper edge).
- **K4 (what the window still needs).** For the surviving range, report:
  - whether the static law changes. Bound it with LVUV1-style (rΛ)⁻² at 1 AU, 24 pc and 1 kpc; PASS iff below 1e-20.
  - any other bound on Λ_HL in that range that CUT1 finds in the record or names from the literature. Name only; a bound
    not read in full is listed as UNREAD.
- **K5 (strong coupling, restated).** Re-run C5's H8 formulas at the candidate. PASS iff p_sc < H_native on both footings,
  i.e. strong coupling gives no cutoff. Information; it does not move the word.

## Mutations (declared now; each must bite)

- **M1.** Drop the z = 3 term of the P sector only (keep the other UV operators). The P modes then stay slow above
  Λ_HL. K3 must FAIL at every Λ_HL.
- **M2.** Flip the sign of the lapse operator (LVUV1's tachyonic sign). The K-step health check must flag every Λ_HL.
- **M3.** Multiply S by 1e6. The surviving range must shrink by 3 dex at its upper edge (D ∝ 1/(S k_c²)), within 0.2 dex.

## Lean

Certify, with the physics premises as explicit hypotheses and no axiom declarations:
- (a) for ω² = v²k² + k⁶/Λ⁴ with 0 < v < 1 and v_p ≤ 1, the crossover exists and k_x ≤ Λ(1 − v²)^{1/4}·c₀ for the stated
- (b) D = 2/(S G p k_c²) is antitone in k_c, and survival holds iff k_c² < 2/(S G p L) (reuse or restate CHER1's
  SurvivalBound);
- (c) if a mode's phase speed falls as Λ²/k³, it is below any v_p > 0 for all large k (the trap: such a mode never closes
  its channel by itself).

A false twin must fail to build. Build with the record's relative-path command, so logs carry no home path.

## Verdict words

- **CUT1-UV-SCALE-SAVES-WINDOW**: K1, K3 and K4 pass. A stated Λ_HL range inside LVUV1's allowed range switches off the
  Cherenkov loss, with every mode either crossing above v_p or not coupling. CONE1's subluminal window is reopened,
  conditional on a Hořava UV at that scale.
- **CUT1-CHANNEL-STAYS-OPEN**: K3 fails at every Λ_HL. The blocking mode is named (for example the heavy lapse mode of K2).
  The subluminal window stays closed by CHER1, and the superluminal causal branch is the remaining door.
- **NOT EVALUABLE**: LVUV1's or CHER1's committed machinery cannot be executed unedited, or the K3 loss is UNRESOLVED at
  every Λ_HL. The reason is stated.

Whatever the word: the law, a₀ and κ are untouched, and κ = 1/2 stays FITTED.
