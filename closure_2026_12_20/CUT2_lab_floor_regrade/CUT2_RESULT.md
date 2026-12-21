# CUT2 — result

**Graded word: CUT2-FLOOR-MOVES (checks 7/7).**

The lab floor of CUT1's window moves from 5.11 meV to **12.2 meV**. CUT1's window now reads: Λ_HL between 12.2 meV and
an edge between 2.371 and 2.943 eV. In lengths, ħc/Λ_HL runs from about 67 to 84 nm (the edge) up to 16.2 μm (the floor;
it was 38.6 μm). The window is 2.29 to 2.38 dex wide (it was 2.67 to 2.76) and stays open.

**The 12.2 meV figure is a sensitivity marker, not a confidence bound.** It is where Δχ² against Newton falls to +4 in a
simplified likelihood of the Lee et al. torque data. Its bracket over the registered variants and the calibration is
11.1 to 12.7 meV. At the old floor, 5.1121 meV, the same likelihood gives Δχ² between 991 and 1289.

Information only; adopts nothing; no gate word moves. CUT1's graded word and files stand as recorded. The law, a₀ and κ
are untouched; frozen v3s κ = ½ stays FITTED. The torque analysis does not depend on the footing; C1 and C6 were run on
the canonical and alt footings separately and never pooled.

Run as frozen: charter 715df71fcf, addendum A1 3b26bfdb32, script d694291e84, all committed before the graded run.
Graded run time 884 s, one process. Output files: `cut2_lab_floor.out` and `cut2_results.json`.

## Why the floor moves

- **The old floor** (LVUV1 addendum A1, reused by CUT1) was ħc/(38.6 μm): it read the z = 3 correction as a Yukawa term
  of range ħc/Λ at gravitational strength, and took Lee et al.'s 95% range limit for such a term. The addendum called
  it an order-of-scale bound.
- **The kernel is not that.** LVUV1's two metric operators give the static response F(q) = (1 − 3q⁴)/(1 − q⁴/2 + 3q⁸/2),
  q = ħck/Λ. Its four complex poles give a potential 1 + Σ w_j exp(−z_j Λr/ħc) with z = 0.3182 ± 0.8957i and
  0.8957 ± 0.3182i, and weights of modulus 0.626. The slowest pair decays over 3.14 ħc/Λ and oscillates. At 5.1121 meV
  that is 121 μm, well inside the measured gaps.
- **Mutation M3 shows this is the cause.** With one Yukawa term of range ħc/Λ in place of the four poles, the same data
  and statistic give Δχ² = −0.05 at 5.1121 meV and a marker of 4.67 meV, close to the old floor.

## Checks

| Check | Result |
|---|---|
| C0 reproduction (seen before freezing) | PASS. Newton χ² = 278.516 for 285 torques (282 nominal degrees of freedom); amplitudes 0.84628, 0.88767, 0.88995; Δχ²(5.1121 meV) = 1227.88; marker 12.205 meV. The lab note reports the same values and the scan cell 12.20 to 12.25 meV. |
| C1 kernel from LVUV1's full matrix (blind) | PASS. The lapse response of the 10-field static matrix with the UV block, over the response without it, equals F(q) to 1.1e-19 at all 288 points: both footings, backgrounds y = 0, 1, 1e8 and g_lab/a₀ (1.05e11 and 8.7e10), three angles, two Λ, six q. No field had to be dropped; none not evaluable. The largest deviation sits at the zero of F (q = 3^(−1/4)). |
| C2 extended bodies against a real-space sum (blind; node counts by addendum A1) | PASS. For a toy pair of 6-fold wedge patterns, the Fourier–Bessel formula and a direct sum over node pairs agree to 4.3e-9 of the Newtonian amplitude in all 16 comparisons (2 gaps, harmonics 6 and 18, Newton, both four-pole scales and a Yukawa term). The two node counts agree to 3.1e-9. Signs agree, including the negative torques of the four-pole kernel. |
| C3 calibration (blind) | PASS. The same statistic excludes a gravitational-strength Yukawa term of either sign above λ_cal = 40.32 μm; the published limit is 38.6 μm. r = 1.0445. |
| C4 quadrature (blind for the base grid) | PASS. Halving the k step, raising the ceiling and doubling the panels moves the marker by 8e-7 meV and Δχ²(5.1121 meV) by 4e-8. |
| C5 old floor disfavoured | PASS. Δχ²(5.1121 meV): P 1227.9, V1 990.8, V2 1226.8, V3 1194.9, V4 1162.8, V6 1227.9, V7+ 1288.8, V7− 1164.7 (threshold 25). |
| C6 window | PASS. CUT1's entries at 0.0051121 eV and 1 eV are all surviving, resolved and healthy (32 each); D·Λ² agrees between them to 1.1e-5; the smallest loss distance at the marker is 1.43e29 m against 3.086e24 m for 100 Mpc; the marker is below 2.371 eV. |

## The marker under each treatment

| Treatment | Torques | Newton χ² | Δχ² at 5.1121 meV | Marker (meV) |
|---|---|---|---|---|
| P (primary) | 285 | 278.516 | 1227.88 | **12.205** |
| V1 gap errors doubled | 285 | 270.934 | 990.75 | 11.076 |
| V2 gaps 52 to 3000 μm | 255 | 263.529 | 1226.83 | 12.196 |
| V3 self-consistent covariance | 285 | 278.515 | 1194.93 | 12.192 |
| V4 gaps ≥ 60 μm | 180 | 188.851 | 1162.78 | 11.731 |
| V6 Δχ² = 3.84 above the scan minimum | 285 | — | 1227.94 | 12.298 |
| V7+ all gaps +3 μm | 285 | 278.647 | 1288.75 | 12.243 |
| V7− all gaps −3 μm | 285 | 278.394 | 1164.69 | 12.100 |
| Calibration-scaled, Λ₄ × r | | | | 12.748 |
| V5a 120ω only (information) | 95 | 60.998 | 1209.35 | 12.057 |
| V5b 18ω and 54ω only (information) | 190 | 217.871 | 22.32 | 5.731 |

- Δχ² under P along the scan: 73.61 at 8 meV, 12.09 at 10 meV, 4.507 at 12 meV, 3.896 at 12.25 meV, 1.356 at 14 meV,
  0.458 at 16 meV, 0.159 at 20 meV, −0.045 at 30 meV. The scan minimum is −0.054 at 27.9 meV: no scale is preferred
  over Newton.
- The crossing is single: every one of the 225 scan values below the marker has Δχ² ≥ 4 (the lowest is 4.13 at
  12.15 meV), and every value above it has Δχ² < 4.
- **The 120ω torques carry the sensitivity** (V5a against V5b). Without them the old floor would be disfavoured only at
  Δχ² = 22 and the marker would sit at 5.7 meV.
- The lab note's variants are reproduced: 11.08 meV here against its 11.10 (doubled gap errors) and 12.20 against 12.20
  (52 to 3000 μm), on its 0.05 meV grid.

## Calibration against the published limit (C3)

- The binding sign is α = +1: the data mildly prefer a positive α near 40 μm (best fit +0.45 at 40 μm, weak-signal
  uncertainty 0.28). α = −1 is excluded from 24.5 μm upward.
- λ_cal/38.6 μm = 1.0445. This simplified likelihood is therefore about 4% **less** sensitive in length than the
  authors' full analysis. The kernel's lengths scale as 1/Λ, so the full analysis would put the marker near 12.7 meV,
  not lower. That value is the upper end of the bracket.
- Weak-signal σ(α), information: 5.29 at 20 μm, 0.283 at 40 μm, 0.150 at 50 μm, 0.0466 at 100 μm. The lab note has
  the same four numbers and quotes the dissertation's as 6.47, 0.286, 0.142 and 0.0326. The 100 μm value differs by
  43%; ranges near 40 to 50 μm, where the marker is set, agree to 6%.

## Mutations

- **M1 bites** (exit 1). The lapse sign is flipped in the closed form only. The response of LVUV1's full matrix then misses it by up to
  0.684 over the 288 points, against the bite line 1e-3, so C1 fails as registered.
- **M2 bites** (exit 1). The thickness factor is set to 1 in the formula (foils treated as thin sheets). The formula then misses the
  real-space sum by up to 2.5e2 of the Newtonian amplitude (harmonic 18, four-pole kernel at 12.25 meV, gap 250 μm), and
  by 1.95 already for the Newtonian torque of harmonic 6 at 100 μm, against the bite line 0.1. C2 fails as registered.
- **M3 bites** (exit 1). One Yukawa term (α = +1, range ħc/Λ) in place of the four poles: Δχ²(5.1121 meV) = −0.05
  against the threshold 25, so C5 fails as registered. The marker under the mutation is 4.67 meV (information).

Each mutation wrote its own files (`cut2_lab_floor_MUTATE_Mx.out`, `cut2_results_MUTATE_Mx.json`) and ran only the
block its bite refers to, as registered.

## Lean

`LabFloor.lean` builds (exit 0); every theorem depends only on the standard axioms (propext, Classical.choice,
Quot.sound). Premises are hypotheses; there are no axiom declarations. Output: `LabFloor_build.out`.

| Theorem | Statement |
|---|---|
| `static_block` (a) | The two stationarity equations of the static block give k²(1 − t/2 + 3t²/2) n = −ρ(1 − 3t), with t = (ħck/Λ)⁴. |
| `static_response` (a′) | For k ≠ 0, n = −(ρ/k²) F with F = (1 − 3t)/(1 − t/2 + 3t²/2). Corollary of (a) and (b). |
| `denominator_ge` (b), `denominator_min` | 1 − t/2 + 3t²/2 ≥ 23/24 for every real t, attained at t = 1/6. The kernel has no real pole. |
| `response_at_zero`, `response_negative` (c) | F = 1 at t = 0 (Newton), and F < 0 for t > 1/3: the response changes sign at q = 3^(−1/4). |
| `window_closed_downward` (d) | If the loss distance is c/Λ² with c > 0 and a path is survived at Λ₂, it is survived at every Λ₁ ≤ Λ₂. |
| `marker_between`, `survives_at_marker` | Instances with the run's numbers, added after the run: 5.1121 meV < 12.205 meV < 2.371 eV; 3.086e24 m < 2.1245e25 m/(0.012205)². |

- **False twin.** `LabFloor_MUTATE.lean` holds four false statements (response with the wrong sign; the denominator of
  the flipped lapse sign, which has a real zero; F > 0 beyond t = 1/3; the window closed upward). All four fail and the
  build exits 1. Output: `LabFloor_MUTATE_build.out`.
- **What Lean does not certify.** That the static block is the right reduction of LVUV1's action (C1 checks that
  numerically against the full matrix), any torque, any χ², the marker itself, and CUT1's 1/Λ² scaling (C6 checks it
  between CUT1's two entries).
- Build, from `fable_independent_2026/lean_2026`: `lake env lean ../../closure_2026_12_20/CUT2_lab_floor_regrade/LabFloor.lean`.

## Limits, and what this lane did not check

1. **The dissertation was not read.** The 95-run table and the pattern geometry are the lab note's transcription
   (which says it checked all 380 value and uncertainty pairs against the university PDF). What supports them here:
   with this lane's own code the Newtonian fit gives χ² = 278.5 for 285 torques, against the authors' published
   275.0 for ν = 285; the published paper confirms the 54 and 99 μm foils, the 52 mm pattern diameter, 95 measurements
   of three torques and the 52 μm to 3.0 mm range; and the four masses in the geometry table imply densities of 21 390 to 21 660 kg m⁻³, within 1% of platinum's
   21 450. A transcription error in a single run would not be caught by these.
2. **The authors' likelihood was not reproduced.** They float five nuisance parameters with penalties (centring x₀ and
   y₀, the gap offset s₀, a surface-roughness correction, the angle calibration) and fix twelve more. Here each
   harmonic has one free amplitude, and the gap error enters through the Newtonian slope. C3 measures the net effect
   for a Yukawa term (4% in length). The four-pole kernel oscillates and a Yukawa term does not, so the transfer of
   that calibration is an estimate. This is why the figure is a marker and not a bound.
3. **No new Cherenkov-loss run.** Survival at 12.2 meV follows from CUT1's own entries at 0.0051121 eV and 1 eV and its
   1/Λ² scaling (C6; Lean (d)). The health test was not repeated at 12.2 meV itself.
4. **The upper edge is untouched.** It is CUT1's bracket (2.371, 2.943) eV. CUT1's own dense-band note (about 4.1 eV)
   and the estimate in `CHER_independent/RESULT.md` (4.296 eV) were not re-graded here.
5. **C1 was run at CONE1's candidate only** (β = 1e-3, η = 1.25 γ_L). The 2 × 2 block contains neither β nor η, so
   the same kernel and the same floor are expected for SPC1's superluminal branch (η/γ_L = 0.99), whose z = 3 band
   quotes the same 5.11e-3 eV lower end. That was not run.
6. **The Hoyle et al. data were not re-analysed.** The lab note found them insensitive here (Δχ² of −0.005 at
   5.1121 meV) and did not use them for its marker; its `torque.py` and the files `I.txt` and `II.txt` were read, not
   reproduced.
7. **Scope of the kernel.** It is the linear static response of LVUV1's operators with unit coefficients, on C5's
   frozen local backgrounds. Another UV action, or other coefficients, needs its own kernel and its own floor. Nothing
   here measures Λ_HL.
8. **The lab note's folder is not on origin** at the time of this lane's push (local commit cc76441429). A
   byte-identical copy of the pinned data file is in `inputs/Lee.txt` (same sha256). To re-run from origin alone,
   place it at the pinned path `closure_2026_12_20/CHER_independent/lab/Lee.txt`. The links to the lab note in this
   folder resolve only once that folder is pushed.

## Places that quote the old floor (listed, not edited)

Only `CUT1_RESULT.md` received a dated pointer. Everything else below is listed for whoever decides on corrections.

- **Flagship paper source** (`deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex`):
  - line 1145, in the section on the preferred-frame window (`sec:pfw`): "Λ_HL from 5×10⁻³ eV to 2.4×10¹⁶ eV", LVUV1's
    health range with the old lab end, rounded. This is the one sentence that states the old floor.
  - lines 1204 and 1243 (same section) and 1282 (Outlook): "Λ_HL ≲ 2.6 eV". These give the upper end only and stay
    true; they do not say that the band now starts near 12 meV.
  - The paper does not cite CUT1 and nowhere writes 5.11 meV.
- **README.md and STANDING.md:** no quote of the floor. README has no CUT1 row; its only related entry is the title of
  the CONE1 note in the DOI index.
- **CONE1 note** (`closure_2026_12_19/CONE1N_subluminal_window_note/CONE1_subluminal_window_2026.tex`, published): no
  quote. It states the Cherenkov closure and LVUV1's no-obstruction result, with no Λ_HL range.
- **Lane files:**
  - LVUV1: `CHARTER_ADDENDUM_A1.md` line 43 (where the floor was frozen), `LVUV1_RESULT.md` lines 20 and 22,
    `lvuv1_uv.py` lines 168, 171 and 238 with its outputs, `LorentzViolatingUV.lean` line 12 and its false twin.
  - CUT1: `FROZEN_CRITERIA.md` lines 23 to 24, 52 and 82; `CUT1_RESULT.md` lines 5, 20, 30 and 51 (the 0.07 to 39 μm
    range); its outputs.
  - SPC1: `FROZEN_CRITERIA.md` lines 32 and 47; `SPC1_RESULT.md` lines 59, 107, 116 ("5.11e-3 eV ≤ Λ_HL ≲ 2.6 eV …
    0.1 μm to 39 μm") and 173.
  - GDK1: `FROZEN_CRITERIA.md` line 66, `CHARTER_ADDENDUM_A1.md` line 62, `gdk1_decay.py` line 64 and its outputs.
    5.11e-3 eV is one of its three test scales; it now lies below the floor, and the other two (1 and 2.6 eV) do not.
  - UVQ4: `uv_both/stdout.txt` lines 4 and 10 (a label).
  - `CHER_independent`: `RESULT.md` (the 0.0051 eV lower endpoint), `front_static/RESULT.md` line 3 and
    `lab/RESULT.md`, which already call it a comparison scale and say the torque comparison supersedes it.
  - `muse_glimmer_push/FINAL_SYNTHESIS.md`, route 11 (says the floor is superseded; now checked here).
- **Not affected:** the "38.6 μm" lines in `explainers/` are about the strong-coupling loop factor at the Eöt-Wash
  scale (lane P3), not about Λ_HL.
- Commit messages that quote the floor (CUT1's result commit among them) cannot be changed; history is never rewritten.

## Disclosures

- **Not blind:** C0, V1 and V2 reproduce numbers read or computed before freezing (charter, disclosure section).
- **Crash test.** Between the charter and the graded run the script was crash-tested once on reduced grids. That run
  showed approximate values of the blind checks before the graded run and exposed the C2 node-count flaw that
  addendum A1 repairs. No threshold was changed after the charter.
- **Lean instances** `marker_between` and `survives_at_marker` use the run's numbers and were added after it.
- **Method note for C3.** The profile over α uses a 0.5 grid on [−20, 20] followed by a bounded scalar minimisation
  around the best grid value.
- **Prediction, as CUT1 stated it, updated.** The range of about 0.07 to 16 μm (ħc/Λ_HL) is the reach of short-range
  gravity experiments. The first sign of this kernel is not a Yukawa excess: at the marker the 120ω torque at 52 μm
  departs from Newton through a damped oscillation with decay length 51 μm and wavelength 113 μm.
