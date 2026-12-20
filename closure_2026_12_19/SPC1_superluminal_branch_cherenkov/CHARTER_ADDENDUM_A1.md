# SPC1 — Charter addendum A1 (committed alone, before any script, Lean file or number of this lane)

Fixes what the charter (`FROZEN_CRITERIA.md`, commit 30efc8e6b3) left to A1. Nothing here moves a check, a threshold or a
word. Information only; frozen v3s κ = 1/2 FITTED; footings never pooled.

## 1. Literature read before freezing (identifiers checked on reading)

- **Moore & Nelson**, JHEP 0109:023 (2001), hep-ph/0106220: the bound c − c_g < 2e-15 c (Galactic) is on **subluminal**
  gravity; their Sec. 4 says that for n < 1 (superluminal) gravitational Cherenkov radiation is impossible.
- **Elliott, Moore & Stoica**, JHEP 0508:066 (2005), hep-ph/0505211: the Cherenkov bound (their Eq. (26),
  ε < 5e-16) limits how far **below** c a mode may be. Superluminal speeds are excluded in that paper only by a separate
  assumption (Sec. 2: they impose in addition that propagation not be superluminal), which the authors say is not on as
  firm ground as the other constraints.
- **Jacobson**, PoS QG-Ph:020 (2007), arXiv:0801.1547, Sec. 4: the squared mode speeds must be ≥ 1 to avoid vacuum
  Cherenkov radiation by matter.
- Hence the charter's premise is the standard reading: Cherenkov forbids only modes slower than the particle.

## 2. Machinery and name rebinding (no committed file is edited)

- **`spc1_branch.py`** (S1, S2, S3, S5 driver, S6, mutations) loads C5 (`covariant_push_2026_10_22/C5_health/c5_health.py`)
  exactly as CONE1 and CHER1 do: source cut at its H4 marker, its two output paths replaced by `os.devnull`, executed.
  It then executes CHER1's committed `cher1_cherenkov.py` without `main()` (as CUT1 does) to take `strength`, `ref_R`, `VT2`
  and `a0L` unedited.
- **Precision.** After loading, `mp.mp.dps = 300` (C5's own is 120); the matrices are lambdified to mpmath and evaluate at
  the current precision. A point raising `NoConvergence` is nudged by k → k(1 + 1e-6) (CHER1 addendum A3). If it still
  fails, or returns fewer than 5 modes, it is retried once at dps 800. A point still failing is counted as an
  **unhealthy point** (S1 fails there) and listed.
- **Strength.** For a mode with phase speed v < v_p(1e19 eV) at (background, k), S = VT2 (1 − VT2)² R/R_ref with
  R from CHER1's `strength(Ms, ω, k, v)` and R_ref from CHER1's `ref_R(k, VT2, foot=foot)`. This is the line of CHER1's
  `S_point`, called through CHER1's own functions. Modes with v ≥ v_p get S = 0 (kinematics).
- **`spc1_heavy.py`** (S4) runs in its own process (LVUV1 sets dps 700 globally). It executes CUT1's committed
  `cut1_cutoff.py` (commit 54fd348bd7; the run checks the file equals HEAD's blob) without `main()`, rebinds only
  `ETAS = [0.99]`, and calls CUT1's `combo`, `loss_I`, `survival` unedited. It uses a 4-process pool, not CUT1's 6, to
  share the machine with running lanes.
- **`spc1_pft1.py`** (S5) executes PFT1's committed `pft1_frame.py` with exactly these one-time string replacements, each
  asserted to occur once:
  - `ETAF = mp.mpf("1.25")` → `ETAF = mp.mpf("<eta/gamma_L>")`;
  - its `OUTF` and `JSONF` lines → files in the SPC1 folder named `spc1_pft1_eta<eta>{_MUTATE_M3}.out/.json`;
  - for SPC1 M3 only, `ALPHA = mp.mpf("1e-2") if MUT == "M1" else mp.mpf(0)` → `ALPHA = mp.mpf("1e-2")`.

  PFT1 is run without `--mutate`. S5 reads PFT1's own O1–O4 pass flags from that JSON.

## 3. Constants

- Proton mass 938.272 MeV; v_p(E) = 1 − m_p²/(2E²) (as CUT1); E = 1e19 and 1e20 eV.
- k in L★ units: k_L = (E/ħc)·L★ with ħc = 1.97327e-7 eV m, L★ = 24 pc, pc from C5 (`PC`).
- Paths: 10 kpc and 100 Mpc (pc from C5).
- G = 1/M_pl², M_pl = 1.2209e19 GeV, ħc = 1.97327e-16 GeV m. D = ħc/(G p I), I = ∫ S_tot k dk in GeV² (CUT1's `D_of`).

## 4. Grids

- **Candidate** β = 1e-3, η/γ_L = 0.99, γ_F = γ_L, μ_K = 0, L★ = 24 pc.
- **Backgrounds.** u/a0 ∈ {0, 0.1, …, 0.9, 0.999} through y = (u/a0)/(1 − u/a0), as CONE1, plus the cosmic ray's own field
  y = 1e8 (CHER1). That makes 12 backgrounds.
- **Angles.** θ = 0°, 15°, …, 90°: 7 angles.
- **k (L★ units).** CONE1's {2.4e-9, 1e-7, 1e-5, 1e-3, 1e-1, 1e1, 1e3, 1e5, 1e6, 1e9, 1e12}, plus {1e15, 1e18, …, 1e42},
  plus k_L(1e19 eV) and k_L(1e20 eV). Points with k above k_L(1e20 eV) are dropped.
- **Crossover.** Where, between two adjacent k, the number of modes with v < v_p(1e20 eV) changes, bisect in log k to
  relative 1e-3. Emission bands are bracketed and integrated with those points included.
- **S6 scan** (each η/γ_L of the charter). Reduced grid: backgrounds u/a0 ∈ {0, 0.5, 0.999} and y = 1e8; angles 0°, 45°,
  90°; the full k list. PFT1 is run once per η.
- **Mutation grids.** Those of S6. M1: η/γ_L = 1.25. M2: η/γ_L = −0.99. M3: PFT1 at 0.99 with α = 1e-2.

## 5. How each check is computed

- **S1.** PASS iff every point of the candidate grid has 5 modes, no zero root, no ghost and no instability (C5's
  `summarize`).
- **S2.** Front v² per point from k₁ = 1e5, k₂ = 1e6 as CONE1: v² = (y₂k₂² − y₁k₁²)/(k₂² − k₁²) on the sorted ω²/k². It is
  compared with CONE1's closed form {γ_L Δ/η, γ_F/η, γ_F/η, 1, 1}, where Δ = 1 + 4ηP̄². PASS iff all five are finite and
  positive at every point and agree with the closed form to relative 1e-6. The front speeds are also reported:
  - scalar: sup and inf;
  - vector: γ_F/η;
  - max |c_T − 1|.
- **S3.** v_min = minimum over the candidate grid of ω/k over all non-tensor modes. Tensor modes are the two modes with
  |ω/k − 1| < 1e-15 at k ≥ 1e5; at lower k all modes are counted.
  - S3 PASS iff v_min ≥ v_p(1e20 eV).
  - Otherwise, for each background and angle, I(E) is computed over every k where some mode has v < v_p(E), with S as
    in §2, by the trapezoid in ln k over the grid and crossover points. A mode still emitting at the top grid point
    below k_L(E) is UNRESOLVED.
  - Conservative: I is the **maximum** over backgrounds and angles, not an average.
  - S3 PASS iff D(E) > path for both E and both paths on both footings, with nothing UNRESOLVED.
  - The tensor c_T − 1 is reported against 1 − v_p(1e20 eV) = 4.40e-23.
- **S4.** CUT1's grid with η/γ_L = 0.99: 2 footings × CUT1's 3 cos θ nodes × 9 Λ_HL, k/Λ from 1e-3 to 1e6 (≤ p), y = 1e8.
  - Per Λ, CUT1's `survival` decides; its flags (UNRESOLVED, unhealthy) are reported.
  - S4 PASS iff some Λ has `all_survive` True.
  - The heavy mode (slowest mode at k ≥ Λ, CUT1's K2 rule) is reported at every Λ: its v and S at k/Λ = 1 to 1e6.
  - Analytic large-k form written now, as charter S4 requires: ω² ≈ 2Λ⁴/(η k⁴), so v = ω/k ∝ Λ²/k³.
  - If CUT1's UNRESOLVED flag is raised at a Λ, that Λ cannot pass. No extrapolation is made.
- **S5.** PASS iff PFT1's O1, O2, O3 and O4 all pass at η/γ_L = 0.99.
- **S6.** For each η of the scan: S1 (health), S2 (finite fronts), S3 (as above, reduced grid) and S5. Window = the η
  where all four pass. Reported.

## 6. Words, mutations, outputs

- Word logic exactly as the charter. S4 runs separately; the word is set in `SPC1_RESULT.md` from both scripts' JSONs.
  - `spc1_branch.py` prints the partial word without S4.
  - `spc1_heavy.py` prints S4.
- Mutation runs write `*_MUTATE_<M>.out/.json` and exit 1 when the mutation bites (its named check fails), 0 otherwise.
- A rerun after a crash resumes from nothing (no checkpoint). A script fix after a graded run is committed and disclosed,
  and the graded run is repeated whole.

## 7. Lean

`SuperluminalBranch.lean`, built from `fable_independent_2026/lean_2026` with
`lake env lean ../../closure_2026_12_19/SPC1_superluminal_branch_cherenkov/SuperluminalBranch.lean`. Outputs:
`SuperluminalBranch_build.out` and `_axioms.out` (`#print axioms` for each theorem). The false twin is
`SuperluminalBranch_MUTATE.lean`, with exactly 3 false claims and exit 1.
