# GCW1 NUM_RESULT: GRAVITY CERTIFICATE REPRODUCED AND NON-VACUOUS

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Word (frozen section 5): **GRAVITY CERTIFICATE REPRODUCED AND NON-VACUOUS**, no suffix (W5 uses the record's law
function `x - log (1 + x)`, not `id`). Build: `bash build_gcw1.sh <out>` from zero compiled files, exit 0, 262 s.

## R (C2): the rebuild
- Toolchain: Lean 4.34.0-rc2 (commit 6a10ac8c22be); Mathlib (lake-manifest.json) 85e3a25e006c35636f0e53b0e9296caca2685bc0.
- 24 modules in `build_gravecert.sh`'s order (FPC1 chain 15, BHS1 5, BHR1, GRAVCERT_Horizon, _Jstress, GRAVCERT),
  each exit 0. Master `GRAVCERT.lean`: exit 0, 5 s, 0 errors / 0 warnings, peak RSS 5.90 GB (5898158080 B; record
  5927780352); free memory before it 29%.
- `GRAVCERT_Axioms.lean`: exit 0; 34 axiom lines (committed record 34), all `[propext, Classical.choice, Quot.sound]`,
  0 `sorryAx`. Source scan (GRAVCERT modules, mutants, every chain source built): 0 sorry / axiom / native_decide.
- Mutants 6/6 fail, exit 1, no import error, errors at M1 10:2, M2 8:2, M3 9:2, M4 9:2, M5 13:2, M6 13:8 (same lines as
  the committed `GRAVCERT_mutate.out`).
- `gravecert_k0.py` writes `gravecert_k0.json` into its `--root`: run with `--k1` on a scratch copy of the GRAVCERT
  folder in the out dir (temp files there too): 62/62 PASS, exit 0. Nothing written into the GRAVCERT folder.

## W (file `GCW1.lean`, namespace `GCW1`), as stated in Lean
Helpers: `canonEL s M Lam K` (the Einstein expression of the cited premise) and
`mkGrav F Mbh hM Lam hL s hs muK hmu gam W Fl dF0 hW0 hW hF0 hF : GRAVCERT.GravPremises` (over `F`, with
`ELgrav := canonEL s Mbh Lam (4 * π * F.G)`, `hilbert := fun _ _ _ _ => rfl`).

- W1 `theorem gravPremises_nonempty (f : DRV1.Footing) : ∃ P : GRAVCERT.GravPremises, P.footing = f ∧ P.X = 541 / 100 ∧
  0 < P.Mbh ∧ 0 ≤ P.Lam ∧ 0 < P.B0 ∧ (∃ tb : ℝ, tb < 0 ∧ P.I = Ioi tb) ∧ ∃ SP : FPC1FS.StaticPremises,
  P.toFullPremises = FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos`
  (model: A16's `fullWitness` on `static_consistent f`; Mbh = 1, Lam = 0, s = 1, muK = 0, gam = 0, W = F = 0, dF0 = 0).
- W2 `theorem gravity_certified_nonvacuous (f : DRV1.Footing) : ∃ P : GRAVCERT.GravPremises, P.footing = f ∧
  (GRAVCERT.PremiseList P ∧ GRAVCERT.ClassicalAnchors P ∧ GRAVCERT.BHChart P ∧ GRAVCERT.BHObservables P ∧
  GRAVCERT.WeakFieldLaw P ∧ GRAVCERT.HorizonChart P ∧ GRAVCERT.Boundary P)`.
- W3 `theorem bh_extension_free (F : FPC1Full.FullPremises) (Mbh : ℝ) (hM : 0 < Mbh) (Lam : ℝ) (hL : 0 ≤ Lam) (s : ℝ)
  (hs : s ^ 2 = 1) (muK : ℝ) (hmu : 0 ≤ muK) (gam : ℝ) (W Fl : ℝ → ℝ) (dF0 : ℝ) (hW0 : W 0 = 0)
  (hW : HasDerivAt W 0 0) (hF0 : Fl 0 = 0) (hF : HasDerivAt Fl dF0 0) : ∃ P : GRAVCERT.GravPremises,
  P.toFullPremises = F ∧ P.Mbh = Mbh ∧ P.Lam = Lam ∧ P.s = s ∧ P.muK = muK ∧ P.gam = gam ∧ P.W = W ∧ P.F = Fl ∧
  P.dF0 = dF0`.
- W4(a) `theorem hilbert_canon (s M Lam K : ℝ) : GRAVCERT.Horizon.HilbertVariationAll s M Lam K (fun m n x =>
  BHS1.A6.Sg (BHS1.A6.j0 (BHS1.A5.vS s M Lam) x).G * BHS1.A5.Ein (BHS1.A5.vS s M Lam) Lam m n x / (4 * K))`.
- W4(b) `theorem hilbert_unique_on_chart (s M Lam K : ℝ) (E1 E2 : Fin 4 → Fin 4 → BHS1.A5.X → ℝ)
  (h1 : GRAVCERT.Horizon.HilbertVariationAll s M Lam K E1) (h2 : GRAVCERT.Horizon.HilbertVariationAll s M Lam K E2) :
  ∀ x ∈ BHS1.A6.D6 GRAVCERT.Horizon.Uall, ∀ m n, E1 m n x = E2 m n x`.
- W5 `theorem gravPremises_law_on (f : DRV1.Footing) : ∃ P : GRAVCERT.GravPremises, P.footing = f ∧ P.X = 541 / 100 ∧
  P.F = (fun x => x - Real.log (1 + x)) ∧ P.W = (fun x => x - Real.log (1 + x)) ∧ P.dF0 = 0 ∧ P.F ≠ (fun _ => 0)`
  (derivative from BHS1 `lawJ_deriv_zero`; non-zero via `lawJ 1 = 1 - log 2 ≠ 0`, `Real.log_two_lt_d9`).

Each is proved on both footings (the footing is a universally quantified argument).

## Twins (C5): 4/4 fail, exit 1, no import error
| twin | planted statement line | error |
|---|---|---|
| T1 `P.X = 542 / 100` | 11 | 19:4 Type mismatch (`exact SP.X_measured`) |
| T2 no `0 < Mbh` | 10 | 15:16 Unknown identifier `hM` |
| T3 agreement at every `x` | 14 | 15:15 `introN` failed (no binder for `x ∈ D6 Uall`) |
| T4 `P.F 1 = 0` | 13 | 18:8 `introN` failed (`intro h` of the `≠` proof) |

## Controls
- C1 anchors: 61 files (every GRAVCERT file incl. `mutate/`; FPC1 15, BHS1 5, BHR1 1, ELV1 4, DRV1 16 sources in the
  import closure), SHA-256 before = after = the pre-check taken before any GCW1 file was written: UNCHANGED.
- C2 R holds (above). C3 GCW1 exit 0, 0 errors, 0 warnings, into the same out dir.
- C4 `GCW1_Axioms.lean`: 12 axiom lines (W1-W5, helpers, `GRAVCERT.gravity_certified`), all three standard; 0 sorryAx;
  GCW1 sources: 0 sorry / axiom / native_decide.

## Departures
- Twin errors sit at the proof step of the planted claim (lines above), not on the statement line itself; the twins
  differ from the true files only in the planted statement, as in GRAVCERT's own mutants.
- W3's law function is the binder `Fl` (the name `F` is taken by the `FullPremises` argument); W1's `...` was filled with
  `0 ≤ P.Lam ∧ 0 < P.B0 ∧ (∃ tb, tb < 0 ∧ P.I = Ioi tb) ∧ ∃ SP, P.toFullPremises = fullWitness SP ...`;
  W5 also sets `W` to the law function and states `dF0 = 0`.
- C1 hashes also the DRV1 sources (prebuilt in lake's build directory; imported by FPC1); extra, not required.

## Notes on the premise structure
- `hilbert` is met by definition: `ELgrav` is a free field and the premise fixes it pointwise on `D6 Uall` (W4); it
  constrains nothing else, so `BHChart` is about the Einstein expression the premise names.
- `muK`, `gam`, `s`, `Mbh`, `Lam` and `W`, `F` beyond their value and slope at 0 are free (W3); no two fields came near
  contradicting. `GravPremises → False` was not found; W1 is a model on each footing.

## Limits, frozen
Non-vacuity is consistency, not evidence that nature satisfies the premises; the gate card is untouched (4 FAILS,
2 NOT DECIDED, 1 NO-GO). The certificate stays conditional and does not derive the action, kappa = 1/2, 5.41 or L*.
The model's background is A13's dust + Lambda with the clock's charge as dust, stiff remainder dropped. Lean does not
derive the Einstein expression from the action integral; Carroll (4.66) stays the one cited statement. S2b, S12d,
S14b, S18 (held sector) and the DRV1 counts are not moved. W5 shows the law function admissible at the stealth point;
it is not a solution with a non-zero law field on the chart.
