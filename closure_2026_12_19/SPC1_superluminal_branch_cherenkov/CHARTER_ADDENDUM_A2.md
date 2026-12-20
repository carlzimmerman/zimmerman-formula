# SPC1 — Charter addendum A2 (numerical repairs, committed before the graded rerun)

Written after the first graded run of `spc1_branch.py` (script ad8f602ba3) was **stopped by hand after about 21 minutes,
before any grid point had finished**. No graded output was written. Two diagnostic scripts, run on the side, are the reason
for this addendum. Their outputs are listed below in full, because they are numbers this lane has now seen. Nothing here
changes a check, a threshold or a word.

## What the diagnostics showed

Candidate (η = 0.99 γ_L, β = 1e-3), canonical footing.

- **y = 1, θ = 45°, dps 300.** All points healthy, 5 modes.
  - The slowest non-tensor phase speed is 0.02885 at kL★ = 2.4e-9 and 1e-3, 0.1591 at 10, and the front value
    1.0050378 at 1e6, 1e24 and 1e42.
  - Strength of the slow mode: 0.001997 at 1e-3 and 0.001949 at 10. At 2.4e-9 it is **4.697e582**.
- **y = 0, θ = 0, dps 300.**
  - The slow mode has v ∝ k: 3.79e-11 at 2.4e-9, 1.58e-5 at 1e-3 and 0.156 at 10.
  - Strength 0.001997 at 1e-3 and 0.001949 at 10. At 2.4e-9 it is **−7.521e593**.
  - At kL★ = 1e24 and 1e42, C5's `modes` **fails** at dps 300 and at dps 800 (`NoConvergence`, maxsteps = 800). At dps 120
    it returns 5 healthy modes (ω²/k² = 1, 1, 1.010101 ×3 at 1e9 and 1e24).
- **PFT1 at η/γ_L = 1 − 1e-12, 1 − 1e-6, 1 − 1e-3** (written by the stopped run): O3 FAILS with c_T − 1 ≈ 5.0e-4. PFT1's
  `tensor_dev` takes every root with |ω/k − 1| < 1e-3 as a tensor. For η/γ_L ≥ 0.999 the vector mode, at
  v ≈ 1 + (1 − η/γ_L)/2, falls inside that window.

## Repairs (frozen now)

1. **Precision ladder.** A1's dps 300 is replaced by C5's own dps 120, the precision at which CONE1 and CHER1 ran it. Order:
   - dps 120;
   - then the CHER1-A3 nudge k → k(1 + 1e-6);
   - then dps 300;
   - then dps 800.

   The first attempt with 5 modes is accepted. A point failing all of them is an unhealthy point, as A1. Resolving 1e-23
   needs far less than dps 120.
2. **Null vectors for the strength.** CHER1's `null_vectors` thresholds the unscaled pencil at 1e-15 of its largest
   singular value. When the entries span many orders, it then takes small but non-zero singular values as null. That
   produces the 1e582 and −1e593 values above; a negative strength is impossible for a positive-norm mode. As CUT1's A2
   did for the same failure, `null_vectors` in CHER1's namespace is **rebound** to the term-magnitude congruence routine
   of CUT1's committed `cut1_cutoff.py` (`null_vectors_scaled`). Its two constants are tied to the working precision:
   - floor 10^−(dps − 50);
   - null threshold 10^−⌊2·dps/7⌋ of the largest scaled singular value.

   At dps 700 these are exactly CUT1's 1e-650 and 1e-200. CHER1's `ref_R` uses the same rebound routine.
3. **Validation of every strength used.** Each S > 0 at dps 120 is recomputed at dps 300: modes are re-solved and the
   root nearest the dps-120 root is used.
   - Agreement to relative 1e-6 is required, or that (point, k) is **UNRESOLVED** in the sense of A1 sec. 5: S3 cannot pass
     through the loss route while it stands.
   - If the dps-300 solve itself fails, the value is kept and listed as "unvalidated".
4. **Control C0** (before the grid; it does not grade the branch). With the rebinding, CHER1's saturated strength must come
   back: angle-averaged S at y = 1e8, η/γ_L = 1.25, kL★ = 1e24, over CHER1's three cos θ nodes, equals (8/3)(a0L★/c²)² to
   relative 1e-6 on both footings (CHER1, CUT1 K0). If C0 fails, the word is NOT EVALUABLE.
5. **PFT1 O3 (kept as frozen).** S5 and S6 still read PFT1's own O1–O4 flags, so the graded S6 window excludes any η where
   PFT1's selector misreads the vector mode. As information, the result note gives SPC1's own tensor deviation at those η,
   from the branch grid: tensors are modes with |ω/k − 1| < 1e-15 at k ≥ 1e5. It also says which η fail S5 only through
   this selector.
6. The PFT1 outputs of the stopped run are deleted and rerun from nothing, as A1 sec. 6.

Frozen v3s κ = 1/2 FITTED; footings never pooled; no gate word moves.
