/-
QW8_LEAN_S14B — module 3: the inner face carries data (F8).

A radial core function whose trace at `‖x‖ = a` is identically `1`: the bump is taken in the
variable `y = ‖x‖²`, centred at `a²`, so the whole sphere `‖x‖ = a` sits in its plateau. Its
`L²(S²)` trace is therefore the class of the constant `1`, and the sphere measure is positive
(`volume.toSphere` is `IsOpenPosMeasure`, `HaarToSphere.lean`), so the trace is not the zero
functional. This is what distinguishes the inner face (natural Neumann condition, free) from the
outer face (Dirichlet, trace zero by support).

No record file is edited.
-/
import QW8Tr_TraceW
import Mathlib.Analysis.InnerProductSpace.Calculus

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- The bump profile in the variable `y = ‖x‖²`: centre `a²`, plateau of radius `(b²-a²)/4`,
support inside `(b²-a²)/2` of the centre. -/
noncomputable def innerWitnessBump (a b : ℝ) (ha : 0 < a) (hab : a < b) :
    ContDiffBump (a ^ 2 : ℝ) :=
  ⟨(b ^ 2 - a ^ 2) / 4, (b ^ 2 - a ^ 2) / 2, by nlinarith, by nlinarith⟩

/-- **The radial witness**: `x ↦ ψ(‖x‖²)` as a complex-valued core function. -/
noncomputable def innerWitness (a b : ℝ) (ha : 0 < a) (hab : a < b) : SmoothShell b :=
  ⟨fun x => ((innerWitnessBump a b ha hab (‖x‖ ^ 2) : ℝ) : ℂ),
    ContDiff.comp Complex.ofRealCLM.contDiff
      ((ContDiffBump.contDiff (f := innerWitnessBump a b ha hab)).comp (contDiff_norm_sq ℝ)),
    by
      have hb : 0 < b := ha.trans hab
      have hsupp : Function.support (fun x : X =>
          ((innerWitnessBump a b ha hab (‖x‖ ^ 2) : ℝ) : ℂ))
          ⊆ closedBall (0 : X) (Real.sqrt ((a ^ 2 + b ^ 2) / 2)) := by
        intro x hx
        have h1 : ((innerWitnessBump a b ha hab (‖x‖ ^ 2) : ℝ) : ℂ) ≠ 0 := hx
        have h2 : innerWitnessBump a b ha hab (‖x‖ ^ 2) ≠ 0 := by
          intro h
          exact h1 (by rw [h]; norm_num)
        have h3 : ‖x‖ ^ 2 ∈ Function.support (innerWitnessBump a b ha hab) := h2
        have h4 : ‖x‖ ^ 2 ∈ closedBall (a ^ 2 : ℝ) (innerWitnessBump a b ha hab).rOut := by
          rw [← ContDiffBump.tsupport_eq (f := innerWitnessBump a b ha hab)]
          exact subset_closure h3
        rw [mem_closedBall, Real.dist_eq] at h4
        have hr : (innerWitnessBump a b ha hab).rOut = (b ^ 2 - a ^ 2) / 2 := rfl
        rw [hr] at h4
        have hle := (abs_le.mp h4).2
        have h7 : ‖x‖ ^ 2 ≤ (a ^ 2 + b ^ 2) / 2 := by linarith
        rw [mem_closedBall, dist_zero_right]
        calc ‖x‖ = Real.sqrt (‖x‖ ^ 2) := (Real.sqrt_sq (norm_nonneg x)).symm
          _ ≤ Real.sqrt ((a ^ 2 + b ^ 2) / 2) := Real.sqrt_le_sqrt h7
      rw [tsupport]
      refine (closure_minimal hsupp isClosed_closedBall).trans (closedBall_subset_ball ?_)
      rw [Real.sqrt_lt' hb]
      nlinarith⟩

/-- **The witness has trace exactly `1` on the inner face**: the plateau of the bump contains
`a²`, so `ψ(‖aθ‖²) = ψ(a²) = 1`. -/
theorem innerWitness_trace_one (ha : 0 < a) (hab : a < b) (θ : sphere (0 : X) 1) :
    (innerWitness a b ha hab).1 (a • (θ : X)) = 1 := by
  have hmem : (a ^ 2 : ℝ) ∈ closedBall (a ^ 2 : ℝ)
      (innerWitnessBump a b ha hab).rIn := by
    rw [mem_closedBall, dist_self]
    exact (innerWitnessBump a b ha hab).rIn_pos.le
  have hone := ContDiffBump.one_of_mem_closedBall (f := innerWitnessBump a b ha hab)
    (x := a ^ 2) hmem
  have hθ1 : ‖(θ : X)‖ = 1 := by
    simpa only [mem_sphere, dist_zero_right] using θ.property
  have hnorm : ‖a • (θ : X)‖ ^ 2 = a ^ 2 := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos ha, hθ1, mul_one, sq]
  show ((innerWitnessBump a b ha hab (‖a • (θ : X)‖ ^ 2) : ℝ) : ℂ) = 1
  rw [hnorm]
  exact_mod_cast hone

/-- The sphere measure is positive on `univ`. -/
theorem sphereMeas_univ_pos : (0 : ℝ) < sphereMeas.real univ := by
  haveI hμ : sphereMeas.IsOpenPosMeasure := inferInstance
  have hne : (univ : Set (sphere (0 : X) 1)).Nonempty :=
    ⟨⟨EuclideanSpace.single (0 : Fin 3) (1 : ℝ), by
      rw [mem_sphere, dist_zero_right, QW5.S14bT.norm_single_zero]⟩, Set.mem_univ _⟩
  have hpos : (0 : ℝ≥0∞) < sphereMeas univ :=
    isOpen_univ.measure_pos (μ := sphereMeas) hne
  have hfin : sphereMeas univ ≠ ⊤ := (measure_lt_top sphereMeas univ).ne
  rw [MeasureTheory.measureReal_def]
  exact ENNReal.toReal_pos hpos.ne' hfin

/-- **F8 — the inner-face trace is not the zero functional.** -/
theorem trAfun_innerWitness_ne_zero (ha : 0 < a) (hab : a < b) :
    trAfun (a := a) (innerWitness a b ha hab) ≠ 0 := by
  intro hzero
  have hfun : (fun θ : sphere (0 : X) 1 => (innerWitness a b ha hab).1 (a • (θ : X)))
      = fun _ => (1 : ℂ) := funext (innerWitness_trace_one ha hab)
  have hmem := memLp_traceOnSphere (a := a) (innerWitness a b ha hab)
  have hsq : ‖(trAfun (a := a) (innerWitness a b ha hab))‖ ^ 2
      = ∫ θ : sphere (0 : X) 1, ‖(1 : ℂ)‖ ^ 2 ∂sphereMeas := by
    rw [trAfun, norm_toLp_sq hmem]
    apply integral_congr_ae
    filter_upwards with θ
    rw [innerWitness_trace_one ha hab θ]
  have hone : (∫ θ : sphere (0 : X) 1, ‖(1 : ℂ)‖ ^ 2 ∂sphereMeas)
      = sphereMeas.real univ := by
    simp only [norm_one, one_pow]
    rw [MeasureTheory.integral_const]
    simp
  have hpos := sphereMeas_univ_pos
  rw [hzero, norm_zero] at hsq
  rw [hone] at hsq
  have : (0 : ℝ) = sphereMeas.real univ := by simpa using hsq.symm
  linarith

/-- **The `W`-level trace is not the zero functional** at the rational witness `a = 1, b = 2`:
F6's map applied to the core gradient class of F8's witness is F8's nonzero trace. -/
theorem trA_ne_zero :
    trA (a := (1 : ℝ)) (b := (2 : ℝ)) (by norm_num) (by norm_num) ≠ 0 := by
  intro hzero
  have h1 : trA (a := (1 : ℝ)) (b := (2 : ℝ)) (by norm_num) (by norm_num)
      ((⟨gradFun (a := (1 : ℝ)) (innerWitness 1 2 (by norm_num) (by norm_num)),
        gradFun_mem _⟩ : GradImage 1 2) : W 1 2) = 0 := by
    rw [hzero]
    rfl
  have h2 := trA_graphFun (a := (1 : ℝ)) (b := (2 : ℝ)) (by norm_num) (by norm_num)
    (innerWitness 1 2 (by norm_num) (by norm_num))
  rw [h2] at h1
  exact trAfun_innerWitness_ne_zero (by norm_num) (by norm_num) h1

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
