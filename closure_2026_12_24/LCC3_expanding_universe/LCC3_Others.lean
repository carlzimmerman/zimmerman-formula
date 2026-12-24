import LCC3_Even
import LCC3_Link
import LCC1_Tools
/-! X4, first half: every field but the metric, varied about a uniform universe. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC3
open LCC1 LCC2

lemma along_time (V : Space) (φ : ℝ → ℝ) (e : Event) : along V (fun z => φ (z 0)) e = 0 := by unfold along; simp only [timeline φ, mul_zero, Finset.sum_const_zero]
lemma spot_zero (e : Event) : spot (fun _ => (0 : Space)) e = e := by funext c; refine Fin.cases rfl (fun i => ?_) c; simp [spot]
lemma pace_zero (e : Event) : pace (fun _ => (0 : Space)) e = Pi.single 0 1 := by
  funext c; refine Fin.cases (by simp [pace]) (fun i => ?_) c
  simp [pace, D, Fin.succ_ne_zero]
lemma len_zero (g : Tab) : len g 0 = 0 := by simp [len]
lemma len_even (n : ℝ) {r : ℝ} (hr : 0 < r) (V : Space) : len (even n r) V = r * ‖V‖ := by
  have : ∑ i : Fin 3, ∑ j : Fin 3, even n r i.succ j.succ * V i * V j = (r * ‖V‖) ^ 2 := by
    rw [mul_pow, norm3]
    simp only [ev_apply, Fin.succ_inj, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true, Fin.sum_univ_three]
    simp [Fin.succ]
    ring
  rw [len, this, Real.sqrt_sq (by positivity)]

lemma time_cd {n : WithTop ℕ∞} {φ : ℝ → ℝ} {e : Event} (h : ContDiffAt ℝ n φ (e 0)) : ContDiffAt ℝ n (fun z : Event => φ (z 0)) e :=
  h.comp e (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt

/-- the root of what is a little less than a square -/
lemma root_drop {n x : ℝ} (hn : 0 < n) (hx : 0 ≤ x) : |√(n ^ 2 - x) - n| ≤ x / n := by
  have h1 : √(n ^ 2 - x) ≤ n := by rw [Real.sqrt_le_left hn.le]; linarith
  have h2 : n - x / n ≤ √(n ^ 2 - x) := by
    by_cases h : x ≤ n ^ 2
    · refine Real.le_sqrt_of_sq_le ?_
      have q : x / n * n = x := div_mul_cancel₀ x hn.ne'
      have q1 : 0 ≤ x / n := by positivity
      have q2 : x / n ≤ n := by rw [div_le_iff₀ hn]; nlinarith
      nlinarith
    · have : n ≤ x / n := by rw [le_div_iff₀ hn]; nlinarith
      linarith [Real.sqrt_nonneg (n ^ 2 - x)]
  rw [abs_of_nonpos (by linarith)]; linarith

section
variable {k : ℕ} {w : Law} {M m f : Fin k → ℝ} {T : Set ℝ} {N a y nu kap mu : ℝ → ℝ}

lemma bits_sum (R Y Z L : ℝ) : ∑ j, (M j * R + m j * (f j * Y + Z) * L) = (∑ j, M j) * R + ((∑ j, m j * f j) * Y + (∑ j, m j) * Z) * L := by
  simp only [Finset.sum_mul, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- the density when no bit is displaced -/
lemma dens_rest (F : World k) (hv : F.v = fun _ _ => 0) (e : Event) : dens w (spread M m f) F e =
    (Lag (F.g e) (slopes F.g e) - w.lam * (vol (F.g e) * Theta (F.g e) (slopes F.g e) ^ 2) - 2 * w.Lam * vol (F.g e)) / (16 * Real.pi * w.c.G)
    + vol (F.g e) * (along (F.P e) F.y e - (w.par (F.mu e)).W (len (F.g e) (F.P e)) + F.y e * F.nu e + F.kap e * F.mu e
      + along (F.Q e) F.kap e + along (F.Z e) F.nu e + along (F.Xi e) F.mu e)
    - ((∑ j, M j) * √(-(F.g e 0 0)) + ((∑ j, m j * f j) * F.y e + (∑ j, m j) * F.kap e) * lapse (F.g e)) := by
  unfold dens
  simp only [hv, spot_zero, pace_zero, bit_rest, spread]
  rw [bits_sum]

/-- a change that is linear: stationary for every change if and only if its factor is zero -/
lemma lin_iff (hT : IsOpen T) {c : ℝ → ℝ} (hc : ContinuousOn c T) {F : (Event → ℝ) → ℝ → ℝ} (h : ∀ g, Bump T g → ∀ s, F g s = ∫ e, s * (c (e 0) * g e)) :
    (∀ g, Bump T g → HasDerivAt (F g) 0 0) ↔ ∀ t ∈ T, c t = 0 := by
  have e : ∀ g, Bump T g → F g = fun s => ∫ e, s * (c (e 0) * g e) := fun g hg => funext (h g hg)
  refine ⟨fun k => found hT hc fun g hg => ?_, fun k g hg => ?_⟩
  · have := k g hg; rw [e g hg] at this; exact (linear _).1 this
  · rw [e g hg, linear]
    refine integral_eq_zero_of_ae (ae_of_all _ fun z => ?_)
    by_cases hz : z 0 ∈ T
    · simp [k _ hz]
    · simp [bump_zero hg hz]

variable (hT : IsOpen T) (hF : Fine T N a)
include hF

lemma N_cont : ContinuousOn N T := fun t ht => (hF.N1 t ht).continuousAt.continuousWithinAt
lemma a_cont : ContinuousOn a T := fun t ht => (hF.a2 t ht).continuousAt.continuousWithinAt

include hT
lemma vary_y (hnu : ContinuousOn nu T) :
    (∀ g : Event → ℝ, Bump T g → HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with y := fun e => (uniform k N a y nu kap mu).y e + s * g e }) 0 0) ↔
      ∀ t ∈ T, N t * a t ^ 3 * nu t - (∑ j, m j * f j) * N t = 0 := by
  refine lin_iff hT (c := fun t => N t * a t ^ 3 * nu t - (∑ j, m j * f j) * N t) (((N_cont hF).mul ((a_cont hF).pow 3)).mul hnu |>.sub (continuousOn_const.mul (N_cont hF))) fun g hg s => ?_
  unfold change; congr 1; funext e
  rw [dens_rest _ rfl, dens_rest _ rfl]
  simp only [uniform, along_zero, len_zero]
  by_cases he : e 0 ∈ T
  · rw [even_vol (hF.N0 _ he) (hF.a0 _ he), even_lapse (hF.N0 _ he) (hF.a0 _ he)]; ring
  · rw [bump_zero hg he]; ring

lemma vary_nu (hy : ContinuousOn y T) :
    (∀ g : Event → ℝ, Bump T g → HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with nu := fun e => (uniform k N a y nu kap mu).nu e + s * g e }) 0 0) ↔
      ∀ t ∈ T, N t * a t ^ 3 * y t = 0 := by
  refine lin_iff hT (c := fun t => N t * a t ^ 3 * y t) (((N_cont hF).mul ((a_cont hF).pow 3)).mul hy) fun g hg s => ?_
  unfold change; congr 1; funext e
  rw [dens_rest _ rfl, dens_rest _ rfl]
  simp only [uniform, along_zero, len_zero]
  by_cases he : e 0 ∈ T
  · rw [even_vol (hF.N0 _ he) (hF.a0 _ he)]; ring
  · rw [bump_zero hg he]; ring

lemma vary_kap (hmu : ContinuousOn mu T) :
    (∀ g : Event → ℝ, Bump T g → HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with kap := fun e => (uniform k N a y nu kap mu).kap e + s * g e }) 0 0) ↔
      ∀ t ∈ T, N t * a t ^ 3 * mu t - (∑ j, m j) * N t = 0 := by
  refine lin_iff hT (c := fun t => N t * a t ^ 3 * mu t - (∑ j, m j) * N t) (((N_cont hF).mul ((a_cont hF).pow 3)).mul hmu |>.sub (continuousOn_const.mul (N_cont hF))) fun g hg s => ?_
  unfold change; congr 1; funext e
  rw [dens_rest _ rfl, dens_rest _ rfl]
  simp only [uniform, along_zero, len_zero]
  by_cases he : e 0 ∈ T
  · rw [even_vol (hF.N0 _ he) (hF.a0 _ he), even_lapse (hF.N0 _ he) (hF.a0 _ he)]; ring
  · rw [bump_zero hg he]; ring

lemma vary_mu (hkap : ContinuousOn kap T) :
    (∀ g : Event → ℝ, Bump T g → HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with mu := fun e => (uniform k N a y nu kap mu).mu e + s * g e }) 0 0) ↔
      ∀ t ∈ T, N t * a t ^ 3 * kap t = 0 := by
  refine lin_iff hT (c := fun t => N t * a t ^ 3 * kap t) (((N_cont hF).mul ((a_cont hF).pow 3)).mul hkap) fun g hg s => ?_
  unfold change; congr 1; funext e
  rw [dens_rest _ rfl, dens_rest _ rfl]
  simp only [uniform, along_zero, len_zero, Par.W_zero]
  by_cases he : e 0 ∈ T
  · rw [even_vol (hF.N0 _ he) (hF.a0 _ he)]; ring
  · rw [bump_zero hg he]; ring

omit hT in
/-- the push's flux: its energy grows as the square, so no flux is a resting point whatever the threshold does -/
lemma vary_P {V : Event → Space} (hV : Bump T V) :
    HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with P := fun e => (uniform k N a y nu kap mu).P e + s • V e }) 0 0 := by
  let b : Event → ℝ := fun e => N (e 0) * a (e 0) ^ 3 * (w.c.K * (a (e 0) ^ 2 * ‖V e‖ ^ 2))
  obtain ⟨b1, b2⟩ := glue (f := b) (n := 0) (U := {e : Event | e 0 ∈ T}) (C := tsupport V) hV.2.1 (fun e he => hV.2.2 e he)
    (fun e he => by
      have a1 := time_cd ((hF.a2 _ he).of_le (m := 0) (by simp))
      exact ((time_cd ((hF.N1 _ he).of_le (m := 0) (by simp))).mul (a1.pow 3)).mul (contDiffAt_const.mul ((a1.pow 2).mul (((hV.1.of_le (by simp)).norm_sq ℝ).contDiffAt))))
    (fun e he => by simp [b, image_eq_zero_of_notMem_tsupport he])
  refine flat (μ := volume) (b1.continuous.integrable_of_hasCompactSupport b2) fun s e => ?_
  rw [dens_rest _ rfl, dens_rest _ rfl]
  simp only [uniform, len_zero, Par.W_zero, along_time, zero_add]
  by_cases he : e 0 ∈ T
  · have pN := hF.N0 _ he
    have pa := hF.a0 _ he
    have W := (w.par (mu (e 0))).W_parabola 0 (a (e 0) • V e) s
    rw [zero_add, norm_zero, Par.W_zero, Par.w_zero, inner_zero_left, mul_zero, sub_zero, sub_zero] at W
    have l : len (even (N (e 0)) (a (e 0))) (s • V e) = ‖s • a (e 0) • V e‖ := by
      rw [len_even _ pa, smul_comm, norm_smul (a (e 0)), Real.norm_of_nonneg pa.le]
    have K : (w.par (mu (e 0))).K = w.c.K := rfl
    have na : ‖a (e 0) • V e‖ ^ 2 = a (e 0) ^ 2 * ‖V e‖ ^ 2 := by rw [norm_smul, Real.norm_of_nonneg pa.le, mul_pow]
    rw [K, na] at W
    rw [even_vol pN pa, l]
    have v : 0 < N (e 0) * a (e 0) ^ 3 := by positivity
    calc _ = |N (e 0) * a (e 0) ^ 3 * -((w.par (mu (e 0))).W ‖s • a (e 0) • V e‖)| := by congr 1; ring
      _ = N (e 0) * a (e 0) ^ 3 * |(w.par (mu (e 0))).W ‖s • a (e 0) • V e‖| := by rw [abs_mul, abs_of_pos v, abs_neg]
      _ ≤ N (e 0) * a (e 0) ^ 3 * (w.c.K * (a (e 0) ^ 2 * ‖V e‖ ^ 2) * s ^ 2) := mul_le_mul_of_nonneg_left W v.le
      _ = _ := by simp only [b]; ring
  · rw [bump_zero hV he]; simp [b, bump_zero hV he, len_zero, Par.W_zero]

omit hT hF in
lemma vary_Q (V : Event → Space) :
    HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with Q := fun e => (uniform k N a y nu kap mu).Q e + s • V e }) 0 0 := by
  have : ∀ s : ℝ, change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with Q := fun e => (uniform k N a y nu kap mu).Q e + s • V e } = 0 := fun s =>
    integral_eq_zero_of_ae (ae_of_all _ fun e => by change _ - _ = (0 : ℝ); rw [dens_rest _ rfl, dens_rest _ rfl]; simp only [uniform, along_time]; ring)
  simp only [this]; exact hasDerivAt_const _ _
omit hT hF in
lemma vary_Z (V : Event → Space) :
    HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with Z := fun e => (uniform k N a y nu kap mu).Z e + s • V e }) 0 0 := by
  have : ∀ s : ℝ, change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with Z := fun e => (uniform k N a y nu kap mu).Z e + s • V e } = 0 := fun s =>
    integral_eq_zero_of_ae (ae_of_all _ fun e => by change _ - _ = (0 : ℝ); rw [dens_rest _ rfl, dens_rest _ rfl]; simp only [uniform, along_time]; ring)
  simp only [this]; exact hasDerivAt_const _ _
omit hT hF in
lemma vary_Xi (V : Event → Space) :
    HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with Xi := fun e => (uniform k N a y nu kap mu).Xi e + s • V e }) 0 0 := by
  have : ∀ s : ℝ, change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with Xi := fun e => (uniform k N a y nu kap mu).Xi e + s • V e } = 0 := fun s =>
    integral_eq_zero_of_ae (ae_of_all _ fun e => by change _ - _ = (0 : ℝ); rw [dens_rest _ rfl, dens_rest _ rfl]; simp only [uniform, along_time]; ring)
  simp only [this]; exact hasDerivAt_const _ _

omit hT hF in
/-- a bit that is pushed aside: minus g(V,V) -/
lemma pair_pace (n r s : ℝ) {V : Event → Space} (hV : Differentiable ℝ V) (e : Event) :
    -pair (even n r) (pace (fun e => 0 + s • V e) e) (pace (fun e => 0 + s • V e) e) = n ^ 2 - s ^ 2 * (r ^ 2 * ∑ i : Fin 3, D 0 (fun z => V z i) e ^ 2) := by
  have d : ∀ i : Fin 3, D 0 (fun z => (0 + s • V z) i) e = s * D 0 (fun z => V z i) e := fun i => by
    have h : DifferentiableAt ℝ (fun z => V z i) e := (EuclideanSpace.proj i : Space →L[ℝ] ℝ).differentiableAt.comp e (hV e)
    have : (fun z => (0 + s • V z) i) = fun z => s * V z i := by funext z; simp
    unfold D; rw [this, (h.hasFDerivAt.const_mul s).fderiv]; rfl
  have w0 : pace (fun e => 0 + s • V e) e 0 = 1 := rfl
  have w1 : pace (fun e => 0 + s • V e) e 1 = s * D 0 (fun z => V z 0) e := d 0
  have w2 : pace (fun e => 0 + s • V e) e 2 = s * D 0 (fun z => V z 1) e := d 1
  have w3 : pace (fun e => 0 + s • V e) e 3 = s * D 0 (fun z => V z 2) e := d 2
  simp only [pair, ev_apply, Fin.sum_univ_four, Fin.sum_univ_three, w0, w1, w2, w3]
  simp
  ring

omit hT in
lemma vary_v (j : Fin k) {V : Event → Space} (hV : Bump T V) :
    HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with v := Function.update (uniform k N a y nu kap mu).v j fun e => (uniform k N a y nu kap mu).v j e + s • V e }) 0 0 := by
  have dV : Differentiable ℝ V := hV.1.differentiable (by simp)
  have cD : ∀ i : Fin 3, ContDiff ℝ 0 (fun e => D 0 (fun z => V z i) e) := fun i => by
    have : ContDiff ℝ 1 fun z => V z i := (EuclideanSpace.proj i : Space →L[ℝ] ℝ).contDiff.comp (hV.1.of_le (by simp))
    exact (this.fderiv_right (m := 0) (by simp)).clm_apply contDiff_const
  have zD : ∀ e ∉ tsupport V, ∀ i : Fin 3, D 0 (fun z => V z i) e = 0 := fun e he i => by
    have o : (fun z => V z i) =ᶠ[𝓝 e] fun _ => 0 := by
      filter_upwards [(isClosed_tsupport V).isOpen_compl.mem_nhds he] with z hz; rw [image_eq_zero_of_notMem_tsupport hz]; rfl
    unfold D; rw [o.fderiv_eq]; simp
  let b : Event → ℝ := fun e => |M j| * (a (e 0) ^ 2 / N (e 0) * ∑ i : Fin 3, D 0 (fun z => V z i) e ^ 2)
  obtain ⟨b1, b2⟩ := glue (f := b) (n := 0) (U := {e : Event | e 0 ∈ T}) (C := tsupport V) hV.2.1 (fun e he => hV.2.2 e he)
    (fun e he => contDiffAt_const.mul ((((time_cd ((hF.a2 _ he).of_le (m := 0) (by simp))).pow 2).div (time_cd ((hF.N1 _ he).of_le (m := 0) (by simp))) (hF.N0 _ he).ne').mul
      (ContDiffAt.sum fun i _ => (cD i).contDiffAt.pow 2)))
    (fun e he => by simp [b, zD e he])
  refine flat (μ := volume) (b1.continuous.integrable_of_hasCompactSupport b2) fun s e => ?_
  let B : (Event → Space) → Fin k → ℝ := fun v i => bit (M i) (m i) (f i) (even (N (e 0)) (a (e 0))) (y (e 0)) (kap (e 0)) (pace v e)
  have e1 : dens w (spread M m f) { uniform k N a y nu kap mu with v := Function.update (uniform k N a y nu kap mu).v j fun e => (uniform k N a y nu kap mu).v j e + s • V e } e
      - dens w (spread M m f) (uniform k N a y nu kap mu) e = -∑ i, (B (Function.update (fun _ _ => (0 : Space)) j (fun e => 0 + s • V e) i) i - B (fun _ => 0) i) := by
    rw [Finset.sum_sub_distrib]
    simp only [dens, uniform, spread, B, spot, Fin.cons_zero]
    ring
  have e2 : ∑ i, (B (Function.update (fun _ _ => (0 : Space)) j (fun e => 0 + s • V e) i) i - B (fun _ => 0) i) = B (fun e => 0 + s • V e) j - B (fun _ => 0) j := by
    rw [Finset.sum_eq_single j (fun i _ hi => by rw [Function.update_of_ne hi, sub_self]) (fun h => absurd (Finset.mem_univ j) h), Function.update_self]
  rw [e1, e2, abs_neg]
  have e0 : (fun _ : Event => (0 : Space)) = fun e => 0 + (0 : ℝ) • V e := by funext e; simp
  simp only [B, bit]
  rw [e0, pair_pace _ _ _ dV, pair_pace _ _ _ dV, zero_pow (by norm_num), zero_mul, sub_zero]
  by_cases he : e 0 ∈ T
  · have pN := hF.N0 _ he
    have U : 0 ≤ ∑ i : Fin 3, D 0 (fun z => V z i) e ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
    have r := root_drop pN (x := s ^ 2 * (a (e 0) ^ 2 * ∑ i : Fin 3, D 0 (fun z => V z i) e ^ 2)) (by positivity)
    rw [Real.sqrt_sq pN.le]
    calc _ = |M j| * |√(N (e 0) ^ 2 - s ^ 2 * (a (e 0) ^ 2 * ∑ i : Fin 3, D 0 (fun z => V z i) e ^ 2)) - N (e 0)| := by rw [← abs_mul]; congr 1; ring
      _ ≤ |M j| * _ := mul_le_mul_of_nonneg_left r (abs_nonneg _)
      _ = _ := by simp only [b]; ring
  · have z := zD e fun h => he (hV.2.2 e h)
    simp [b, z]
end

end LCC3
