import LCC18_Uni2
import LCC12_Expand
/-! The other ten fields, and all eleven conditions at once: a universe that grows unequally as `Grows` asks, with no push, helper zero and matter at rest, is stationary in the action on record. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC18.Uni
open LCC1 LCC2 LCC3

/-- the energy of the flux grows no faster than its square -/
lemma W_small (c : Par) {x : ℝ} (hx : 0 ≤ x) : |c.W x| ≤ c.K * x ^ 2 := by
  have h := c.W_parabola 0 (EuclideanSpace.single (0 : Fin 3) x) 1
  rw [zero_add, one_smul, norm_zero, Par.W_zero, Par.w_zero, inner_zero_left, mul_zero, sub_zero, sub_zero] at h
  have : ‖(EuclideanSpace.single (0 : Fin 3) x : Space)‖ = x := by simp [abs_of_nonneg hx]
  rw [this, one_pow, mul_one] at h; exact h

/-- the size of a vector in the slice -/
lemma len_dg {x : Fin 3 → ℝ} (hx : ∀ i, 0 < x i) (s : ℝ) (V : Space) : len (dg x) (s • V) ^ 2 = s ^ 2 * ∑ i, x i * V i ^ 2 := by
  have e : ∑ i : Fin 3, ∑ j : Fin 3, dg x i.succ j.succ * (s • V) i * (s • V) j = s ^ 2 * ∑ i, x i * V i ^ 2 := by
    simp only [dg_apply, Fin.succ_inj, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true, Fin.sum_univ_three]
    simp [Fin.succ]; ring
  rw [len, e, Real.sq_sqrt]
  exact mul_nonneg (sq_nonneg s) (Finset.sum_nonneg fun i _ => mul_nonneg (hx i).le (sq_nonneg _))

lemma along_const (V : Space) (c : ℝ) (e : Event) : along V (fun _ => c) e = 0 := along_time V (fun _ => c) e

/-- a bit that is pushed aside: minus g(V,V) -/
lemma pair_dg (x : Fin 3 → ℝ) (s : ℝ) {V : Event → Space} (hV : Differentiable ℝ V) (e : Event) :
    -pair (dg x) (pace (fun e => 0 + s • V e) e) (pace (fun e => 0 + s • V e) e) = 1 ^ 2 - s ^ 2 * ∑ i : Fin 3, x i * D 0 (fun z => V z i) e ^ 2 := by
  have d : ∀ i : Fin 3, D 0 (fun z => (0 + s • V z) i) e = s * D 0 (fun z => V z i) e := fun i => by
    have h : DifferentiableAt ℝ (fun z => V z i) e := (EuclideanSpace.proj i : Space →L[ℝ] ℝ).differentiableAt.comp e (hV e)
    have : (fun z => (0 + s • V z) i) = fun z => s * V z i := by funext z; simp
    unfold D; rw [this, (h.hasFDerivAt.const_mul s).fderiv]; rfl
  have w0 : pace (fun e => 0 + s • V e) e 0 = 1 := rfl
  have w1 : pace (fun e => 0 + s • V e) e 1 = s * D 0 (fun z => V z 0) e := d 0
  have w2 : pace (fun e => 0 + s • V e) e 2 = s * D 0 (fun z => V z 1) e := d 1
  have w3 : pace (fun e => 0 + s • V e) e 3 = s * D 0 (fun z => V z 2) e := d 2
  simp only [pair, dg_apply, Fin.sum_univ_four, Fin.sum_univ_three, w0, w1, w2, w3]
  simp
  ring

/-- the clock's rate is the same all over a slice -/
lemma lift_dg (X : Fin 3 → ℝ → ℝ) (V : Space) (e : Event) : LCC9.lift (fun e => dg fun l => X l (e 0)) V e = 0 := by
  have : along V (fun z : Event => lapse (dg fun l => X l (z 0))) e = 0 := by
    unfold along
    exact Finset.sum_eq_zero fun i _ => by rw [timeline (fun t => lapse (dg fun l => X l t))]; ring
  unfold LCC9.lift; rw [this, zero_div]

section
variable {n : ℕ} {w : Law} {M m f : Fin n → ℝ} {T : Set ℝ} {X k : Fin 3 → ℝ → ℝ} {V nu mu : ℝ → ℝ}

/-- a change that the action does not feel at all -/
lemma no_change {F : World n} {F' : ℝ → World n} (h : ∀ s e, dens w (LCC3.spread M m f) (F' s) e = dens w (LCC3.spread M m f) F e) :
    HasDerivAt (fun s : ℝ => LCC3.change w (LCC3.spread M m f) F (F' s)) 0 0 := by
  have : ∀ s : ℝ, LCC3.change w (LCC3.spread M m f) F (F' s) = 0 := fun s => integral_eq_zero_of_ae (ae_of_all _ fun e => by change _ - _ = (0 : ℝ); rw [h, sub_self])
  simp only [this]; exact hasDerivAt_const _ _

/-- the flux -/
lemma vary_flux (hG : Grows w (∑ j, M j) T X k V) {U : Event → Space} (hU : Bump T U) :
    HasDerivAt (fun s : ℝ => LCC3.change w (LCC3.spread M m f) (uw n X nu mu) { uw n X nu mu with P := fun e => (uw n X nu mu).P e + s • U e }) 0 0 := by
  let b : Event → ℝ := fun e => V (e 0) * (w.c.K * ∑ i, X i (e 0) * U e i ^ 2)
  have cU : ∀ i : Fin 3, ContDiff ℝ 0 fun e => U e i := fun i => ((contDiff_piLp 2).1 hU.1 i).of_le (by simp)
  obtain ⟨b1, b2⟩ := glue (f := b) (n := 0) (U := {e : Event | e 0 ∈ T}) (C := tsupport U) hU.2.1 (fun e he => hU.2.2 e he)
    (fun e he => (time_cd ((hG.cV _ he).of_le (by simp))).mul (contDiffAt_const.mul (ContDiffAt.sum fun i _ => (time_cd ((hG.cX i _ he).of_le (by simp))).mul ((cU i).contDiffAt.pow 2))))
    (fun e he => by simp [b, image_eq_zero_of_notMem_tsupport he])
  refine flat (μ := volume) (b1.continuous.integrable_of_hasCompactSupport b2) fun s e => ?_
  rw [dens_rest _ rfl, dens_rest _ rfl]
  simp only [uw, uniform, len_zero, Par.W_zero, along_const, zero_add]
  by_cases he : e 0 ∈ T
  · have l := len_dg (fun i => hG.pos i _ he) s (U e)
    have W : |(w.par (mu (e 0))).W (len (dg fun l => X l (e 0)) (s • U e))| ≤ (w.par (mu (e 0))).K * len (dg fun l => X l (e 0)) (s • U e) ^ 2 := W_small _ (Real.sqrt_nonneg _)
    rw [l, show (w.par (mu (e 0))).K = w.c.K from rfl] at W
    have v := hG.V0 _ he
    rw [hG.dvol he]
    calc _ = |V (e 0) * -((w.par (mu (e 0))).W (len (dg fun l => X l (e 0)) (s • U e)))| := by congr 1; ring
      _ = V (e 0) * |(w.par (mu (e 0))).W (len (dg fun l => X l (e 0)) (s • U e))| := by rw [abs_mul, abs_of_pos v, abs_neg]
      _ ≤ V (e 0) * _ := mul_le_mul_of_nonneg_left W v.le
      _ = _ := by simp only [b]; ring
  · rw [bump_zero hU he]; simp [b, bump_zero hU he, len_zero, Par.W_zero]

/-- the places of matter -/
lemma vary_place (hG : Grows w (∑ j, M j) T X k V) (j : Fin n) {U : Event → Space} (hU : Bump T U) :
    HasDerivAt (fun s : ℝ => LCC3.change w (LCC3.spread M m f) (uw n X nu mu) { uw n X nu mu with v := Function.update (uw n X nu mu).v j fun e => (uw n X nu mu).v j e + s • U e }) 0 0 := by
  have dU : Differentiable ℝ U := hU.1.differentiable (by simp)
  have cD : ∀ i : Fin 3, ContDiff ℝ 0 (fun e => D 0 (fun z => U z i) e) := fun i => by
    have : ContDiff ℝ 1 fun z => U z i := ((contDiff_piLp 2).1 hU.1 i).of_le (by simp)
    exact (this.fderiv_right (m := 0) (by simp)).clm_apply contDiff_const
  have zD : ∀ e ∉ tsupport U, ∀ i : Fin 3, D 0 (fun z => U z i) e = 0 := fun e he i => by
    have o : (fun z => U z i) =ᶠ[𝓝 e] fun _ => 0 := by
      filter_upwards [(isClosed_tsupport U).isOpen_compl.mem_nhds he] with z hz; rw [image_eq_zero_of_notMem_tsupport hz]; rfl
    unfold D; rw [o.fderiv_eq]; simp
  let b : Event → ℝ := fun e => |M j| * ∑ i : Fin 3, X i (e 0) * D 0 (fun z => U z i) e ^ 2
  obtain ⟨b1, b2⟩ := glue (f := b) (n := 0) (U := {e : Event | e 0 ∈ T}) (C := tsupport U) hU.2.1 (fun e he => hU.2.2 e he)
    (fun e he => contDiffAt_const.mul (ContDiffAt.sum fun i _ => (time_cd ((hG.cX i _ he).of_le (by simp))).mul ((cD i).contDiffAt.pow 2)))
    (fun e he => by simp [b, zD e he])
  refine flat (μ := volume) (b1.continuous.integrable_of_hasCompactSupport b2) fun s e => ?_
  let B : (Event → Space) → Fin n → ℝ := fun v i => bit (M i) (m i) (f i) (dg fun l => X l (e 0)) 0 0 (pace v e)
  have e1 : dens w (LCC3.spread M m f) { uw n X nu mu with v := Function.update (uw n X nu mu).v j fun e => (uw n X nu mu).v j e + s • U e } e
      - dens w (LCC3.spread M m f) (uw n X nu mu) e = -∑ i, (B (Function.update (fun _ _ => (0 : Space)) j (fun e => 0 + s • U e) i) i - B (fun _ => 0) i) := by
    rw [Finset.sum_sub_distrib]
    simp only [dens, uw, uniform, LCC3.spread, B, spot, Fin.cons_zero]
    ring
  have e2 : ∑ i, (B (Function.update (fun _ _ => (0 : Space)) j (fun e => 0 + s • U e) i) i - B (fun _ => 0) i) = B (fun e => 0 + s • U e) j - B (fun _ => 0) j := by
    rw [Finset.sum_eq_single j (fun i _ hi => by rw [Function.update_of_ne hi, sub_self]) (fun h => absurd (Finset.mem_univ j) h), Function.update_self]
  rw [e1, e2, abs_neg]
  have e0 : (fun _ : Event => (0 : Space)) = fun e => 0 + (0 : ℝ) • U e := by funext e; simp
  simp only [B, bit]
  rw [e0, pair_dg _ _ dU, pair_dg _ _ dU, zero_pow (by norm_num), zero_mul, sub_zero]
  by_cases he : e 0 ∈ T
  · have S : 0 ≤ ∑ i : Fin 3, X i (e 0) * D 0 (fun z => U z i) e ^ 2 := Finset.sum_nonneg fun i _ => mul_nonneg (hG.pos i _ he).le (sq_nonneg _)
    have r := root_drop one_pos (x := s ^ 2 * ∑ i : Fin 3, X i (e 0) * D 0 (fun z => U z i) e ^ 2) (by positivity)
    rw [Real.sqrt_sq zero_le_one]
    calc _ = |M j| * |√(1 ^ 2 - s ^ 2 * ∑ i : Fin 3, X i (e 0) * D 0 (fun z => U z i) e ^ 2) - 1| := by rw [← abs_mul]; congr 1; ring
      _ ≤ |M j| * _ := mul_le_mul_of_nonneg_left r (abs_nonneg _)
      _ = _ := by simp only [b]; ring
  · have z := zD e fun h => he (hU.2.2 e h)
    simp [b, z]

/-- LCC3's ten conditions -/
theorem steady3 (h0 : w.lam = 0) (hG : Grows w (∑ j, M j) T X k V) (hn : ∀ t ∈ T, V t * nu t = ∑ j, m j * f j) (hm : ∀ t ∈ T, V t * mu t = ∑ j, m j) :
    LCC3.Steady w (LCC3.spread M m f) T (uw n X nu mu) where
  metric _ h1 h2 := metric_zero h0 hG h1 h2
  y g hg := no_change fun s e => by
    rw [dens_rest _ rfl, dens_rest _ rfl]
    simp only [uw, uniform, along_zero, len_zero]
    by_cases he : e 0 ∈ T
    · rw [hG.dvol he, dg_lapse fun i => hG.pos i _ he]; linear_combination s * g e * hn _ he
    · rw [bump_zero hg he]; ring
  nu g hg := no_change fun s e => by
    rw [dens_rest _ rfl, dens_rest _ rfl]; simp only [uw, uniform, along_zero, len_zero]; ring
  kap g hg := no_change fun s e => by
    rw [dens_rest _ rfl, dens_rest _ rfl]
    simp only [uw, uniform, along_zero, len_zero]
    by_cases he : e 0 ∈ T
    · rw [hG.dvol he, dg_lapse fun i => hG.pos i _ he]; linear_combination s * g e * hm _ he
    · rw [bump_zero hg he]; ring
  mu g hg := no_change fun s e => by
    rw [dens_rest _ rfl, dens_rest _ rfl]; simp only [uw, uniform, along_zero, len_zero, Par.W_zero]; ring
  P _ hU := vary_flux hG hU
  Q U _ := no_change fun s e => by rw [dens_rest _ rfl, dens_rest _ rfl]; simp only [uw, uniform, along_const]
  Z U _ := no_change fun s e => by rw [dens_rest _ rfl, dens_rest _ rfl]; simp only [uw, uniform, along_time]
  Xi U _ := no_change fun s e => by rw [dens_rest _ rfl, dens_rest _ rfl]; simp only [uw, uniform, along_time]
  v j _ hU := vary_place hG j hU

/-- the helper's part of the action about this universe -/
lemma part_dg (hG : Grows w (∑ j, M j) T X k V) (G : ℝ) (L : Event → Space) {e : Event} (he : e 0 ∈ T) :
    LCC12.part G (fun e => dg fun l => X l (e 0)) L e = (4 * sm k (e 0) * LCC4.div L e - 6 * (LCC4.div L e ^ 2 / V (e 0))) / (16 * Real.pi * G) := by
  have p : ∀ i, 0 < (fun l => X l (e 0)) i := fun i => hG.pos i _ he
  have r := LCC12.root_lapse (dg_neg p) (dg_i00 p)
  have v := hG.dvol he
  have d : LCC9.spread L e = LCC4.div L e := rfl
  have v0 := (hG.V0 _ he).ne'
  unfold LCC12.part LCC11.lift
  rw [r, v, d, dg_slopes fun i => hG.dX i _ he, dtheta p]
  unfold sm
  field_simp

/-- the helper: its spreading stands beside a function of time, which adds up to nothing, and in a square -/
lemma vary_helper (h0 : w.lam = 0) (hG : Grows w (∑ j, M j) T X k V) {U : Event → Space} (hU : Bump T U) :
    HasDerivAt (fun s : ℝ => LCC12.change w (LCC3.spread M m f) (uw n X nu mu) (fun _ => 0) (uw n X nu mu) fun e => (fun _ => (0 : Space)) e + s • U e) 0 0 := by
  have G := w.c.hG
  have pi := Real.pi_pos
  obtain ⟨cU, sU, zU⟩ := LCC12.div_bump hU
  have dU := hU.1.differentiable (by simp)
  have i0 : Integrable (fun e => sm k (e 0) * LCC4.div U e) ∧ ∫ e, sm k (e 0) * LCC4.div U e = 0 := by
    have c : ∀ i : Fin 3, Bump T fun z => U z i := fun i => ⟨(contDiff_piLp 2).1 hU.1 i, hU.2.1.comp_left (g := fun v : Space => v i) rfl, fun e he => hU.2.2 e (tsupport_comp_subset (g := fun v : Space => v i) rfl U he)⟩
    have s := fun i => no_side (c := sm k) (fun t ht => (hG.csm ht).continuousAt.continuousWithinAt) (c i) i
    have e1 : (fun e => sm k (e 0) * LCC4.div U e) = fun e => ∑ i : Fin 3, sm k (e 0) * D i.succ (fun z => U z i) e := funext fun e => by unfold LCC4.div; rw [Finset.mul_sum]
    rw [e1]
    exact ⟨integrable_finsetSum _ fun i _ => (s i).1, by rw [integral_finsetSum _ fun i _ => (s i).1]; exact Finset.sum_eq_zero fun i _ => (s i).2⟩
  have i1 : Integrable fun e => LCC4.div U e ^ 2 / V (e 0) := by
    have c0 : ContDiff ℝ 0 (LCC4.div U) := contDiff_zero.2 cU
    obtain ⟨b1, b2⟩ := glue (f := fun e : Event => LCC4.div U e ^ 2 / V (e 0)) (n := 0) (U := {e : Event | e 0 ∈ T}) (C := tsupport U) hU.2.1 (fun e he => hU.2.2 e he)
      (fun e he => (c0.contDiffAt.pow 2).div (time_cd ((hG.cV _ he).of_le (by simp))) (hG.V0 _ he).ne') (fun e he => by simp [zU e he])
    exact b1.continuous.integrable_of_hasCompactSupport b2
  have e : ∀ (s : ℝ) e, LCC11.dens w (LCC3.spread M m f) (uw n X nu mu) (fun e => (fun _ => (0 : Space)) e + s • U e) e - LCC11.dens w (LCC3.spread M m f) (uw n X nu mu) (fun _ => 0) e =
      s * (4 / (16 * Real.pi * w.c.G) * (sm k (e 0) * LCC4.div U e)) + s ^ 2 * (-(6 / (16 * Real.pi * w.c.G)) * (LCC4.div U e ^ 2 / V (e 0))) := fun s e => by
    rw [LCC12.dens_parts h0, LCC12.dens_parts h0, add_sub_add_left_eq_sub, LCC12.part_still (LCC12.div_zero' e)]
    by_cases he : e 0 ∈ T
    · change LCC12.part w.c.G (fun e => dg fun l => X l (e 0)) _ e - 0 = _
      rw [part_dg hG _ _ he, LCC12.div_add (differentiableAt_const _) (dU e), LCC12.div_zero']
      ring
    · have o := LCC12.off hU he
      have : (fun z => (fun _ => (0 : Space)) z + s • U z) =ᶠ[𝓝 e] fun _ => 0 := o.mono fun z hz => by simp only [hz, smul_zero, add_zero]
      rw [LCC12.part_near EventuallyEq.rfl this, LCC12.part_still (LCC12.div_zero' e), zU e fun z => he (hU.2.2 e z)]; ring
  have e2 : (fun s : ℝ => LCC12.change w (LCC3.spread M m f) (uw n X nu mu) (fun _ => 0) (uw n X nu mu) fun e => (fun _ => (0 : Space)) e + s • U e) = fun s =>
      s * 0 + s ^ 2 * (-(6 / (16 * Real.pi * w.c.G)) * ∫ e, LCC4.div U e ^ 2 / V (e 0)) := funext fun s => by
    unfold LCC12.change
    simp only [e]
    rw [integral_add ((i0.1.const_mul _).const_mul _) ((i1.const_mul _).const_mul _), integral_const_mul, integral_const_mul, integral_const_mul, integral_const_mul, i0.2, mul_zero]
  rw [e2]; exact LCC12.start _ _

/-- ALL ELEVEN CONDITIONS of the action on record, helper zero -/
theorem steady (h0 : w.lam = 0) (hG : Grows w (∑ j, M j) T X k V) (hn : ∀ t ∈ T, V t * nu t = ∑ j, m j * f j) (hm : ∀ t ∈ T, V t * mu t = ∑ j, m j) :
    LCC12.Steady w (LCC3.spread M m f) T (uw n X nu mu) (fun _ => 0) := by
  let U := uw n X nu mu
  have S := steady3 (n := n) (M := M) h0 hG hn hm
  have f0 : ∀ e, LCC12.falls U e = 0 := LCC12.falls_zero rfl rfl
  have pz : ∀ (g : Event → Tab) e, LCC12.part w.c.G g (fun _ => 0) e = 0 := fun g e => LCC12.part_still (LCC12.div_zero' e)
  have cs : ∀ F' : World n, F'.P = U.P → F'.Q = U.Q → LCC12.change w (LCC3.spread M m f) U (fun _ => 0) F' (fun _ => 0) = LCC3.change w (LCC3.spread M m f) U F' := fun F' hP hQ =>
    LCC12.change_same h0 f0 (LCC12.falls_zero hP hQ) fun e => by rw [pz, pz]
  have fl : ∀ F' : World n, F'.g = U.g → ∀ e, LCC12.falls F' e = 0 := fun F' h e => by
    unfold LCC12.falls; rw [h, show LCC9.lift U.g _ e = 0 from lift_dg _ _ _, show LCC9.lift U.g _ e = 0 from lift_dg _ _ _]; ring
  have cg : ∀ F' : World n, F'.g = U.g → LCC12.change w (LCC3.spread M m f) U (fun _ => 0) F' (fun _ => 0) = LCC3.change w (LCC3.spread M m f) U F' := fun F' h =>
    LCC12.change_same h0 f0 (fl F' h) fun e => by rw [pz, pz]
  refine ⟨fun H h1 h2 => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun j V hV => ?_, fun V hV => vary_helper h0 hG hV⟩
  · rw [show (fun s : ℝ => LCC12.change w (LCC3.spread M m _) U (fun _ => 0) { U with g := fun e => U.g e + s • H e } fun _ => 0) = _ from funext fun s => cs _ rfl rfl]; exact S.metric H h1 h2
  · rw [show (fun s : ℝ => LCC12.change w _ U (fun _ => 0) { U with y := fun e => U.y e + s * f e } fun _ => 0) = _ from funext fun s => cs _ rfl rfl]; exact S.y f hf
  · rw [show (fun s : ℝ => LCC12.change w _ U (fun _ => 0) { U with nu := fun e => U.nu e + s * f e } fun _ => 0) = _ from funext fun s => cs _ rfl rfl]; exact S.nu f hf
  · rw [show (fun s : ℝ => LCC12.change w _ U (fun _ => 0) { U with kap := fun e => U.kap e + s * f e } fun _ => 0) = _ from funext fun s => cs _ rfl rfl]; exact S.kap f hf
  · rw [show (fun s : ℝ => LCC12.change w _ U (fun _ => 0) { U with mu := fun e => U.mu e + s * f e } fun _ => 0) = _ from funext fun s => cs _ rfl rfl]; exact S.mu f hf
  · rw [show (fun s : ℝ => LCC12.change w _ U (fun _ => 0) { U with P := fun e => U.P e + s • V e } fun _ => 0) = _ from funext fun s => cg _ rfl]; exact S.P V hV
  · rw [show (fun s : ℝ => LCC12.change w _ U (fun _ => 0) { U with Q := fun e => U.Q e + s • V e } fun _ => 0) = _ from funext fun s => cg _ rfl]; exact S.Q V hV
  · rw [show (fun s : ℝ => LCC12.change w _ U (fun _ => 0) { U with Z := fun e => U.Z e + s • V e } fun _ => 0) = _ from funext fun s => cs _ rfl rfl]; exact S.Z V hV
  · rw [show (fun s : ℝ => LCC12.change w _ U (fun _ => 0) { U with Xi := fun e => U.Xi e + s • V e } fun _ => 0) = _ from funext fun s => cs _ rfl rfl]; exact S.Xi V hV
  · rw [show (fun s : ℝ => LCC12.change w _ U (fun _ => 0) { U with v := Function.update U.v j fun e => U.v j e + s • V e } fun _ => 0) = _ from funext fun s => cs _ rfl rfl]; exact S.v j V hV
end
end LCC18.Uni
