import LCC30_StatementRipples
import LCC11_S3
import LCC11_Wave
import LCC11_False
/-! LCC30, T4, T4w, F8, F9: small and short ripples with a push for every kind. The equations are won by changing one field after the other; then LCC11's box. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1
open LCC2 (Event D)
open LCC4 (HasD D_near)
open LCC9 (phase spread grad lap Fine cube)
open LCC11 (Rip soft rate shapes Smooth Fits Bump)

variable {k : ℕ} {ι : Type} {c : Par} {o f L : ℝ} {k0 : LCC10.Shape} {m : Fin k → ℝ} {v : Fin k → Space} {J : Set ℝ} {G X : Rip k} {z u zX uX : ι → Event → ℝ} {w q : Event → ℝ}

/-! ### slopes of one potential -/
lemma inner3 (p q : Space) : ⟪p, q⟫ = ∑ i, p i * q i := by simp [PiLp.inner_apply, mul_comm]
lemma grad_nil (e : Event) : grad (fun _ => 0) e = 0 := by ext i; exact (HasD.const 0).v
lemma grad_off (hq : LCC3.Bump J q) {e : Event} (he : e 0 ∉ J) : grad q e = 0 := by
  ext i; exact LCC4.bump_D hq (fun h => he (hq.2.2 e h)) i.succ
lemma grad_push (hw : Fine J w) (hq : LCC3.Bump J q) (t : ℝ) (e : Event) : grad (fun e => w e + t * q e) e = grad w e + t • grad q e := by
  ext i
  change D i.succ (fun e => w e + t * q e) e = D i.succ w e + t * D i.succ q e
  by_cases he : e 0 ∈ J
  · exact ((HasD.of (hw e he)).add ((HasD.of hq.1.contDiffAt).cmul t)).v
  · have n : e ∉ tsupport q := fun h => he (hq.2.2 e h)
    rw [LCC4.bump_D hq n, mul_zero, add_zero]
    refine D_near ?_ _
    filter_upwards [(isClosed_tsupport q).isOpen_compl.mem_nhds n] with z hz
    rw [image_eq_zero_of_notMem_tsupport hz, mul_zero, add_zero]
/-- by parts -/
lemma grad_parts (hw : Fine J w) (hq : LCC3.Bump J q) : Integrable (fun e => ⟪grad w e, grad q e⟫) ∧ ∫ e, ⟪grad w e, grad q e⟫ = -∫ e, lap w e * q e := by
  have hD : ∀ i : Fin 3, ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 (D i.succ w) e := fun i e he => LCC10.D_cd' (hw e he) i.succ (by simp)
  have a := fun i : Fin 3 => LCC4.by_parts hq (hD i) i.succ
  have e1 : (fun e => ⟪grad w e, grad q e⟫) = fun e => ∑ i : Fin 3, D i.succ w e * D i.succ q e := by funext e; rw [inner3]; rfl
  have e2 : (fun e => lap w e * q e) = fun e => ∑ i : Fin 3, D i.succ (D i.succ w) e * q e := by funext e; simp only [lap, Finset.sum_mul]
  rw [e1, e2]
  refine ⟨integrable_finsetSum _ fun i _ => (a i).1, ?_⟩
  rw [integral_finsetSum _ fun i _ => (a i).1, integral_finsetSum _ fun i _ => (a i).2.1, ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun i _ => (a i).2.2
lemma lap_cd (hw : Fine J w) : ∀ e, e 0 ∈ J → ContDiffAt ℝ ∞ (lap w) e := fun e he => ContDiffAt.sum fun i _ => LCC10.D_cd' (LCC10.D_cd' (hw e he) i.succ (n := ∞) (by simp)) i.succ (by simp)
lemma grad_cont (hq : ContDiff ℝ ∞ q) : Continuous (grad q) := (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i : Fin 3 => (hq.continuous_fderiv (by simp)).clm_apply continuous_const)

/-! ### changes of all the potentials -/
lemma Nudge.bump (N : Nudge J zX) (i : ι) : LCC3.Bump J (zX i) := by
  obtain ⟨C, hC, hCJ, h0⟩ := N.ends
  have s : tsupport (zX i) ⊆ C := closure_minimal (fun e he => by by_contra h; exact he (h0 e h i)) hC.isClosed
  exact ⟨N.smooth i, hC.of_isClosed_subset (isClosed_tsupport _) s, fun e he => hCJ (s he)⟩
lemma Nudge.nil : Nudge J (fun (_ : ι) (_ : Event) => (0 : ℝ)) := ⟨fun _ => contDiff_const, ∅, isCompact_empty, empty_subset _, fun _ _ _ => rfl⟩
lemma Nudge.single [DecidableEq ι] (hq : LCC3.Bump J q) (i : ι) : Nudge J fun (j : ι) e => if j = i then q e else 0 :=
  ⟨fun j => by split_ifs; exacts [hq.1, contDiff_const], tsupport q, hq.2.1, hq.2.2, fun e he j => by rw [image_eq_zero_of_notMem_tsupport he, ite_self]⟩
/-- all the slopes at once -/
noncomputable def gr (z : ι → Event → ℝ) (e : Event) : ι → Space := fun i => grad (z i) e
lemma gr_push (hz : ∀ i, Fine J (z i)) (N : Nudge J zX) (t : ℝ) (e : Event) : gr (push z zX t) e = gr z e + t • gr zX e := funext fun i => grad_push (hz i) (N.bump i) t e
lemma gr_off (N : Nudge J zX) {e : Event} (he : e 0 ∉ J) : gr zX e = 0 := funext fun i => grad_off (N.bump i) he
lemma gr_nil (e : Event) : gr (fun (_ : ι) (_ : Event) => (0 : ℝ)) e = 0 := funext fun _ => grad_nil e
lemma push_nil (t : ℝ) : push z (fun _ _ => 0) t = z := by funext i e; simp [push]
section
variable [Fintype ι]
omit [Fintype ι] in
/-- what is continuous in the slopes of two changes, and nothing where there is no change, has a sum -/
lemma Nudge.int (N : Nudge J zX) (N' : Nudge J uX) {P : (ι → Space) × (ι → Space) → ℝ} (hP : Continuous P) (P0 : P (0, 0) = 0) : Integrable fun e => P (gr zX e, gr uX e) := by
  obtain ⟨C, hC, _, h0⟩ := N.ends
  obtain ⟨C', hC', _, h0'⟩ := N'.ends
  have cz : Continuous (gr zX) := continuous_pi fun i => grad_cont (N.smooth i)
  have cu : Continuous (gr uX) := continuous_pi fun i => grad_cont (N'.smooth i)
  refine (hP.comp (cz.prodMk cu)).integrable_of_hasCompactSupport (HasCompactSupport.intro (hC.union hC') fun e he => ?_)
  have n1 : e ∉ C := fun h => he (Or.inl h)
  have n2 : e ∉ C' := fun h => he (Or.inr h)
  have a1 : gr zX e = 0 := funext fun i => by
    have o : zX i =ᶠ[𝓝 e] fun _ => 0 := by filter_upwards [hC.isClosed.isOpen_compl.mem_nhds n1] with y hy using h0 y hy i
    ext j; change D j.succ (zX i) e = 0
    rw [D_near o]; exact (HasD.const 0).v
  have a2 : gr uX e = 0 := funext fun i => by
    have o : uX i =ᶠ[𝓝 e] fun _ => 0 := by filter_upwards [hC'.isClosed.isOpen_compl.mem_nhds n2] with y hy using h0' y hy i
    ext j; change D j.succ (uX i) e = 0
    rw [D_near o]; exact (HasD.const 0).v
  simp only [Function.comp_apply, a1, a2, P0]
lemma pair_parts (hz : ∀ i, Fine J (z i)) (N : Nudge J uX) : Integrable (fun e => ∑ i, ⟪grad (z i) e, grad (uX i) e⟫) ∧ ∫ e, ∑ i, ⟪grad (z i) e, grad (uX i) e⟫ = -∑ i, ∫ e, lap (z i) e * uX i e := by
  have a := fun i => grad_parts (hz i) (N.bump i)
  refine ⟨integrable_finsetSum _ fun i _ => (a i).1, ?_⟩
  rw [integral_finsetSum _ fun i _ => (a i).1, ← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun i _ => (a i).2
/-- what gives nothing with every change has no slopes of slopes -/
lemma lap_none (oJ : IsOpen J) (hz : ∀ i, Fine J (z i)) (h : ∀ q : ι → Event → ℝ, Nudge J q → ∫ e, ∑ i, ⟪grad (z i) e, grad (q i) e⟫ = 0) (i : ι) : ∀ e, e 0 ∈ J → lap (z i) e = 0 := by
  classical
  refine LCC10.nothing oJ (lap_cd (hz i)) fun g hg => ?_
  have N := Nudge.single hg i
  have a := h _ N
  rw [(pair_parts hz N).2, Finset.sum_eq_single i (fun j _ hj => by simp [hj]) (by simp)] at a
  simpa using a

/-! ### the action of ripples, changed -/
variable {B : (ι → Space) →L[ℝ] ℝ} {H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ}
noncomputable def P1 (f : ℝ) (B : (ι → Space) →L[ℝ] ℝ) (H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ) (G X : Rip k) (z u zX uX : ι → Event → ℝ) (e : Event) : ℝ :=
  (∑ i, ⟪grad (z i) e, grad (uX i) e⟫) + (∑ i, ⟪grad (u i) e, grad (zX i) e⟫) - f * G.a e * B (gr zX e) - f * X.a e * B (gr z e) - (H (gr z e) (gr zX e) + H (gr zX e) (gr z e)) / 2
noncomputable def P2 (f : ℝ) (B : (ι → Space) →L[ℝ] ℝ) (H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ) (X : Rip k) (zX uX : ι → Event → ℝ) (e : Event) : ℝ :=
  (∑ i, ⟪grad (zX i) e, grad (uX i) e⟫) - f * X.a e * B (gr zX e) - H (gr zX e) (gr zX e) / 2
lemma expand (hz : ∀ i, Fine J (z i)) (hu : ∀ i, Fine J (u i)) (N : Nudge J zX) (N' : Nudge J uX) (t : ℝ) (e : Event) :
    softK c o f B H k0 m v (LCC11.plus G X t) (push z zX t) (push u uX t) e - softK c o f B H k0 m v G z u e
      = (soft c o f 0 k0 m v (quiet (LCC11.plus G X t)) e - soft c o f 0 k0 m v (quiet G) e) + t * P1 f B H G X z u zX uX e + t ^ 2 * P2 f B H X zX uX e := by
  have a := gr_push hz N t e
  have b := gr_push hu N' t e
  have s : ∑ i, ⟪grad (push z zX t i) e, grad (push u uX t i) e⟫ = (∑ i, ⟪grad (z i) e, grad (u i) e⟫) + t * ((∑ i, ⟪grad (z i) e, grad (uX i) e⟫) + ∑ i, ⟪grad (u i) e, grad (zX i) e⟫) + t ^ 2 * ∑ i, ⟪grad (zX i) e, grad (uX i) e⟫ := by
    rw [← Finset.sum_add_distrib, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    have a1 : grad (push z zX t i) e = grad (z i) e + t • grad (zX i) e := congrFun a i
    have b1 : grad (push u uX t i) e = grad (u i) e + t • grad (uX i) e := congrFun b i
    rw [a1, b1]
    simp only [inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right]
    rw [real_inner_comm (grad (u i) e) (grad (zX i) e)]; ring
  unfold softK P1 P2
  rw [s]
  change _ + (_ - f * (G.a e + t * X.a e) * B (gr (push z zX t) e) - H (gr (push z zX t) e) (gr (push z zX t) e) / 2) - (_ + (_ - f * G.a e * B (gr z e) - H (gr z e) (gr z e) / 2)) = _
  rw [a]
  simp only [map_add, map_smul, add_apply, FunLike.coe_smul, Pi.smul_apply, smul_eq_mul]
  ring

lemma deriv_of {A : ℝ → Event → ℝ} {p1 p2 : Event → ℝ} {a : ℝ} (iA : ∀ t, Integrable (A t)) (i1 : Integrable p1) (i2 : Integrable p2) (hA : HasDerivAt (fun t => ∫ e, A t e) a 0) :
    HasDerivAt (fun t : ℝ => ∫ e, (A t e + t * p1 e + t ^ 2 * p2 e)) (a + ∫ e, p1 e) 0 := by
  have e : (fun t : ℝ => ∫ e, (A t e + t * p1 e + t ^ 2 * p2 e)) = fun t => (∫ e, A t e) + t * (∫ e, p1 e) + t ^ 2 * ∫ e, p2 e := by
    funext t
    have i3 : Integrable fun e => A t e + t * p1 e := (iA t).add (i1.const_mul t)
    rw [integral_add i3 (i2.const_mul _), integral_add (iA t) (i1.const_mul t), integral_const_mul, integral_const_mul]
  rw [e]
  have i : HasDerivAt (fun t : ℝ => t) 1 0 := hasDerivAt_id 0
  exact ((hA.add (i.mul_const _)).add ((i.fun_pow 2).mul_const _)).congr_deriv (by simp)
end

/-! ### gravity, clock, helper and matter -/
def nil : Rip k := ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
lemma nil_bump : Bump J (nil : Rip k) := ⟨contDiff_const, contDiff_const, contDiff_const, contDiff_const, contDiff_const, contDiff_const, fun _ => contDiff_const, fun _ _ _ => rfl, ∅, isCompact_empty, empty_subset _, fun _ _ => ⟨rfl, rfl, rfl, rfl, rfl, rfl, fun _ => rfl⟩⟩
lemma plus_nil (t : ℝ) : LCC11.plus G nil t = G := by cases G; simp [LCC11.plus, nil]
lemma quiet_plus (t : ℝ) : quiet (LCC11.plus G X t) = LCC11.plus (quiet G) (quiet X) t := by simp [quiet, LCC11.plus]
lemma quiet_smooth (S : Smooth J G) : Smooth J (quiet G) := ⟨S.a, S.b, S.s, S.l, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, S.x, S.sym, S.near⟩
lemma quiet_fits (F : Fits L J G) : Fits L J (quiet G) := ⟨F.a, F.b, F.s, F.l, fun _ _ => rfl, fun _ _ => rfl, F.pace⟩
lemma quiet_off {C : Set Event} (h0 : ∀ e, e ∉ C → X.a e = 0 ∧ X.b e = 0 ∧ X.s e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0) :
    ∀ e, e ∉ C → (quiet X).a e = 0 ∧ (quiet X).b e = 0 ∧ (quiet X).s e = 0 ∧ (quiet X).l e = 0 ∧ (quiet X).u e = 0 ∧ (quiet X).p e = 0 ∧ ∀ j, (quiet X).x j e = 0 := fun e he => by
  obtain ⟨a, b, c, d, _, _, h⟩ := h0 e he; exact ⟨a, b, c, d, rfl, rfl, h⟩
lemma quiet_bump (B : Bump J X) : Bump J (quiet X) := ⟨B.a, B.b, B.s, B.l, contDiff_const, contDiff_const, B.x, B.sym, by obtain ⟨C, hC, hCJ, h0⟩ := B.ends; exact ⟨C, hC, hCJ, quiet_off h0⟩⟩
lemma pair_quiet (e : Event) : LCC11.pair c o f 0 k0 m v (quiet G) X e = LCC11.pair c o f 0 k0 m v (quiet G) (quiet X) e := by
  have a : LCC11.ru (quiet G) e = 0 := by
    have : spread (quiet G).p e = 0 := Finset.sum_eq_zero fun i _ => (HasD.const 0).v
    rw [LCC11.ru, this, neg_zero]
  have b : ∀ i, LCC11.rp c f 0 (quiet G) i e = 0 := fun i => by
    have : grad (quiet G).u e = 0 := grad_nil e
    rw [LCC11.rp, this]; simp [LCC10.pull, quiet]
  unfold LCC11.pair
  simp only [a, b, zero_mul]; rfl
/-- with no push of its own the action of gravity's ripples sees no flux: the equations follow from changes that leave it out -/
lemma obeys_quiet (hk : ∀ i j, k0 i j = k0 j i) (hv : ∀ j, ‖v j‖ < 1) (oJ : IsOpen J) (S : Smooth J G)
    (h : ∀ X : Rip k, Bump J X → HasDerivAt (fun t : ℝ => ∫ e, (soft c o f 0 k0 m v (quiet (LCC11.plus G X t)) e - soft c o f 0 k0 m v (quiet G) e)) 0 0) : LCC11.Obeys c o f 0 k0 m v J (quiet G) :=
  (LCC11.soft_obeys hk hv oJ (quiet_smooth S)).1 fun X hX => by
    obtain ⟨C, hC, hCJ, h0⟩ := hX.ends
    have a := LCC11.flat_iff (c := c) (o := o) (f := f) (b := 0) (m := m) hk hv (quiet_smooth S) hX hC hCJ h0
    have a' := LCC11.flat_iff (c := c) (o := o) (f := f) (b := 0) (m := m) hk hv (quiet_smooth S) (quiet_bump hX) hC hCJ (quiet_off h0)
    have y := h X hX
    simp only [quiet_plus] at y
    have z := a'.unique y
    simp only [← pair_quiet] at z
    rwa [z] at a
lemma quiet_obeys (O : LCC11.Obeys c o f 0 k0 m v J G) : LCC11.Obeys c o f 0 k0 m v J (quiet G) where
  even := O.even
  clock e he := by
    have := O.clock e he
    rw [inner_zero_right] at this ⊢; exact this
  drift := O.drift
  shape := O.shape
  charge _ _ := Finset.sum_eq_zero fun i _ => (HasD.const 0).v
  push e _ := by
    have : grad (quiet G).u e = 0 := grad_nil e
    rw [this]; simp [quiet]
  matter := O.matter
/-- the change of gravity's part has a sum -/
lemma soft_int (S : Smooth J G) (hX : Bump J X) (t : ℝ) : Integrable fun e => soft c o f 0 k0 m v (quiet (LCC11.plus G X t)) e - soft c o f 0 k0 m v (quiet G) e := by
  obtain ⟨C, hC, hCJ, h0⟩ := hX.ends
  have S' := quiet_smooth S
  have Sp : Smooth J (quiet (LCC11.plus G X t)) := quiet_smooth (LCC11.plus_smooth S hX.smooth t)
  have same : LCC11.Same C (quiet G) (quiet (LCC11.plus G X t)) := fun e he => by
    obtain ⟨a, b, c, d, f, g, h⟩ := h0 e he
    refine ⟨?_, ?_, ?_, ?_, rfl, rfl, fun j => ?_⟩ <;> simp [quiet, LCC11.plus, a, b, c, d, h]
  have i : IntegrableOn (fun e => soft c o f 0 k0 m v (quiet (LCC11.plus G X t)) e - soft c o f 0 k0 m v (quiet G) e) C :=
    ContinuousOn.integrableOn_compact hC fun e he => ((LCC11.soft_cd Sp (hCJ he)).continuousAt.sub (LCC11.soft_cd S' (hCJ he)).continuousAt).continuousWithinAt
  refine i.integrable_of_forall_notMem_eq_zero fun e he => ?_
  rw [LCC11.soft_off _ _ _ _ _ _ _ hC same he, sub_self]

/-! ### the equations of an allowed ripple -/
section
variable [Fintype ι] {B : (ι → Space) →L[ℝ] ℝ} {H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ}
variable (oJ : IsOpen J) (hz : ∀ i, Fine J (z i)) (hu : ∀ i, Fine J (u i)) (R : Rings c o f B H k0 m v J G z u)
include oJ hz hu R
/-- by changing the Y_i: the pulls' ripples have no source -/
lemma lap_z (i : ι) : ∀ e, e 0 ∈ J → lap (z i) e = 0 := by
  refine lap_none oJ hz (fun q N => ?_) i
  have r := R nil (fun _ _ => 0) q nil_bump Nudge.nil N
  have e : ∀ (t : ℝ) e, softK c o f B H k0 m v (LCC11.plus G nil t) (push z (fun _ _ => 0) t) (push u q t) e - softK c o f B H k0 m v G z u e = 0 + t * (∑ i, ⟪grad (z i) e, grad (q i) e⟫) + t ^ 2 * 0 := fun t e => by
    rw [expand hz hu Nudge.nil N, plus_nil, sub_self]
    have a : P1 f B H G nil z u (fun _ _ => 0) q e = ∑ i, ⟪grad (z i) e, grad (q i) e⟫ := by simp [P1, gr_nil, grad_nil, nil]
    have b : P2 f B H (nil : Rip k) (fun _ _ => 0) q e = 0 := by simp [P2, gr_nil, grad_nil, nil]
    rw [a, b]
  simp only [e] at r
  have := deriv_of (A := fun _ _ => 0) (a := 0) (fun _ => integrable_zero _ _ _) (pair_parts hz N).1 (integrable_zero _ _ _) (by simpa using hasDerivAt_const (0 : ℝ) (0 : ℝ))
  simpa using this.unique r
/-- by changing gravity, clock, helper and matter: LCC11's equations, without a push -/
lemma rest_obeys (hk : ∀ i j, k0 i j = k0 j i) (hv : ∀ j, ‖v j‖ < 1) (S : Smooth J G) (gz : ∀ e, e 0 ∈ J → ∀ i, grad (z i) e = 0) : LCC11.Obeys c o f 0 k0 m v J (quiet G) := by
  refine obeys_quiet hk hv oJ S fun X hX => ?_
  have r := R X (fun _ _ => 0) (fun _ _ => 0) hX Nudge.nil Nudge.nil
  obtain ⟨C, _, hCJ, h0⟩ := hX.ends
  have e : ∀ (t : ℝ) e, softK c o f B H k0 m v (LCC11.plus G X t) (push z (fun _ _ => 0) t) (push u (fun _ _ => 0) t) e - softK c o f B H k0 m v G z u e = soft c o f 0 k0 m v (quiet (LCC11.plus G X t)) e - soft c o f 0 k0 m v (quiet G) e := fun t e => by
    rw [expand hz hu Nudge.nil Nudge.nil]
    have a : P1 f B H G X z u (fun _ _ => 0) (fun _ _ => 0) e = 0 := by
      by_cases he : e 0 ∈ J
      · have : gr z e = 0 := funext fun i => gz e he i
        simp [P1, gr_nil, grad_nil, this]
      · have : X.a e = 0 := (h0 e fun h => he (hCJ h)).1
        simp [P1, gr_nil, grad_nil, this]
    have b : P2 f B H X (fun _ _ => 0) (fun _ _ => 0) e = 0 := by simp [P2, gr_nil, grad_nil]
    rw [a, b, mul_zero, mul_zero, add_zero, add_zero]
  simpa only [e] using r
/-- by changing the chi_i: the pushes' ripples have no source, where the clock's rate and the pulls have none -/
lemma lap_u (gz : ∀ e, e 0 ∈ J → ∀ i, grad (z i) e = 0) (ga : ∀ e, e 0 ∈ J → G.a e = 0) (i : ι) : ∀ e, e 0 ∈ J → lap (u i) e = 0 := by
  refine lap_none oJ hu (fun q N => ?_) i
  have r := R nil q (fun _ _ => 0) nil_bump N Nudge.nil
  have e : ∀ (t : ℝ) e, softK c o f B H k0 m v (LCC11.plus G nil t) (push z q t) (push u (fun _ _ => 0) t) e - softK c o f B H k0 m v G z u e = 0 + t * (∑ i, ⟪grad (u i) e, grad (q i) e⟫) + t ^ 2 * -(H (gr q e) (gr q e) / 2) := fun t e => by
    rw [expand hz hu N Nudge.nil, plus_nil, sub_self]
    have a : P1 f B H G nil z u q (fun _ _ => 0) e = ∑ i, ⟪grad (u i) e, grad (q i) e⟫ := by
      by_cases he : e 0 ∈ J
      · have : gr z e = 0 := funext fun i => gz e he i
        simp [P1, grad_nil, nil, this, ga e he]
      · simp [P1, grad_nil, nil, gr_off N he]
    have b : P2 f B H (nil : Rip k) q (fun _ _ => 0) e = -(H (gr q e) (gr q e) / 2) := by simp [P2, grad_nil, nil]
    rw [a, b]
  simp only [e] at r
  have i2 : Integrable fun e => -(H (gr q e) (gr q e) / 2) := N.int Nudge.nil (P := fun p => -(H p.1 p.1 / 2)) (by fun_prop) (by simp)
  have := deriv_of (A := fun _ _ => 0) (a := 0) (fun _ => integrable_zero _ _ _) (pair_parts hu N).1 i2 (by simpa using hasDerivAt_const (0 : ℝ) (0 : ℝ))
  simpa using this.unique r
end

/-- no source on a closed slice: no slope -/
lemma flat_grad (hL : 0 < L) (oJ : IsOpen J) (hc : J.OrdConnected) (hw : Fine J w) (gw : LCC9.Glued L w) (z : ∀ e, e 0 ∈ J → lap w e = 0) : ∀ e, e 0 ∈ J → grad w e = 0 := fun e he => by
  ext i; exact LCC11.flat_lap hL oJ hc hw gw he (γ := 0) (fun y hy => z y (hy ▸ he)) e rfl i

theorem t4 : T4 := by
  intro k ι _ c o f L B H k0 m v J G z u hD ho hf hof hL hk hv oJ hc S F Z R e he
  have hz := fun i => (Z i).1; have hu := fun i => (Z i).2.1
  have gz : ∀ e, e 0 ∈ J → ∀ i, grad (z i) e = 0 := fun e he i => flat_grad hL oJ hc (hz i) (Z i).2.2.1 (lap_z oJ hz hu R i) e he
  have O := rest_obeys oJ hz hu R hk hv S gz
  have a := LCC11.s4 k c o f L 0 k0 m v J (quiet G) hD ho hf hof hL hv oJ hc (quiet_smooth S) (quiet_fits F) O
  have b := LCC11.s5 k c o f L 0 k0 m v J (quiet G) hD ho hf hof hL hv oJ hc (quiet_smooth S) (quiet_fits F) O
  have gu : ∀ e, e 0 ∈ J → ∀ i, grad (u i) e = 0 := fun e he i => flat_grad hL oJ hc (hu i) (Z i).2.2.2 (lap_u oJ hz hu R gz (fun e he => (a e he).1.1) i) e he
  exact ⟨⟨(a e he).1.1, (a e he).1.2.1, fun i => ⟨gz e he i, gu e he i⟩⟩, b.1 e he, (a e he).2.1, (a e he).2.2⟩

/-- an allowed ripple, made of one of LCC11's without a push, and potentials without a source -/
lemma rings_of [Fintype ι] {B : (ι → Space) →L[ℝ] ℝ} {H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ} (hk : ∀ i j, k0 i j = k0 j i) (hv : ∀ j, ‖v j‖ < 1) (oJ : IsOpen J) (S : Smooth J G) (O : LCC11.Obeys c o 0 0 k0 m v J G)
    (hz : ∀ i, Fine J (z i)) (hu : ∀ i, Fine J (u i)) (lz : ∀ i e, e 0 ∈ J → lap (z i) e = 0) (lu : ∀ i e, e 0 ∈ J → lap (u i) e = 0) (hH : ∀ e p, H (gr z e) p + H p (gr z e) = 0) : Rings c o 0 B H k0 m v J G z u := by
  intro X zX uX hX N N'
  have n0 : ∀ {w : ι → Event → ℝ} {q : ι → Event → ℝ}, (∀ i e, e 0 ∈ J → lap (w i) e = 0) → Nudge J q → ∑ i, ∫ e, lap (w i) e * q i e = 0 := fun {w q} hw M => by
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [← integral_zero Event ℝ (μ := volume)]
    refine integral_congr_ae (ae_of_all _ fun e => ?_)
    by_cases he : e 0 ∈ J
    · simp [hw i e he]
    · have : q i e = 0 := image_eq_zero_of_notMem_tsupport fun h => he ((M.bump i).2.2 e h)
      simp [this]
  have e : ∀ (t : ℝ) e, softK c o 0 B H k0 m v (LCC11.plus G X t) (push z zX t) (push u uX t) e - softK c o 0 B H k0 m v G z u e
      = (soft c o 0 0 k0 m v (quiet (LCC11.plus G X t)) e - soft c o 0 0 k0 m v (quiet G) e) + t * ((∑ i, ⟪grad (z i) e, grad (uX i) e⟫) + ∑ i, ⟪grad (u i) e, grad (zX i) e⟫) + t ^ 2 * ((∑ i, ⟪gr zX e i, gr uX e i⟫) - H (gr zX e) (gr zX e) / 2) := fun t e => by
    rw [expand hz hu N N']
    have a : P1 0 B H G X z u zX uX e = (∑ i, ⟪grad (z i) e, grad (uX i) e⟫) + ∑ i, ⟪grad (u i) e, grad (zX i) e⟫ := by simp [P1, hH]
    have b : P2 0 B H X zX uX e = (∑ i, ⟪gr zX e i, gr uX e i⟫) - H (gr zX e) (gr zX e) / 2 := by simp [P2, gr]
    rw [a, b]
  simp only [e]
  have g := (LCC11.soft_obeys hk hv oJ (quiet_smooth S)).2 (quiet_obeys O) (quiet X) (quiet_bump hX)
  simp only [← quiet_plus] at g
  have a := pair_parts hz N'
  have b := pair_parts hu N
  have i2 : Integrable fun e => (∑ i, ⟪gr zX e i, gr uX e i⟫) - H (gr zX e) (gr zX e) / 2 := N.int N' (P := fun p => (∑ i, ⟪p.1 i, p.2 i⟫) - H p.1 p.1 / 2) (by fun_prop) (by simp)
  have r := deriv_of (fun t => soft_int S hX t) (a.1.add b.1) i2 g
  refine r.congr_deriv ?_
  have : ∫ e, ((fun e => ∑ i, ⟪grad (z i) e, grad (uX i) e⟫) + fun e => ∑ i, ⟪grad (u i) e, grad (zX i) e⟫) e = 0 := by
    rw [show ((fun e => ∑ i, ⟪grad (z i) e, grad (uX i) e⟫) + fun e => ∑ i, ⟪grad (u i) e, grad (zX i) e⟫) = fun e => (∑ i, ⟪grad (z i) e, grad (uX i) e⟫) + ∑ i, ⟪grad (u i) e, grad (zX i) e⟫ from rfl]
    rw [integral_add a.1 b.1, a.2, b.2, n0 lz N', n0 lu N]; simp
  rw [this, add_zero]

theorem t4w : T4w := by
  refine ⟨LCC11.s6.1, ?_, ?_⟩
  · intro k ι _ c o f L B H k0 m v J G z u q d A hD ho hf hof hL hk hv oJ hc S F Z R hq h
    have hz := fun i => (Z i).1; have hu := fun i => (Z i).2.1
    have gz : ∀ e, e 0 ∈ J → ∀ i, grad (z i) e = 0 := fun e he i => flat_grad hL oJ hc (hz i) (Z i).2.2.1 (lap_z oJ hz hu R i) e he
    exact LCC11.s6.2.1 k c o f L 0 k0 m v J (quiet G) q d A hD ho hf hof hL hv oJ hc (quiet_smooth S) (quiet_fits F) (rest_obeys oJ hz hu R hk hv S gz) hq h
  · intro k ι _ c o L B H k0 m v n q d P Q ho hk hv hs
    obtain ⟨G, S, O, st, fit, _⟩ := LCC11.s6.2.2 k c o L 0 k0 m v n q d P Q ho hs
    have l0 : ∀ (i : ι) (e : Event), e 0 ∈ (univ : Set ℝ) → lap ((fun (_ : ι) (_ : Event) => (0 : ℝ)) i) e = 0 := fun i e _ => Finset.sum_eq_zero fun j _ => by
      have : D j.succ (fun _ : Event => (0 : ℝ)) = fun _ => 0 := funext fun y => (HasD.const 0).v
      rw [this]; exact (HasD.const 0).v
    exact ⟨G, S, rings_of hk hv isOpen_univ S O (fun _ _ _ => contDiffAt_const) (fun _ _ _ => contDiffAt_const) l0 l0 fun e p => by rw [gr_nil]; simp, st, fit⟩

theorem f8 : ¬F8 := fun h => by
  let c : Par := ⟨1, 1, 1 / 2, 1 / 10, one_pos, one_pos, by norm_num, by norm_num⟩
  have d1 : ∀ i : Fin 3, D i.succ (fun e : Event => e 1) = fun _ => if i = 0 then 1 else 0 := fun i => funext fun e => by
    have : HasFDerivAt (fun e : Event => e 1) (ContinuousLinearMap.proj 1 : Event →L[ℝ] ℝ) e := hasFDerivAt_apply 1 e
    unfold D; rw [this.fderiv]
    fin_cases i <;> simp
  have l1 : ∀ (i : Unit) (e : Event), e 0 ∈ (univ : Set ℝ) → lap ((fun (_ : Unit) (e : Event) => e 1) i) e = 0 := fun i e _ => Finset.sum_eq_zero fun j _ => by rw [d1]; exact (HasD.const _).v
  have l0 : ∀ (i : Unit) (e : Event), e 0 ∈ (univ : Set ℝ) → lap ((fun (_ : Unit) (_ : Event) => (0 : ℝ)) i) e = 0 := fun i e _ => Finset.sum_eq_zero fun j _ => by
    have : D j.succ (fun _ : Event => (0 : ℝ)) = fun _ => 0 := funext fun y => (HasD.const 0).v
    rw [this]; exact (HasD.const 0).v
  obtain ⟨G, S, O, _, fit, _⟩ := LCC11.s6.2.2 0 c 1 1 0 0 (fun _ => 0) (fun _ => 0) 0 (fun j => j.elim0) (fun j => j.elim0) (fun j => j.elim0) (fun j => j.elim0) one_pos fun j => j.elim0
  have R := rings_of (c := c) (o := 1) (B := 0) (H := 0) (z := fun _ e => e 1) (u := fun _ _ => 0) (fun _ _ => rfl) (fun j => j.elim0) isOpen_univ S O (fun _ _ _ => by fun_prop) (fun _ _ _ => contDiffAt_const) l1 l0 fun e p => by simp
  have g := h c 1 G (fun _ e => e 1) (fun _ _ => 0) (by norm_num) one_pos S (fit fun j => j.elim0) (fun _ => ⟨fun _ _ => by fun_prop, fun _ _ => contDiffAt_const⟩) R 0
  have := congrArg (fun p : Space => p 0) g
  simp [grad, d1] at this

theorem f9 : ¬F9 := LCC11.f1
end LCC30
