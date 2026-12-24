import LCC2_Metric
/-! U1 and U2: Hilbert's action from the definition of curvature, and the divergence of the clock's direction. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC2
open LCC1

/-! ### the products of Christoffel's symbols -/
section sums
variable (I : Tab) (G : Fin 4 → Fin 4 → Fin 4 → ℝ)

/-- two loops -/
def sA : ℝ := ∑ a, ∑ b, ∑ c, ∑ d, I a b * (G c a d * G d b c)
/-- one trace -/
def sB : ℝ := ∑ a, ∑ b, ∑ c, ∑ d, I a b * (G c a b * G d c d)
/-- two traces -/
def sC : ℝ := ∑ c, ∑ b, (∑ d, G d d c) * I c b * ∑ d, G d d b

variable {I G}

lemma r1 (hG : ∀ c a b, G c a b = G c b a) : ∑ a, ∑ b, ∑ c, ∑ d, I a b * (G c c d * G d a b) = sB I G := by
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun d _ => by rw [hG d d c]; ring

lemma r2 : ∑ a, ∑ b, ∑ c, ∑ d, I a b * (G c b d * G d a c) = sA I G := by
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun d _ => by ring

lemma r3 (hG : ∀ c a b, G c a b = G c b a) : ∑ c, (∑ d, G d d c) * (∑ a, ∑ b, I a b * G c a b) = sB I G := by
  have : ∀ c, (∑ d, G d d c) * (∑ a, ∑ b, I a b * G c a b) = ∑ a, ∑ b, ∑ d, I a b * (G c a b * G d c d) := fun c => by
    rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.sum_mul]; exact Finset.sum_congr rfl fun d _ => by rw [hG d d c]; ring
  simp only [this]
  rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.sum_comm]

lemma r4 (hG : ∀ c a b, G c a b = G c b a) : ∑ c, ∑ a, ∑ b, (∑ f, (I b f * G a c f + I a f * G b c f)) * G c a b = 2 * sA I G := by
  have e1 : ∑ c, ∑ a, ∑ b, ∑ f, I b f * G a c f * G c a b = sA I G := by
    -- a, b, c, d of sA are b, f, c, a here
    have : ∀ c, ∑ a, ∑ b, ∑ f, I b f * G a c f * G c a b = ∑ b, ∑ f, ∑ a, I b f * (G c b a * G a f c) := fun c => by
      rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun b _ => ?_
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun f _ => Finset.sum_congr rfl fun a _ => by rw [hG c a b, hG a c f]; ring
    simp only [this]
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_comm]
  have e2 : ∑ c, ∑ a, ∑ b, ∑ f, I a f * G b c f * G c a b = sA I G := by
    have : ∀ c, ∑ a, ∑ b, ∑ f, I a f * G b c f * G c a b = ∑ a, ∑ f, ∑ b, I a f * (G c a b * G b f c) := fun c => by
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun f _ => Finset.sum_congr rfl fun b _ => by rw [hG b c f]; ring
    simp only [this]
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_comm]
  rw [two_mul]; nth_rw 1 [← e1]; rw [← e2]
  simp only [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
  rw [Finset.sum_mul]; exact Finset.sum_congr rfl fun f _ => by ring

lemma r5 (hG : ∀ c a b, G c a b = G c b a) (hI : ∀ a b, I a b = I b a) :
    ∑ c, ∑ b, (∑ f, (I b f * G c c f + I c f * G b c f)) * (∑ d, G d d b) = sC I G + sB I G := by
  have e1 : ∑ c, ∑ b, (∑ f, I b f * G c c f) * (∑ d, G d d b) = sC I G := by
    rw [Finset.sum_comm, sC]
    have : ∀ b, ∑ c, (∑ f, I b f * G c c f) * (∑ d, G d d b) = ∑ f, (∑ d, G d d f) * I f b * (∑ d, G d d b) := fun b => by
      rw [← Finset.sum_mul, Finset.sum_comm, Finset.sum_mul]
      exact Finset.sum_congr rfl fun f _ => by rw [← Finset.mul_sum, hI b f]; ring
    simp only [this]
    exact Finset.sum_comm
  have e2 : ∑ c, ∑ b, (∑ f, I c f * G b c f) * (∑ d, G d d b) = sB I G := by
    rw [← r3 hG, Finset.sum_comm]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [← Finset.sum_mul, mul_comm]
  rw [← e1, ← e2, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun b _ => by rw [Finset.sum_add_distrib]; ring

/-- the slopes of Christoffel's symbols in the two forms -/
lemma r6 {dG : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ} (hG : ∀ e c a b, dG e c a b = dG e c b a) (hI : ∀ a b, I a b = I b a) :
    ∑ c, ∑ a, ∑ b, I c b * dG c a a b = ∑ a, ∑ b, ∑ c, I a b * dG b c a c := by
  have : ∀ c, ∑ a, ∑ b, I c b * dG c a a b = ∑ b, ∑ a, I b c * dG c a b a := fun c => by
    rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun a _ => by rw [hG c a a b, hI c b]
  simp only [this]
  exact Finset.sum_comm
end sums

variable {g : Event → Tab} {x : Event}

lemma cd_chr {n : WithTop ℕ∞} (h : ∀ a b, ContDiffAt ℝ (n + 1) (fun z => g z a b) x) (d : (g x).det ≠ 0) (c a b : Fin 4) :
    ContDiffAt ℝ n (Chr g c a b) x := by
  have hs : ∀ c a b, ContDiffAt ℝ n (fun z => slopes g z c a b) x := fun c a b =>
    ((h a b).fderiv_right le_rfl).clm_apply contDiffAt_const
  have hi : ∀ a b, ContDiffAt ℝ n (fun z => (g z)⁻¹ a b) x := cd_inv (fun a b => (h a b).of_le le_self_add) d
  unfold Chr Gam
  exact contDiffAt_const.mul (ContDiffAt.sum fun e _ => (hi c e).mul (((hs a e b).add (hs b e a)).sub (hs e a b)))

theorem u1 : U1 := by
  intro g x hs h hd
  have d := hd.ne
  have h1 : ∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) x := fun a b => (h a b).of_le (by norm_num)
  have hg : ∀ a b, DifferentiableAt ℝ (fun z => g z a b) x := fun a b => (h1 a b).differentiableAt (by simp)
  have ks : ∀ z c a b, slopes g z c a b = slopes g z c b a := fun z c a b => by
    unfold slopes D; congr 3; funext w; exact (hs w).apply b a
  have hI : ∀ a b, (g x)⁻¹ a b = (g x)⁻¹ b a := inv_symm (hs x)
  have hC : ∀ c a b, DifferentiableAt ℝ (Chr g c a b) x := fun c a b =>
    (cd_chr (n := 1) (fun a b => by simpa [one_add_one_eq_two] using h a b) d c a b).differentiableAt (by simp)
  have hi : ∀ a b, DifferentiableAt ℝ (fun z => (g z)⁻¹ a b) x := fun a b => (cd_inv h1 d a b).differentiableAt (by simp)
  let G : Fin 4 → Fin 4 → Fin 4 → ℝ := fun c a b => Chr g c a b x
  let dG : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ := fun e c a b => D e (Chr g c a b) x
  have sG : ∀ c a b, G c a b = G c b a := fun c a b => gam_symm (ks x) c a b
  have sdG : ∀ e c a b, dG e c a b = dG e c b a := fun e c a b => by
    have : Chr g c a b = Chr g c b a := funext fun z => gam_symm (ks z) c a b
    change D e _ x = D e _ x; rw [this]
  have dI : ∀ c a b, D c (fun z => (g z)⁻¹ a b) x = -∑ f, ((g x)⁻¹ b f * G a c f + (g x)⁻¹ a f * G b c f) := fun c a b => by
    exact (d_inv h1 d _ a b).trans (gam_dinv (hs x) (ks x) c a b)
  have dv : ∀ c, D c (fun z => vol (g z)) x = vol (g x) * ∑ b, G b b c := fun c => by
    have := (d_vol hg hd (Pi.single c 1)).2
    unfold D; rw [this]; congr 1; exact (gam_trace (hs x) (ks x) c).symm
  have fl : ∀ c, D c (flow g c) x = vol (g x) * ((∑ b, G b b c) * ((∑ a, ∑ b, (g x)⁻¹ a b * G c a b) - ∑ b, (g x)⁻¹ c b * ∑ a, G a a b)
      + ((∑ a, ∑ b, (D c (fun z => (g z)⁻¹ a b) x * G c a b + (g x)⁻¹ a b * dG c c a b))
        - ∑ a, ∑ b, (D c (fun z => (g z)⁻¹ c b) x * G a a b + (g x)⁻¹ c b * dG c a a b))) := fun c => by
    have s : HasFDerivAt (flow g c) _ x := (d_vol hg hd 0).1.mul (HasFDerivAt.fun_sum (u := Finset.univ) fun a _ => HasFDerivAt.fun_sum (u := Finset.univ) fun b _ =>
      ((hi a b).hasFDerivAt.mul (hC c a b).hasFDerivAt).sub ((hi c b).hasFDerivAt.mul (hC a a b).hasFDerivAt))
    have e0 : ∑ b, (g x)⁻¹ c b * ∑ a, G a a b = ∑ a, ∑ b, (g x)⁻¹ c b * G a a b := by
      rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun b _ => by rw [Finset.mul_sum]
    have dv' := dv c
    unfold D at dv' ⊢
    rw [s.fderiv, e0, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    simp only [add_apply, smul_apply, _root_.sum_apply, sub_apply, smul_eq_mul, dv', ← Finset.sum_sub_distrib]
    have e1 : ∀ a b, (g x)⁻¹ a b * fderiv ℝ (Chr g c a b) x (Pi.single c 1) + Chr g c a b x * fderiv ℝ (fun z => (g z)⁻¹ a b) x (Pi.single c 1)
        - ((g x)⁻¹ c b * fderiv ℝ (Chr g a a b) x (Pi.single c 1) + Chr g a a b x * fderiv ℝ (fun z => (g z)⁻¹ c b) x (Pi.single c 1))
        = fderiv ℝ (fun z => (g z)⁻¹ a b) x (Pi.single c 1) * G c a b + (g x)⁻¹ a b * dG c c a b
          - (fderiv ℝ (fun z => (g z)⁻¹ c b) x (Pi.single c 1) * G a a b + (g x)⁻¹ c b * dG c a a b) := fun a b => by
      simp only [G, dG, D]; ring
    simp only [e1, G]; ring
  -- the curvature
  have L : Scal g x = (∑ a, ∑ b, ∑ c, (g x)⁻¹ a b * dG c c a b) - (∑ a, ∑ b, ∑ c, (g x)⁻¹ a b * dG b c a c) + sB (g x)⁻¹ G - sA (g x)⁻¹ G := by
    rw [← r1 sG, ← r2]
    simp only [Scal, Ric, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [mul_add, Finset.mul_sum, mul_sub, add_sub_assoc, ← Finset.sum_sub_distrib]
    congr 1
    exact Finset.sum_congr rfl fun d _ => by simp only [G]; ring
  have R : Lag (g x) (slopes g x) = vol (g x) * (sA (g x)⁻¹ G - sB (g x)⁻¹ G) := by
    unfold Lag; congr 1; rw [sA, sB]; simp only [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun d _ => by
      rw [mul_sub]; rfl
  have p1 := r3 (I := (g x)⁻¹) sG
  have p2 : ∑ c, (∑ b, G b b c) * ∑ b, (g x)⁻¹ c b * ∑ a, G a a b = sC (g x)⁻¹ G := by
    rw [sC]; refine Finset.sum_congr rfl fun c _ => ?_
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun b _ => by ring
  have p3 : ∑ c, ∑ a, ∑ b, D c (fun z => (g z)⁻¹ a b) x * G c a b = -(2 * sA (g x)⁻¹ G) := by
    rw [← r4 sG]; simp only [dI, neg_mul, Finset.sum_neg_distrib]
  have p4 : ∑ c, ∑ a, ∑ b, D c (fun z => (g z)⁻¹ c b) x * G a a b = -(sC (g x)⁻¹ G + sB (g x)⁻¹ G) := by
    rw [← r5 sG hI]; simp only [dI, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [← Finset.mul_sum, Finset.sum_neg_distrib]; ring
  have p5 := r6 (I := (g x)⁻¹) sdG hI
  have p6 : ∑ c, ∑ a, ∑ b, (g x)⁻¹ a b * dG c c a b = ∑ a, ∑ b, ∑ c, (g x)⁻¹ a b * dG c c a b := by
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_comm]
  rw [L, R]
  simp only [fl]
  rw [← Finset.mul_sum, ← mul_add]; congr 1
  simp only [mul_sub, Finset.sum_add_distrib, Finset.sum_sub_distrib]
  rw [p1, p2, p3, p4, p5, p6]; ring

/-- the place of an event, as a linear map -/
noncomputable def placeL : Event →L[ℝ] Space :=
  (EuclideanSpace.equiv (Fin 3) ℝ).symm.toContinuousLinearMap.comp (ContinuousLinearMap.pi fun i : Fin 3 => ContinuousLinearMap.proj i.succ)

lemma placeL_eq (e : Event) : placeL e = place e := rfl

theorem u2 : U2 := by
  constructor
  · intro g x hs h1 hd hn
    have d := hd.ne
    have hg : ∀ a b, DifferentiableAt ℝ (fun z => g z a b) x := fun a b => (h1 a b).differentiableAt (by simp)
    have ks : ∀ c a b, slopes g x c a b = slopes g x c b a := fun c a b => by
      unfold slopes D; congr 3; funext w; exact (hs w).apply b a
    have hi : ∀ a b, DifferentiableAt ℝ (fun z => (g z)⁻¹ a b) x := fun a b => (cd_inv h1 d a b).differentiableAt (by simp)
    have dI : ∀ c a b, fderiv ℝ (fun z => (g z)⁻¹ a b) x (Pi.single c 1) = dinv (g x) (slopes g x) c a b := fun c a b => d_inv h1 d _ a b
    have p : 0 < -(g x)⁻¹ 0 0 := by linarith
    have q := Real.sqrt_pos.2 p
    have s := Real.mul_self_sqrt p.le
    have hf : HasDerivAt (fun u : ℝ => 1 / √(-u)) ((1 / √(-(g x)⁻¹ 0 0)) ^ 3 / 2) ((g x)⁻¹ 0 0) := by
      have := ((hasDerivAt_neg ((g x)⁻¹ 0 0)).sqrt p.ne').inv q.ne'
      simp only [one_div]
      refine this.congr_deriv ?_
      field_simp
    have hl := HasDerivAt.comp_hasFDerivAt (f := fun z => (g z)⁻¹ 0 0) x hf (hi 0 0).hasFDerivAt
    change HasFDerivAt (fun z => lapse (g z)) _ x at hl
    have dl : ∀ c, HasFDerivAt (fun z => lapse (g z)) (fderiv ℝ (fun z => lapse (g z)) x) x ∧
        fderiv ℝ (fun z => lapse (g z)) x (Pi.single c 1) = lapse (g x) ^ 3 / 2 * dinv (g x) (slopes g x) c 0 0 := fun c => by
      refine ⟨hl.differentiableAt.hasFDerivAt, ?_⟩
      rw [hl.fderiv, smul_apply, smul_eq_mul, dI]; rfl
    have v := fun c => (d_vol hg hd (Pi.single c 1))
    have key : ∀ a, D a (fun z => vol (g z) * clock (g z) a) x = vol (g x) * ((∑ b, Chr g b b a x) * clock (g x) a
        + (-(lapse (g x) ^ 3 / 2 * dinv (g x) (slopes g x) a 0 0) * (g x)⁻¹ a 0 - lapse (g x) * dinv (g x) (slopes g x) a a 0)) := fun a => by
      have := (v a).1.fun_mul (((dl a).1.fun_mul (hi a 0).hasFDerivAt).fun_neg)
      have e := this.fderiv
      unfold D clock
      rw [e]
      simp only [add_apply, smul_apply, neg_apply, smul_eq_mul, (dl a).2, dI, (v a).2]
      have t : ∑ b, Chr g b b a x = 1 / 2 * ∑ i, ∑ b, (g x)⁻¹ i b * fderiv ℝ (fun z => g z b i) x (Pi.single a 1) := gam_trace (hs x) ks a
      rw [t]; ring
    simp only [key, ← Finset.mul_sum]
    congr 1
    rw [Theta, Finset.sum_add_distrib, add_comm]
    congr 1
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.sum_mul]; rfl
  · intro g e h
    funext c a b
    have l : HasFDerivAt (fun z => g (place z) a b) ((fderiv ℝ (fun z => g z a b) (place e)).comp placeL) e :=
      (h a b).hasFDerivAt.comp e (placeL.hasFDerivAt)
    change fderiv ℝ (fun z => g (place z) a b) e (Pi.single c 1) = _
    rw [l.fderiv, ContinuousLinearMap.comp_apply, placeL_eq]
    refine Fin.cases ?_ (fun i => ?_) c
    · have : place (Pi.single 0 1) = 0 := by ext j; simp [place]
      rw [this, map_zero]; rfl
    · have : place (Pi.single i.succ 1) = EuclideanSpace.single i 1 := by
        ext j; simp [place, Pi.single_apply]
      rw [this]; rfl

end LCC2
