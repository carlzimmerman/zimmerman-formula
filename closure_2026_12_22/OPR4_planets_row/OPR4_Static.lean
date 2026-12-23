import OPR4_Defs

/-!
# OPR4_Static: curvature of a static metric, the held clock, exact static equations (T2)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace OPR4
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

/-! ## rules for the coordinate derivative -/

section rules
variable {f g : X → ℝ} {x : X}

lemma pdr_add (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (i : Fin 4) :
    pd i (fun y => f y + g y) x = pd i f x + pd i g x :=
  pd_of_hasDerivAt ((line_hasDerivAt hf i).add (line_hasDerivAt hg i))

lemma pdr_sub (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (i : Fin 4) :
    pd i (fun y => f y - g y) x = pd i f x - pd i g x :=
  pd_of_hasDerivAt ((line_hasDerivAt hf i).sub (line_hasDerivAt hg i))

lemma pdr_mul (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) (i : Fin 4) :
    pd i (fun y => f y * g y) x = pd i f x * g x + f x * pd i g x := by
  have h := (line_hasDerivAt hf i).mul (line_hasDerivAt hg i)
  simp only [Function.update_eq_self] at h
  exact pd_of_hasDerivAt h

lemma pdr_exp (hf : DifferentiableAt ℝ f x) (i : Fin 4) :
    pd i (fun y => Real.exp (f y)) x = Real.exp (f x) * pd i f x := by
  have h := (line_hasDerivAt hf i).exp
  simp only [Function.update_eq_self] at h
  exact pd_of_hasDerivAt h

lemma pdr_sum {ι : Type*} (s : Finset ι) {F : ι → X → ℝ} (h : ∀ j, DifferentiableAt ℝ (F j) x) (i : Fin 4) :
    pd i (fun y => ∑ j ∈ s, F j y) x = ∑ j ∈ s, pd i (F j) x :=
  pd_of_hasDerivAt (HasDerivAt.fun_sum fun j _ => line_hasDerivAt (h j) i)

end rules

variable {U : Set X} {n z : X → ℝ}

lemma st_dn (hs : StaticOK U n z) {x : X} (hx : x ∈ U) : DifferentiableAt ℝ n x := diff_of_contDiffOn hs.hU hs.hn hx
lemma st_dz (hs : StaticOK U n z) {x : X} (hx : x ∈ U) : DifferentiableAt ℝ z x := diff_of_contDiffOn hs.hU hs.hz hx
lemma dpd {f : X → ℝ} (hU : IsOpen U) (hf : ContDiffOn ℝ ∞ f U) {x : X} (hx : x ∈ U) (i : Fin 4) :
    DifferentiableAt ℝ (fun y => pd i f y) x := diff_of_contDiffOn hU (pd_contDiffOn hU hf i) hx

/-! ## the metric -/

lemma e2 (t : ℝ) : Real.exp (-2 * t) = (Real.exp (2 * t))⁻¹ := by rw [← Real.exp_neg]; congr 1; ring

lemma det_st (n z : X → ℝ) (x : X) : det4 (mat (stG n z) x) = -(Real.exp (-2 * n x) * Real.exp (-2 * z x) ^ 3) := by
  simp [det4, mat, stG]; ring

lemma low_st (n z : X → ℝ) (a b : Fin 4) (x : X) :
    low (stG n z) a b x = if a = b then (if a = 0 then -Real.exp (2 * n x) else Real.exp (2 * z x)) else 0 := by
  unfold low gl
  rw [det_st, e2, e2]
  have h1 := (Real.exp_pos (2 * n x)).ne'
  have h2 := (Real.exp_pos (2 * z x)).ne'
  fin_cases a <;> fin_cases b <;> simp [cof, mat, stG, Real.exp_neg] <;> field_simp

lemma sq_st (n z : X → ℝ) (x : X) : HIL1.sq (stG n z) x = Real.exp (n x + 3 * z x) := by
  unfold HIL1.sq Sg
  rw [det_st, neg_neg]
  have : Real.exp (-2 * n x) * Real.exp (-2 * z x) ^ 3 = Real.exp (-(n x + 3 * z x)) ^ 2 := by
    rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_add]; congr 1; push_cast; ring
  rw [this, Real.sqrt_sq (Real.exp_pos _).le, ← Real.exp_neg, neg_neg]

lemma st_background (hs : StaticOK U n z) : Background U (stG n z) where
  hU := hs.hU
  smooth a b := by
    unfold stG
    split_ifs
    · exact ((contDiffOn_const.mul hs.hn).exp).neg
    · exact (contDiffOn_const.mul hs.hz).exp
    · exact contDiffOn_const
  symm a b x _ := by
    unfold stG
    by_cases h : a = b
    · subst h; rfl
    · simp [h, Ne.symm h]
  det x _ := by rw [det_st]; have := Real.exp_pos (-2 * n x); have := Real.exp_pos (-2 * z x); simp; positivity

/-! ## Christoffel symbols -/

def cA (l m k j : Fin 4) : ℝ := if l = 0 then (if m = 0 then (if j = k then 1 else 0) else if k = 0 then (if j = m then 1 else 0) else 0) else 0
def cB (l m k j : Fin 4) : ℝ :=
  if l = 0 ∨ m = 0 ∨ k = 0 then 0 else
    (if l = m ∧ j = k then 1 else 0) + (if l = k ∧ j = m then 1 else 0) - (if m = k ∧ j = l then 1 else 0)
def cC (l m k : Fin 4) : ℝ := if l ≠ 0 ∧ m = 0 ∧ k = 0 then 1 else 0

/-- the closed form from first derivatives p = dn, q = dz and E = e^(2n-2z). -/
def Ch (p q : Fin 4 → ℝ) (E : ℝ) (l m k : Fin 4) : ℝ := (∑ j, (cA l m k j * p j + cB l m k j * q j)) + cC l m k * (E * p l)

lemma pd_low_st (hs : StaticOK U n z) {x : X} (hx : x ∈ U) (i a b : Fin 4) :
    pd i (low (stG n z) a b) x = if a = b then (if a = 0 then -(2 * pd i n x * Real.exp (2 * n x))
      else 2 * pd i z x * Real.exp (2 * z x)) else 0 := by
  have e : low (stG n z) a b = fun y => if a = b then (if a = 0 then -Real.exp (2 * n y) else Real.exp (2 * z y)) else 0 :=
    funext fun y => low_st n z a b y
  rw [e]
  have hn := st_dn hs hx
  have hz := st_dz hs hx
  split_ifs
  · have h1 := pdr_exp (f := fun y => 2 * n y) (hn.const_mul 2) i
    have h2 := pd_const_mul (-1) (fun y => Real.exp (2 * n y)) i x
    simp only [neg_one_mul] at h2
    rw [h2, h1, pd_const_mul]; ring
  · rw [pdr_exp (f := fun y => 2 * z y) (hz.const_mul 2) i, pd_const_mul]; ring
  · exact pd_const 0 i x

lemma GamG_st (hs : StaticOK U n z) {x : X} (hx : x ∈ U) (l m k : Fin 4) :
    GamG (stG n z) l m k x = Ch (fun j => pd j n x) (fun j => pd j z x) (Real.exp (2 * n x - 2 * z x)) l m k := by
  unfold GamG
  simp only [pd_low_st hs hx]
  have h0 := hs.tn x hx
  have h1 := hs.tz x hx
  have hN := (Real.exp_pos (2 * n x)).ne'
  have hZ := (Real.exp_pos (2 * z x)).ne'
  unfold stG Ch cA cB cC
  rw [Real.exp_sub]
  simp only [e2]
  fin_cases l <;> fin_cases m <;> fin_cases k <;> simp [Fin.sum_univ_four, h0, h1] <;> (try field_simp)

lemma pd_GamG_st (hs : StaticOK U n z) {x : X} (hx : x ∈ U) (σ l m k : Fin 4) :
    pd σ (GamG (stG n z) l m k) x =
      (∑ j, (cA l m k j * pd σ (fun y => pd j n y) x + cB l m k j * pd σ (fun y => pd j z y) x)) +
        cC l m k * (Real.exp (2 * n x - 2 * z x) * (2 * pd σ n x - 2 * pd σ z x) * pd l n x +
          Real.exp (2 * n x - 2 * z x) * pd σ (fun y => pd l n y) x) := by
  have hn := st_dn hs hx
  have hz := st_dz hs hx
  have h2 : ∀ j, DifferentiableAt ℝ (fun y => pd j n y) x := dpd hs.hU hs.hn hx
  have h3 : ∀ j, DifferentiableAt ℝ (fun y => pd j z y) x := dpd hs.hU hs.hz hx
  have hd : DifferentiableAt ℝ (fun y => 2 * n y - 2 * z y) x := (hn.const_mul 2).sub (hz.const_mul 2)
  rw [pd_congr hs.hU (fun y hy => GamG_st hs hy l m k) hx σ]
  unfold Ch
  have hj : ∀ j, DifferentiableAt ℝ (fun y => cA l m k j * pd j n y + cB l m k j * pd j z y) x := fun j =>
    ((h2 j).const_mul _).add ((h3 j).const_mul _)
  rw [pdr_add (f := fun y => ∑ j, (cA l m k j * pd j n y + cB l m k j * pd j z y))
      (g := fun y => cC l m k * (Real.exp (2 * n y - 2 * z y) * pd l n y))
      (DifferentiableAt.fun_sum fun j _ => hj j) ((hd.exp.mul (h2 l)).const_mul _),
    pdr_sum _ hj, pd_const_mul, pdr_mul hd.exp (h2 l), pdr_exp hd, pdr_sub (hn.const_mul 2) (hz.const_mul 2),
    pd_const_mul, pd_const_mul]
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [pdr_add ((h2 j).const_mul _) ((h3 j).const_mul _), pd_const_mul, pd_const_mul]

/-! ## Ricci: the algebra -/

/-- the Ricci tensor from p = dn, q = dz, P = ddn, Q = ddz. -/
def RiA (p q : Fin 4 → ℝ) (P Q : Fin 4 → Fin 4 → ℝ) (E : ℝ) (b c : Fin 4) : ℝ :=
  let dC : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ := fun σ l m k => (∑ j, (cA l m k j * P σ j + cB l m k j * Q σ j)) +
    cC l m k * (E * (2 * p σ - 2 * q σ) * p l + E * P σ l)
  (∑ a, (dC a a b c - dC c a b a)) + ∑ a, ∑ e, (Ch p q E a a e * Ch p q E e b c - Ch p q E a c e * Ch p q E e b a)

lemma RicG_st (hs : StaticOK U n z) {x : X} (hx : x ∈ U) (b c : Fin 4) :
    RicG (stG n z) b c x = RiA (fun j => pd j n x) (fun j => pd j z x) (fun i j => pd i (fun y => pd j n y) x)
      (fun i j => pd i (fun y => pd j z y) x) (Real.exp (2 * n x - 2 * z x)) b c := by
  unfold RicG RiA
  simp only [pd_GamG_st hs hx, GamG_st hs hx]

section alg
variable {p q : Fin 4 → ℝ} {P Q : Fin 4 → Fin 4 → ℝ} {E : ℝ}

lemma RiA_val (hp : p 0 = 0) (hq : q 0 = 0) (hP : ∀ i, P 0 i = 0 ∧ P i 0 = 0) (hQ : ∀ i, Q 0 i = 0 ∧ Q i 0 = 0)
    (sP : ∀ i j, P i j = P j i) (sQ : ∀ i j, Q i j = Q j i) (b c : Fin 4) :
    RiA p q P Q E b c =
      if b = 0 then (if c = 0 then E * ((P 1 1 + P 2 2 + P 3 3) + (p 1 * (p 1 + q 1) + p 2 * (p 2 + q 2) + p 3 * (p 3 + q 3)))
        else 0) else if c = 0 then 0 else
      -(P b c + Q b c) - p b * p c + q b * q c + p b * q c + q b * p c -
        (if b = c then (Q 1 1 + Q 2 2 + Q 3 3) + (q 1 * q 1 + q 2 * q 2 + q 3 * q 3) + (p 1 * q 1 + p 2 * q 2 + p 3 * q 3)
          else 0) := by
  have a1 := sP 2 1
  have a2 := sP 3 1
  have a3 := sP 3 2
  have b1 := sQ 2 1
  have b2 := sQ 3 1
  have b3 := sQ 3 2
  unfold RiA Ch cA cB cC
  fin_cases b <;> fin_cases c <;>
    simp [Fin.sum_univ_four, hp, hq, hP, hQ, a1, a2, a3, b1, b2, b3] <;> ring

end alg

lemma dot_expand (f g : X → ℝ) (x : X) : dot f g x = pd 1 f x * pd 1 g x + pd 2 f x * pd 2 g x + pd 3 f x * pd 3 g x := by
  unfold dot; rw [Fin.sum_univ_three]; rfl
lemma lap_expand (f : X → ℝ) (x : X) :
    lap f x = pd 1 (fun y => pd 1 f y) x + pd 2 (fun y => pd 2 f y) x + pd 3 (fun y => pd 3 f y) x := by
  unfold lap; rw [Fin.sum_univ_three]; rfl

lemma pd2_static {f : X → ℝ} (hU : IsOpen U) (hf : ContDiffOn ℝ ∞ f U) (ht : ∀ x ∈ U, pd 0 f x = 0) {x : X} (hx : x ∈ U)
    (i : Fin 4) : pd 0 (fun y => pd i f y) x = 0 ∧ pd i (fun y => pd 0 f y) x = 0 := by
  have h : pd i (fun y => pd 0 f y) x = 0 := by
    rw [pd_congr hU (G := fun _ => 0) ht hx i]; exact pd_const 0 i x
  exact ⟨by rw [pd_pd_comm hU hf hx]; exact h, h⟩

theorem ricci_static (hs : StaticOK U n z) {x : X} (hx : x ∈ U) :
    RicG (stG n z) 0 0 x = Real.exp (2 * n x - 2 * z x) * (lap n x + dot n (fun y => n y + z y) x) ∧
    (∀ i : Fin 3, RicG (stG n z) 0 i.succ x = 0 ∧ RicG (stG n z) i.succ 0 x = 0) ∧
    ∀ i j : Fin 3, RicG (stG n z) i.succ j.succ x =
      -(pd i.succ (fun y => pd j.succ n y) x + pd i.succ (fun y => pd j.succ z y) x)
        - pd i.succ n x * pd j.succ n x + pd i.succ z x * pd j.succ z x
        + pd i.succ n x * pd j.succ z x + pd i.succ z x * pd j.succ n x
        - (if i = j then lap z x + dot z z x + dot n z x else 0) := by
  have key := RiA_val (p := fun j => pd j n x) (q := fun j => pd j z x) (P := fun i j => pd i (fun y => pd j n y) x)
    (Q := fun i j => pd i (fun y => pd j z y) x) (E := Real.exp (2 * n x - 2 * z x)) (hs.tn x hx) (hs.tz x hx)
    (pd2_static hs.hU hs.hn hs.tn hx) (pd2_static hs.hU hs.hz hs.tz hx) (fun i j => pd_pd_comm hs.hU hs.hn hx i j)
    (fun i j => pd_pd_comm hs.hU hs.hz hx i j)
  refine ⟨?_, fun i => ⟨?_, ?_⟩, fun i j => ?_⟩
  · rw [RicG_st hs hx, key, lap_expand, dot_expand]
    simp only [pdr_add (st_dn hs hx) (st_dz hs hx), ite_true]
  · rw [RicG_st hs hx, key]; simp
  · rw [RicG_st hs hx, key]; simp
  · rw [RicG_st hs hx, key, lap_expand, dot_expand, dot_expand]
    simp only [Fin.succ_ne_zero, ite_false, Fin.succ_inj]

/-! ## the held clock -/

lemma pd_tauH (i : Fin 4) (x : X) : pd i tauH x = if i = 0 then 1 else 0 := by
  have h : pd i (fun y : X => (fun t : ℝ => t) (y 0)) x = _ := ELV1.FRW.pd_timeOnly (fun t => t) i x
  show pd i (fun y : X => (fun t : ℝ => t) (y 0)) x = _
  rw [h]; simp

lemma quad_held (n z : X → ℝ) (x : X) :
    -∑ a, ∑ b, stG n z a b x * pd a tauH x * pd b tauH x = Real.exp (-n x) ^ 2 := by
  have : Real.exp (-n x) ^ 2 = Real.exp (-2 * n x) := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
  simp [pd_tauH, stG, Fin.sum_univ_four, this]

lemma Qc_held (n z : X → ℝ) (x : X) : Qc (stG n z) tauH x = Real.exp (-n x) := by
  have := quad_held n z x
  unfold FEQ1.Qc Qf
  simp only [mat]
  rw [this, Real.sqrt_sq (Real.exp_pos _).le]

theorem held_clock (hs : StaticOK U n z) (mu K : ℝ) :
    MBg U (stG n z) tauH lam0 ∧ ∀ x ∈ U, Qc (stG n z) tauH x = Real.exp (-n x) ∧
      Etau mu K (stG n z) tauH x = 0 := by
  refine ⟨⟨st_background hs, (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffOn, contDiffOn_const, fun x _ => ?_⟩, fun x hx =>
    ⟨Qc_held n z x, ?_⟩⟩
  · rw [quad_held]; positivity
  · have hc : ∀ m, clockCur mu K (stG n z) tauH m = fun y => if m = 0 then
        -(mu ^ 2 / K) * (Real.exp (3 * z y - n y) - Real.exp (3 * z y)) else 0 := by
      intro m; funext y
      unfold clockCur
      rw [sq_st, Qc_held]
      have e : ∑ k, stG n z m k y * pd k tauH y = if m = 0 then -Real.exp (-2 * n y) else 0 := by
        fin_cases m <;> simp [pd_tauH, stG]
      rw [e]
      split_ifs
      · have h1 : Real.exp (3 * z y - n y) = Real.exp (n y + 3 * z y) * Real.exp (-2 * n y) := by
          rw [← Real.exp_add]; congr 1; ring
        have h2 : Real.exp (3 * z y) = Real.exp (3 * z y - n y) * (Real.exp (-n y))⁻¹ := by
          rw [← Real.exp_neg, ← Real.exp_add]; congr 1; ring
        rw [h2, h1]
        have := (Real.exp_pos (-n y)).ne'
        field_simp
      · ring
    unfold Etau
    simp only [hc]
    rw [Fin.sum_univ_four]
    have hn := st_dn hs hx
    have hz := st_dz hs hx
    have h3 : DifferentiableAt ℝ (fun y => 3 * z y) x := hz.const_mul 3
    have h4 : DifferentiableAt ℝ (fun y => 3 * z y - n y) x := h3.sub hn
    have h5 : pd 0 (fun y => 3 * z y) x = 0 := by rw [pd_const_mul, hs.tz x hx, mul_zero]
    simp only [ite_true, one_ne_zero, ite_false, pd_const, add_zero, show (2 : Fin 4) ≠ 0 by decide,
      show (3 : Fin 4) ≠ 0 by decide]
    rw [pd_const_mul, pdr_sub h4.exp h3.exp, pdr_exp h4, pdr_exp h3, pdr_sub h3 hn, h5, hs.tn x hx]
    ring

/-! ## the static metric equations -/

lemma nn_pos : vsq (stG n z) vrest = fun x => Real.exp (n x) ^ 2 := by
  funext x
  have : Real.exp (n x) ^ 2 = Real.exp (2 * n x) := by rw [← Real.exp_nat_mul]; congr 1
  simp [vsq, vrest, low_st, Fin.sum_univ_four, this]

lemma uF_rest (a : Fin 4) (x : X) : uF (stG n z) vrest a x = if a = 0 then -Real.exp (n x) else 0 := by
  unfold uF
  rw [nn_pos]
  simp only
  rw [Real.sqrt_sq (Real.exp_pos _).le]
  have : Real.exp (2 * n x) = Real.exp (n x) * Real.exp (n x) := by rw [← Real.exp_add]; congr 1; ring
  have h := (Real.exp_pos (n x)).ne'
  fin_cases a <;> simp [vrest, low_st, this]
  field_simp

/-- Einstein's equations for a static diagonal source S = diag(s0 e^(2n), s1 e^(2z), ...), in trace-reversed form. -/
lemma einstein_static_iff (hs : StaticOK U n z) {x : X} (hx : x ∈ U) {S : Fin 4 → Fin 4 → ℝ} {s0 s1 : ℝ}
    (hS : ∀ a b, S a b = if a = b then (if a = 0 then s0 * Real.exp (2 * n x) else s1 * Real.exp (2 * z x)) else 0) :
    (∀ a b, EinG (stG n z) 0 a b x = S a b) ↔
      lap n x + dot n (fun y => n y + z y) x = Real.exp (2 * z x) * ((s0 + 3 * s1) / 2) ∧
        ∀ i j : Fin 3, RicG (stG n z) i.succ j.succ x =
          if i = j then Real.exp (2 * z x) * ((s0 - s1) / 2) else 0 := by
  obtain ⟨r00, r0i, -⟩ := ricci_static hs hx
  set A := lap n x + dot n (fun y => n y + z y) x with hA
  have hN := Real.exp_pos (2 * n x)
  have hZ := Real.exp_pos (2 * z x)
  have o1 := r0i 0
  have o2 := r0i 1
  have o3 := r0i 2
  simp only [Fin.succ_zero_eq_one, show (Fin.succ 1 : Fin 4) = 2 from rfl, show (Fin.succ 2 : Fin 4) = 3 from rfl] at o1 o2 o3
  have hR : RsG (stG n z) x = (Real.exp (2 * z x))⁻¹ *
      (-A + RicG (stG n z) 1 1 x + RicG (stG n z) 2 2 x + RicG (stG n z) 3 3 x) := by
    unfold RsG
    simp only [Fin.sum_univ_four, stG, e2, r00, Real.exp_sub]
    simp
    field_simp
  have hEin : ∀ a b, EinG (stG n z) 0 a b x = S a b ↔ RicG (stG n z) a b x =
      (if a = b then (if a = 0 then s0 * Real.exp (2 * n x) else s1 * Real.exp (2 * z x)) else 0) +
      RsG (stG n z) x * (if a = b then (if a = 0 then -Real.exp (2 * n x) else Real.exp (2 * z x)) else 0) / 2 := by
    intro a b
    rw [hS a b]; unfold EinG; rw [low_st]
    constructor <;> intro h <;> linarith
  simp only [hEin]
  have e00 : ∀ R : ℝ, (RicG (stG n z) 0 0 x = s0 * Real.exp (2 * n x) + R * -Real.exp (2 * n x) / 2 ↔
      (Real.exp (2 * z x))⁻¹ * A = s0 - R / 2) := by
    intro R
    rw [r00, Real.exp_sub]
    constructor
    · intro h
      have : Real.exp (2 * n x) * ((Real.exp (2 * z x))⁻¹ * A - (s0 - R / 2)) = 0 := by
        linear_combination h
      rcases mul_eq_zero.mp this with h | h
      · exact absurd h hN.ne'
      · linarith
    · intro h
      have : Real.exp (2 * n x) / Real.exp (2 * z x) * A = Real.exp (2 * n x) * ((Real.exp (2 * z x))⁻¹ * A) := by ring
      rw [this, h]; ring
  have zi : ∀ r : ℝ, r = Real.exp (2 * z x) * ((Real.exp (2 * z x))⁻¹ * r) := fun r => by field_simp
  constructor
  · intro h
    have h0 := h 0 0
    have h1 := h 1 1
    have h2 := h 2 2
    have h3 := h 3 3
    simp only [ite_true] at h0
    rw [e00] at h0
    simp only [ite_true, one_ne_zero, show (2 : Fin 4) ≠ 0 by decide, show (3 : Fin 4) ≠ 0 by decide, ite_false] at h1 h2 h3
    have g : ∀ {r : ℝ}, r = s1 * Real.exp (2 * z x) + RsG (stG n z) x * Real.exp (2 * z x) / 2 →
        (Real.exp (2 * z x))⁻¹ * r = s1 + RsG (stG n z) x / 2 := fun h => by rw [h]; field_simp
    have g1 := g h1
    have g2 := g h2
    have g3 := g h3
    have hRv : RsG (stG n z) x = s0 - 3 * s1 := by
      have : RsG (stG n z) x = -((Real.exp (2 * z x))⁻¹ * A) + (Real.exp (2 * z x))⁻¹ * RicG (stG n z) 1 1 x +
        (Real.exp (2 * z x))⁻¹ * RicG (stG n z) 2 2 x + (Real.exp (2 * z x))⁻¹ * RicG (stG n z) 3 3 x := by rw [hR]; ring
      linarith
    refine ⟨?_, fun i j => ?_⟩
    · rw [zi A, h0, hRv]; ring
    · rw [h i.succ j.succ, hRv]
      simp only [Fin.succ_inj, Fin.succ_ne_zero, ite_false]
      split_ifs <;> ring
  · rintro ⟨h0, h1⟩
    have hRv : RsG (stG n z) x = s0 - 3 * s1 := by
      have a1 := h1 0 0
      have a2 := h1 1 1
      have a3 := h1 2 2
      simp only [Fin.succ_zero_eq_one, show (Fin.succ 1 : Fin 4) = 2 from rfl, show (Fin.succ 2 : Fin 4) = 3 from rfl,
        ite_true] at a1 a2 a3
      rw [hR, a1, a2, a3, h0]; field_simp; ring
    intro a b
    refine Fin.cases ?_ (fun i => ?_) a <;> refine Fin.cases ?_ (fun j => ?_) b
    · simp only [ite_true]
      rw [e00, h0, hRv]; field_simp; ring
    · rw [(r0i j).1]; simp [(Fin.succ_ne_zero j).symm]
    · rw [(r0i i).2]; simp
    · rw [h1 i j, hRv]
      simp only [Fin.succ_inj, Fin.succ_ne_zero, ite_false]
      split_ifs <;> ring

/-- the spatial equation Eij = 0 is the trace-reversed Ricci equation. -/
lemma Eij_iff (hs : StaticOK U n z) {x : X} (hx : x ∈ U) (K mu : ℝ) (rho p : X → ℝ) (i j : Fin 3) :
    Eij K mu n z rho p i j x = 0 ↔ RicG (stG n z) i.succ j.succ x =
      if i = j then Real.exp (2 * z x) * (K * (rho x - p x) + mu ^ 2 * (Real.exp (-n x) - 1)) else 0 := by
  rw [(ricci_static hs hx).2.2 i j]
  unfold Eij
  split_ifs <;> constructor <;> intro h <;> linarith

lemma Tfl_rest (e : ℝ → ℝ) (r0 : X → ℝ) (a b : Fin 4) (x : X) :
    Tfl e r0 vrest (stG n z) a b x = if a = b then (if a = 0 then rhoF e r0 vrest (stG n z) x * Real.exp (2 * n x)
      else prF e r0 vrest (stG n z) x * Real.exp (2 * z x)) else 0 := by
  have : Real.exp (2 * n x) = Real.exp (n x) * Real.exp (n x) := by rw [← Real.exp_add]; congr 1; ring
  unfold Tfl
  rw [uF_rest, uF_rest, low_st, this]
  by_cases h : a = b
  · subst h
    by_cases h0 : a = 0
    · simp [h0]; ring
    · simp [h0]
  · by_cases h0 : a = 0
    · have : b ≠ 0 := fun h1 => h (h0.trans h1.symm)
      simp [h, this]
    · simp [h, h0]

lemma Tm_held (mu gam K : ℝ) (hK : K ≠ 0) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0) (a b : Fin 4) (x : X) :
    4 * K * TmF mu gam K W F (stG n z) tauH lam0 a b x =
      if a = b then (if a = 0 then -(mu ^ 2 * (Real.exp (-n x) ^ 2 - 1)) * Real.exp (2 * n x)
        else -(mu ^ 2 * (Real.exp (-n x) - 1) ^ 2) * Real.exp (2 * z x)) else 0 := by
  have hQ : (bj (stG n z) tauH lam0 x).Q = Real.exp (-n x) := Qc_held n z x
  have hT : ∀ i, (bj (stG n z) tauH lam0 x).T1 i = if i = 0 then 1 else 0 := fun i => pd_tauH i x
  have hg : gl (bj (stG n z) tauH lam0 x).G b a = _ := low_st n z b a x
  have hq := (Real.exp_pos (-n x)).ne'
  have h2 : Real.exp (2 * n x) = (Real.exp (-n x) ^ 2)⁻¹ := by
    rw [← Real.exp_nat_mul, ← Real.exp_neg]; congr 1; push_cast; ring
  unfold TmF Tm
  rw [hQ, hT, hT, hg, hW0, hF0]
  by_cases h : a = b
  · subst h
    by_cases h0 : a = 0
    · simp only [h0, ite_true, h2]; field_simp; ring
    · simp only [h0, ite_true, ite_false]; field_simp; ring
  · have h' : b ≠ a := Ne.symm h
    by_cases h0 : a = 0
    · have : b ≠ 0 := fun h1 => h (h0.trans h1.symm)
      simp [h, h', this]
    · simp [h, h', h0]

theorem static_held_iff {r0 : X → ℝ} {e W F : ℝ → ℝ} (hs : StaticOK U n z) (mu gam K : ℝ) (hK : K ≠ 0)
    (hW0 : W 0 = 0) (hF0 : F 0 = 0) (_hf : FluidOK U (stG n z) e r0 vrest) {x : X} (hx : x ∈ U) :
    (∀ a b, EinG (stG n z) 0 a b x + 4 * K * TmF mu gam K W F (stG n z) tauH lam0 a b x =
        2 * K * Tfl e r0 vrest (stG n z) a b x) ↔
      E00 K mu n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) x = 0 ∧
        ∀ i j, Eij K mu n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) i j x = 0 := by
  set ρ := rhoF e r0 vrest (stG n z) with hρ
  set p := prF e r0 vrest (stG n z) with hp
  have h := einstein_static_iff hs hx
    (S := fun a b => 2 * K * Tfl e r0 vrest (stG n z) a b x - 4 * K * TmF mu gam K W F (stG n z) tauH lam0 a b x)
    (s0 := 2 * K * ρ x + mu ^ 2 * (Real.exp (-n x) ^ 2 - 1)) (s1 := 2 * K * p x + mu ^ 2 * (Real.exp (-n x) - 1) ^ 2)
    (fun a b => by
      rw [Tm_held mu gam K hK hW0 hF0, Tfl_rest]
      split_ifs <;> ring)
  simp only [eq_sub_iff_add_eq] at h
  rw [h]
  refine and_congr ?_ (forall₂_congr fun i j => ?_)
  · unfold E00
    rw [sub_eq_zero]
    have : (2 * K * ρ x + mu ^ 2 * (Real.exp (-n x) ^ 2 - 1) + 3 * (2 * K * p x + mu ^ 2 * (Real.exp (-n x) - 1) ^ 2)) / 2 =
      K * (ρ x + 3 * p x) + mu ^ 2 * (Real.exp (-n x) - 1) * (2 * Real.exp (-n x) - 1) := by ring
    rw [this]
  · rw [Eij_iff hs hx]
    have : (2 * K * ρ x + mu ^ 2 * (Real.exp (-n x) ^ 2 - 1) - (2 * K * p x + mu ^ 2 * (Real.exp (-n x) - 1) ^ 2)) / 2 =
      K * (ρ x - p x) + mu ^ 2 * (Real.exp (-n x) - 1) := by ring
    rw [this]

theorem static_fall_iff {r0 : X → ℝ} {e : ℝ → ℝ} (hs : StaticOK U n z) (K : ℝ)
    (_hf : FluidOK U (stG n z) e r0 vrest) {x : X} (hx : x ∈ U) :
    (∀ a b, EinG (stG n z) 0 a b x = 2 * K * Tfl e r0 vrest (stG n z) a b x) ↔
      E00 K 0 n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) x = 0 ∧
        ∀ i j, Eij K 0 n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) i j x = 0 := by
  set ρ := rhoF e r0 vrest (stG n z) with hρ
  set p := prF e r0 vrest (stG n z) with hp
  have h := einstein_static_iff hs hx (S := fun a b => 2 * K * Tfl e r0 vrest (stG n z) a b x)
    (s0 := 2 * K * ρ x) (s1 := 2 * K * p x) (fun a b => by
      rw [Tfl_rest]
      split_ifs <;> ring)
  rw [h]
  refine and_congr ?_ (forall₂_congr fun i j => ?_)
  · unfold E00
    rw [sub_eq_zero]
    have : (2 * K * ρ x + 3 * (2 * K * p x)) / 2 =
      K * (ρ x + 3 * p x) + 0 ^ 2 * (Real.exp (-n x) - 1) * (2 * Real.exp (-n x) - 1) := by ring
    rw [this]
  · rw [Eij_iff hs hx]
    have : (2 * K * ρ x - 2 * K * p x) / 2 = K * (ρ x - p x) + 0 ^ 2 * (Real.exp (-n x) - 1) := by ring
    rw [this]

end OPR4
end
