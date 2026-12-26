import LCC10_Adm
import LCC9_Law
/-! The whole action on record at one event, told by clock's rate N, drift V, shape h, the push's potential Y = N y and flux P, and the places of matter. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)

/-- the inverse of the shape -/
noncomputable def qi (h : Shape) : Shape := fun i j => (Matrix.of h)⁻¹ i j
lemma qi_inv {h : Shape} (hd : 0 < (Matrix.of h).det) : Inv h (qi h) := Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 hd.ne')
lemma qi_symm {h : Shape} (hs : ∀ i j, h i j = h j i) (i j : Fin 3) : qi h i j = qi h j i := by
  have s : (Matrix.of h).IsSymm := by ext i j; exact hs j i
  exact (s.inv.apply i j).symm

section theta
variable {N : Event → ℝ} {V : Event → Space} {h : Event → Shape} {e : Event} {q : Shape}
/-- the clock's spreading: the bending rate's trace over N -/
lemma Theta_mix (hp : 0 < N e) (H : Inv (h e) q) (hd : 0 < (Matrix.of (h e)).det) (hz : ∀ᶠ z in 𝓝 e, ∀ i j, h z i j = h z j i) (qs : ∀ i j, q i j = q j i)
    (hN : ContDiffAt ℝ ∞ N e) (hV : ∀ i, ContDiffAt ℝ ∞ (fun z => V z i) e) (hh : ∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) e) :
    Theta (mix (N e) (V e) (h e)) (slopes (fun z => mix (N z) (V z) (h z)) e) = (∑ i, up q (Ee V h e) i i) / N e := by
  -- a shape symmetric everywhere, the same near e
  let h' : Event → Shape := fun z i j => (h z i j + h z j i) / 2
  have near : ∀ᶠ z in 𝓝 e, h' z = h z := hz.mono fun z k => by funext i j; simp only [h', k j i]; ring
  have at_e : h' e = h e := near.self_of_nhds
  have hh' : ∀ i j, ContDiffAt ℝ ∞ (fun z => h' z i j) e := fun i j => ((hh i j).add (hh j i)).div_const 2
  have sl : slopes (fun z => mix (N z) (V z) (h z)) e = slopes (fun z => mix (N z) (V z) (h' z)) e := by
    funext c a b; exact (D_near (near.mono fun z k => by simp only [k]) c).symm
  have sD' : sD h' e = sD h e := by funext c i j; exact D_near (near.mono fun z k => by simp only [k]) c
  have Ee' : Ee V h' e = Ee V h e := by unfold Ee; rw [sD', at_e]
  have dN := hN.differentiableAt (by simp); have dV := fun i => (hV i).differentiableAt (by simp); have dh := fun i j => (hh' i j).differentiableAt (by simp)
  have H' : Inv (h' e) q := by rw [at_e]; exact H
  have hd' : 0 < (Matrix.of (h' e)).det := by rw [at_e]; exact hd
  have gc : ∀ a b, ContDiffAt ℝ 1 (fun z => mix (N z) (V z) (h' z) a b) e := fun a b => by
    have n1 := hN.of_le (m := 1) (by simp); have v1 := fun i => (hV i).of_le (m := 1) (by simp); have h1 := fun i j => (hh' i j).of_le (m := 1) (by simp)
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · exact (n1.pow 2).neg.add (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => ((h1 i j).mul (v1 i)).mul (v1 j))
    · show ContDiffAt ℝ 1 (fun z => ∑ i, h' z i j * V z i) e; exact ContDiffAt.sum fun i _ => (h1 i j).mul (v1 i)
    · show ContDiffAt ℝ 1 (fun z => ∑ j, h' z i j * V z j) e; exact ContDiffAt.sum fun j _ => (h1 i j).mul (v1 j)
    · exact h1 i j
  have g0 : (mix (N e) (V e) (h' e)).det < 0 := by rw [mix_det]; have := mul_pos (pow_pos hp 2) hd'; linarith
  have i0 : (mix (N e) (V e) (h' e))⁻¹ 0 0 < 0 := by rw [mix_inv hp.ne' _ H', inm00]; have := inv_pos.2 (pow_pos hp 2); linarith
  have u := u2.1 (fun z => mix (N z) (V z) (h' z)) e (fun z => mix_symm _ _ fun i j => by simp only [h']; ring) gc g0 i0
  rw [sl, ← at_e, ← Ee']
  -- vol times the clock's direction
  have pos : ∀ᶠ z in 𝓝 e, 0 < N z ∧ 0 < (Matrix.of (h' z)).det := by
    have c1 := continuousAt_const.eventually_lt hN.continuousAt hp
    have c2 : ContinuousAt (fun z => (Matrix.of (h' z)).det) e := by
      simp only [Matrix.det_fin_three, Matrix.of_apply]
      have k := fun i j => (hh' i j).continuousAt
      exact ((((((k 0 0).mul (k 1 1)).mul (k 2 2)).sub (((k 0 0).mul (k 1 2)).mul (k 2 1))).sub (((k 0 1).mul (k 1 0)).mul (k 2 2))).add (((k 0 1).mul (k 1 2)).mul (k 2 0))).add (((k 0 2).mul (k 1 0)).mul (k 2 1)) |>.sub (((k 0 2).mul (k 1 1)).mul (k 2 0))
    exact c1.and (continuousAt_const.eventually_lt c2 hd')
  have one1 : ∀ z, 0 < N z → 0 < (Matrix.of (h' z)).det → vol (mix (N z) (V z) (h' z)) * clock (mix (N z) (V z) (h' z)) 0 = Fo (fun _ => 1) h' z := fun z n d => by
    unfold clock Fo; rw [mix_vol n, mix_lapse n _ (qi_inv d), mix_inv n.ne' _ (qi_inv d), inm00]; field_simp
  have one2 : ∀ (i : Fin 3) z, 0 < N z → 0 < (Matrix.of (h' z)).det → vol (mix (N z) (V z) (h' z)) * clock (mix (N z) (V z) (h' z)) i.succ = -(Fo (fun _ => 1) h' z * V z i) := fun i z n d => by
    unfold clock Fo; rw [mix_vol n, mix_lapse n _ (qi_inv d), mix_inv n.ne' _ (qi_inv d), inms0]; field_simp
  have F1 := fun c => Fo_D (N := fun _ => 1) (h := h') (e := e) one_pos H' hd' qs (differentiableAt_const _) dh c
  rw [Fin.sum_univ_succ, D_near (pos.mono fun z k => one1 z k.1 k.2) 0, (F1 0).v] at u
  have k2 : ∀ i : Fin 3, D i.succ (fun z => vol (mix (N z) (V z) (h' z)) * clock (mix (N z) (V z) (h' z)) i.succ) e = _ := fun i =>
    (D_near (pos.mono fun z k => one2 i z k.1 k.2) i.succ).trans (hmul (F1 i.succ) (LCC4.HasD.of (hV i))).neg.v
  simp only [k2] at u
  rw [mix_vol hp] at u
  have hs' : ∀ i j, h' e i j = h' e j i := fun i j => by simp only [h']; ring
  rw [tr_E H' hs' qs]
  have r0 : 0 < √(Matrix.of (h' e)).det := Real.sqrt_pos.2 hd'
  have z1 : ∀ c, D c (fun _ : Event => (1 : ℝ)) e = 0 := fun c => (HasD.const 1).v
  have f1 : Fo (fun _ => 1) h' e = √(Matrix.of (h' e)).det := by simp [Fo]
  simp only [z1, f1] at u
  have vd : ∀ c i, D c (fun z => V z i) e = vD V e c i := fun _ _ => rfl
  simp only [vd] at u
  rw [eq_div_iff hp.ne']
  refine mul_left_cancel₀ r0.ne' ?_
  calc _ = N e * √(Matrix.of (h' e)).det * Theta (mix (N e) (V e) (h' e)) (slopes (fun z => mix (N z) (V z) (h' z)) e) := by ring
    _ = _ := by rw [u]; simp only [Fin.sum_univ_three]; ring
end theta

/-! ### the density -/
/-- N; its slopes; h; bending rate times N; slopes of h; Y; its slopes; P -/
abbrev XX := ℝ × (Fin 3 → ℝ) × Shape × Shape × (Fin 3 → Shape) × ℝ × (Fin 3 → ℝ) × (Fin 3 → ℝ)
/-- all but matter and the sum of slopes -/
noncomputable def body (w : Law) (nu k mu : ℝ) : XX → ℝ := fun (N, n, h, E, s, Y, y, P) =>
  (√(Matrix.of h).det / N * (∑ i, ∑ j, up (qi h) E i j * up (qi h) E j i - (1 + w.lam) * (∑ i, up (qi h) E i i) ^ 2)
    + √(Matrix.of h).det * (N * L3 (qi h) (Fin.cons 0 s) - ∑ i, n i * Fl (qi h) (Fin.cons 0 s) i) - 2 * w.Lam * (N * √(Matrix.of h).det)) / (16 * Real.pi * w.c.G)
  + √(Matrix.of h).det * (∑ i, P i * y i - N * (w.par mu).W √(∑ i, ∑ j, h i j * P i * P j) + Y * nu + k * mu)
/-- a bit of matter: N, h, Y where it stands, W = dx/dt + V -/
noncomputable def lump (M m f k : ℝ) (N : ℝ) (h : Shape) (Y : ℝ) (W : Fin 3 → ℝ) : ℝ := M * √(N ^ 2 - ∑ i, ∑ j, h i j * W i * W j) + m * (f * Y + k)

section
variable {k : ℕ} (w : Law) (K : Fin k → Kind) (nu kp mu : ℝ) {N : Event → ℝ} {V : Event → Space} {h : Event → Shape} {Y : Event → ℝ} {P Q Z Xi : Event → Space} {v : Fin k → Event → Space} {e : Event}

lemma lump_eq (M m f : ℝ) {N : ℝ} (hp : 0 < N) (V : Space) {h : Shape} (hd : 0 < (Matrix.of h).det) (Y : ℝ) (u : Fin 3 → ℝ) :
    bit M m f (mix N V h) (Y / N) (kp / N) (Fin.cons 1 u) = lump M m f kp N h Y fun i => u i + V i := by
  unfold bit lump
  rw [mix_lapse hp V (qi_inv hd)]
  rw [mul_assoc m, show (f * (Y / N) + kp / N) * N = f * Y + kp by field_simp]
  congr 3
  · simp only [pair, Fin.sum_univ_succ (n := 3), Fin.cons_zero, Fin.cons_succ, mix00, mix0s, mixs0, mixss]
    simp only [Fin.sum_univ_three]; ring

lemma ones_near (hp : 0 < N e) (hd : 0 < (Matrix.of (h e)).det) (hN : ContDiffAt ℝ ∞ N e) (hh : ∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) e) : ∀ᶠ z in 𝓝 e, 0 < N z ∧ 0 < (Matrix.of (h z)).det := by
  have c2 : ContinuousAt (fun z => (Matrix.of (h z)).det) e := by
    simp only [Matrix.det_fin_three, Matrix.of_apply]
    have k := fun i j => (hh i j).continuousAt
    exact ((((((k 0 0).mul (k 1 1)).mul (k 2 2)).sub (((k 0 0).mul (k 1 2)).mul (k 2 1))).sub (((k 0 1).mul (k 1 0)).mul (k 2 2))).add (((k 0 1).mul (k 1 2)).mul (k 2 0))).add (((k 0 2).mul (k 1 0)).mul (k 2 1)) |>.sub (((k 0 2).mul (k 1 1)).mul (k 2 0))
  exact (continuousAt_const.eventually_lt hN.continuousAt hp).and (continuousAt_const.eventually_lt c2 hd)

/-- what the action reads at e -/
noncomputable def xx (N : Event → ℝ) (V : Event → Space) (h : Event → Shape) (Y : Event → ℝ) (P : Event → Space) (e : Event) : XX :=
  (N e, fun i => D i.succ N e, h e, Ee V h e, fun i => sD h e i.succ, Y e, fun i => D i.succ Y e, fun i => P e i)

/-- THE WHOLE ACTION AT ONE EVENT -/
lemma dens_eq (hp : 0 < N e) (hd : 0 < (Matrix.of (h e)).det) (hz : ∀ᶠ z in 𝓝 e, ∀ i j, h z i j = h z j i)
    (hN : ContDiffAt ℝ ∞ N e) (hV : ∀ i, ContDiffAt ℝ ∞ (fun z => V z i) e) (hh : ∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) e) (hY : DifferentiableAt ℝ Y e)
    (hsp : ∀ j, 0 < N (spot (v j) e) ∧ 0 < (Matrix.of (h (spot (v j) e))).det) :
    LCC9.dens w K ⟨fun z => mix (N z) (V z) (h z), fun z => Y z / N z, fun _ => nu, fun z => kp / N z, fun _ => mu, P, Q, Z, Xi, v⟩ e
      = body w nu kp mu (xx N V h Y P e) + curl N V h e / (16 * Real.pi * w.c.G)
        - ∑ j, lump ((K j).M (place e)) ((K j).m (place e)) (K j).f kp (N (spot (v j) e)) (h (spot (v j) e)) (Y (spot (v j) e)) (fun i => D 0 (fun z => v j z i) e + V (spot (v j) e) i) := by
  have H := qi_inv hd
  have qs := qi_symm hz.self_of_nhds
  have dN := hN.differentiableAt (by simp)
  have near := ones_near hp hd hN hh
  have lap : ∀ᶠ z in 𝓝 e, lapse (mix (N z) (V z) (h z)) = N z := near.mono fun z k => mix_lapse k.1 _ (qi_inv k.2)
  have dl : ∀ c, D c (fun z => lapse (mix (N z) (V z) (h z))) e = D c N e := fun c => D_near lap c
  have n1 : ∀ c, HasD c (fun z => (N z)⁻¹) (-(D c N e) / N e ^ 2) e := fun c => by
    refine ⟨dN.fun_inv hp.ne', ?_⟩
    have k := (hasDerivAt_inv hp.ne').comp_hasFDerivAt e dN.hasFDerivAt
    have : D c (fun z => (N z)⁻¹) e = _ := congrArg (fun L => L (Pi.single c 1)) k.fderiv
    rw [this]; simp [D]; ring
  have dY : ∀ c, D c (fun z => Y z / N z) e = D c Y e / N e - Y e * D c N e / N e ^ 2 := fun c => by
    have k := hmul (hof (c := c) hY) (n1 c)
    have : (fun z => Y z / N z) = fun z => Y z * (N z)⁻¹ := funext fun z => div_eq_mul_inv _ _
    rw [this, k.v]; field_simp; ring
  have dk : ∀ c, D c (fun z => kp / N z) e = -(kp * D c N e / N e ^ 2) := fun c => by
    have k := (n1 c).cmul kp
    have : (fun z => kp / N z) = fun z => kp * (N z)⁻¹ := funext fun z => div_eq_mul_inv _ _
    rw [this, k.v]; ring
  have d0 : ∀ (a : ℝ) c, D c (fun _ : Event => a) e = 0 := fun a c => (HasD.const a).v
  have bits : ∀ j, bit ((K j).M (place e)) ((K j).m (place e)) (K j).f (mix (N (spot (v j) e)) (V (spot (v j) e)) (h (spot (v j) e))) (Y (spot (v j) e) / N (spot (v j) e)) (kp / N (spot (v j) e)) (pace (v j) e)
      = lump ((K j).M (place e)) ((K j).m (place e)) (K j).f kp (N (spot (v j) e)) (h (spot (v j) e)) (Y (spot (v j) e)) (fun i => D 0 (fun z => v j z i) e + V (spot (v j) e) i) := fun j =>
    lump_eq kp _ _ _ (hsp j).1 _ (hsp j).2 _ _
  have ln : len (mix (N e) (V e) (h e)) (P e) = √(∑ i, ∑ j, h e i j * P e i * P e j) := rfl
  have L3e : L3 (qi (h e)) (Fin.cons 0 fun i => sD h e i.succ) = L3 (qi (h e)) (sD h e) := by unfold L3 ga; simp only [Fin.cons_succ]
  have Fle : ∀ i, Fl (qi (h e)) (Fin.cons 0 fun i => sD h e i.succ) i = Fl (qi (h e)) (sD h e) i := fun i => by unfold Fl ga; simp only [Fin.cons_succ]
  unfold LCC9.dens LCC3.dens
  simp only [bits]
  rw [Lag_mix hp H hd hz qs hN hV hh, Theta_mix hp H hd hz qs hN hV hh, mix_vol hp, ln]
  simp only [LCC9.lift, along, dl, dY, dk, d0, lap.self_of_nhds, body, xx, L3e, Fle, Fo]
  generalize ∑ i, ∑ j, up (qi (h e)) (Ee V h e) i j * up (qi (h e)) (Ee V h e) j i = EE
  generalize ∑ i, up (qi (h e)) (Ee V h e) i i = θ
  generalize ∑ j : Fin k, lump _ _ _ _ _ _ _ _ = B
  have pg : 16 * Real.pi * w.c.G ≠ 0 := by have := w.c.hG; have := Real.pi_pos; positivity
  have pn := hp.ne'
  simp only [Fin.sum_univ_three]
  field_simp
  ring
end
end LCC10
