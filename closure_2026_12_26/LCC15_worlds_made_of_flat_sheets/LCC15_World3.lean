import LCC15_World1
import LCC13_Seen
/-! F3 is false: a universe of cold matter alone (Lam = 0, G = 1/(54 pi)), its slices numbered so that volume times clock's rate is the same at all times: size x^(2/9), clock x^(-2/3), x = 1 + b s; b = 1, and b = -1 for the same one run backward. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15.Uni
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (cube Glued)
open LCC10 (Real3)
open LCC13.World

variable {k : ℕ}

/-- a uniform world with clock N and size a is a motion -/
theorem motion_any {w : Law} {M m f : Fin k → ℝ} {J : Set ℝ} {A : ℝ} {N a : ℝ → ℝ} (hlam : w.lam = 0) (hthr : ContDiff ℝ 1 w.thr) (hJ : IsOpen J) (hN : ∀ t ∈ J, ContDiffAt ℝ 2 N t) (hF : Fine J N a)
    (hx : Expands w M m f J N a (fun _ => 0) (fun t => (∑ j, m j * f j) / a t ^ 3) (fun _ => 0) fun t => (∑ j, m j) / a t ^ 3) :
    Motion w (LCC3.spread M m f) J A (uni k N a (fun t => (∑ j, m j * f j) / a t ^ 3) (fun t => (∑ j, m j) / a t ^ 3) fun _ => 0) := by
  have q : ∀ (x : ℝ) t, t ∈ J → ContDiffAt ℝ 1 (fun t => x / a t ^ 3) t := fun x t ht =>
    contDiffAt_const.div (((hF.a2 t ht).of_le (by norm_num)).pow 3) (by have := hF.a0 t ht; positivity)
  have div0 : ∀ e : Event, LCC4.div (fun _ => (0 : Space)) e = 0 := fun e => Finset.sum_eq_zero fun i _ => dD_const _ (fun _ _ => rfl) e
  have v0 : ∀ (j : Fin k) (i : Fin 3) e, D 0 (fun z => (uni k N a (fun t => (∑ j, m j * f j) / a t ^ 3) (fun t => (∑ j, m j) / a t ^ 3) fun _ => 0).F.v j z i) e = 0 := fun j i e => dD_const 0 (fun _ _ => rfl) e
  exact
  { told := LCC13.World.told _ _ _ _ _
    N := ⟨fun e he => soft_time (hN _ he), fun e he => hF.N0 _ he⟩
    h := by
      refine ⟨fun e he => ?_, fun e he => ?_⟩
      · refine contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => ?_
        by_cases h : i = j
        · have := (soft_time (e := e) (hF.a2 (e 0) he)).pow 2
          simpa [uni, h] using this
        · simpa [uni, h] using (contDiffAt_const : ContDiffAt ℝ _ (fun _ : Event => (0 : ℝ)) e)
      · change (Matrix.of fun i j : Fin 3 => if i = j then a (e 0) ^ 2 else 0).PosDef
        rw [shape_diag]; exact Matrix.PosDef.diagonal fun _ => by have := hF.a0 _ he; positivity
    l := fun e _ => contDiffAt_const
    y := fun e _ => contDiffAt_const
    P := fun e _ => continuousAt_const
    even := ⟨fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m j * f j) _ he), fun e _ => contDiffAt_const, fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m j) _ he)⟩
    keep := ⟨fun e _ => contDiffAt_const, fun e _ => contDiffAt_const, fun e _ => contDiffAt_const⟩
    v := fun j => ⟨fun e _ => contDiffAt_const, fun i e _ => by rw [funext (v0 j i)]; exact contDiffAt_const⟩
    slow := fun j e he => by simp only [v0, mul_zero, Finset.sum_const_zero]; exact pow_pos (hF.N0 _ he) 2
    glued := ⟨glued_time A N, glued_time A fun t => fun i j => if i = j then a t ^ 2 else 0, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, glued_time A fun t => (∑ j, m j * f j) / a t ^ 3, fun _ _ => rfl,
      glued_time A fun t => (∑ j, m j) / a t ^ 3, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ => rfl⟩
    thr := fun e _ => hthr.contDiffAt
    obeys := (LCC12.e7 k w M m f J N a _ _ _ _ (fun _ => 0) hlam hJ hF continuousOn_const (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) continuousOn_const
      (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) (LCC12.held_zero _)).2 ⟨hx, fun e _ => div0 e⟩ }

/-- a uniform world is within the limits, whatever its clock -/
theorem within_any {w : Law} {M m f : Fin k → ℝ} {A : ℝ} {N a : ℝ → ℝ} {J : Set ℝ} (hF : Fine J N a) (hlam : w.lam = 0) (heps : w.c.eps ≤ 1)
    (hx : Expands w M m f J N a (fun _ => 0) (fun t => (∑ j, m j * f j) / a t ^ 3) (fun _ => 0) fun t => (∑ j, m j) / a t ^ 3)
    (hM : 0 < ∑ j, M j) (hA : 0 < A) {t : ℝ} (ht : t ∈ J) :
    Within w (LCC3.spread M m f) A t (uni k N a (fun t => (∑ j, m j * f j) / a t ^ 3) (fun t => (∑ j, m j) / a t ^ 3) fun _ => 0) := by
  obtain ⟨S, hS⟩ : ∃ S, S = uni k N a (fun t => (∑ j, m j * f j) / a t ^ 3) (fun t => (∑ j, m j) / a t ^ 3) fun _ => 0 := ⟨_, rfl⟩
  rw [← hS]
  have ha := hF.a0 t ht
  have n0 := hF.N0 t ht
  have G := w.c.hG
  have Se : ∀ e i j, S.h e i j = if i = j then a (e 0) ^ 2 else 0 := fun e i j => by rw [hS]; rfl
  have hm : 0 < mass (LCC3.spread M m f) A t S := by
    have v : bulk A t S = A ^ 3 * a t ^ 3 := by
      unfold bulk; rw [← cube_vol hA]; refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
      rw [hS]; exact root_uni _ _ _ _ _ _ ha
    unfold mass; rw [v]
    refine div_pos ?_ (by positivity)
    have : ∀ j, ∫ x in cube A, (LCC3.spread M m f j).M (place (Fin.cons t x)) = A ^ 3 * M j := fun j => cube_vol hA (M j)
    rw [Finset.sum_congr rfl fun j _ => this j, ← Finset.mul_sum]; positivity
  have L : Long A t √(3 / 2 * 1 ^ 5 * (a t * A) ^ 2) S := by
    refine g3.1 k A t (a t) 1 S hA ha le_rfl (fun e he => ?_) (fun e he => ?_) ?_ fun e he u => ?_
    · subst he
      refine continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => ?_
      simp only [Se]
      by_cases h : i = j
      · have q : ContinuousAt (fun z : Event => a (z 0) ^ 2) e := (soft_time (e := e) (hF.a2 (e 0) ht)).continuousAt.pow 2
        simp only [h, ite_true]; exact q
      · simpa only [h, ite_false] using (continuousAt_const : ContinuousAt (fun _ : Event => (0 : ℝ)) e)
    · subst he
      have : S.h e = fun i j => if i = j then a (e 0) ^ 2 else 0 := funext fun i => funext fun j => Se e i j
      unfold Real3; rw [this]
      rw [shape_diag]; exact Matrix.PosDef.diagonal fun _ => by positivity
    · rw [hS]; exact glued_time A fun t => fun i j => if i = j then a t ^ 2 else 0
    · subst he
      have : ∑ i, ∑ j, S.h e i j * u i * u j = a (e 0) ^ 2 * ∑ i, u i ^ 2 := by
        rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_
        rw [Finset.sum_eq_single i (fun j _ h => by rw [Se, ite_eq_right h.symm]; ring) (by simp), Se, ite_eq_left rfl]; ring
      rw [this, one_mul]; exact ⟨le_rfl, le_rfl⟩
  have Y0 : ∀ e, S.Y e = 0 := fun e => by rw [hS]; exact mul_zero _
  refine ⟨N t, N t, 0, _, ⟨⟨n0, fun e he => ?_⟩, fun e e' _ _ => by rw [Y0, Y0, sub_zero], fun e he => ?_, L, ?_⟩, heps, by linarith, by linarith, ?_⟩
  · subst he; rw [hS]; exact ⟨le_rfl, le_rfl⟩
  · subst he
    rw [hS, grow_uni (hF.da ht).differentiableAt ha (space_div 0 e) n0.ne']
    have q := hx.first _ ht; rw [hlam] at q
    have : 0 < 8 * Real.pi * w.c.G * ((∑ j, M j) / a (e 0) ^ 3) := by positivity
    nlinarith [q]
  · rw [mul_zero]; simpa using mul_pos (pow_pos n0 3) hm
  · simpa using mul_pos (mul_pos (three_pos (α := ℝ)) n0) hm

/-! ### cold matter alone -/
def M1 : Fin 1 → ℝ := fun _ => 1
def m1 : Fin 1 → ℝ := fun _ => 0
noncomputable def wd : Law := ⟨⟨1 / (54 * Real.pi), 1, 1, 1, by positivity, one_pos, one_pos, one_pos⟩, fun _ => 1, fun _ => one_pos, 0, 0⟩
noncomputable def ad (b s : ℝ) : ℝ := (1 + b * s) ^ (2 / 9 : ℝ)
noncomputable def nd (b s : ℝ) : ℝ := (1 + b * s) ^ (-(2 / 3) : ℝ)

section
variable {b s : ℝ} (h : 0 < 1 + b * s)
include h
lemma d_pow (p : ℝ) : HasDerivAt (fun s => (1 + b * s) ^ p) (b * p * (1 + b * s) ^ (p - 1)) s := by
  have li : HasDerivAt (fun s : ℝ => 1 + b * s) b s := by simpa using ((hasDerivAt_id s).const_mul b).const_add 1
  exact li.rpow_const (Or.inl h.ne')
lemma c_pow (p : ℝ) : ContDiffAt ℝ 2 (fun s => (1 + b * s) ^ p) s :=
  ((contDiff_const.add (contDiff_const.mul contDiff_id)).contDiffAt : ContDiffAt ℝ 2 (fun s : ℝ => 1 + b * s) s).rpow_const_of_ne h.ne'
lemma ad_cube : ad b s ^ 3 = (1 + b * s) ^ (2 / 3 : ℝ) := by
  unfold ad; rw [← Real.rpow_natCast, ← Real.rpow_mul h.le]; norm_num
/-- volume times clock's rate is 1 at all times -/
lemma even_pace : ad b s ^ 3 * nd b s = 1 := by
  rw [ad_cube h]; unfold nd; rw [← Real.rpow_add h]; norm_num
lemma ad_rate : rate (nd b) (ad b) s = b * (2 / 9) * (1 + b * s) ^ (-(1 / 3) : ℝ) := by
  have d : deriv (ad b) s = b * (2 / 9) * (1 + b * s) ^ (2 / 9 - 1 : ℝ) := (d_pow h _).deriv
  unfold rate; rw [d]; unfold ad nd
  rw [← Real.rpow_add h, mul_div_assoc, ← Real.rpow_sub h]; norm_num
end

lemma ad_fine {b : ℝ} {J : Set ℝ} (hJ : ∀ s ∈ J, 0 < 1 + b * s) : Fine J (nd b) (ad b) :=
  ⟨fun s hs => (c_pow (hJ s hs) _).of_le (by norm_num), fun s hs => c_pow (hJ s hs) _, fun s hs => Real.rpow_pos_of_pos (hJ s hs) _, fun s hs => Real.rpow_pos_of_pos (hJ s hs) _⟩

lemma ad_expands {b : ℝ} (hb : b ^ 2 = 1) {J : Set ℝ} (oJ : IsOpen J) (hJ : ∀ s ∈ J, 0 < 1 + b * s) :
    Expands wd M1 m1 m1 J (nd b) (ad b) (fun _ => 0) (fun t => (∑ j, m1 j * m1 j) / ad b t ^ 3) (fun _ => 0) fun t => (∑ j, m1 j) / ad b t ^ 3 := by
  have sM : ∑ j, M1 j = 1 := by simp [M1]
  have G : wd.c.G = 1 / (54 * Real.pi) := rfl
  have l0 : wd.lam = 0 := rfl
  have L0 : wd.Lam = 0 := rfl
  have pi := Real.pi_pos
  have inv : ∀ s ∈ J, 1 / ad b s ^ 3 = (1 + b * s) ^ (-(2 / 3) : ℝ) := fun s hs => by rw [ad_cube (hJ s hs), Real.rpow_neg (hJ s hs).le, one_div]
  refine ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun s hs => ?_, fun s hs => ?_⟩
  · have sq : ((1 + b * s) ^ (-(1 / 3) : ℝ)) ^ 2 = (1 + b * s) ^ (-(2 / 3) : ℝ) := by rw [← Real.rpow_natCast, ← Real.rpow_mul (hJ s hs).le]; norm_num
    rw [ad_rate (hJ s hs), sM, inv s hs, G, l0, L0, mul_pow, mul_pow, sq, hb]; field_simp; ring
  · have e : rate (nd b) (ad b) =ᶠ[𝓝 s] fun s => b * (2 / 9) * (1 + b * s) ^ (-(1 / 3) : ℝ) := eventuallyEq_of_mem (oJ.mem_nhds hs) fun s hs => ad_rate (hJ s hs)
    have d : deriv (rate (nd b) (ad b)) s = b * (2 / 9) * (b * (-(1 / 3)) * (1 + b * s) ^ (-(1 / 3) - 1 : ℝ)) := by
      rw [e.deriv_eq]; exact ((d_pow (hJ s hs) _).const_mul _).deriv
    have r : (1 + b * s) ^ (-(1 / 3) - 1 : ℝ) / nd b s = (1 + b * s) ^ (-(2 / 3) : ℝ) := by unfold nd; rw [← Real.rpow_sub (hJ s hs)]; norm_num
    have : deriv (rate (nd b) (ad b)) s / nd b s = b ^ 2 * (-(2 / 27)) * ((1 + b * s) ^ (-(1 / 3) - 1 : ℝ) / nd b s) := by rw [d]; ring
    rw [this, r, sM, inv s hs, G, l0, hb]; field_simp; ring

noncomputable def dust (b : ℝ) : Story 1 := uni 1 (nd b) (ad b) (fun t => (∑ j, m1 j * m1 j) / ad b t ^ 3) (fun t => (∑ j, m1 j) / ad b t ^ 3) fun _ => 0

lemma dust_speed (b : ℝ) (j : Fin 1) (e : Event) : (dust b).speed j e = 0 := by
  funext i
  have : D 0 (fun z => (dust b).F.v j z i) e = 0 := dD_const 0 (fun _ _ => rfl) e
  change D 0 (fun z => (dust b).F.v j z i) e / _ = 0
  rw [this, zero_div]

lemma dust_usual (b : ℝ) {e : Event} (he : e 0 = 0) : (dust b).usual e 0 0 = b * (2 / 9) := by
  have h : 0 < 1 + b * e 0 := by rw [he]; norm_num
  have q := (d_pow h (2 / 9)).pow 2
  have d : D 0 (fun z => (dust b).h z 0 0) e = 2 * (b * (2 / 9)) := by
    refine (timeD (φ := fun t => ((1 + b * t) ^ (2 / 9 : ℝ)) ^ 2) q).trans ?_
    rw [he]; simp
  have n : (dust b).N e = 1 := by change (1 + b * e 0) ^ (-(2 / 3) : ℝ) = 1; rw [he]; simp
  unfold Story.usual; rw [d, n]; ring

/-- F3: the universe of cold matter, and the same one run backward -/
theorem _root_.LCC15.f3_false : ¬ F3 := fun F => by
  have hJ : ∀ s ∈ Ioo (-1 : ℝ) 1, 0 < 1 + (1 : ℝ) * s := fun s hs => by linarith [hs.1]
  have hJ' : ∀ s ∈ Ioo (-1 : ℝ) 1, 0 < 1 + (-1 : ℝ) * s := fun s hs => by linarith [hs.2]
  have X := ad_expands (b := 1) (by norm_num) isOpen_Ioo hJ
  have X' := ad_expands (b := -1) (by norm_num) isOpen_Ioo hJ'
  have pM : 0 < ∑ j, M1 j := by simp [M1]
  have z : (0 : ℝ) ∈ Ioo (-1 : ℝ) 1 := by norm_num
  have R : ∀ {b s : ℝ}, 0 < 1 + b * s → ∀ x, (dust b).root (Fin.cons s x) * (dust b).N (Fin.cons s x) = 1 := fun {b s} h x => by
    have : (dust b).root (Fin.cons s x) = ad b s ^ 3 := root_uni _ _ _ _ _ _ (Real.rpow_pos_of_pos h _)
    rw [this]; exact even_pace h
  have := (F 1 wd (LCC3.spread M1 m1 m1) (Ioo (-1) 1) 1 0 0 (dust 1) (dust (-1)) isOpen_Ioo isPreconnected_Ioo z one_pos (stuff (fun _ => by simp [M1, m1]) 1) (carried fun _ => by simp [m1])
    (fun _ _ => contDiffAt_const) (motion_any rfl contDiff_const isOpen_Ioo (fun s hs => c_pow (hJ s hs) _) (ad_fine hJ) X) (motion_any rfl contDiff_const isOpen_Ioo (fun s hs => c_pow (hJ' s hs) _) (ad_fine hJ') X')
    (flat_uni _ _ _ _ _ _ _ _ _) (flat_uni _ _ _ _ _ _ _ _ _) (fun e he => ?_) (fun _ _ _ _ => rfl) (fun j e _ _ => by rw [dust_speed, dust_speed])
    (fun s hs => setIntegral_congr_fun measurableSet_Icc fun x _ => (R (hJ' s hs) x).trans (R (hJ s hs) x).symm) (fun s hs => within_any (ad_fine hJ) rfl le_rfl X pM one_pos hs) 0 z).look.usual (Fin.cons 0 0) rfl
  · have q := congrFun (congrFun this 0) 0
    rw [dust_usual _ rfl, dust_usual _ rfl] at q; norm_num at q
  · funext i j; change (if i = j then ((1 + -1 * e 0) ^ (2 / 9 : ℝ)) ^ 2 else 0) = if i = j then ((1 + 1 * e 0) ^ (2 / 9 : ℝ)) ^ 2 else 0
    rw [he]; norm_num

end LCC15.Uni
