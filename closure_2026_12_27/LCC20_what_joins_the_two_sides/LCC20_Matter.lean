import LCC20_Slope
/-! MATTER ALONG ONE SIDE OF A MOMENT: a bit's own clock, gamma, momentum per mass and speed come to a value from each side; the momentum per mass tells the speed. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC10 (Shape Real3)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J O : Set ℝ} {A z : ℝ} {S : Story k}

section half
variable (H : Half w J O z S)
include H
/-- where a bit of matter is, along one side: clock's rate a, shape h, dx/dt u, slower than light -/
lemma Half.bit (j : Fin k) {e : Event} (he : e 0 = z) : ∃ (a : ℝ) (h : Shape) (u : Space), 0 < a ∧ Real3 h ∧ LCC13.sq h u < a ^ 2 ∧ Tendsto (fun e => S.N (spot (S.F.v j) e)) (At O e) (𝓝 a) ∧ Tendsto (fun e => S.h (spot (S.F.v j) e)) (At O e) (𝓝 h) ∧ Tendsto (LCC13.dash (S.F.v j)) (At O e) (𝓝 u) := by
  have es : (spot (S.F.v j) e) 0 = z := (spot_time _ e).trans he
  obtain ⟨a, a0, ha⟩ := H.N _ es; obtain ⟨h, rh, hh⟩ := H.h _ es; obtain ⟨u, hu⟩ := H.dash j e he
  have sp := spot_at (O := O) (H.v j e he)
  exact ⟨a, h, u, a0, rh, H.slower j he a0 ha hh hu, ha.comp sp, hh.comp sp, hu⟩
omit H in
lemma sq_cont : Continuous fun p : Shape × Space => LCC13.sq p.1 p.2 := by
  unfold LCC13.sq
  refine continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => ?_
  exact ((by fun_prop : Continuous fun p : Shape × Space => p.1 i j).mul ((PiLp.continuous_apply 2 _ i).comp continuous_snd)).mul ((PiLp.continuous_apply 2 _ j).comp continuous_snd)
lemma Half.own_lim (j : Fin k) {e : Event} (he : e 0 = z) : ∃ o, 0 < o ∧ Tendsto (S.own j) (At O e) (𝓝 o) := by
  obtain ⟨a, h, u, a0, -, s, ha, hh, hu⟩ := H.bit j he
  refine ⟨√(a ^ 2 - LCC13.sq h u), Real.sqrt_pos.2 (sub_pos.2 s), ?_⟩
  have t1 : Tendsto (fun e => LCC13.sq (S.h (spot (S.F.v j) e)) (LCC13.dash (S.F.v j) e)) (At O e) (𝓝 (LCC13.sq h u)) := by
    have c := (sq_cont.tendsto (h, u)).comp (hh.prodMk_nhds hu); exact c
  have t2 : Tendsto (fun e => S.N (spot (S.F.v j) e) ^ 2) (At O e) (𝓝 (a ^ 2)) := ha.pow 2
  exact Tendsto.sqrt (t2.sub t1)
lemma Half.gam (j : Fin k) : Has O z (S.gam j) := fun e he => by
  obtain ⟨o, o0, ho⟩ := H.own_lim j he; obtain ⟨a, h, u, a0, -, s, ha, hh, hu⟩ := H.bit j he
  exact ⟨a / o, ha.div ho o0.ne'⟩
lemma Half.mom (j : Fin k) (i : Fin 3) : Has O z fun e => S.mom j e i := fun e he => by
  obtain ⟨o, o0, ho⟩ := H.own_lim j he; obtain ⟨a, h, u, a0, -, s, ha, hh, hu⟩ := H.bit j he
  refine ⟨(∑ l, h i l * u l) / o, Tendsto.div (tendsto_finsetSum _ fun l _ => ?_) ho o0.ne'⟩
  exact (((by fun_prop : Continuous fun h : Shape => h i l).tendsto h).comp hh).mul (((PiLp.continuous_apply 2 _ l).tendsto u).comp hu)
lemma Half.speed (j : Fin k) (i : Fin 3) : Has O z fun e => S.speed j e i := fun e he => by
  obtain ⟨a, h, u, a0, -, s, ha, hh, hu⟩ := H.bit j he
  exact ⟨u i / a, (((PiLp.continuous_apply 2 _ i).tendsto u).comp hu).div ha a0.ne'⟩
end half

/-- MOMENTUM PER MASS TELLS THE SPEED (by the clock's own time) -/
lemma mom_speed {h : Shape} (rh : Real3 h) {a a' : ℝ} {u u' : Space} (a0 : 0 < a) (a0' : 0 < a') (s : LCC13.sq h u < a ^ 2) (s' : LCC13.sq h u' < a' ^ 2)
    (q : ∀ i, (∑ l, h i l * u l) / √(a ^ 2 - LCC13.sq h u) = (∑ l, h i l * u' l) / √(a' ^ 2 - LCC13.sq h u')) (i : Fin 3) : u i / a = u' i / a' := by
  set o := √(a ^ 2 - LCC13.sq h u) with ho
  set o' := √(a' ^ 2 - LCC13.sq h u') with ho'
  have o0 : 0 < o := Real.sqrt_pos.2 (sub_pos.2 s); have o0' : 0 < o' := Real.sqrt_pos.2 (sub_pos.2 s')
  have oo : o ^ 2 = a ^ 2 - LCC13.sq h u := Real.sq_sqrt (sub_pos.2 s).le
  have oo' : o' ^ 2 = a' ^ 2 - LCC13.sq h u' := Real.sq_sqrt (sub_pos.2 s').le
  have d := LCC10.real_det rh
  have sy := LCC10.real_symm rh; have qs := LCC10.qi_symm sy
  -- u / o is told
  have w1 : ∀ m, u m / o = u' m / o' := fun m => by
    have k1 : ∀ v : Space, ∑ i, LCC10.qi h m i * (∑ l, h i l * v l) = v m := fun v => by
      have e : ∀ l, LCC10.qi h m 0 * h 0 l + LCC10.qi h m 1 * h 1 l + LCC10.qi h m 2 * h 2 l = if l = m then 1 else 0 := fun l => by
        rw [← (LCC10.qi_inv d).at l m, qs m 0, qs m 1, qs m 2, sy l 0, sy l 1, sy l 2]; ring
      have r : v m = v 0 * (if (0 : Fin 3) = m then 1 else 0) + v 1 * (if (1 : Fin 3) = m then 1 else 0) + v 2 * (if (2 : Fin 3) = m then 1 else 0) := by fin_cases m <;> simp
      rw [r, ← e 0, ← e 1, ← e 2]; simp only [Fin.sum_univ_three]; ring
    have k2 : ∀ (v : Space) (c : ℝ), ∑ i, LCC10.qi h m i * ((∑ l, h i l * v l) / c) = v m / c := fun v c => by
      rw [← k1 v, Finset.sum_div]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [← k2 u o, ← k2 u' o']; exact Finset.sum_congr rfl fun i _ => by rw [q i]
  -- so is a / o
  have ss : LCC13.sq h u / o ^ 2 = LCC13.sq h u' / o' ^ 2 := by
    have e : ∀ (v : Space) (c : ℝ), LCC13.sq h v / c ^ 2 = ∑ i, ∑ j, h i j * (v i / c) * (v j / c) := fun v c => by
      unfold LCC13.sq; rw [Finset.sum_div]; refine Finset.sum_congr rfl fun i _ => ?_
      rw [Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by ring
    rw [e, e]; simp only [w1]
  have r : (a / o) ^ 2 = (a' / o') ^ 2 := by
    have x1 : (a / o) ^ 2 = 1 + LCC13.sq h u / o ^ 2 := by rw [div_pow]; field_simp; linarith
    have x2 : (a' / o') ^ 2 = 1 + LCC13.sq h u' / o' ^ 2 := by rw [div_pow]; field_simp; linarith
    rw [x1, x2, ss]
  have r' : a / o = a' / o' := by
    have p := (div_pos a0 o0).le; have p' := (div_pos a0' o0').le
    exact (pow_left_inj₀ p p' two_ne_zero).1 r
  have f : ∀ (v : Space) (b c : ℝ), 0 < b → 0 < c → v i / b = (v i / c) / (b / c) := fun v b c hb hc => by field_simp
  rw [f u a o a0 o0, f u' a' o' a0' o0', w1, r']
end LCC20
