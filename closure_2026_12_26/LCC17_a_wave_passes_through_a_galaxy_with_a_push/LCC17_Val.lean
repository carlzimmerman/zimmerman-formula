import LCC17_Rad
import LCC17_Pol
/-! The wave's slopes at one event, in closed form. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near D_comm)
open LCC9 (grad spread dir)
open LCC10 (hmul Shape)
/-! ### a sum of swings at one event -/
noncomputable def lo (n : ℕ) (e : Event) (g : Al) : ℝ := sw (Tn n (e 0) * g)
section
variable (n : ℕ) (e : Event) (g g' : Al) (c : ℝ)
lemma lo_add : lo n e (g + g') = lo n e g + lo n e g' := by unfold lo; rw [mul_add, map_add]
lemma lo_sub : lo n e (g - g') = lo n e g - lo n e g' := by unfold lo; rw [mul_sub, map_sub]
lemma lo_neg : lo n e (-g) = -lo n e g := by unfold lo; rw [mul_neg, map_neg]
lemma lo_smul : lo n e (c • g) = c * lo n e g := by unfold lo; rw [mul_smul_comm, map_smul, smul_eq_mul]
lemma lo_sum {ι : Type*} (s : Finset ι) (g : ι → Al) : lo n e (∑ i ∈ s, g i) = ∑ i ∈ s, lo n e (g i) := by unfold lo; rw [Finset.mul_sum, map_sum]
/-- twice in time: by the square of the swing -/
lemma lo_W : lo n e (Wa * Wa * g) = -lo (n + 2) e g := by
  unfold lo; rw [← map_neg]; congr 1; ext w
  change (w : ℝ) ^ n * Real.cos (w * e 0 + n * (Real.pi / 2)) * ((w : ℝ) * w * g w) = -((w : ℝ) ^ (n + 2) * Real.cos (w * e 0 + ((n + 2 : ℕ) : ℝ) * (Real.pi / 2)) * g w)
  rw [show (w : ℝ) * e 0 + ((n + 2 : ℕ) : ℝ) * (Real.pi / 2) = w * e 0 + n * (Real.pi / 2) + Real.pi by push_cast; ring, Real.cos_add_pi]; ring
lemma Wv_lo (V : ℝ → Al) (P : Event → ℝ) : Wv V P n e = lo n e (V (far2 e)) * P e := rfl
end
/-! ### turning shears -/
noncomputable def T2 (F G : ℝ → Al) (n : ℕ) (i l : Fin 3) (e : Event) : ℝ := Wv F (Q1 i l) n e + Wv G (Q2 i l) n e
lemma rip_s (n : ℕ) (e : Event) (i l : Fin 3) : (rip n).s e i l = T2 (fun u => Vv u 0) (fun u => Vv u 1) n i l e := rfl
lemma far_e (e : Event) : far2 e = place e 0 * place e 0 + (place e 1 * place e 1 + place e 2 * place e 2) := by unfold far2; rw [LCC16.nsq, Fin.sum_univ_three]; ring
noncomputable def Tx (F G F' G' : Al) (n : ℕ) (i l m : Fin 3) (e : Event) : ℝ := lo n e F * dQ1 i l m e + lo n e G * dQ2 i l m e + 2 * place e m * (lo n e F' * Q1 i l e + lo n e G' * Q2 i l e)
section
variable {F G : ℝ → Al} {F' G' : Al} {e : Event} (hF : HasDerivAt F F' (far2 e)) (hG : HasDerivAt G G' (far2 e)) (h : place e ≠ 0) (n : ℕ) (i l m : Fin 3)
include hF hG h
lemma T2_d : HasD m.succ (T2 F G n i l) (Tx (F (far2 e)) (G (far2 e)) F' G' n i l m e) e := by
  have a := (Wv_D n hF (p_Q1 i l) h m.succ).add (Wv_D n hG (p_Q2 i l) h m.succ)
  refine ⟨a.d, a.v.trans ?_⟩; simp only [Fin.cases_succ]
  rw [(Q1_x i l m e).v, (Q2_x i l m e).v]; unfold Tx lo; ring
lemma T2_0 : HasD 0 (T2 F G n i l) (T2 F G (n + 1) i l e) e := by
  have a := (Wv_D n hF (p_Q1 i l) h 0).add (Wv_D n hG (p_Q2 i l) h 0)
  exact ⟨a.d, a.v⟩
end
lemma ax0 (e : Event) : ax 0 e = -place e 1 := rfl
lemma ax1 (e : Event) : ax 1 e = place e 0 := rfl
lemma ax2 (e : Event) : ax 2 e = 0 := rfl
lemma cx0 : cx 0 = 0 := rfl
lemma cx1 : cx 1 = 0 := rfl
lemma cx2 : cx 2 = 1 := rfl
/-- its slopes added up -/
lemma Tx_div (F G F' G' : Al) (n : ℕ) (l : Fin 3) (e : Event) : ∑ i, Tx F G F' G' n i l i e = lo n e ((2 : ℝ) • F' + (6 : ℝ) • G + (2 * far2 e) • G') * zA l e := by
  simp only [lo_add, lo_smul]; rw [far_e, Fin.sum_univ_three]
  fin_cases l <;> simp [Tx, dQ1, dQ2, Q1, Q2, zA, ax0, ax1, ax2, cx0, cx1, cx2, Jx', axle] <;> ring
/-- its slopes along the way out -/
lemma Tx_out (F G F' G' : Al) (n : ℕ) (i l : Fin 3) (e : Event) : ∑ m, place e m * Tx F G F' G' n i l m e = lo n e (F + (2 * far2 e) • F') * Q1 i l e + lo n e ((3 : ℝ) • G + (2 * far2 e) • G') * Q2 i l e := by
  simp only [lo_add, lo_smul]; rw [far_e, Fin.sum_univ_three]
  fin_cases i <;> fin_cases l <;> simp [Tx, dQ1, dQ2, Q1, Q2, ax0, ax1, ax2, cx0, cx1, cx2, Jx', axle] <;> ring
/-- second slopes of the shear of the third power -/
noncomputable def ddQ (i l m : Fin 3) (e : Event) : ℝ := 2 * cx m * ((if i = m then 1 else 0) * ax l e + place e i * Jx' l m + (Jx' i m * place e l + ax i e * (if l = m then 1 else 0))) + 2 * place e 2 * ((if i = m then 1 else 0) * Jx' l m + Jx' i m * (if l = m then 1 else 0))
lemma dQ2_x (i l m : Fin 3) (e : Event) : HasD m.succ (dQ2 i l m) (ddQ i l m e) e := by
  have a := (hmul (sp_x m i e) (ax_x l m e)).add (hmul (ax_x i m e) (sp_x m l e))
  have b := (((ax_x l m e).cmul (if i = m then 1 else 0)).add ((sp_x m i e).cmul (Jx' l m))).add (((sp_x m l e).cmul (Jx' i m)).add ((ax_x i m e).cmul (if l = m then 1 else 0)))
  have c := (a.cmul (cx m)).add (hmul (z_x m e) b)
  have k : ∀ z, dQ2 i l m z = cx m * (place z i * ax l z + ax i z * place z l) + place z 2 * (((if i = m then 1 else 0) * ax l z + Jx' l m * place z i) + (Jx' i m * place z l + (if l = m then 1 else 0) * ax i z)) := fun z => by unfold dQ2; ring
  refine ⟨c.d.congr_of_eventuallyEq (.of_forall k), (D_near (.of_forall k) _).trans (c.v.trans ?_)⟩
  unfold ddQ; ring
section
variable {F G F1 G1 : ℝ → Al} {F2 G2 : Al} {e : Event} (h : place e ∉ Z0)
include h
/-- THE SECOND SLOPES ADDED UP -/
theorem T2_lap (hF : ∀ u ∈ Uo, HasDerivAt F (F1 u) u) (hG : ∀ u ∈ Uo, HasDerivAt G (G1 u) u) (hF1 : HasDerivAt F1 F2 (far2 e)) (hG1 : HasDerivAt G1 G2 (far2 e)) (n : ℕ) (i l : Fin 3) :
    ∑ m : Fin 3, D m.succ (D m.succ (T2 F G n i l)) e = lo n e ((10 : ℝ) • F1 (far2 e) + (4 * far2 e) • F2 + (2 : ℝ) • G (far2 e)) * Q1 i l e + lo n e ((18 : ℝ) • G1 (far2 e) + (4 * far2 e) • G2) * Q2 i l e := by
  have q := off_U.1 h; have h0 := off_0 h
  have v : ∀ m : Fin 3, D m.succ (D m.succ (T2 F G n i l)) e = lo n e (F1 (far2 e)) * (2 * place e m) * dQ1 i l m e + (lo n e (G (far2 e)) * ddQ i l m e + lo n e (G1 (far2 e)) * (2 * place e m) * dQ2 i l m e)
      + (lo n e (F1 (far2 e)) * (2 * Q1 i l e + 2 * place e m * dQ1 i l m e) + lo n e F2 * (2 * place e m) * (2 * place e m * Q1 i l e))
      + (lo n e (G1 (far2 e)) * (2 * Q2 i l e + 2 * place e m * dQ2 i l m e) + lo n e G2 * (2 * place e m) * (2 * place e m * Q2 i l e)) := fun m => by
    have nr : D m.succ (T2 F G n i l) =ᶠ[𝓝 e] fun z => Wv F (dQ1 i l m) n z + Wv G (dQ2 i l m) n z + (Wv F1 (fun e => 2 * (place e m * Q1 i l e)) n z + Wv G1 (fun e => 2 * (place e m * Q2 i l e)) n z) := by
      filter_upwards [off_near h] with z hz
      rw [(T2_d (hF _ (off_U.1 hz)) (hG _ (off_U.1 hz)) (off_0 hz) n i l m).v]; unfold Tx; simp only [Wv_lo]; ring
    have p1 : Pol 2 fun e => 2 * (place e m * Q1 i l e) := ((Pol.of_x m).mul (p_Q1 i l)).cmul 2
    have p2 : Pol 4 fun e => 2 * (place e m * Q2 i l e) := ((Pol.of_x m).mul (p_Q2 i l)).cmul 2
    have x := sp_x m m e; rw [ite_eq_left rfl] at x
    have d1 := ((hmul x (Q1_x i l m e)).cmul 2).v
    have d2 := ((hmul x (Q2_x i l m e)).cmul 2).v
    have a := ((Wv_D n (hF _ q) (p_dQ1 i l m) h0 m.succ).add (Wv_D n (hG _ q) (p_dQ2 i l m) h0 m.succ)).add ((Wv_D n hF1 p1 h0 m.succ).add (Wv_D n hG1 p2 h0 m.succ))
    rw [D_near nr, a.v]; simp only [Fin.cases_succ]
    rw [d1, d2, (dQ2_x i l m e).v, show D m.succ (dQ1 i l m) e = 0 from (HasD.const _).v]; unfold lo; ring
  simp only [v, lo_add, lo_smul]; rw [far_e, Fin.sum_univ_three]
  generalize lo n e (F1 _) = a1; generalize lo n e F2 = a2; generalize lo n e (G _) = b0; generalize lo n e (G1 _) = b1; generalize lo n e G2 = b2
  fin_cases i <;> fin_cases l <;> simp [ddQ, dQ1, dQ2, Q1, Q2, ax0, ax1, ax2, cx0, cx1, cx2, Jx', axle] <;> ring
end
/-! ### what is read of the wave -/
section
variable {e : Event} (h : place e ∉ Z0) (n : ℕ)
include h
lemma s_d (i l m : Fin 3) : HasD m.succ (fun z => (rip n).s z i l) (Tx (Vv (far2 e) 0) (Vv (far2 e) 1) (At (far2 e)) (K1 (far2 e)) n i l m e) e := T2_d (v0_d (off_U.1 h)) (v1_d (off_U.1 h)) (off_0 h) n i l m
lemma b_d (i m : Fin 3) : HasD m.succ (fun z => (rip n).b z i) (lo (n + 1) e (Vv (far2 e) 2) * dzA i m e + 2 * place e m * (lo (n + 1) e (Vv (far2 e) 3) * zA i e)) e := by
  have a := Wv_D (n + 1) (v2_d (off_U.1 h)) (p_zA i) (off_0 h) m.succ
  refine ⟨a.d, a.v.trans ?_⟩; simp only [Fin.cases_succ]; rw [(zA_x i m e).v]; unfold lo; ring
lemma b_sp : spread (rip n).b e = 0 := by
  unfold LCC9.spread; simp only [fun i => (b_d h n i i).v]; rw [Fin.sum_univ_three]
  simp [dzA, zA, ax0, ax1, ax2, cx0, cx1, cx2, Jx', axle]; ring
/-- the shear -/
theorem tw_e (i l : Fin 3) : twist (rip n) e i l = T2 (fun u => Vv u 0 - Vv u 2) (fun u => Vv u 1 - (2 : ℝ) • Vv u 3) (n + 1) i l e := by
  unfold twist; rw [b_sp h n, ((s_soft i l n).2.1 e).v, (b_d h n l i).v, (b_d h n i l).v]
  change T2 _ _ (n + 1) i l e - _ - _ + _ = _
  unfold T2; simp only [Wv_lo, lo_sub, lo_smul]
  generalize lo (n + 1) e (Vv _ 0) = a0; generalize lo (n + 1) e (Vv _ 1) = a1; generalize lo (n + 1) e (Vv _ 2) = a2; generalize lo (n + 1) e (Vv _ 3) = a3
  fin_cases i <;> fin_cases l <;> simp [LCC10.one, dzA, zA, Q1, Q2, ax0, ax1, ax2, cx0, cx1, cx2, Jx', axle] <;> ring
/-- how matter goes across the names -/
theorem gt_e (j : Fin 2) (i : Fin 3) : gait (rip n) j e i = lo (n + 1) e (Xi j (far2 e) + Vv (far2 e) 2) * zA i e := by
  change D 0 (offZ (Wv (Xi j) (zA i) n)) e + Wv (fun u => Vv u 2) (zA i) (n + 1) e = _
  rw [offZ_t n (cd_Xi j) (p_zA i) e, offZ_o h, Wv_lo, Wv_lo, lo_add]; ring
end
end LCC17
