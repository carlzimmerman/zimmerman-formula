import LCC17_Field
import LCC16_S1
/-! The wave, written down as a small ripple of LCC14's kind, and that it is as smooth as a ripple should be. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near)
open LCC9 (grad spread dir)
open LCC10 (hmul Shape)
/-! ### three shapes -/
/-- the third axis -/
def cx (i : Fin 3) : ℝ := if i = 2 then 1 else 0
/-- turning shears: the first grows with the distance, the second with its third power -/
noncomputable def Q1 (i j : Fin 3) (e : Event) : ℝ := cx i * ax j e + ax i e * cx j
noncomputable def Q2 (i j : Fin 3) (e : Event) : ℝ := place e 2 * (place e i * ax j e + ax i e * place e j)
noncomputable def zA (i : Fin 3) (e : Event) : ℝ := place e 2 * ax i e
noncomputable def dQ1 (i j m : Fin 3) (_ : Event) : ℝ := cx i * Jx' j m + Jx' i m * cx j
noncomputable def dQ2 (i j m : Fin 3) (e : Event) : ℝ := cx m * (place e i * ax j e + ax i e * place e j) + place e 2 * ((if i = m then 1 else 0) * ax j e + place e i * Jx' j m + (Jx' i m * place e j + ax i e * (if j = m then 1 else 0)))
noncomputable def dzA (i m : Fin 3) (e : Event) : ℝ := cx m * ax i e + place e 2 * Jx' i m
section
variable (i j m : Fin 3) (e : Event)
lemma z_x : HasD m.succ (fun z => place z 2) (cx m) e := by
  have := sp_x m 2 e; unfold cx; simpa only [eq_comm] using this
lemma Q1_x : HasD m.succ (Q1 i j) (dQ1 i j m e) e := by
  have := ((ax_x j m e).cmul (cx i)).add ((ax_x i m e).cmul (cx j))
  refine ⟨this.d.congr_of_eventuallyEq (.of_forall fun z => by unfold Q1; ring), (D_near (.of_forall fun z => by unfold Q1; ring) _).trans (this.v.trans ?_)⟩
  unfold dQ1; ring
lemma Q2_x : HasD m.succ (Q2 i j) (dQ2 i j m e) e := by
  have := hmul (z_x m e) ((hmul (sp_x m i e) (ax_x j m e)).add (hmul (ax_x i m e) (sp_x m j e)))
  refine ⟨this.d, this.v.trans ?_⟩; unfold dQ2; ring
lemma zA_x : HasD m.succ (zA i) (dzA i m e) e := by
  have := hmul (z_x m e) (ax_x i m e); refine ⟨this.d, this.v.trans ?_⟩; unfold dzA; ring
end
lemma p_ax (l : Fin 3) : Pol 1 (ax l) := by
  fin_cases l
  · exact ((Pol.of_x 1).cmul (-1)).congr fun e => show -(e 2) = -1 * e 2 by ring
  · exact (Pol.of_x 0).congr fun e => rfl
  · refine ((Pol.of_x 0).cmul 0).congr fun e => ?_; change (0 : ℝ) = 0 * _; ring
lemma p_Q1 (i j : Fin 3) : Pol 1 (Q1 i j) := (((p_ax j).cmul (cx i)).add ((p_ax i).cmul (cx j))).congr fun e => by unfold Q1; ring
lemma p_sh (i j : Fin 3) : Pol 2 fun e => place e i * ax j e + ax i e * place e j := ((Pol.of_x i).mul (p_ax j)).add ((p_ax i).mul (.of_x j))
lemma p_Q2 (i j : Fin 3) : Pol 3 (Q2 i j) := (Pol.of_x 2).mul (p_sh i j)
lemma p_zA (i : Fin 3) : Pol 2 (zA i) := (Pol.of_x 2).mul (p_ax i)
lemma p_dQ1 (i j m : Fin 3) : Pol 0 (dQ1 i j m) := .const _
lemma p_dQ2 (i j m : Fin 3) : Pol 2 (dQ2 i j m) := by
  have a := (p_sh i j).cmul (cx m)
  have b := (Pol.of_x 2).mul ((((p_ax j).cmul (if i = m then 1 else 0)).add ((Pol.of_x i).cmul (Jx' j m))).add (((Pol.of_x j).cmul (Jx' i m)).add ((p_ax i).cmul (if j = m then 1 else 0))))
  exact (a.add b).congr fun e => by unfold dQ2; ring
lemma p_dzA (i m : Fin 3) : Pol 1 (dzA i m) := (((p_ax i).cmul (cx m)).add ((Pol.of_x 2).cmul (Jx' i m))).congr fun e => by unfold dzA; ring
lemma p_far : Pol 2 far2 := by
  refine (((Pol.of_x 0).mul (.of_x 0)).add (((Pol.of_x 1).mul (.of_x 1)).add ((Pol.of_x 2).mul (.of_x 2)))).congr fun e => ?_
  unfold far2; rw [LCC16.nsq, Fin.sum_univ_three]; ring
/-! ### the fields -/
/-- where the push is on, the ripple of its flux; and how far matter of kind j is moved -/
noncomputable def Pw (u : ℝ) : Al := pp u • (Vv u 0 + u • Vv u 1)
noncomputable def Xi (j : Fin 2) (u : ℝ) : Al := -(Wa * Wa * (Iv (ka j u) * Vv u 2))
/-- nothing on the edges, where these two may jump -/
noncomputable def offZ (F : Event → ℝ) (e : Event) : ℝ := open Classical in if place e ∈ Z0 then 0 else F e
/-- THE WAVE, and all its rates in time: n = 0 is the wave, n + 1 is how fast n changes -/
noncomputable def rip (n : ℕ) : Rip 2 where
  a _ := 0
  d _ := 0
  s e i j := Wv (fun u => Vv u 0) (Q1 i j) n e + Wv (fun u => Vv u 1) (Q2 i j) n e
  b e := WithLp.toLp 2 fun i => Wv (fun u => Vv u 2) (zA i) (n + 1) e
  l _ := 0
  u _ := 0
  p e := WithLp.toLp 2 fun i => offZ (Wv Pw (zA i) n) e
  x j e := WithLp.toLp 2 fun i => offZ (Wv (Xi j) (zA i) n) e
lemma offZ_o {F : Event → ℝ} {e : Event} (h : place e ∉ Z0) : offZ F e = F e := ite_eq_right h
lemma offZ_i {F : Event → ℝ} {e : Event} (h : place e ∈ Z0) : offZ F e = 0 := ite_eq_left h
lemma off_near {e : Event} (h : place e ∉ Z0) : ∀ᶠ z in 𝓝 e, place z ∉ Z0 := (Z0_cl.isOpen_compl.preimage pl_ct).mem_nhds h
section
variable {V : ℝ → Al} {P : Event → ℝ} {d : ℕ}
/-- a field that may jump at the edges -/
lemma offZ_jump (n : ℕ) (hV : Bn V) (cV : ∀ u ∈ Uo, ContDiffAt ℝ ∞ V u) (hP : Pol (d + 1) P) : Jump Z0 univ (offZ (Wv V P n)) := by
  refine ⟨fun e _ hz => ?_, fun C _ hC => ?_⟩
  · refine ContDiffAt.congr_of_eventuallyEq ((qw_cd n (cV _ (off_U.1 hz))).mul (hP.cd e (off_0 hz))) ?_
    filter_upwards [off_near hz] with z hz; exact offZ_o hz
  · obtain ⟨R, hR⟩ := hC.isBounded.exists_norm_le
    obtain ⟨B, B0, hB⟩ := Wv_b n hV hP (√3 * R)
    refine ⟨B * |√3 * R|, fun e he => ?_⟩
    by_cases hz : place e ∈ Z0
    · rw [offZ_i hz]; simp; positivity
    · have r : ‖place e‖ ≤ √3 * R := by
        rw [EuclideanSpace.norm_eq]
        have : ∑ i, ‖place e i‖ ^ 2 ≤ 3 * R ^ 2 := by
          refine (Finset.sum_le_sum fun i _ => pow_le_pow_left₀ (norm_nonneg _) ((norm_le_pi_norm e i.succ).trans (hR e he)) 2).trans ?_; simp
        refine (Real.sqrt_le_sqrt this).trans ?_
        have R0 : 0 ≤ R := (norm_nonneg _).trans (hR e he)
        rw [Real.sqrt_mul (by norm_num), Real.sqrt_sq R0]
      rw [offZ_o hz]; exact (hB e r).trans (mul_le_mul_of_nonneg_left (r.trans (le_abs_self _)) B0)
/-- how fast it changes, also on the edges -/
lemma offZ_t (n : ℕ) (cV : ∀ u ∈ Uo, ContDiffAt ℝ ∞ V u) (hP : Pol d P) (e : Event) : D 0 (offZ (Wv V P n)) e = offZ (Wv V P (n + 1)) e := by
  by_cases hz : place e ∈ Z0
  · rw [offZ_i hz]
    by_cases q : DifferentiableAt ℝ (offZ (Wv V P n)) e
    · have l : HasDerivAt (fun s : ℝ => e + s • (Pi.single 0 1 : Event)) (Pi.single 0 1) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single 0 1 : Event)).const_add e
      have b := HasFDerivAt.comp_hasDerivAt (l := offZ (Wv V P n)) (f := fun s : ℝ => e + s • (Pi.single 0 1 : Event)) (0 : ℝ) (by simpa using q.hasFDerivAt) l
      have k : (offZ (Wv V P n) ∘ fun s : ℝ => e + s • (Pi.single 0 1 : Event)) = fun _ => 0 := funext fun s => offZ_i (by
        have : place (e + s • (Pi.single 0 1 : Event)) = place e := by ext i; change e i.succ + s * (Pi.single 0 1 : Event) i.succ = e i.succ; simp
        rwa [this])
      rw [k] at b; exact b.unique (hasDerivAt_const _ _)
    · unfold LCC2.D; rw [fderiv_zero_of_not_differentiableAt q]; rfl
  · rw [offZ_o hz, D_near (F := Wv V P n) ((off_near hz).mono fun z hz => offZ_o hz)]
    have h := off_U.1 hz
    exact (Wv_D n ((cV _ h).differentiableAt (by simp)).hasDerivAt hP (off_0 hz) 0).v
end
/-! ### smooth enough -/
lemma cd_pp {u : ℝ} (h : u ∈ Uo) : ContDiffAt ℝ ∞ pp u := pp_cd (off1 h.2 (le_of_lt h.1)) (off4 h.2 (le_of_lt h.1))
lemma mild_pp : Mild pp := ⟨fun u _ => pp_lat u, fun _ h => cd_pp h⟩
lemma tame_Pw : Tame Pw := .smul mild_pp tame_T
lemma cd_Iv (j : Fin 2) {u : ℝ} (q : u ∈ Uo) : ContDiffAt ℝ ∞ (fun u => Iv (ka j u)) u := by
  have a : ContDiffAt ℝ ∞ (fun u => Wa * Wa - ka j u • (1 : Al)) u := contDiffAt_const.sub ((c_ka q.2 q.1 j).smul contDiffAt_const)
  exact ContDiffAt.comp (g := Ring.inverse) u (contDiffAt_ringInverse ℝ (n := ∞) (Iv_u (ka_b j q.1)).1.unit) a
lemma cd_Xi (j : Fin 2) : ∀ u ∈ Uo, ContDiffAt ℝ ∞ (Xi j) u := fun _ q => cng (ckm _ (cml (cd_Iv j q) ((tame_v 2).cd _ q)))
lemma Iv_b (j : Fin 2) {u : ℝ} (h : 0 < u) (w : Iw) : 0 < Iv (ka j u) w ∧ Iv (ka j u) w ≤ 2 := by
  have k := wk (w := w) w.2 j h
  rw [(Iv_u (ka_b j h)).2]; exact ⟨by positivity, by rw [div_le_iff₀ (by linarith)]; linarith⟩
lemma bn_Iv (j : Fin 2) : Bn fun u => Iv (ka j u) := .of 2 fun u hu => (ContinuousMap.norm_le _ zero_le_two).2 fun w => by
  rw [Real.norm_eq_abs, abs_of_pos (Iv_b j hu w).1]; exact (Iv_b j hu w).2
lemma bn_Xi (j : Fin 2) : Bn (Xi j) := ((Bn.const _).mul ((bn_Iv j).mul (bn_V 2))).neg
section
variable {E E' : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F G : Event → E} {Z : Set Space}
lemma soft_add (h : Soft Z univ F) (h' : Soft Z univ G) : Soft Z univ fun e => F e + G e := by
  have o := isOpen_univ (X := ℝ)
  refine .of o (fun e he hz => (h.1 e he hz).add (h'.1 e he hz)) (fun e he => (h.2.1 e he).fun_add (h'.2.1 e he)) fun e he => ?_
  exact ((h.slat o he).add (h'.slat o he)).congr (.of_forall fun y => fderiv_fun_add (h.2.1 y trivial) (h'.2.1 y trivial))
lemma soft_sum {ι : Type*} (S : Finset ι) {F : ι → Event → E} (h : ∀ i, Soft Z univ (F i)) : Soft Z univ fun e => ∑ i ∈ S, F i e := by
  classical
  induction S using Finset.induction_on with
  | empty => simpa using s00 (F := E) (isOpen_univ (X := ℝ))
  | insert i S hi ih => simp only [Finset.sum_insert hi]; exact soft_add (h i) ih
lemma soft_sh {F : Event → Shape} (h : ∀ i j, Soft Z univ fun e => F e i j) : Soft Z univ F := by
  have k : F = fun e => ∑ i, ∑ j, (ContinuousLinearMap.single ℝ (fun _ : Fin 3 => Fin 3 → ℝ) i).comp (ContinuousLinearMap.single ℝ (fun _ : Fin 3 => ℝ) j) (F e i j) := funext fun e => by
    funext a b; simp only [Finset.sum_apply, ContinuousLinearMap.comp_apply, ContinuousLinearMap.single_apply]
    rw [Finset.sum_eq_single a (fun i _ hi => Finset.sum_eq_zero fun j _ => by rw [Pi.single_eq_of_ne hi.symm]; rfl) (by simp), Finset.sum_eq_single b (fun j _ hj => by rw [Pi.single_eq_same, Pi.single_eq_of_ne hj.symm]) (by simp), Pi.single_eq_same, Pi.single_eq_same]
  rw [k]; exact soft_sum _ fun i => soft_sum _ fun j => (h i j).clm isOpen_univ _
lemma soft_vec {F : Event → Space} (h : ∀ i, Soft Z univ fun e => F e i) : Soft Z univ F := by
  have k : F = fun e => ∑ i, ((ContinuousLinearMap.id ℝ ℝ).smulRight (EuclideanSpace.single i (1 : ℝ) : Space)) (F e i) := funext fun e => by
    ext a; simp [Pi.single_apply]
  rw [k]; exact soft_sum _ fun i => (h i).clm isOpen_univ _
lemma jump_vec {F : Fin 3 → Event → ℝ} (h : ∀ i, Jump Z univ (F i)) : Jump Z univ fun e => (WithLp.toLp 2 fun i => F i e : Space) := by
  refine ⟨fun e he hz => (contDiffAt_piLp 2).2 fun i => (h i).1 e he hz, fun C hC cC => ?_⟩
  choose B hB using fun i => (h i).2 C hC cC
  refine ⟨∑ i, B i, fun e he => (EuclideanSpace.norm_eq _).trans_le ?_⟩
  refine (Real.sqrt_le_sqrt (Finset.sum_sq_le_sq_sum_of_nonneg fun i _ => norm_nonneg _)).trans ?_
  rw [Real.sqrt_sq (Finset.sum_nonneg fun i _ => norm_nonneg _)]; exact Finset.sum_le_sum fun i _ => hB i e he
end
/-! ### its shape -/
lemma dfar (m : Fin 3) (e : Event) : D m.succ far2 e = 2 * place e m := (far2_D m e).v
/-- near the middle: a part that runs with the distance, and one of its third power -/
lemma w0_split (i j : Fin 3) (n : ℕ) (e : Event) : Wv (fun u => Vv u 0) (Q1 i j) n e = sw (Tn n (e 0) * A0) * Q1 i j e + Wv Ah (fun e => far2 e * Q1 i j e) n e := by
  rcases eq_or_ne (place e) 0 with k | k
  · obtain ⟨C, _, hC, -⟩ := (p_Q1 i j).bd
    have z : Q1 i j e = 0 := abs_nonpos_iff.1 ((hC e).trans (by simp [k]))
    unfold Wv; simp only [z, mul_zero, add_zero]
  · unfold Wv; simp only [Ah_e (far0 k)]; rw [mul_add, map_add, mul_smul_comm, map_smul, smul_eq_mul]; ring
lemma Vu {u : ℝ} (q : u ∈ Uo) (g : Al) : g = u⁻¹ • (u • g) := uu q.1 g
theorem s_soft (i j : Fin 3) (n : ℕ) : Soft Z0 univ (fun e => (rip n).s e i j) ∧ (∀ e, HasD 0 (fun e => (rip n).s e i j) ((rip (n + 1)).s e i j) e) ∧
    ∀ m e, HasD m.succ (fun e => (rip n).s e i j) (sw (Tn n (e 0) * A0) * dQ1 i j m e + (Wv Ah (fun e => 2 * place e m * Q1 i j e + far2 e * dQ1 i j m e) n e + Wv (fun u => At u - Ah u) (fun e => 2 * (place e m * (far2 e * Q1 i j e)) / far2 e) n e)
      + (Wv (fun u => Vv u 1) (dQ2 i j m) n e + Wv Kh (fun e => 2 * (place e m * Q2 i j e) / far2 e) n e)) e := by
  have q1 : ContDiff ℝ ∞ (Q1 i j) := by unfold Q1; exact (contDiff_const.mul (ax_cd j)).add ((ax_cd i).mul contDiff_const)
  have tc : ∀ n, ContDiff ℝ ∞ fun e : Event => sw (Tn n (e 0) * A0) := fun n => sw.contDiff.comp (((Tn_cd n).comp (by fun_prop : ContDiff ℝ ∞ fun e : Event => e 0)).mul contDiff_const)
  have a : Soft Z0 univ fun e : Event => sw (Tn n (e 0) * A0) * Q1 i j e := Soft.sm isOpen_univ ((tc n).mul q1)
  have pf : Pol 3 fun e => far2 e * Q1 i j e := p_far.mul (p_Q1 i j)
  have b := Wv_soft (d := 1) (V := Ah) (V' := fun u => At u - Ah u) (P := fun e => far2 e * Q1 i j e) (dP := fun m e => 2 * place e m * Q1 i j e + far2 e * dQ1 i j m e) n tame_Ah (tame_At.sub tame_Ah) (fun u q => Ah_d q) pf
    (fun m => (((Pol.of_x m).cmul 2).mul (p_Q1 i j)).add (p_far.mul (p_dQ1 i j m))) (fun m e => by
      rw [(hmul (far2_D m e) (Q1_x i j m e)).v]; ring)
  have c := Wv_soft (d := 1) (V := fun u => Vv u 1) (V' := Kh) (P := Q2 i j) (dP := dQ2 i j) n (tame_v 1) tame_Kh (fun u q => (Vv_di q 1).congr_deriv (by
      change (-(2 * u)⁻¹) • _ = u⁻¹ • ((-(1 / 2) : ℝ) • _); rw [smul_smul]; congr 1; field_simp)) (p_Q2 i j) (p_dQ2 i j) fun m e => (Q2_x i j m e).v
  have f : ∀ n, (fun e => (rip n).s e i j) = fun e => sw (Tn n (e 0) * A0) * Q1 i j e + Wv Ah (fun e => far2 e * Q1 i j e) n e + Wv (fun u => Vv u 1) (Q2 i j) n e := fun n => funext fun e => by
    change Wv _ _ n e + _ = _; rw [w0_split]
  refine ⟨by rw [f]; exact soft_add (soft_add a b.1) c.1, fun e => ?_, fun m e => ?_⟩
  swap
  · have x := qw_D (e := e) (V := fun _ => A0) n (hasDerivAt_const (far2 e) A0) m.succ
    have := ((hmul x (Q1_x i j m e)).add (b.2.2 m e)).add (c.2.2 m e)
    rw [f]; refine ⟨this.d, this.v.trans ?_⟩; simp only [Fin.cases_succ, mul_zero, map_zero, zero_mul, add_zero, zero_add]
  have t : HasD 0 (fun e : Event => sw (Tn n (e 0) * A0) * Q1 i j e) (sw (Tn (n + 1) (e 0) * A0) * Q1 i j e) e := by
    have x := qw_D (e := e) (V := fun _ => A0) n (hasDerivAt_const (far2 e) A0) 0
    have y : HasD 0 (Q1 i j) 0 e := by
      have := ((ax_t j e).cmul (cx i)).add ((ax_t i e).cmul (cx j))
      exact ⟨this.d.congr_of_eventuallyEq (.of_forall fun z => by unfold Q1; ring), (D_near (.of_forall fun z => by unfold Q1; ring) _).trans (this.v.trans (by ring))⟩
    have := hmul x y; refine ⟨this.d, this.v.trans ?_⟩; simp only [Fin.cases_zero]; ring
  have := (t.add (b.2.1 e)).add (c.2.1 e)
  rw [f]; refine ⟨this.d, this.v.trans ?_⟩; exact (congrFun (f (n + 1)) e).symm
theorem b_soft (i : Fin 3) (n : ℕ) : Soft Z0 univ (fun e => (rip n).b e i) ∧ (∀ e, HasD 0 (fun e => (rip n).b e i) ((rip (n + 1)).b e i) e) ∧
    ∀ m e, HasD m.succ (fun e => (rip n).b e i) (Wv (fun u => Vv u 2) (dzA i m) (n + 1) e + Wv (fun u => u • Vv u 3) (fun e => 2 * (place e m * zA i e) / far2 e) (n + 1) e) e :=
  Wv_soft (d := 0) (n + 1) (tame_v 2) (.smul .id (tame_v 3)) (fun u q => (Vv_di q 2).congr_deriv (Vu q _)) (p_zA i) (p_dzA i) fun m e => (zA_x i m e).v
/-- how fast the wave changes is the next of its kind -/
theorem rip_rate (n : ℕ) : LCC14.rate (rip n) = rip (n + 1) := by
  unfold LCC14.rate
  have hs : (fun e i j => D 0 (fun z => (rip n).s z i j) e) = (rip (n + 1)).s := funext fun e => funext fun i => funext fun j => ((s_soft i j n).2.1 e).v
  have hb : (fun e => (WithLp.toLp 2 fun i => D 0 (fun z => (rip n).b z i) e : Space)) = (rip (n + 1)).b := funext fun e => by ext i; exact ((b_soft i n).2.1 e).v
  have hp : (fun e => (WithLp.toLp 2 fun i => D 0 (fun z => (rip n).p z i) e : Space)) = (rip (n + 1)).p := funext fun e => by ext i; exact offZ_t n tame_Pw.cd (p_zA i) e
  have hx : (fun (j : Fin 2) e => (WithLp.toLp 2 fun i => D 0 (fun z => (rip n).x j z i) e : Space)) = (rip (n + 1)).x := funext fun j => funext fun e => by ext i; exact offZ_t n (cd_Xi j) (p_zA i) e
  have hl : (fun e => (WithLp.toLp 2 fun i => D 0 (fun z => (rip n).l z i) e : Space)) = (rip (n + 1)).l := funext fun e => by ext i; exact D00 0
  rw [hs, hb, hp, hx, hl, show ebb (rip n).a = (rip (n + 1)).a from ebb0, show ebb (rip n).d = (rip (n + 1)).d from ebb0, show ebb (rip n).u = (rip (n + 1)).u from ebb0]
theorem rip_fair (n : ℕ) : Fair Z0 univ (rip n) where
  a := k00 isOpen_univ
  d := k00 isOpen_univ
  s := soft_sh fun i j => (s_soft i j n).1
  b := soft_vec fun i => (b_soft i n).1
  l := s00 isOpen_univ
  u := k00 isOpen_univ
  p := jump_vec fun i => offZ_jump (d := 1) n tame_Pw.b0 tame_Pw.cd (p_zA i)
  x j := jump_vec fun i => offZ_jump (d := 1) n (bn_Xi j) (cd_Xi j) (p_zA i)
  v j := by
    have : (fun e => (WithLp.toLp 2 fun i => D 0 (fun z => (rip n).x j z i) e : Space)) = (rip (n + 1)).x j := congrFun (congrArg Rip.x (rip_rate n)) j
    rw [this]; exact jump_vec fun i => offZ_jump (d := 1) (n + 1) (bn_Xi j) (cd_Xi j) (p_zA i)
  sym e _ i j := by
    have a : Q1 i j = Q1 j i := funext fun e => by unfold Q1; ring
    have b : Q2 i j = Q2 j i := funext fun e => by unfold Q2; ring
    change Wv _ (Q1 i j) n e + Wv _ (Q2 i j) n e = Wv _ (Q1 j i) n e + Wv _ (Q2 j i) n e; rw [a, b]
  even e _ := by
    change ∑ i, (sw _ * Q1 i i e + sw _ * Q2 i i e) = 0
    rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    have a : ∑ i, Q1 i i e = 0 := by simp only [Fin.sum_univ_three, Q1]; simp [cx, ax]
    have b : ∑ i, Q2 i i e = 0 := by
      have o := ax_out e; rw [Fin.sum_univ_three] at o ⊢; unfold Q2; linear_combination 2 * place e 2 * o
    rw [a, b]; ring
end LCC17
