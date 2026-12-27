import LCC15_Drift5
/-! For every bounded change of the time-space parts the first change of the action is zero; and what that says on a slice. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC15.Drift
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near)
open LCC9 (spread Glued cube)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

/-- what matter's momentum meets of the shift -/
noncomputable def feels (K : Fin k → Kind) (S : Story k) (ξ : Fin 3 → Event → ℝ) (j : Fin k) (e : Event) : ℝ := (K j).M (place e) * ∑ i, S.mom j e i * ξ i (spot (S.F.v j) e)
/-- where a change of the time-space parts is felt -/
lemma felt_cross (hA : 0 < A) (M : Motion w K J A S) {η : Event → Fin 3 → ℝ} (hη : LCC3.Bump J η) :
    ∃ C : Set Event, IsCompact C ∧ (∀ e ∈ C, e 0 ∈ J) ∧ ∀ e, e ∉ C → (η =ᶠ[𝓝 e] fun _ => 0) ∧ ∀ j, η (spot (S.F.v j) e) = 0 := by
  have b := bump_map (J := J) (p := fun x : Fin 3 → ℝ => (((0, fun i _ => x i), 0, 0, 0) : Fld)) (by fun_prop) rfl hη
  obtain ⟨C, cC, CJ, C0⟩ := felt hA M b
  have back : ∀ x : Fin 3 → ℝ, (((0, fun i _ => x i), 0, 0, 0) : Fld) = 0 → x = 0 := fun x h => by
    funext i; exact congrFun (congrFun (congrArg (fun y : Fld => y.1.2) h) i) 0
  exact ⟨C, cC, CJ, fun e he => ⟨(C0 e he).1.mono fun z hz => back _ hz, fun j => back _ ((C0 e he).2 j)⟩⟩

section one
variable (oJ : IsOpen J) (hK : Stuff K A) (M : Motion w K J A S)
include oJ hK M
/-- the action's first change with every bounded change of the time-space parts is zero -/
theorem zero_cross {η : Event → Fin 3 → ℝ} (hη : LCC3.Bump J η) {C : Set Event} (cC : IsCompact C) (CJ : ∀ e ∈ C, e 0 ∈ J) (C0 : ∀ e, e ∉ C → (η =ᶠ[𝓝 e] fun _ => 0) ∧ ∀ j, η (spot (S.F.v j) e) = 0) :
    ∫ e in C, (start w S (xi S η) e + ∑ j, feels K S (xi S η) j e) = 0 := by
  have η1 : ∀ e, ContDiffAt ℝ 1 η e := fun e => hη.1.contDiffAt.of_le (by simp)
  have x1 : ∀ i e, e 0 ∈ J → ContDiffAt ℝ 1 (xi S η i) e := fun i e he => xi_c1 M η1 he i
  have own : ∀ e j, (S.N (spot (S.F.v j) e) ^ 2 - LCC13.sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e)).sqrt = S.own j e := fun e j => rfl
  have v := LCC3.under (μ := (MeasureTheory.MeasureSpace.volume : Measure Event)) (G := fun z : ℝ × (Dat × (Fin k → Dam)) => Gs (z.1, z.2.1) - ∑ j, Gm1 (z.1, z.2.2 j)) (q := fun e => (dat w S (xi S η) e, fun j => dam K S (xi S η) j e))
    (f := fun s e => LCC11.dens w K { S.F with g := fun z => S.F.g z + s • cross (η z) } S.l e - LCC11.dens w K S.F S.l e) (c := fun e => start w S (xi S η) e + ∑ j, feels K S (xi S η) j e) cC
    (fun e he => ((dat_ca M (CJ e he) fun i => x1 i e (CJ e he)).prodMk (continuousAt_pi.2 fun j => dam_ca M hK x1 (CJ e he) j)).continuousWithinAt)
    (fun e he => by
      have eJ := CJ e he
      refine ContDiffAt.sub ?_ (ContDiffAt.sum fun j _ => ?_)
      · exact ContDiffAt.comp (g := Gs) (f := fun z : ℝ × (Dat × (Fin k → Dam)) => (z.1, z.2.1)) _ (Gs_cd (M.N.2 e eJ)) (by fun_prop)
      · exact ContDiffAt.comp (g := Gm1) (f := fun z : ℝ × (Dat × (Fin k → Dam)) => (z.1, z.2.2 j)) _ (Gm_cd (M.N.2 (spot (S.F.v j) e) eJ) (Real.sqrt_pos.1 (own_pos M eJ j))) (by fun_prop))
    (fun s e he => by
      have z := dens_cross (w := w) (K := K) M oJ η1 (CJ e he) 0
      have g0 : (fun z => S.F.g z + (0 : ℝ) • cross (η z)) = S.F.g := funext fun z => by rw [zero_smul, add_zero]
      rw [g0] at z
      show _ - LCC11.dens w K S.F S.l e = _
      rw [dens_cross (w := w) (K := K) M oJ η1 (CJ e he) s]
      exact congrArg (fun y => _ - y) z)
    (fun s e he => by show _ - _ = _; rw [far_cross w K (C0 e he).1 (C0 e he).2 s, sub_self])
    (fun e he => by
      have eJ := CJ e he
      refine ((start_is M oJ (xi S η) eJ).sub (HasDerivAt.fun_sum fun j _ => Gm_line (M.N.2 (spot (S.F.v j) e) eJ) (Real.sqrt_pos.1 (own_pos M eJ j)) _ _ _ _)).congr_deriv ?_
      rw [Finset.sum_neg_distrib, sub_neg_eq_add]; congr 1
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [own]; unfold feels Story.mom; congr 1
      simp only [Fin.sum_univ_three]; ring)
  have sy : ∀ e, (cross (η e)).IsSymm := fun e => by
    refine Matrix.IsSymm.ext fun a b => ?_
    refine Fin.cases (Fin.cases rfl (fun j => rfl) b) (fun i => Fin.cases rfl (fun j => rfl) b) a
  have P : ∀ p : (Fin 3 → ℝ) → ℝ, ContDiff ℝ ∞ p → p 0 = 0 → LCC3.Bump J fun e => p (η e) := fun p hp h0 => bump_map hp h0 hη
  have h := M.obeys.metric (fun e => cross (η e)) sy fun a b => by
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · exact P (fun _ => 0) contDiff_const rfl
    · exact P (fun x => x j) (by fun_prop) rfl
    · exact P (fun x => x i) (by fun_prop) rfl
    · exact P (fun _ => 0) contDiff_const rfl
  exact v.unique h

/-! ### as sums over the covector and its slopes -/
omit oJ hK M in
/-- a functional told by three numbers -/
lemma lin_apply (a : Fin 3 → ℝ) (x : Fin 3 → ℝ) : (∑ l, a l • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) l) x = ∑ l, a l * x l := by
  simp [sum_apply]
omit oJ hK M in
lemma lin_ca {a : Event → Fin 3 → ℝ} {e : Event} (h : ∀ l, ContinuousAt (fun z => a z l) e) : ContinuousAt (fun z => ∑ l, a z l • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) l) e :=
  tendsto_finsetSum _ fun l _ => (h l).smul continuousAt_const
end one
noncomputable def ca (w : Law) (S : Story k) (e : Event) (j : Fin 3) : ℝ := ∑ i, al w S e i * S.q e i j + ∑ c, ∑ i, be w S e c i * D c (fun z => S.q z i j) e
noncomputable def cb (w : Law) (S : Story k) (c : Fin 4) (e : Event) (j : Fin 3) : ℝ := ∑ i, be w S e c i * S.q e i j
noncomputable def cc (K : Fin k → Kind) (S : Story k) (m : Fin k) (e : Event) (j : Fin 3) : ℝ := -((K m).M (place e) * ∑ i, S.mom m e i * S.q (spot (S.F.v m) e) i j)
section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S)
include M
lemma xi_D {η : Event → Fin 3 → ℝ} {e : Event} (he : e 0 ∈ J) (hη : ContDiffAt ℝ 1 η e) (c : Fin 4) (i : Fin 3) :
    D c (xi S η i) e = ∑ j, (D c (fun z => S.q z i j) e * η e j + S.q e i j * fderiv ℝ η e (Pi.single c 1) j) := by
  have h := HasD.sum (c := c) Finset.univ fun j : Fin 3 => hmul (hof (c := c) ((q_c2 M he i j).differentiableAt (by simp))) (hof (c := c) ((contDiffAt_pi.1 hη j).differentiableAt (by simp)))
  refine h.v.trans (Finset.sum_congr rfl fun j _ => ?_)
  have p : D c (fun z => η z j) e = fderiv ℝ η e (Pi.single c 1) j := by
    have := fderiv_pi (𝕜 := ℝ) (φ := fun j z => η z j) (x := e) fun j => (contDiffAt_pi.1 hη j).differentiableAt (by simp)
    exact (congrFun (congrArg (fun L => L (Pi.single c 1)) this) j).symm
  rw [p]; ring
lemma start_lin {η : Event → Fin 3 → ℝ} {e : Event} (he : e 0 ∈ J) (hη : ContDiffAt ℝ 1 η e) :
    ∑ l, ca w S e l * η e l + ∑ c, ∑ l, cb w S c e l * fderiv ℝ η e (Pi.single c 1) l = start w S (xi S η) e := by
  rw [start_eq]; simp only [xi_D M he hη]
  have a : ∑ l, ca w S e l * η e l = ∑ l, al w S e l * xi S η l e + ∑ c, ∑ i, be w S e c i * ∑ j, D c (fun z => S.q z i j) e * η e j := by
    unfold ca xi; simp only [Fin.sum_univ_three, Fin.sum_univ_four]; ring
  have b : ∀ c, ∑ l, cb w S c e l * fderiv ℝ η e (Pi.single c 1) l = ∑ i, be w S e c i * ∑ j, S.q e i j * fderiv ℝ η e (Pi.single c 1) j := fun c => by
    unfold cb; simp only [Fin.sum_univ_three]; ring
  simp only [a, b, Finset.sum_add_distrib, mul_add]; ring
omit M in
lemma feels_lin (η : Event → Fin 3 → ℝ) (j : Fin k) (e : Event) : ∑ l, cc K S j e l * η (spot (S.F.v j) e) l = -feels K S (xi S η) j e := by
  unfold cc feels xi; simp only [Fin.sum_univ_three]; ring

lemma fo_c2 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 2 (fo S) e := (root_c2 M he).div (M.n2 he) (M.N.2 e he).ne'
lemma tt_ca {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : ContinuousAt (fun z => tt S z i j) e :=
  ContinuousAt.sub (tendsto_finsetSum _ fun l _ => (mb_c1 M he i l).continuousAt.mul (q_c2 M he l j).continuousAt) ((grow_c1 M he).continuousAt.mul (q_c2 M he i j).continuousAt)
lemma al_ca {e : Event} (he : e 0 ∈ J) (l : Fin 3) : ContinuousAt (fun z => al w S z l) e :=
  ((continuousAt_const.mul (root_c2 M he).continuousAt).mul (tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (tt_ca M he i j).mul (sD_c1 M he l.succ i j).continuousAt)).neg
lemma be_ca {e : Event} (he : e 0 ∈ J) (c : Fin 4) (l : Fin 3) : ContinuousAt (fun z => be w S z c l) e := by
  have f : ∀ c, ContinuousAt (D c (fo S)) e := fun c => (D_c1 (fo_c2 M he) c).continuousAt
  refine Fin.cases ?_ (fun m => ?_) c
  · exact continuousAt_const.mul (f _)
  · refine (continuousAt_const.mul (ContinuousAt.add ((root_c2 M he).continuousAt.mul (tendsto_finsetSum _ fun j _ => ((tt_ca M he m j).mul (M.h2 he l j).continuousAt).add ((tt_ca M he j m).mul (M.h2 he j l).continuousAt))) ?_)).neg
    split_ifs
    · exact f 0
    · exact continuousAt_const
lemma ca_ca {e : Event} (he : e 0 ∈ J) (l : Fin 3) : ContinuousAt (fun z => ca w S z l) e :=
  ContinuousAt.add (tendsto_finsetSum _ fun i _ => (al_ca M he i).mul (q_c2 M he i l).continuousAt) (tendsto_finsetSum _ fun c _ => tendsto_finsetSum _ fun i _ => (be_ca M he c i).mul (D_c1 (q_c2 M he i l) c).continuousAt)
lemma cb_ca {e : Event} (he : e 0 ∈ J) (c : Fin 4) (l : Fin 3) : ContinuousAt (fun z => cb w S c z l) e :=
  tendsto_finsetSum _ fun i _ => (be_ca M he c i).mul (q_c2 M he i l).continuousAt
include hK in
lemma cc_ca {e : Event} (he : e 0 ∈ J) (m : Fin k) (l : Fin 3) : ContinuousAt (fun z => cc K S m z l) e :=
  (((hK.smooth m).1.comp LCC13.place_cont).continuousAt.mul (tendsto_finsetSum _ fun i _ => (mom_c1 M he m i).continuousAt.mul (at_sp M he m fun _ h => (q_c2 M h i l).continuousAt))).neg

lemma glue_fo : Glued A (fo S) := (glue_root M).pair M.glued.1 fun a b => a / b
lemma glue_tt : Glued A (tt S) := fun e m => by unfold tt; rw [glue_mb M e m, glue_q M e m, glue_grow M e m]
lemma glue_al : Glued A (al w S) := fun e m => by unfold al; rw [glue_tt M e m, glue_root M e m, glue_sD M e m]
lemma glue_be : Glued A (be w S) := fun e m => by
  have f : ∀ c, D c (fo S) (e + A • Pi.single m.succ 1) = D c (fo S) e := fun c => (glue_fo M).D c e m
  unfold be; simp only [f]; rw [glue_tt M e m, glue_root M e m, glue_h M e m]
lemma glue_ca : Glued A (ca w S) := fun e m => by
  have f : ∀ c i j, D c (fun z => S.q z i j) (e + A • Pi.single m.succ 1) = D c (fun z => S.q z i j) e := fun c i j => ((glue_q M).map fun q => q i j).D c e m
  unfold ca; simp only [f]; rw [glue_al M e m, glue_be M e m, glue_q M e m]
lemma glue_cb (c : Fin 4) : Glued A (cb w S c) := fun e m => by unfold cb; rw [glue_be M e m, glue_q M e m]
include hK in
lemma glue_cc (j : Fin k) : Glued A (cc K S j) := fun e m => by
  have a : (K j).M (place (e + A • Pi.single m.succ 1)) = (K j).M (place e) := (hK.glued j).1 e m
  have b : S.q (spot (S.F.v j) (e + A • Pi.single m.succ 1)) = S.q (spot (S.F.v j) e) := Glued_spot (M.glue_v j) (glue_q M) e m
  unfold cc; rw [a, glue_mom M j e m, b]
end one
end LCC15.Drift
