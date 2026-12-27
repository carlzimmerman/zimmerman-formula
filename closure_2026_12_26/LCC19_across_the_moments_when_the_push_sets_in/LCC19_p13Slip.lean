import LCC13_Slip
import LCC19_Statement
import LCC19_p13Vary
/-! For the wider class of motions: what LCC13_Slip proves of a motion, changed in 1 place where the wider class asks for it. What a motion obeys on every slice: the first change of the action under every change of the fields that fits the box. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC2 hiding far
open LCC1 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued cube slab)
open LCC10 hiding Same Bump first
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}
/-- the bounded piece of space-time where a bounded change is felt -/
lemma felt (hA : 0 < A) (M : Motion w K J A S) {f : Event → Fld} (hf : LCC3.Bump J f) :
    ∃ C : Set Event, IsCompact C ∧ (∀ e ∈ C, e 0 ∈ J) ∧ ∀ e, e ∉ C → (f =ᶠ[𝓝 e] fun _ => 0) ∧ ∀ j, f (spot (S.F.v j) e) = 0 := by
  have cs := hf.2.1.isCompact
  let I : Set ℝ := (fun e : Event => e 0) '' tsupport f
  have cI : IsCompact I := cs.image (continuous_apply 0)
  have IJ : I ⊆ J := by rintro _ ⟨e, h, rfl⟩; exact hf.2.2 e h
  obtain ⟨R, hR⟩ := cs.exists_bound_of_continuousOn (f := fun e : Event => e) continuousOn_id
  choose B B0 hB using fun j => glued_bdd hA cI IJ (f := S.F.v j) (fun e he => M.vc he j) (M.glue_v j)
  have R0 : ∀ e ∈ tsupport f, ∀ i : Fin 3, |e i.succ| ≤ R := fun e he i => (norm_le_pi_norm e i.succ).trans (hR e he)
  have BB : ∀ j, B j ≤ ∑ j, B j := fun j => Finset.single_le_sum (f := B) (fun j _ => B0 j) (Finset.mem_univ j)
  have B1 : 0 ≤ ∑ j, B j := Finset.sum_nonneg fun j _ => B0 j
  refine ⟨room I (R + ∑ j, B j), room_compact cI _, fun e he => IJ he.1, fun e he => ?_⟩
  by_cases h : e 0 ∈ I
  · have : ¬ ∀ i : Fin 3, |e i.succ| ≤ R + ∑ j, B j := fun q => he ⟨h, q⟩
    push Not at this
    obtain ⟨i, hi⟩ := this
    refine ⟨near0 fun q => ?_, fun j => image_eq_zero_of_notMem_tsupport fun q => ?_⟩
    · linarith [R0 e q i]
    · have a := R0 _ q i
      have b : |S.F.v j e i| ≤ B j := (PiLp.norm_apply_le (S.F.v j e) i).trans (hB j e h)
      rw [spot_place] at a
      have := abs_sub_abs_le_abs_sub (e i.succ) (-(S.F.v j e i)); rw [sub_neg_eq_add, abs_neg] at this
      linarith [BB j]
  · exact ⟨near0 fun q => h ⟨e, q, rfl⟩, fun j => image_eq_zero_of_notMem_tsupport fun q => h ⟨_, q, spot_time _ e⟩⟩
section parts
variable (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) {f g : Event → Fld} (hf : LCC3.Bump J f) (hg : LCC3.Bump J g)
include hA M hf in
lemma int_a : Integrable fun e => Fd w S e (look (f e, slop f e)) := by
  obtain ⟨C, cC, CJ, C0⟩ := felt hA M hf
  refine IntegrableOn.integrable_of_forall_notMem_eq_zero (s := C) (ContinuousOn.integrableOn_compact cC fun e he => ?_) fun e he => ?_
  · exact ((Fd_ca M (CJ e he)).clm_apply (look_cont hf.1).continuousAt).continuousWithinAt
  · rw [slop_zero (C0 e he).1, (C0 e he).1.self_of_nhds, look_zero, map_zero]
include hA hK M hf in
lemma int_c (j : Fin k) : Integrable fun e => Fd1 K S j e (look1 (f (spot (S.F.v j) e))) := by
  obtain ⟨C, cC, CJ, C0⟩ := felt hA M hf
  refine IntegrableOn.integrable_of_forall_notMem_eq_zero (s := C) (ContinuousOn.integrableOn_compact cC fun e he => ?_) fun e he => ?_
  · exact ((Fd1_ca hK M (CJ e he) j).clm_apply (look1.continuous.continuousAt.comp (f := fun e => f (spot (S.F.v j) e)) (hf.1.continuous.continuousAt.comp (f := spot (S.F.v j)) (M.spot_ca (CJ e he) j)))).continuousWithinAt
  · rw [(C0 e he).2 j, map_zero, map_zero]
include hA hK M hf hg in
lemma Form_add : Form w K S (f + g) = Form w K S f + Form w K S g := by
  have s : ∀ e, look ((f + g) e, slop (f + g) e) = look (f e, slop f e) + look (g e, slop g e) := fun e => by
    rw [← map_add]; congr 1; refine Prod.ext rfl (funext fun c => ?_)
    show fderiv ℝ (f + g) e _ = fderiv ℝ f e _ + fderiv ℝ g e _
    rw [fderiv_add (hf.1.differentiable (by simp)).differentiableAt (hg.1.differentiable (by simp)).differentiableAt]; rfl
  have a : ∫ e, Fd w S e (look ((f + g) e, slop (f + g) e)) = (∫ e, Fd w S e (look (f e, slop f e))) + ∫ e, Fd w S e (look (g e, slop g e)) := by
    rw [← integral_add (int_a hA M hf) (int_a hA M hg)]; exact integral_congr_ae (ae_of_all _ fun e => by show Fd w S e (look ((f + g) e, slop (f + g) e)) = _; rw [s, map_add])
  have c : ∀ j, ∫ e, Fd1 K S j e (look1 ((f + g) (spot (S.F.v j) e))) = (∫ e, Fd1 K S j e (look1 (f (spot (S.F.v j) e)))) + ∫ e, Fd1 K S j e (look1 (g (spot (S.F.v j) e))) := fun j => by
    rw [← integral_add (int_c hA hK M hf j) (int_c hA hK M hg j)]; exact integral_congr_ae (ae_of_all _ fun e => by show Fd1 K S j e (look1 ((f + g) (spot (S.F.v j) e))) = _; rw [Pi.add_apply, map_add, map_add])
  unfold Form
  simp only [a, c, Finset.sum_add_distrib]
  ring
variable (oJ : IsOpen J)
include oJ hA hK M hf in
/-- if the action does not change to first order, its first change is zero -/
lemma first_of (h : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (nudge S.F f s) (nudgeL S.l f s)) 0 0) : Form w K S f = 0 := by
  obtain ⟨C, cC, CJ, C0⟩ := felt hA M hf
  have v := vary2 (Φ := fun x => Act w (hat x)) (Λ := fun j => Lumq (K j).f) (q := raw S.F S.l) (δ := fun e => look (f e, slop f e)) (z := fun j e => (par1 K S j e, raw1 S.F (spot (S.F.v j) e))) (ζ := fun j e => ((0 : ℝ × ℝ × Space), look1 (f (spot (S.F.v j) e))))
    (f := fun s e => LCC11.dens w K (nudge S.F f s) (nudgeL S.l f s) e - LCC11.dens w K S.F S.l e) cC (fun e he => (M.raw_ca (CJ e he)).continuousWithinAt) (look_cont hf.1).continuousOn
    (fun j e he => ((par1_ca hK M (CJ e he) j).prodMk (ContinuousAt.comp (g := raw1 S.F) (f := spot (S.F.v j)) (M.raw1_ca (e := spot (S.F.v j) e) (CJ e he)) (M.spot_ca (CJ e he) j))).continuousWithinAt)
    (fun j e he => (continuousAt_const.prodMk (look1.continuous.continuousAt.comp (f := fun e => f (spot (S.F.v j) e)) (hf.1.continuous.continuousAt.comp (f := spot (S.F.v j)) (M.spot_ca (CJ e he) j)))).continuousWithinAt)
    (fun e he => M.act_c1 (CJ e he)) (fun j e he => lump_c1 M (CJ e he) j) (by
      filter_upwards [dens_nudge oJ M hf] with s hs e
      refine ⟨fun he => ?_, fun he => ?_⟩
      · have eJ := CJ e he
        have nJ : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds eJ
        rw [hs e eJ, dens_raw w K S.l (nJ.mono fun z hz => M.plain hz) (fun a b => (M.g1 eJ a b).differentiableAt (by simp)) fun j => M.plain (e := spot (S.F.v j) e) eJ]
        rfl
      · rw [far w K (C0 e he).1 (C0 e he).2 s, sub_self])
  have u := h.unique v
  unfold Form
  rw [u]
  have a0 : ∀ e, e ∉ C → Fd w S e (look (f e, slop f e)) = 0 := fun e he => by rw [slop_zero (C0 e he).1, (C0 e he).1.self_of_nhds, look_zero, map_zero]
  have c0 : ∀ j e, e ∉ C → Fd1 K S j e (look1 (f (spot (S.F.v j) e))) = 0 := fun j e he => by rw [(C0 e he).2 j, map_zero, map_zero]
  rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := C) a0]
  simp only [fun j => (setIntegral_eq_integral_of_forall_compl_eq_zero (μ := (MeasureTheory.MeasureSpace.volume : Measure Event)) (s := C) (c0 j)).symm]
  rw [← integral_finsetSum _ fun j _ => (int_c hA hK M hf j).integrableOn, ← integral_sub (int_a hA M hf).integrableOn (integrable_finsetSum _ fun j _ => (int_c hA hK M hf j).integrableOn)]
  rfl
/-! ### every motion's first change is zero -/
macro "one_part" : tactic => `(tactic| (refine world_ext ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ <;> first | rfl | (funext e; simp [nudge, half_zero, blk_zero, pG, py, pn, pk, pm, pP, pQ, pZ, pX, pL])))
include hA hK M hf oJ in
/-- the first change of the action is zero for every motion and every bounded change of the fields -/
theorem first : Form w K S f = 0 := by
  obtain ⟨d1, d2, d3, d4, d5, d6, d7, d8, d9, d10⟩ := parts_cd
  have B := fun {p : Fld → Fld} (hp : ContDiff ℝ ∞ p) (h0 : p 0 = 0) => bump_map (J := J) hp h0 hf
  have b1 := B d1 rfl; have b2 := B d2 rfl; have b3 := B d3 rfl; have b4 := B d4 rfl; have b5 := B d5 rfl
  have b6 := B d6 rfl; have b7 := B d7 rfl; have b8 := B d8 rfl; have b9 := B d9 rfl; have b10 := B d10 rfl
  have F := fun {g : Event → Fld} (hg : LCC3.Bump J g) => first_of hA hK M hg oJ
  have P : ∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] (p : Fld → E), ContDiff ℝ ∞ p → p 0 = 0 → LCC3.Bump J fun e => p (f e) := fun p hp h0 => bump_map hp h0 hf
  have L0 : ∀ (g : Event → Fld), (∀ e, (g e).2.2.2 = 0) → ∀ s, nudgeL S.l g s = S.l := fun g hg s => by funext e; simp [nudgeL, hg e]
  have z1 : Form w K S (fun e => pG (f e)) = 0 := F b1 (by
    refine (M.obeys.metric (fun e => blk (-(f e).1.1) (half (f e).1.2)) (fun e => ?_) fun a b => ?_).congr_of_eventuallyEq (Eventually.of_forall fun s => ?_)
    · refine Matrix.IsSymm.ext fun a b => ?_
      refine Fin.cases (Fin.cases rfl (fun j => rfl) b) (fun i => Fin.cases rfl (fun j => ?_) b) a
      exact half_symm _ _ _
    · refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
      · exact P (fun x => -x.1.1) (by fun_prop) (by simp)
      · exact P (fun x => (0 : ℝ)) (by fun_prop) rfl
      · exact P (fun x => (0 : ℝ)) (by fun_prop) rfl
      · exact P (fun x => half x.1.2 i j) (by unfold half; fun_prop) (by simp [half])
    · show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _
      rw [L0 _ (fun e => rfl)]; congr 1; one_part)
  have z2 : Form w K S (fun e => py (f e)) = 0 := F b2 ((M.obeys.y _ (P (fun x => x.2.1.1) (by fun_prop) rfl)).congr_of_eventuallyEq (Eventually.of_forall fun s => by
    show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _; rw [L0 _ (fun e => rfl)]; congr 1; one_part))
  have z3 : Form w K S (fun e => pn (f e)) = 0 := F b3 ((M.obeys.nu _ (P (fun x => x.2.1.2.1) (by fun_prop) rfl)).congr_of_eventuallyEq (Eventually.of_forall fun s => by
    show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _; rw [L0 _ (fun e => rfl)]; congr 1; one_part))
  have z4 : Form w K S (fun e => pk (f e)) = 0 := F b4 ((M.obeys.kap _ (P (fun x => x.2.1.2.2.1) (by fun_prop) rfl)).congr_of_eventuallyEq (Eventually.of_forall fun s => by
    show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _; rw [L0 _ (fun e => rfl)]; congr 1; one_part))
  have z5 : Form w K S (fun e => pm (f e)) = 0 := F b5 ((M.obeys.mu _ (P (fun x => x.2.1.2.2.2) (by fun_prop) rfl)).congr_of_eventuallyEq (Eventually.of_forall fun s => by
    show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _; rw [L0 _ (fun e => rfl)]; congr 1; one_part))
  have z6 : Form w K S (fun e => pP (f e)) = 0 := F b6 ((M.obeys.P _ (P (fun x => x.2.2.1.1) (by fun_prop) rfl)).congr_of_eventuallyEq (Eventually.of_forall fun s => by
    show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _; rw [L0 _ (fun e => rfl)]; congr 1; one_part))
  have z7 : Form w K S (fun e => pQ (f e)) = 0 := F b7 ((M.obeys.Q _ (P (fun x => x.2.2.1.2.1) (by fun_prop) rfl)).congr_of_eventuallyEq (Eventually.of_forall fun s => by
    show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _; rw [L0 _ (fun e => rfl)]; congr 1; one_part))
  have z8 : Form w K S (fun e => pZ (f e)) = 0 := F b8 ((M.obeys.Z _ (P (fun x => x.2.2.1.2.2.1) (by fun_prop) rfl)).congr_of_eventuallyEq (Eventually.of_forall fun s => by
    show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _; rw [L0 _ (fun e => rfl)]; congr 1; one_part))
  have z9 : Form w K S (fun e => pX (f e)) = 0 := F b9 ((M.obeys.Xi _ (P (fun x => x.2.2.1.2.2.2) (by fun_prop) rfl)).congr_of_eventuallyEq (Eventually.of_forall fun s => by
    show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _; rw [L0 _ (fun e => rfl)]; congr 1; one_part))
  have z10 : Form w K S (fun e => pL (f e)) = 0 := F b10 ((M.obeys.helper _ (P (fun x => x.2.2.2) (by fun_prop) rfl)).congr_of_eventuallyEq (Eventually.of_forall fun s => by
    show LCC12.change w K S.F S.l _ _ = LCC12.change w K S.F S.l _ _; congr 1; one_part))
  have q : f = (fun e => pG (f e)) + ((fun e => py (f e)) + ((fun e => pn (f e)) + ((fun e => pk (f e)) + ((fun e => pm (f e)) + ((fun e => pP (f e)) + ((fun e => pQ (f e)) + ((fun e => pZ (f e)) + ((fun e => pX (f e)) + fun e => pL (f e))))))))) := funext fun e => parts (f e)
  have ad : ∀ {g h : Event → Fld}, LCC3.Bump J g → LCC3.Bump J h → LCC3.Bump J (g + h) := fun {g h} a b => ⟨a.1.add b.1, a.2.1.add b.2.1, fun e he => by
    rcases tsupport_add g h he with h | h
    exacts [a.2.2 e h, b.2.2 e h]⟩
  have c9 := ad b9 b10; have c8 := ad b8 c9; have c7 := ad b7 c8; have c6 := ad b6 c7; have c5 := ad b5 c6; have c4 := ad b4 c5; have c3 := ad b3 c4; have c2 := ad b2 c3
  rw [q, Form_add hA hK M b1 c2, Form_add hA hK M b2 c3, Form_add hA hK M b3 c4, Form_add hA hK M b4 c5, Form_add hA hK M b5 c6, Form_add hA hK M b6 c7, Form_add hA hK M b7 c8, Form_add hA hK M b8 c9, Form_add hA hK M b9 b10,
    z1, z2, z3, z4, z5, z6, z7, z8, z9, z10]
  norm_num
end parts
end LCC19
