import LCC15_Drift4
/-! What the closed form reads has no jumps; and for every bounded change of the time-space parts the first change of the action is zero. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC15.Drift
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near)
open LCC9 (spread Glued)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

section one
variable (M : Motion w K J A S)
include M
lemma Aa_ca {e : Event} (he : e 0 ∈ J) : ContinuousAt (Aa w S.F S.h) e := by
  have r : ContinuousAt (fun z => √(Matrix.of (S.h z)).det) e := (root_c2 M he).continuousAt
  have W : ContinuousAt (fun z => Wr w.c (w.thr (S.F.mu z)) √(LCC13.sq (S.h z) (S.F.P z))) e := W_ca M he
  have cp : ∀ {V : Event → Space}, ContinuousAt V e → ∀ i, ContinuousAt (fun z => V z i) e := fun h i => (PiLp.continuous_apply 2 _ i).continuousAt.comp h
  have al' : ∀ {V : Event → Space} {F : Event → ℝ}, ContinuousAt V e → ContDiffAt ℝ 1 F e → ContinuousAt (fun z => along (V z) F z) e := fun hV hF => by
    unfold along; exact tendsto_finsetSum _ fun i _ => (cp hV i).mul (D_ca hF i.succ)
  have y := M.y e he; have nu := M.even.1 e he; have kp := M.even.2.1 e he; have mu := M.even.2.2 e he
  unfold Aa
  exact (r.mul ((((((al' (M.P e he) y).sub W).add (y.continuousAt.mul nu.continuousAt)).add (kp.continuousAt.mul mu.continuousAt)).add (al' (M.keep.1 e he).continuousAt kp)).add (al' (M.keep.2.1 e he).continuousAt nu)
    |>.add (al' (M.keep.2.2 e he).continuousAt mu))).sub ((continuousAt_const.mul r).div_const _)
lemma Bb_ca {e : Event} (he : e 0 ∈ J) (i : Fin 3) : ContinuousAt (fun z => Bb S.F S.h z i) e := by
  have r : ContinuousAt (fun z => √(Matrix.of (S.h z)).det) e := (root_c2 M he).continuousAt
  have cp : ∀ {V : Event → Space}, ContinuousAt V e → ∀ i, ContinuousAt (fun z => V z i) e := fun h i => (PiLp.continuous_apply 2 _ i).continuousAt.comp h
  exact r.mul (((M.y e he).continuousAt.mul (cp (M.P e he) i)).add ((M.even.2.1 e he).continuousAt.mul (cp (M.keep.1 e he).continuousAt i)))

lemma dat_ca {ξ : Fin 3 → Event → ℝ} {e : Event} (he : e 0 ∈ J) (hξ : ∀ i, ContDiffAt ℝ 1 (ξ i) e) : ContinuousAt (dat w S ξ) e := by
  have N := (M.n2 he).continuousAt
  have r := (root_c2 M he).continuousAt
  have r0 := (root0 M he).ne'
  have n : ∀ c, ContinuousAt (D c S.N) e := fun c => D_ca (n1 M he) c
  have h : ∀ i j, ContinuousAt (fun z => S.h z i j) e := fun i j => (M.h2 he i j).continuousAt
  have q : ∀ i j, ContinuousAt (fun z => S.q z i j) e := fun i j => (q_c2 M he i j).continuousAt
  have s : ∀ c i j, ContinuousAt (fun z => sD S.h z c i j) e := fun c i j => (sD_c1 M he c i j).continuousAt
  have x : ∀ i, ContinuousAt (ξ i) e := fun i => (hξ i).continuousAt
  have dx : ∀ c i, ContinuousAt (D c (ξ i)) e := fun c i => D_ca (hξ i) c
  have sp := (spread_c1 M he).continuousAt
  have uc := (uu_c1 M he hξ).continuousAt
  have du' : ∀ c, ContinuousAt (fun z => du S ξ z c) e := fun c => (D_ca (uu_c1 M he hξ) c).div_const 2
  have dv' : ContinuousAt (dv ξ) e := tendsto_finsetSum _ fun i _ => dx i.succ i
  have li : ∀ i j, ContinuousAt (fun z => lie S ξ z i j) e := fun i j => tendsto_finsetSum _ fun l _ => (((x l).mul (s l.succ i j)).add ((h l j).mul (dx i.succ l))).add ((h i l).mul (dx j.succ l))
  have U : ∀ i j, ContinuousAt (fun z => S.U z i j) e := fun i j => by unfold Story.U up; exact tendsto_finsetSum _ fun l _ => (q i l).mul ((s 0 l j).div_const 2)
  have U1 : ∀ i j, ContinuousAt (fun z => u1 S ξ z i j) e := fun i j => by unfold u1 up; exact tendsto_finsetSum _ fun l _ => (q i l).mul ((li l j).neg.div_const 2)
  have t : ContinuousAt S.θ e := tendsto_finsetSum _ fun i _ => U i i
  have EE : ContinuousAt S.EE e := tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (U i j).mul (U j i)
  have t1 : ContinuousAt (fun z => ∑ i, u1 S ξ z i i) e := tendsto_finsetSum _ fun i _ => U1 i i
  have g : ∀ i, ContinuousAt (fun z => gg S z i) e := fun i => tendsto_finsetSum _ fun l _ => continuousAt_const.mul (tendsto_finsetSum _ fun a _ => (q l a).mul (((s i.succ a l).add (s l.succ a i)).sub (s a.succ i l)))
  have b : ∀ i, ContinuousAt (fun z => b1 w S z i) e := fun i => (Bb_ca M he i).sub ((r.mul (Fl_c1 M he i).continuousAt).mul continuousAt_const)
  have w1 : ∀ i, ContinuousAt (fun z => ∑ l : Fin 3, ξ l z * D l.succ (ξ i) z) e := fun i => tendsto_finsetSum _ fun l _ => (x l).mul (dx l.succ i)
  have l3 := (L3_c1 M he).continuousAt
  have a := Aa_ca M he
  have ς2 : ContinuousAt (fun z => spread S.l z ^ 2 / S.root z) e := (sp.pow 2).div r r0
  have m1 : ContinuousAt (fun z => ∑ i, ∑ j, (S.U z i j * u1 S ξ z j i + u1 S ξ z i j * S.U z j i)) e := tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => ((U i j).mul (U1 j i)).add ((U1 i j).mul (U j i))
  have m2 : ContinuousAt (fun z => ∑ i, ∑ j, u1 S ξ z i j * u1 S ξ z j i) e := tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (U1 i j).mul (U1 j i)
  have m3 : ContinuousAt (fun z => ∑ i : Fin 3, ∑ j : Fin 3, D j.succ (ξ i) z * D i.succ (ξ j) z) e := tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (dx j.succ i).mul (dx i.succ j)
  have p1 : ContinuousAt (fun z => ∑ i : Fin 3, D i.succ S.N z * ∑ l : Fin 3, ξ l z * D l.succ (ξ i) z) e := tendsto_finsetSum _ fun i _ => (n i.succ).mul (w1 i)
  have p2 : ContinuousAt (fun z => ∑ i : Fin 3, du S ξ z i.succ * ∑ l : Fin 3, ξ l z * D l.succ (ξ i) z) e := tendsto_finsetSum _ fun i _ => (du' i.succ).mul (w1 i)
  unfold dat
  refine N.prodMk (uc.prodMk (ContinuousAt.prodMk ?_ (ContinuousAt.prodMk ?_ (ContinuousAt.prodMk ?_ (ContinuousAt.prodMk ?_ (ContinuousAt.prodMk ?_ (ContinuousAt.prodMk ?_ (ContinuousAt.prodMk ?_ ?_))))))))
  · exact (continuousAt_const.mul (((r.mul (EE.sub (t.pow 2))).add ((continuousAt_const.mul t).mul sp)).sub (continuousAt_const.mul ς2))).add (N.mul (tendsto_finsetSum _ fun i _ => (n i.succ).mul (b i)))
  · exact continuousAt_const.mul ((((r.mul (m1.sub ((continuousAt_const.mul t).mul t1))).add ((continuousAt_const.mul t1).mul sp)).sub ((r.mul t).mul dv')).add (r.mul (tendsto_finsetSum _ fun i _ => (g i).mul (dx 0 i))))
  · exact (continuousAt_const.mul ((((r.mul (m2.sub (t1.pow 2))).sub (r.mul m3)).sub ((r.mul t1).mul dv')).sub (r.mul (tendsto_finsetSum _ fun i _ => (g i).mul (w1 i))))).add (tendsto_finsetSum _ fun i _ => (du' i.succ).mul (b i))
  · exact ((continuousAt_const.mul r).mul N).mul (((n 0).mul dv').sub (tendsto_finsetSum _ fun i _ => (n i.succ).mul (dx 0 i)))
  · exact ((continuousAt_const.mul r).mul N).mul (p1.sub (ContinuousAt.mul (tendsto_finsetSum _ fun i _ => (x i).mul (n i.succ)) dv'))
  · exact (continuousAt_const.mul r).mul (((du' 0).mul dv').sub (tendsto_finsetSum _ fun i _ => (du' i.succ).mul (dx 0 i)))
  · exact (continuousAt_const.mul r).mul (p2.sub (ContinuousAt.mul (tendsto_finsetSum _ fun i _ => (x i).mul (du' i.succ)) dv'))
  · exact a.add ((r.mul l3).mul continuousAt_const)

omit M in
lemma at_sp (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (j : Fin k) {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContinuousAt f e) : ContinuousAt (fun z => f (spot (S.F.v j) z)) e :=
  ContinuousAt.comp (g := f) (f := spot (S.F.v j)) (hf _ he) (M.spot_ca he j)
lemma dam_ca (hK : Stuff K A) {ξ : Fin 3 → Event → ℝ} (hξ : ∀ i e, e 0 ∈ J → ContDiffAt ℝ 1 (ξ i) e) {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (dam K S ξ j) e := by
  have m1 : ContinuousAt (fun z => (K j).M (place z)) e := ((hK.smooth j).1.comp LCC13.place_cont).continuousAt
  have m2 : ContinuousAt (fun z => (K j).m (place z)) e := ((hK.smooth j).2.comp LCC13.place_cont).continuousAt
  have y := at_sp M he j fun e he => (M.y e he).continuousAt
  have kp := at_sp M he j fun e he => (M.even.2.1 e he).continuousAt
  have N := at_sp M he j fun e he => (M.n2 he).continuousAt
  have h := fun i l => at_sp M he j (f := fun z => S.h z i l) fun e he => (M.h2 he i l).continuousAt
  have u := at_sp M he j fun e he => (uu_c1 M he fun i => hξ i e he).continuousAt
  have x := fun i => at_sp M he j fun e he => (hξ i e he).continuousAt
  have d := fun i => (dash_c1 M he j i).continuousAt
  unfold dam
  refine m1.prodMk ((m2.mul ((continuousAt_const.mul y).add kp)).prodMk (N.prodMk (u.prodMk (ContinuousAt.prodMk ?_ ?_))))
  · unfold LCC13.sq; exact (N.pow 2).sub (tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun l _ => ((h i l).mul (d i)).mul (d l))
  · exact tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun l _ => ((h i l).mul (d l)).mul (x i)
omit M in
/-- where nothing is changed the action is the same -/
lemma far_cross (w : Law) (K : Fin k → Kind) {F : World k} {l : Event → Space} {η : Event → Fin 3 → ℝ} {e : Event} (hf : η =ᶠ[𝓝 e] fun _ => 0) (hs : ∀ j, η (spot (F.v j) e) = 0) (s : ℝ) :
    LCC11.dens w K { F with g := fun z => F.g z + s • cross (η z) } l e = LCC11.dens w K F l e := by
  have c0 : cross 0 = 0 := by refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_ <;> simp
  have hg : (fun z => F.g z + s • cross (η z)) =ᶠ[𝓝 e] F.g := hf.mono fun y hy => by show F.g y + s • cross (η y) = F.g y; rw [show η y = 0 from hy, c0, smul_zero, add_zero]
  have sl : slopes (fun z => F.g z + s • cross (η z)) e = slopes F.g e := by funext c i j; exact D_near (hg.mono fun y hy => by simp only at hy; simp only [hy]) c
  have D9 : LCC9.dens { w with lam := 0 } K { F with g := fun z => F.g z + s • cross (η z) } e = LCC9.dens { w with lam := 0 } K F e := by
    refine dens9_local hg .rfl .rfl .rfl .rfl rfl rfl rfl rfl (fun j => .rfl) fun j => ⟨?_, rfl, rfl⟩
    show F.g _ + s • cross (η (spot (F.v j) e)) = _
    rw [hs j]; rw [c0, smul_zero, add_zero]
  unfold LCC11.dens LCC11.lift
  rw [D9]; simp only [sl, hg.self_of_nhds]
end one
end LCC15.Drift
