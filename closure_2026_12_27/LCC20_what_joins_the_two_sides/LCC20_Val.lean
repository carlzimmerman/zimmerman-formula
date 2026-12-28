import LCC20_Side
/-! ALL THAT THE ACTION READS COMES TO A VALUE along each side of each moment, and the density has one continuous slope at that value. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC19.Whole
open LCC4 (HasD D_near spot_emb emb emb_zero emb_succ)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix qi up sD hof hmul)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-! ### all that the action reads comes to a value -/
section half
variable (H : Half w J O z S)
include H
lemma Half.hij (i j : Fin 3) : Has O z fun u => S.h u i j := fun e he => by
  obtain ⟨a, -, ha⟩ := H.h e he; exact ⟨a i j, ((by fun_prop : Continuous fun h : Shape => h i j).tendsto a).comp ha⟩
lemma Half.Nh : Has O z S.N := fun e he => by obtain ⟨a, -, ha⟩ := H.N e he; exact ⟨a, ha⟩
lemma Half.hh : Has O z S.h := fun e he => by obtain ⟨a, -, ha⟩ := H.h e he; exact ⟨a, ha⟩
lemma Half.root : Has O z S.root := by
  have c : Continuous fun h : Shape => √(Matrix.of h).det := by
    refine Real.continuous_sqrt.comp ?_
    have : Continuous fun h : Shape => (Matrix.of h : Matrix (Fin 3) (Fin 3) ℝ) := continuous_id
    exact this.matrix_det
  exact H.hh.map c
lemma Half.q (i j : Fin 3) : Has O z fun u => S.q u i j := fun e he => by
  obtain ⟨a, ra, ha⟩ := H.h e he
  have c : ContinuousAt (fun h : Shape => qi h i j) a := (LCC10.cd_qi (n := 1) (h := fun h : Shape => h) (x := a) (fun i j => by fun_prop) (LCC10.real_det ra) i j).continuousAt
  exact ⟨qi a i j, c.tendsto.comp ha⟩
omit H in
lemma Has.inv {f : Event → ℝ} (h : ∀ e : Event, e 0 = z → ∃ a, 0 < a ∧ Tendsto f (At O e) (𝓝 a)) : Has O z fun u => (f u)⁻¹ := fun e he => by
  obtain ⟨a, a0, ha⟩ := h e he; exact ⟨a⁻¹, ha.inv₀ a0.ne'⟩
end half

section halfM
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) (H : Half w J O z S)
include M H
lemma Half.sp : Has O z (spread S.l) := by
  have g : Has O z fun u => ∑ i, ∑ l, S.q u i l * S.bend u l i := Has.sum _ fun i => Has.sum _ fun l => (H.q i l).mul (H.bend l i)
  have θ : Has O z fun u => ∑ i, ∑ l, S.q u i l * (sD S.h u 0 l i / 2) := Has.sum _ fun i => Has.sum _ fun l => (H.q i l).mul ((H.dh 0 l i).map (continuous_id.div_const 2))
  refine (((H.root).mul (θ.sub (H.Nh.mul g))).map (continuous_id.div_const 3)).congr (H.near.mono fun s hs e he => ?_)
  have eJ : e 0 ∈ J := by rw [he]; exact hs
  have a := LCC19.grow_eq M eJ
  have g1 : S.grow e = ∑ i, ∑ l, S.q e i l * S.bend e l i := grow_sum
  have g2 : S.θ e = ∑ i, ∑ l, S.q e i l * (sD S.h e 0 l i / 2) := rfl
  rw [LCC19.sig_root M eJ, ← g1, ← g2]
  show S.root e * (S.θ e - S.N e * S.grow e) / 3 = _
  rw [a]; ring
lemma Half.gab (a b : Fin 4) : Has O z fun u => S.F.g u a b := by
  refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
  · simp only [g00 M.toFits]; exact H.Nh.map (by fun_prop : Continuous fun x : ℝ => -x ^ 2)
  · simp only [g0s M.toFits]; exact .const 0
  · simp only [gs0 M.toFits]; exact .const 0
  · simp only [gss M.toFits]; exact H.hij i j
lemma Half.dgab (c a b : Fin 4) : Has O z (D c fun u => S.F.g u a b) := by
  refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
  · simp only [g00 M.toFits]
    refine (((H.dN c).mul H.Nh).map (by fun_prop : Continuous fun x : ℝ => -(2 * x))).congr (H.near.mono fun s hs e he => ?_)
    have dn := (n1 M.toFits (e := e) (by rw [he]; exact hs)).differentiableAt (by simp)
    have q : (fun u => -(S.N u) ^ 2) = fun u => -(S.N u * S.N u) := funext fun u => by ring
    rw [q, ((hmul (hof (c := c) dn) (hof dn)).neg).v]; ring
  · simp only [g0s M.toFits]; have : (D c fun _ : Event => (0 : ℝ)) = fun _ => 0 := funext fun u => D_none _ _
    rw [this]; exact .const 0
  · simp only [gs0 M.toFits]; have : (D c fun _ : Event => (0 : ℝ)) = fun _ => 0 := funext fun u => D_none _ _
    rw [this]; exact .const 0
  · simp only [gss M.toFits]; exact H.dh c i j
include oJ hA hK in
lemma Half.dnu (i : Fin 3) : Has O z (D i.succ S.F.nu) := (Has.const 0).congr (H.near.mono fun s hs e he => (LCC19.nu_even oJ hA hK M (by rw [he]; exact hs) i).symm)
include oJ hA hK in
lemma Half.dmu (i : Fin 3) : Has O z (D i.succ S.F.mu) := (Has.const 0).congr (H.near.mono fun s hs e he => (LCC19.mu_even oJ hA hK M (by rw [he]; exact hs) i).symm)
include oJ hA hK in
lemma Half.dkap (i : Fin 3) : Has O z (D i.succ S.F.kap) := by
  refine (((H.kap.mul (H.dN i.succ)).mul (Has.inv H.N)).neg).congr (H.near.mono fun s hs e he => ?_)
  have eJ : e 0 ∈ J := by rw [he]; exact hs
  have n := (M.N.2 e eJ).ne'
  have a := LCC19.kp_even oJ hA hK M eJ i
  have b : D i.succ S.kp e = D i.succ S.N e * S.F.kap e + S.N e * D i.succ S.F.kap e := ((hmul (hof ((M.N.1 e eJ).differentiableAt (by simp))) (hof ((M.even.2.1 e eJ).differentiableAt (by simp)))).v).trans (add_comm _ _)
  rw [a] at b; field_simp; linarith
include oJ hA hK in
lemma Half.big : Has O z (big S.F S.l) := by
  have nb : ∀ {f : Event → ℝ}, Has O z f → (∀ i : Fin 3, Has O z (D i.succ f)) → Has O z (nb f) := fun h h' => h.prod (.pi h')
  exact ((Has.pi fun a => .pi fun b => H.gab M a b).prod (.pi fun c => .pi fun a => .pi fun b => H.dgab M c a b)).prod
    (((nb H.y.1 H.y.2).prod ((nb H.nu (H.dnu oJ hA hK M)).prod ((nb H.kap (H.dkap oJ hA hK M)).prod (nb H.mu (H.dmu oJ hA hK M))))).prod ((H.P.prod (H.keep.1.prod (H.keep.2.1.prod H.keep.2.2))).prod (H.sp M)))
/-- the metric's values are those of a clock that runs and of a shape that measures lengths -/
lemma Half.metric {e : Event} (he : e 0 = z) : ∃ a h, 0 < a ∧ Real3 h ∧ Tendsto S.N (At O e) (𝓝 a) ∧ Tendsto S.h (At O e) (𝓝 h) ∧ ∀ i j, Tendsto (fun u => S.F.g u i j) (At O e) (𝓝 (mix a 0 h i j)) := by
  obtain ⟨a, a0, ha⟩ := H.N e he; obtain ⟨h, rh, hh⟩ := H.h e he
  refine ⟨a, h, a0, rh, ha, hh, fun i j => ?_⟩
  refine Fin.cases (Fin.cases ?_ (fun j => ?_) j) (fun i => Fin.cases ?_ (fun j => ?_) j) i
  · simp only [g00 M.toFits]
    have : mix a 0 h 0 0 = -a ^ 2 := by simp
    rw [this]; exact (ha.pow 2).neg
  · simp only [g0s M.toFits]
    have : mix a 0 h 0 j.succ = 0 := by simp
    rw [this]; exact tendsto_const_nhds
  · simp only [gs0 M.toFits]
    have : mix a 0 h i.succ 0 = 0 := by simp
    rw [this]; exact tendsto_const_nhds
  · simp only [gss M.toFits]
    exact ((by fun_prop : Continuous fun h : Shape => h i j).tendsto h).comp hh
omit M H in
lemma mix_runs {a : ℝ} {h : Shape} (a0 : 0 < a) (rh : Real3 h) : Runs (mix a 0 h) := by
  have d := LCC10.real_det rh
  refine ⟨?_, ?_⟩
  · rw [LCC10.mix_det]; have := mul_pos (pow_pos a0 2) d; linarith
  · rw [LCC10.mix_inv a0.ne' 0 (LCC10.qi_inv d), LCC10.inm00]; have := inv_pos.2 (pow_pos a0 2); linarith
include oJ hA hK in
/-- what the action reads comes to a value, and the density has one continuous slope there -/
lemma Half.big_lim {e : Event} (he : e 0 = z) : ∃ x : Big, Tendsto (LCC19.Whole.big S.F S.l) (At O e) (𝓝 x) ∧ ContDiffAt ℝ 1 (Den w) x ∧ Runs (Matrix.of x.1.1) := by
  have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
  obtain ⟨x, hx⟩ := H.big oJ hA hK M e he
  obtain ⟨a, h, a0, rh, ha, hh, hg⟩ := H.metric M he
  have q : ∀ i j, x.1.1 i j = mix a 0 h i j := fun i j => tendsto_nhds_unique (((by fun_prop : Continuous fun x : Big => x.1.1 i j).tendsto x).comp hx) (hg i j)
  have q1 : Matrix.of x.1.1 = mix a 0 h := by ext i j; exact q i j
  have q2 : (fun i j : Fin 3 => x.1.1 i.succ j.succ) = h := by funext i j; rw [q]; simp
  have m : Tendsto S.F.mu (At O e) (𝓝 x.2.1.2.2.2.1) := ((by fun_prop : Continuous fun x : Big => x.2.1.2.2.2.1).tendsto x).comp hx
  have r : Runs (Matrix.of x.1.1) := by rw [q1]; exact mix_runs a0 rh
  exact ⟨x, hx, Den_cd r (by rw [q2]; exact rh) (H.thr e he _ m), r⟩
omit M in
lemma Half.dash (j : Fin k) : Has O z (dash (S.F.v j)) := .vec fun i => H.dv j i 0
include hK in
/-- the same for one kind of matter -/
lemma Half.mat_lim (j : Fin k) {e : Event} (he : e 0 = z) : ∃ y, Tendsto (fun u => (par1 K S j u, there S.F (spot (S.F.v j) u))) (At O e) (𝓝 y) ∧ ContDiffAt ℝ 1 (Mat (K j).f) y := by
  have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
  have hv := H.v j
  have t : Has O z (there S.F) := (Has.pi fun a => .pi fun b => H.gab M a b).prod (H.y.1.prod H.kap)
  have p : Has O z (par1 K S j) := (Has.of fun e _ => ((hK.smooth j).1.comp place_cont).continuousAt).prod ((Has.of fun e _ => ((hK.smooth j).2.comp place_cont).continuousAt).prod (H.dash j))
  obtain ⟨y, hy⟩ := (p.prod (t.spot hv)) e he
  have es : (spot (S.F.v j) e) 0 = z := (spot_time _ e).trans he
  obtain ⟨a, h, a0, rh, ha, hh, hg⟩ := H.metric M es
  have sp := spot_at (O := O) (hv e he)
  have q : ∀ a' b, y.2.1 a' b = mix a 0 h a' b := fun a' b => tendsto_nhds_unique (((by fun_prop : Continuous fun y : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) => y.2.1 a' b).tendsto y).comp hy) ((hg a' b).comp sp)
  have q1 : Matrix.of y.2.1 = mix a 0 h := by ext i j; exact q i j
  have u : ∀ i : Fin 3, Tendsto (fun u => LCC13.dash (S.F.v j) u i) (At O e) (𝓝 (y.1.2.2 i)) := fun i => ((((PiLp.continuous_apply 2 _ i).comp (continuous_snd.comp (continuous_snd.comp continuous_fst)) : Continuous fun y : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) => y.1.2.2 i)).tendsto y).comp hy
  refine ⟨y, hy, Mat_cd _ (by rw [q1]; exact mix_runs a0 rh) ?_⟩
  obtain ⟨c, c1, hc⟩ := H.slow j e he
  have hN : Tendsto (fun u => S.N (spot (S.F.v j) u)) (At O e) (𝓝 a) := ha.comp sp
  have hs : Tendsto (fun u => LCC13.sq (S.h (spot (S.F.v j) u)) (LCC13.dash (S.F.v j) u)) (At O e) (𝓝 (∑ i, ∑ l, h i l * y.1.2.2 i * y.1.2.2 l)) := by
    unfold LCC13.sq
    refine tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun l _ => ?_
    exact ((((by fun_prop : Continuous fun h : Shape => h i l).tendsto h).comp (hh.comp sp)).mul (u i)).mul (u l)
  have le := le_of_tendsto_of_tendsto hs ((hN.pow 2).const_mul c) hc
  have a2 := pow_pos a0 2
  have pr : pair (Matrix.of y.2.1) (Fin.cons 1 fun i : Fin 3 => y.1.2.2 i) (Fin.cons 1 fun i : Fin 3 => y.1.2.2 i) = -a ^ 2 + ∑ i, ∑ l, h i l * y.1.2.2 i * y.1.2.2 l := by
    rw [q1]
    simp only [pair, Fin.sum_univ_succ (n := 3), Fin.cons_zero, Fin.cons_succ, LCC10.mix00, LCC10.mix0s, LCC10.mixs0, LCC10.mixss, PiLp.zero_apply]
    simp only [Fin.sum_univ_three]; ring
  rw [pr]; nlinarith
end halfM

end LCC20
