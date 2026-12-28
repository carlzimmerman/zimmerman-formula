import LCC20_Accept
/-! WHAT THE PAIRS COME TO, by the closed form for all ten parts of the metric: they are told by the shape, k_ij and the slopes of sqrt(h)/N in space. So a world that passes the moments has pairs without a jump: R1. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC19.Whole LCC19.Cut
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix qi up sD hof hmul)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-- what the metric's pair comes to, by the values of the shape, of k_ij and of the slopes of sqrt(h)/N -/
noncomputable def cv (w : Law) (h B : Shape) (φ : Fin 3 → ℝ) (X : Chg) : ℝ :=
  √(Matrix.of h).det * (∑ i, ∑ j, (∑ l, qi h i l * B l j) * up (qi h) (fun i j => X.1 i.succ j.succ) j i - (∑ i, ∑ l, qi h i l * B l i) * ∑ i, up (qi h) (fun i j => X.1 i.succ j.succ) i i) / (16 * Real.pi * w.c.G)
    + LCC15.Drift.kap0 w * ∑ i : Fin 3, φ i * ∑ j, qi h i j * X.1 0 j.succ
lemma lim_q {l : Filter Event} {h : Shape} (rh : Real3 h) (hh : Tendsto S.h l (𝓝 h)) (i j : Fin 3) : Tendsto (fun u => S.q u i j) l (𝓝 (qi h i j)) := by
  have c : ContinuousAt (fun h : Shape => qi h i j) h := (LCC10.cd_qi (n := 1) (h := fun h : Shape => h) (fun i j => by fun_prop) (LCC10.real_det rh) i j).continuousAt
  exact c.tendsto.comp hh
lemma lim_root {l : Filter Event} {h : Shape} (hh : Tendsto S.h l (𝓝 h)) : Tendsto S.root l (𝓝 (√(Matrix.of h).det)) := by
  have c : Continuous fun h : Shape => √(Matrix.of h).det := by
    refine Real.continuous_sqrt.comp ?_
    have : Continuous fun h : Shape => (Matrix.of h : Matrix (Fin 3) (Fin 3) ℝ) := continuous_id
    exact this.matrix_det
  exact (c.tendsto _).comp hh
/-- WHAT THE METRIC'S PAIR COMES TO -/
theorem cov_lim (oJ : IsOpen J) (M : LCC19.Motion w K J A S) {l : Filter Event} (nr : ∀ᶠ u in l, u 0 ∈ J) {h B : Shape} {φ : Fin 3 → ℝ} (rh : Real3 h) (hh : Tendsto S.h l (𝓝 h)) (hB : ∀ i j, Tendsto (fun u => S.bend u i j) l (𝓝 (B i j)))
    (hφ : ∀ i : Fin 3, Tendsto (D i.succ (LCC15.Drift.fo S)) l (𝓝 (φ i))) (X : Chg) (sX : ∀ a b, X.1 a b = X.1 b a) : Tendsto (cov w S X) l (𝓝 (cv w h B φ X)) := by
  have q := fun i j => lim_q (S := S) rh hh i j
  have m : ∀ i j, Tendsto (fun u => S.mb u i j) l (𝓝 (∑ l, qi h i l * B l j)) := fun i j => by
    show Tendsto (fun u => ∑ l, S.q u i l * S.bend u l j) _ _
    exact tendsto_finsetSum _ fun a _ => (q i a).mul (hB a j)
  have up' : ∀ i j, Tendsto (fun u => up (S.q u) (fun i j => X.1 i.succ j.succ) i j) l (𝓝 (up (qi h) (fun i j => X.1 i.succ j.succ) i j)) := fun i j => by
    unfold up; exact tendsto_finsetSum _ fun a _ => (q i a).mul tendsto_const_nhds
  have g : Tendsto S.grow l (𝓝 (∑ i, ∑ l, qi h i l * B l i)) := by
    show Tendsto (fun u => ∑ i, S.mb u i i) _ _; exact tendsto_finsetSum _ fun i _ => m i i
  have t := (((lim_root (S := S) hh).mul ((tendsto_finsetSum Finset.univ fun i _ => tendsto_finsetSum Finset.univ fun j _ => (m i j).mul (up' j i)).sub (g.mul (tendsto_finsetSum Finset.univ fun i _ => up' i i)))).div_const (16 * Real.pi * w.c.G)).add
    ((tendsto_finsetSum Finset.univ fun i _ => (hφ i).mul (tendsto_finsetSum Finset.univ fun j _ => (q i j).mul_const (X.1 0 j.succ))).const_mul (LCC15.Drift.kap0 w))
  exact t.congr' (nr.mono fun u hu => (cov_sym oJ M hu X sX).symm)
/-- the slopes of sqrt(h)/N in space, by those of the shape and of N -/
lemma fo_slope (M : LCC19.Motion w K J A S) {e : Event} (he : e 0 ∈ J) (c : Fin 4) :
    D c (LCC15.Drift.fo S) e = (S.root e / 2 * (∑ i, ∑ j, S.q e i j * D c (fun z => S.h z j i) e) - S.root e / S.N e * D c S.N e) / S.N e := by
  have n := M.N.2 e he
  have dr : DifferentiableAt ℝ S.root e := (LCC19.root_c2 M he).differentiableAt (by simp)
  have dn : DifferentiableAt ℝ S.N e := (M.N.1 e he).differentiableAt (by simp)
  have df : DifferentiableAt ℝ (LCC15.Drift.fo S) e := ((LCC19.root_c2 M he).of_le (by norm_num) |>.div (M.N.1 e he) n.ne' : ContDiffAt ℝ 1 (LCC15.Drift.fo S) e).differentiableAt (by simp)
  have l : HasDerivAt (fun r : ℝ => e + r • (Pi.single c 1 : Event)) (Pi.single c 1 : Event) 0 := (((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single c 1 : Event)).const_add e).congr_deriv (one_smul _ _)
  have e0 : e + (0 : ℝ) • (Pi.single c 1 : Event) = e := by rw [zero_smul, add_zero]
  have on : ∀ {f : Event → ℝ}, DifferentiableAt ℝ f e → HasDerivAt (fun r : ℝ => f (e + r • (Pi.single c 1 : Event))) (D c f e) 0 := fun {f} d => by
    have a : HasFDerivAt f (fderiv ℝ f e) (e + (0 : ℝ) • (Pi.single c 1 : Event)) := by rw [e0]; exact d.hasFDerivAt
    exact a.comp_hasDerivAt (0 : ℝ) l
  have r : D c S.root e = S.root e / 2 * ∑ i, ∑ j, S.q e i j * D c (fun z => S.h z j i) e := by
    have a := LCC13.root_turn (H := fun r : ℝ => S.h (e + r • (Pi.single c 1 : Event))) (X := fun i j => D c (fun z => S.h z i j) e) (h := S.h e) (r0 := 0) (fun i j => on ((M.h2 he i j).differentiableAt (by simp))) (by show S.h _ = _; rw [e0]) (LCC10.real_det (M.h.2 e he))
    exact (on dr).unique a
  have p : D c S.root e = LCC15.Drift.fo S e * D c S.N e + D c (LCC15.Drift.fo S) e * S.N e := by
    have a := (hmul (hof (c := c) df) (hof (c := c) dn)).v
    rw [← a]
    refine LCC4.D_near ?_ c
    have nJ : ∀ᶠ u : Event in 𝓝 e, S.N u ≠ 0 := dn.continuousAt.eventually_ne n.ne'
    filter_upwards [nJ] with u hu
    show S.root u = S.root u / S.N u * S.N u; rw [div_mul_cancel₀ _ hu]
  rw [← r, eq_div_iff n.ne', p]; show _ = _ + _ - S.root e / S.N e * _; unfold LCC15.Drift.fo; ring

section ask
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include oJ ap hA hK W
/-- A WORLD THAT PASSES THE MOMENTS HAS PAIRS WITHOUT A JUMP -/
theorem pairs_of (P : LCC19.Passes w K J Z A S) : Pairs w K J Z S := by
  have oO := LCC19.Shut.open_off oJ ap
  have M := W.between
  have n1 : ∀ z : ℝ, (𝓝[Iio z] z).NeBot := fun z => inferInstance
  have n2 : ∀ z : ℝ, (𝓝[Ioi z] z).NeBot := fun z => inferInstance
  refine ⟨fun z hz X sX e he => ?_, fun z hz j i e he => ?_⟩
  · have eJ : e 0 ∈ J ∩ Z := by rw [he]; exact hz
    obtain ⟨H1, H2⟩ : Half w (J \ Z) (Iio z) z S ∧ Half w (J \ Z) (Ioi z) z S := ⟨half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩), half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)⟩
    have both : ∀ {f : Event → ℝ}, LCC19.Closes J Z f → ∃ y, Tendsto f (At (Iio z) e) (𝓝 y) ∧ Tendsto f (At (Ioi z) e) (𝓝 y) := fun {f} c => by
      obtain ⟨y, hy⟩ := c e eJ
      have := parts ap eJ.1 hy; unfold Before After at this; rw [he] at this; exact ⟨y, this⟩
    choose B hB using fun i j => both (P.bend i j).1
    choose dN hdN using fun c => both (P.slope c)
    choose dh hdh using fun i j c => both (P.bent i j c).1
    obtain ⟨ch, rh⟩ := P.h e eJ
    obtain ⟨cN, N0⟩ := P.N e eJ
    let φ : Fin 3 → ℝ := fun c => (√(Matrix.of (S.h e)).det / 2 * (∑ i, ∑ j, qi (S.h e) i j * dh j i c) - √(Matrix.of (S.h e)).det / S.N e * dN c) / S.N e
    have key : ∀ {O : Set ℝ}, Half w (J \ Z) O z S → (∀ i j, Tendsto (fun u => S.bend u i j) (At O e) (𝓝 (B i j))) → (∀ c : Fin 3, Tendsto (D c.succ S.N) (At O e) (𝓝 (dN c))) → (∀ i j (c : Fin 3), Tendsto (D c.succ fun u => S.h u i j) (At O e) (𝓝 (dh i j c))) →
        val O (cov w S X) e = cv w (S.h e) B φ X := fun {O} H b n h => by
      have nr := At_ev (e := e) (p := fun s => s ∈ J \ Z) (by rw [he]; exact H.near)
      have hh : Tendsto S.h (At O e) (𝓝 (S.h e)) := ch.tendsto.mono_left At_le
      have hN : Tendsto S.N (At O e) (𝓝 (S.N e)) := cN.tendsto.mono_left At_le
      refine val_eq H.ne he (cov_lim oO M nr rh hh b (fun c => ?_) X sX)
      have r := lim_root (S := S) hh
      refine (((((r.div_const 2).mul (tendsto_finsetSum Finset.univ fun i _ => tendsto_finsetSum Finset.univ fun j _ => (lim_q (S := S) rh hh i j).mul (h j i c))).sub ((r.div hN N0.ne').mul (n c))).div hN N0.ne')).congr' ?_
      exact nr.mono fun u hu => (fo_slope M hu c.succ).symm
    rw [key H1 (fun i j => (hB i j).1) (fun c => (hdN c).1) (fun i j c => (hdh i j c).1), key H2 (fun i j => (hB i j).2) (fun c => (hdN c).2) (fun i j c => (hdh i j c).2)]
  · have eJ : e 0 ∈ J ∩ Z := by rw [he]; exact hz
    have es : (spot (S.F.v j) e) 0 ∈ J ∩ Z := by rw [spot_time]; exact eJ
    have cs : ContinuousAt (spot (S.F.v j)) e := by
      have : spot (S.F.v j) = fun e => e + emb (S.F.v j e) := funext fun e => spot_emb _ _
      rw [this]; exact continuousAt_id.add (emb.continuous.continuousAt.comp (P.v j e eJ).continuousAt)
    have cd : ∀ i, ContinuousAt (fun u => LCC13.dash (S.F.v j) u i) e := fun i => D_ca ((contDiffAt_piLp 2).1 (P.v j e eJ) i) 0
    have ch : ∀ a b, ContinuousAt (fun u => S.h (spot (S.F.v j) u) a b) e := fun a b => (by fun_prop : Continuous fun h : Shape => h a b).continuousAt.comp (ContinuousAt.comp (g := S.h) (f := spot (S.F.v j)) (P.h _ es).1 cs)
    have cn : ContinuousAt (fun u => S.N (spot (S.F.v j) u)) e := ContinuousAt.comp (g := S.N) (f := spot (S.F.v j)) (P.N _ es).1 cs
    have cq : ContinuousAt (fun u => LCC13.sq (S.h (spot (S.F.v j) u)) (LCC13.dash (S.F.v j) u)) e := by
      unfold LCC13.sq; exact tendsto_finsetSum _ fun a _ => tendsto_finsetSum _ fun b _ => ((ch a b).mul (cd a)).mul (cd b)
    have o0 : 0 < S.own j e := Real.sqrt_pos.2 (sub_pos.2 (P.slow j e eJ))
    have c : ContinuousAt (mo K S j i) e := by
      unfold mo Story.mom
      exact (((hK.smooth j).1.comp place_cont).continuousAt).mul (ContinuousAt.div (tendsto_finsetSum _ fun l _ => (ch i l).mul (cd l)) (((cn.pow 2).sub cq).sqrt) o0.ne')
    rw [val_eq (n1 z) he (c.tendsto.mono_left At_le), val_eq (n2 z) he (c.tendsto.mono_left At_le)]
end ask
theorem r1 : R1 := fun _ _ _ _ _ _ _ oJ ap hA hK W P => accept oJ ap hA hK W (pairs_of oJ ap hA hK W P)
end LCC20
#print axioms LCC20.r1
