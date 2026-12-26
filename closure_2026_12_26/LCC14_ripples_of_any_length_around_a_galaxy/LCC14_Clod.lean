import LCC14_Path
import LCC14_Event
import LCC11_Sum
/-! Matter's part of the action to second order, when its bits are moved. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread grad)
open LCC10
open LCC11 (fat fat_compact fat_sub fat_time)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G : Rip k} {D' : Set Event}

lemma spot_eq (x : Event → Space) (r : ℝ) (e : Event) : spot (fun z => r • x z) e = e + r • emb (x e) := by rw [spot_emb, map_smul]
lemma place_moved (e : Event) (r : ℝ) (x : Space) : place (e + r • emb x) = place e + r • x := by
  rw [← map_smul, place_add, place_emb]
lemma time_moved (e : Event) (r : ℝ) (x : Space) : (e + r • emb x) 0 = e 0 := by simp [LCC4.emb_zero]
lemma dot_grad' (F : Event → ℝ) (e : Event) (x : Space) : fderiv ℝ F e (emb x) = ⟪x, grad F e⟫ := by
  rw [LCC4.along_emb, PiLp.inner_apply]; exact Finset.sum_congr rfl fun i _ => by simp [grad, mul_comm]
/-- above zero and even on a bounded piece: evenly so -/
lemma low_on {X : Type*} [TopologicalSpace X] {F : X → ℝ} {D : Set X} (hD : IsCompact D) (c : ContinuousOn F D) (p : ∀ x ∈ D, 0 < F x) : ∃ m, 0 < m ∧ ∀ x ∈ D, m ≤ F x := by
  rcases D.eq_empty_or_nonempty with rfl | ne
  · exact ⟨1, one_pos, by simp⟩
  · obtain ⟨x, hx, h⟩ := hD.exists_isMinOn ne c; exact ⟨F x, p x hx, fun y hy => h hy⟩

variable (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (cD : IsCompact D') (hD : D' ⊆ {e | e 0 ∈ J})
include hS
lemma home_n (y : Space) : Smo S.n y ∧ (y ∉ Z → ContDiffAt ℝ ∞ S.n y) := hS.n.at_rest y
lemma home_f (y : Space) : Smo S.f y ∧ (y ∉ Z → ContDiffAt ℝ ∞ S.f y) := hS.f.at_rest y
lemma home_Y (y : Space) : Smo S.Y y ∧ (y ∉ Z → ContDiffAt ℝ ∞ S.Y y) := hS.Y.at_rest y
include cD
/-- one number under n and f on a bounded piece -/
lemma low_nf : ∃ m, 0 < m ∧ ∀ e ∈ D', m ≤ S.n (place e) ∧ m ≤ S.f (place e) ∧ m ≤ S.n (place e) / S.f (place e) := by
  have cn : ContinuousOn (fun e : Event => S.n (place e)) D' := fun e _ => (hS.n.2.1 e trivial).continuousAt.continuousWithinAt
  have cf : ContinuousOn (fun e : Event => S.f (place e)) D' := fun e _ => (hS.f.2.1 e trivial).continuousAt.continuousWithinAt
  obtain ⟨a, a0, ha⟩ := low_on cD cn fun e _ => hS.n0 _
  obtain ⟨b, b0, hb⟩ := low_on cD cf fun e _ => hS.f0 _
  obtain ⟨c, c0, hc⟩ := low_on cD (cn.div cf fun e _ => (hS.f0 _).ne') fun e _ => div_pos (hS.n0 _) (hS.f0 _)
  exact ⟨min a (min b c), lt_min a0 (lt_min b0 c0), fun e he => ⟨(min_le_left _ _).trans (ha e he), ((min_le_right _ _).trans (min_le_left _ _)).trans (hb e he), ((min_le_right _ _).trans (min_le_right _ _)).trans (hc e he)⟩⟩
include oJ hG hD
/-- small enough for all events of a bounded piece -/
lemma fit_all : ∃ δ m, 0 < δ ∧ 0 < m ∧ ∀ e ∈ D', ∀ r, |r| ≤ δ → Fit S G r e ∧ m ≤ size S G r e := by
  obtain ⟨m, m0, hm⟩ := low_nf hS cD
  obtain ⟨Ba, a0, ha⟩ := hG.a.bd oJ cD hD
  obtain ⟨Bd, d0, hd⟩ := hG.d.bd oJ cD hD
  obtain ⟨Bs, s0, hs⟩ := (hG.s.kink oJ).bd oJ cD hD
  obtain ⟨δ, δ0, hδ⟩ := sheet_pos (A := D') (s := G.s) (B := Bs) fun e he => (hs e he).1
  refine ⟨min δ (m / (2 * (Ba + Bd + 1))), m / 2, lt_min δ0 (by positivity), by positivity, fun e he r hr => ?_⟩
  have r2 := hr.trans (min_le_right _ _)
  have small : ∀ B, 0 ≤ B → B ≤ Ba + Bd → ∀ v : ℝ, |v| ≤ B → -(m / 2) ≤ r * v := fun B b0 hB v hv => by
    have : |r * v| ≤ m / 2 := by
      rw [abs_mul]
      calc _ ≤ m / (2 * (Ba + Bd + 1)) * (Ba + Bd + 1) := mul_le_mul r2 (by linarith) (abs_nonneg _) (by positivity)
        _ = _ := by field_simp
    exact (abs_le.1 this).1
  obtain ⟨n1, f1, _⟩ := hm e he
  have x1 : m / 2 ≤ size S G r e := by have := small Bd d0 (by linarith) (G.d e) (by simpa using (hd e he).1); unfold size; linarith
  exact ⟨⟨by linarith, by have := small Ba a0 (by linarith) (G.a e) (by simpa using (ha e he).1); linarith, hδ e he r (hr.trans (min_le_left _ _))⟩, x1⟩

omit cD hD in
lemma beat_lat {e : Event} (he : e 0 ∈ J) : Lat (beat S G) e := by
  have n := (hS.n.lat isOpen_univ (e := e) trivial); have f := (hS.f.lat isOpen_univ (e := e) trivial)
  have f0 := (hS.f0 (place e)).ne'
  exact ((hG.a.lat oJ he).div f f0).sub ((n.mul (hG.d.lat oJ he)).div (f.pow 2) (pow_ne_zero 2 f0))
omit cD hD in
lemma beat_cd {e : Event} (he : e 0 ∈ J) (hz : place e ∉ Z) : ContDiffAt ℝ ∞ (beat S G) e := by
  obtain ⟨⟨n, f, _⟩, a, d, _⟩ := smooth_at hS oJ hG he hz
  have f0 := (hS.f0 (place e)).ne'
  exact (a.div f f0).sub ((n.mul d).div (f.pow 2) (pow_ne_zero 2 f0))

/-- MATTER'S PART TO SECOND ORDER -/
theorem two_clod (j : Fin k) : ∃ b, Two {e ∈ D' | place e ∉ Z} (fun e r => clod K S G j r e) (fun e => (K j).M (place e) * (S.n (place e) / S.f (place e)) + (K j).m (place e) * ((K j).f * S.Y (place e))) b
    fun e => (K j).M (place e) * (twice (fun x => S.n x / S.f x) (place e) (G.x j e) / 2 + ⟪G.x j e, grad (beat S G) e⟫ - G.d e / S.f (place e) * beat S G e - S.f (place e) ^ 5 / (2 * S.n (place e)) * ‖gait G j e‖ ^ 2)
      + (K j).m (place e) * (K j).f * (twice S.Y (place e) (G.x j e) / 2 + ⟪G.x j e, grad G.u e⟫) := by
  set A := {e ∈ D' | place e ∉ Z} with hA
  obtain ⟨B', hB'⟩ := (hG.x j).2 D' hD cD
  set B := max B' 0
  have B0 : 0 ≤ B := le_max_right _ _
  have hB : ∀ e ∈ A, ‖G.x j e‖ ≤ B := fun e he => (hB' e he.1).trans (le_max_left _ _)
  have cE := fat_compact (ρ := B) cD
  have hE := fat_time (ρ := B) hD
  set E := fat B D' with hEdef
  have ins : ∀ e ∈ A, ∀ r : ℝ, |r| ≤ 1 → e + r • emb (G.x j e) ∈ E := fun e he r hr => ⟨(e, r • G.x j e), ⟨he.1, by
    rw [mem_closedBall_zero_iff, norm_smul, Real.norm_eq_abs]; calc _ ≤ 1 * B := mul_le_mul hr (hB e he) (norm_nonneg _) zero_le_one
      _ = B := one_mul _⟩, by simp only [map_smul]⟩
  obtain ⟨R, hR⟩ := (cD.image (f := place) place_cd.continuous).isBounded.exists_norm_le
  have hR' : ∀ e ∈ A, ‖place e‖ ≤ R := fun e he => hR _ ⟨e, he.1, rfl⟩
  obtain ⟨m, m0, hm⟩ := low_nf hS cD
  obtain ⟨δ, m', δ0, m0', hf⟩ := fit_all hS oJ hG cE hE
  have sm := fun e (he : e ∈ A) => smooth_at hS oJ hG (hD he.1) he.2
  -- the clock's rate at the moved place
  have N1 := path2 (A := A) (x := G.x j) (F := fun y => S.n y / S.f y) (fun y => (home_n hS y).1.div (home_f hS y).1 (hS.f0 y).ne') hR' hB fun e he => ((home_n hS _).2 he.2).div ((home_f hS _).2 he.2) (hS.f0 _).ne'
  have b1 := path1 (A := A) (x := G.x j) (F := beat S G) cE (fun y hy => beat_lat hS oJ hG (hE hy)) hB ins fun e he => (beat_cd hS oJ hG (hD he.1) he.2).differentiableAt (by simp)
  have d1 := path1 (A := A) (x := G.x j) (F := G.d) cE (fun y hy => hG.d.lat oJ (hE hy)) hB ins fun e he => (sm e he).2.2.1.differentiableAt (by simp)
  have f1 := path1 (A := A) (x := G.x j) (F := fun e => S.f (place e)) cE (fun y _ => hS.f.lat isOpen_univ trivial) hB ins fun e he => (sm e he).1.2.1.differentiableAt (by simp)
  have x1 : Nul A (fun e r => size S G r (e + r • emb (G.x j e))) fun e => S.f (place e) := (f1.nul.add (Nul.r.mul d1.nul)).congr one_pos (fun _ _ _ _ => rfl) fun _ _ => by ring
  have x1i := x1.inv m0' (lt_min δ0 one_pos) (fun e he r hr => (hf _ (ins e he r (hr.trans (min_le_right _ _))) r (hr.trans (min_le_left _ _))).2) fun e _ => (hS.f0 _).ne'
  have cr := ((b1.nul.mul d1.nul).mul x1i).two
  have T := (N1.add b1.lift).sub cr
  have T' : Two A (fun e r => tick S G r (e + r • emb (G.x j e))) _ _ _ := T.congr (lt_min δ0 one_pos) (fun e he r hr => by
    have q := (hf _ (ins e he r (hr.trans (min_le_right _ _))) r (hr.trans (min_le_left _ _))).1.x
    have p := hS.f0 (place (e + r • emb (G.x j e)))
    rw [← place_moved]
    unfold tick beat; unfold size at q ⊢
    have q' := q.ne'; have p' := p.ne'
    field_simp; ring) (fun _ _ => rfl) (fun _ _ => rfl) fun _ _ => rfl
  -- speed
  have bb := fun a : Fin 3 => path1 (A := A) (x := G.x j) (F := fun e => G.b e a) cE (fun y hy => (hG.b.i oJ a).lat oJ (hE hy)) hB ins fun e he => ((sm e he).2.2.2.2.1 a).differentiableAt (by simp)
  have ss := fun a b : Fin 3 => path1 (A := A) (x := G.x j) (F := fun e => G.s e a b) cE (fun y hy => (hG.s.ij oJ a b).lat oJ (hE hy)) hB ins fun e he => ((sm e he).2.2.2.1 a b).differentiableAt (by simp)
  obtain ⟨V, hV⟩ := (hG.v j).2 D' hD cD
  have vv := fun a : Fin 3 => Nul.const (A := A) (a := fun e => D 0 (fun z => G.x j z a) e) ⟨V, fun e he => (vabs (WithLp.toLp 2 fun i => D 0 (fun z => G.x j z i) e : Space) a).trans (hV e he.1)⟩
  have dl := fun a b : Fin 3 => Nul.const (A := A) (a := fun _ => if a = b then (1 : ℝ) else 0) ⟨1, fun _ _ => by split_ifs <;> simp⟩
  have Q := (Nul.sum Finset.univ fun a _ => Nul.sum Finset.univ fun b _ => (((x1.mul x1).mul (x1.mul x1)).mul ((dl a b).add (Nul.r.mul (ss a b).nul))).mul (((vv a).add (bb a).nul).mul ((vv b).add (bb b).nul))).two
  have N0 : ∀ e ∈ A, √(S.n (place e) / S.f (place e) * (S.n (place e) / S.f (place e))) = S.n (place e) / S.f (place e) := fun e _ => Real.sqrt_mul_self (div_nonneg (hS.n0 _).le (hS.f0 _).le)
  have L := ((T'.mul T').sub Q).sqrt (m := m ^ 2) (pow_pos m0 2) fun e he => by
    have := (hm e he.1).2.2
    simp only [add_zero, sub_zero]; nlinarith
  -- the push's potential at the moved place
  have Y1 := path2 (A := A) (x := G.x j) (F := S.Y) (fun y => (home_Y hS y).1) hR' hB fun e he => (home_Y hS _).2 he.2
  have u1 := path1 (A := A) (x := G.x j) (F := G.u) cE (fun y hy => hG.u.lat oJ (hE hy)) hB ins fun e he => (sm e he).2.2.2.2.2.2.1.differentiableAt (by simp)
  obtain ⟨BM, hM⟩ := (hS.M j).2 D' (fun _ _ => trivial) cD
  obtain ⟨Bm, hm'⟩ := (hS.m j).2 D' (fun _ _ => trivial) cD
  have cM := Two.const (A := A) (a := fun e => (K j).M (place e)) ⟨BM, fun e he => hM e he.1⟩
  have cm := Two.const (A := A) (a := fun e => (K j).m (place e)) ⟨Bm, fun e he => hm' e he.1⟩
  refine ⟨_, ((cM.mul L).add (cm.mul ((Y1.add u1.lift).cmul (K j).f))).congr one_pos (fun e he r hr => ?_) (fun e he => ?_) (fun _ _ => rfl) fun e he => ?_⟩
  · unfold clod lump
    rw [spot_eq, place_moved]
    have dv : ∀ i, D 0 (fun z => r * (G.x j z) i) e = r * D 0 (fun z => G.x j z i) e := fun i => ((HasD.of ((sm e he).2.2.2.2.2.2.2.2 j i)).cmul r).v
    simp only [PiLp.smul_apply, smul_eq_mul]
    simp only [dv]
    congr 2
    · congr 2
      · ring
      · rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun b _ => ?_
        unfold shape; ring
    · ring
  · simp only [add_zero, sub_zero]; rw [N0 e he]
  · have g2 : ‖gait G j e‖ ^ 2 = ∑ a, (D 0 (fun z => G.x j z a) e + G.b e a) ^ 2 := by
      rw [EuclideanSpace.norm_sq_eq]; refine Finset.sum_congr rfl fun a _ => ?_
      rw [Real.norm_eq_abs, sq_abs]; rfl
    simp only [dot_grad', add_zero, sub_zero]
    rw [N0 e he, g2]
    have n0 := (hS.n0 (place e)).ne'; have f0 := (hS.f0 (place e)).ne'
    generalize twice (fun x => S.n x / S.f x) (place e) (G.x j e) = t1
    generalize twice S.Y (place e) (G.x j e) = t2
    generalize ⟪G.x j e, grad (beat S G) e⟫ = t3
    generalize ⟪G.x j e, grad G.u e⟫ = t4
    generalize fderiv ℝ (fun y => S.n y / S.f y) (place e) (G.x j e) = t5
    generalize beat S G e = t6
    generalize S.n (place e) = n at *; generalize S.f (place e) = f at *
    simp only [Fin.sum_univ_three, Fin.isValue, reduceIte, Fin.reduceEq]
    field_simp; ring
end LCC14
