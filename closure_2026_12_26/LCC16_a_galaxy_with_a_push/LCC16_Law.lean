import LCC16_Statement
import LCC14_Same
/-! What a ripple that keeps the names obeys: the two-sided form sums to nothing against every change that keeps them; and from it the law in time, for every ripple that fades and keeps the names. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G Φ X : Rip k} {e : Event} {t : ℝ} {m : ℕ} {Θ : Event → ℝ}

/-- X is nothing off C -/
def Off (C : Set Event) (X : Rip k) : Prop := ∀ e, e ∉ C → X.a e = 0 ∧ X.d e = 0 ∧ X.s e = 0 ∧ X.b e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0
/-! ### where nothing changes -/
lemma two_off' {C : Set Event} (cC : IsClosed C) (z : Off C X) (he : e ∉ C) : two c K S G X e = 0 := by
  have o : ∀ᶠ z in 𝓝 e, z ∉ C := cC.isOpen_compl.mem_nhds he
  have D0 : ∀ {F : Event → ℝ}, (∀ e ∉ C, F e = 0) → ∀ c, D c F e = 0 := fun h c => by rw [D_near (F := fun _ => 0) (o.mono h) c]; exact (HasD.const 0).v
  obtain ⟨a, d, s, b, l, u, p, x⟩ := z e he
  have j0 : jt X e = 0 := by
    refine Prod.ext (Prod.ext a (Prod.ext d (Prod.ext s (Prod.ext b (Prod.ext p (funext x)))))) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
    · funext i; exact D0 (fun e he => (z e he).1) _
    · funext i; exact D0 (fun e he => (z e he).2.1) _
    · funext i; exact D0 (fun e he => (z e he).2.2.2.2.2.1) _
    · funext i j; exact D0 (F := fun z => X.s z i j) (fun e he => by rw [(z e he).2.2.1]; rfl) _
    · funext m i j; exact D0 (F := fun z => X.s z i j) (fun e he => by rw [(z e he).2.2.1]; rfl) _
    · funext i j; exact D0 (F := fun z => X.b z j) (fun e he => by rw [(z e he).2.2.2.1]; rfl) _
    · funext j; ext i; exact D0 (F := fun z => X.x j z i) (fun e he => by rw [(z e he).2.2.2.2.2.2.2 j]; rfl) _
  have sw : swell S X e = 0 := by
    unfold swell LCC9.spread
    rw [D0 (fun e he => (z e he).2.1), b, Finset.sum_eq_zero fun i _ => D0 (F := fun z => X.b z i) (fun e he => by rw [(z e he).2.2.2.1]; rfl) i.succ, Finset.sum_eq_zero fun i _ => D0 (F := fun z => X.l z i) (fun e he => by rw [(z e he).2.2.2.2.1]; rfl) i.succ]; simp
  unfold two; rw [j0, sw]; unfold pol; rw [add_zero]
  have q0 : QQ c K S (place e) (0 : Jt k) = 0 := by
    unfold QQ q1 q2 q3 q4 q5 q6 q7 q8 q9 q10 q11
    have z1 : ∀ (F : Space → ℝ) y, twice F y 0 = 0 := fun F y => by unfold twice; simp
    simp [jtw, jga, dv, sa, pz, py, bt, dbt, Ja, Jd, Js, Jb, Jp, Jx, Jda, Jdd, Jdu, Jst, Jds, Jdb, Jv, z1, LCC10.one]
  rw [q0]; ring
lemma mv_off' {C : Set Event} {G' : Rip k} (s : Same C G G') (hC : IsClosed C) (he : e ∉ C) : moving c K S G' e - holding c K S G' e = moving c K S G e - holding c K S G e := by
  have o : ∀ᶠ z in 𝓝 e, z ∉ C := hC.isOpen_compl.mem_nhds he
  obtain ⟨a, d, s1, b, l, u, p, x⟩ := s e he
  have Da : ∀ c, D c G'.a e = D c G.a e := fun c => D_near (o.mono fun z hz => (s z hz).1) c
  have Dd : ∀ c, D c G'.d e = D c G.d e := fun c => D_near (o.mono fun z hz => (s z hz).2.1) c
  have Du : ∀ c, D c G'.u e = D c G.u e := fun c => D_near (o.mono fun z hz => (s z hz).2.2.2.2.2.1) c
  have Ds : ∀ c i j, D c (fun z => G'.s z i j) e = D c (fun z => G.s z i j) e := fun c i j => D_near (o.mono fun z hz => by simp only [(s z hz).2.2.1]) c
  have Db : ∀ c i, D c (fun z => G'.b z i) e = D c (fun z => G.b z i) e := fun c i => D_near (o.mono fun z hz => by simp only [(s z hz).2.2.2.1]) c
  have Dl : ∀ c i, D c (fun z => G'.l z i) e = D c (fun z => G.l z i) e := fun c i => D_near (o.mono fun z hz => by simp only [(s z hz).2.2.2.2.1]) c
  have Dx : ∀ j c i, D c (fun z => G'.x j z i) e = D c (fun z => G.x j z i) e := fun j c i => D_near (o.mono fun z hz => by simp only [(s z hz).2.2.2.2.2.2.2 j]) c
  have Dc : ∀ c, D c (beat S G') e = D c (beat S G) e := fun c => D_near (o.mono fun z hz => by simp only [beat, (s z hz).1, (s z hz).2.1]) c
  unfold moving holding twist swell gait bent strain pull veer LCC9.spread LCC9.grad
  simp only [Da, Dd, Du, Ds, Db, Dl, Dx, Dc, a, d, s1, b, u, p, x]
  simp only [beat, a, d]

/-! ### a change is read as fading -/
lemma _root_.LCC14.De.dims {F : Event → ℝ} (h : De Z J m F) : Dims Z J m F := fun t t' ht => by obtain ⟨B, _, b⟩ := h.bd t t' ht; exact ⟨B, b⟩
lemma Dims.de {F : Event → ℝ} (h : Dims Z J m F) (s : ∀ e, e 0 ∈ J → place e ∉ Z → ContinuousAt F e) : De Z J m F :=
  .of s fun t t' ht => by
    obtain ⟨B, b⟩ := h t t' ht
    exact ⟨|B|, abs_nonneg _, fun e he hz => (b e he hz).trans (by have := one_far (place e); gcongr; exact le_abs_self B)⟩
theorem Change.fd (hS : Home c K S Z) (oJ : IsOpen J) (h : Change Z J X) : Fd Z J X := by
  have sm := fun e he hz => sm_all (e := e) hS oJ h.fair he hz
  exact {
    u := h.u.1.de fun e he hz => (h.fair.u.1 e he hz).continuousAt
    j := {
      a := h.a.1.de fun e he hz => (h.fair.a.1 e he hz).continuousAt
      d := h.d.1.de fun e he hz => (h.fair.d.1 e he hz).continuousAt
      s := fun i l => ((h.s i l).1.de fun e he hz => ((sm e he hz).2.2.1 i l).continuousAt).mono (by norm_num)
      b := fun i => (h.b i).1.de fun e he hz => ((sm e he hz).2.2.2.1 i).continuousAt
      p := fun i => (h.p i).de fun e he hz => ((h.fair.p.i i).1 e he hz).continuousAt
      x := fun R m j i => ((h.fair.x j).i i).cut R m
      da := fun i => (h.a.2 i).de fun e he hz => (LCC10.D_cd' (n := 0) (h.fair.a.1 e he hz) _ (by simp)).continuousAt
      dd := fun i => (h.d.2 i).de fun e he hz => (LCC10.D_cd' (n := 0) (h.fair.d.1 e he hz) _ (by simp)).continuousAt
      du := fun i => (h.u.2 i).de fun e he hz => (LCC10.D_cd' (n := 0) (h.fair.u.1 e he hz) _ (by simp)).continuousAt
      st := fun i l => ((h.s i l).2 0).de fun e he hz => (LCC10.D_cd' (n := 0) ((sm e he hz).2.2.1 i l) _ (by simp)).continuousAt
      ds := fun m i l => ((h.s i l).2 m.succ).de fun e he hz => (LCC10.D_cd' (n := 0) ((sm e he hz).2.2.1 i l) _ (by simp)).continuousAt
      db := fun i l => ((h.b l).2 i).de fun e he hz => (LCC10.D_cd' (n := 0) ((sm e he hz).2.2.2.1 l) _ (by simp)).continuousAt
      v := fun R m j i => ((h.fair.v j).i i).cut R m } }
lemma Change.sh (hS : Home c K S Z) (oJ : IsOpen J) (h : Change Z J X) (i l) : De Z J 2 fun e => X.s e i l :=
  (h.s i l).1.de fun e he hz => ((sm_all (e := e) hS oJ h.fair he hz).2.2.1 i l).continuousAt
lemma Change.off (h : Change Z J X) : ∃ T : Set ℝ, IsCompact T ∧ T ⊆ J ∧ Off {e | e 0 ∈ T} X := h.ends
lemma time_cl {T : Set ℝ} (cT : IsCompact T) : IsClosed {e : Event | e 0 ∈ T} := cT.isClosed.preimage (continuous_apply 0)

/-! ### the first change of the action -/
section
variable (hS : Home c K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (h : Change Z J X)
include hS oJ hG h
/-- off Z it is the two-sided form -/
lemma turn (hz : place e ∉ Z) : deriv (fun t : ℝ => act c K S (plus G X t) e) 0 = two c K S G X e := by
  by_cases he : e 0 ∈ J
  · have : (fun t : ℝ => act c K S (plus G X t) e) = fun t => LCC14.act c K S G e + t * two c K S G X e + t ^ 2 * LCC14.act c K S X e := funext fun t => act_plus hS oJ hG h.fair he hz t
    rw [this]
    have d := (((hasDerivAt_id (0 : ℝ)).mul_const (two c K S G X e)).const_add (LCC14.act c K S G e)).add (((hasDerivAt_id (0 : ℝ)).pow 2).mul_const (LCC14.act c K S X e))
    refine (d.congr_deriv (g' := two c K S G X e) ?_).deriv; simp
  · obtain ⟨T, cT, hT, z⟩ := h.off
    have n : e ∉ {e : Event | e 0 ∈ T} := fun k => he (hT k)
    rw [two_off' (time_cl cT) z n]
    have sm : ∀ t, Same {e : Event | e 0 ∈ T} G (plus G X t) := fun t e he => by
      obtain ⟨a, d, s, b, l, u, p, x⟩ := z e he
      refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, fun j => ?_⟩ <;> simp only [plus, a, d, s, b, l, u, p, x, mul_zero, smul_zero, add_zero]
    have : (fun t : ℝ => act c K S (plus G X t) e) = fun _ => act c K S G e := funext fun t => mv_off' (sm t) (time_cl cT) n
    rw [this]; exact deriv_const _ _
end
lemma null (hS : Home c K S Z) : ∀ᵐ e : Event, place e ∉ Z := by have := place_null (Z := Z) hS.thin; rw [ae_iff]; simpa using this
/-- THE EQUATION: against every change that keeps the names the two-sided form sums to nothing -/
theorem Kept.two (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (A : Kept w K S Z J G) (h : Change Z J X) : ∫ e, two (w.par S.mu) K S G X e = 0 := by
  rw [← A.allowed X h]; exact integral_congr_ae ((null hS).mono fun e hz => (turn hS oJ A.fair h hz).symm)

/-! ### a ripple that fades and keeps the names, times a function of time, is such a change -/
/-- the shape has no slopes that add up, off Z -/
def Flat (Z : Set Space) (J : Set ℝ) (Φ : Rip k) : Prop := ∀ e, e 0 ∈ J → place e ∉ Z → ∀ j, ∑ i : Fin 3, D i.succ (fun z => Φ.s z i j) e = 0
/-- then also on Z -/
lemma Flat.all (hS : Home c K S Z) (oJ : IsOpen J) (hΦ : Fair Z J Φ) (f : Flat Z J Φ) (he : e 0 ∈ J) (j : Fin 3) : ∑ i : Fin 3, D i.succ (fun z => Φ.s z i j) e = 0 := by
  have cp : Continuous fun x : Space => pt (e 0) x := pt_cd.continuous.comp (by fun_prop : Continuous fun x : Space => (e 0, x))
  have at' : ∀ {f : Event → ℝ}, Kink Z J f → Continuous fun x : Space => f (pt (e 0) x) := fun {f} h => continuous_iff_continuousAt.2 fun x => ContinuousAt.comp (f := fun x => pt (e 0) x) (h.lat oJ (show pt (e 0) x 0 ∈ J from he)).cont cp.continuousAt
  have cs : Continuous fun x : Space => ∑ i : Fin 3, D i.succ (fun z => Φ.s z i j) (pt (e 0) x) := continuous_finsetSum _ fun i _ => at' ((hΦ.s.ij oJ i j).D oJ i.succ)
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using hS.thin
  have := all0 cs (nz.mono fun x hx => f (pt (e 0) x) he (by rwa [place_pt]) j) (place e)
  rwa [pt_place] at this
section
variable (hS : Home c K S Z) (oJ : IsOpen J) (hΦ : Fair Z J Φ) (fΦ : Fd Z J Φ) (sΦ : ∀ i l, De Z J 2 fun e => Φ.s e i l) (aΦ : Flat Z J Φ) {T : ℝ → ℝ} (cT : ContDiff ℝ ∞ T) (kT : HasCompactSupport T) (sT : tsupport T ⊆ J)
include cT
lemma tm_cd : ContDiff ℝ ∞ fun e : Event => T (e 0) := cT.comp (by fun_prop)
omit cT in
lemma tm_De (c0 : Continuous T) : De Z J 0 fun e => T (e 0) := .of (fun e _ _ => (c0.comp (continuous_apply 0)).continuousAt) fun t t' ht => by
  obtain ⟨B, b⟩ := (isCompact_Icc (a := t) (b := t')).exists_bound_of_continuousOn c0.continuousOn
  exact ⟨|B|, abs_nonneg _, fun e he _ => by rw [pow_zero, div_one]; exact (b (e 0) he).trans (le_abs_self B)⟩
lemma tm_sp {F : Event → ℝ} (h : ContDiffAt ℝ ∞ F e) (i : Fin 3) : D i.succ (fun z => T (z 0) * F z) e = T (e 0) * D i.succ F e := by
  have := HasD.tm (c := i.succ) (cT.differentiable (by simp) (e 0)).hasDerivAt (HasD.of (c := i.succ) h)
  simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add] at this; exact this.v
lemma tm_tm {F : Event → ℝ} (h : ContDiffAt ℝ ∞ F e) : D 0 (fun z => T (z 0) * F z) e = deriv T (e 0) * F e + T (e 0) * D 0 F e := by
  have := HasD.tm (c := 0) (cT.differentiable (by simp) (e 0)).hasDerivAt (HasD.of (c := 0) h)
  simpa using this.v
include hS oJ hΦ fΦ sΦ aΦ kT sT
theorem change_of : Change Z J (mulr (fun e => T (e 0)) Φ) := by
  have cT' : Continuous (deriv T) := (contDiff_infty_iff_deriv.1 cT).2.continuous
  have d0 := tm_De (Z := Z) (J := J) cT.continuous; have d1 := tm_De (Z := Z) (J := J) cT'
  have sm := fun e he hz => sm_all (e := e) hS oJ hΦ he hz
  have f := fΦ.j
  have v : ∀ {F : Event → ℝ} {m}, De Z J m F → Dims Z J m fun e => T (e 0) * F e := fun h => ((d0.mul h).mono (by omega)).dims
  have q : ∀ {F : Event → ℝ} (i : Fin 3), (∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) → De Z J 2 (D i.succ F) → Dims Z J 2 (D i.succ fun e => T (e 0) * F e) := fun i s h => ((d0.mul h).mono (m' := 2) (by omega)).congr (fun e he hz => tm_sp cT (s e he hz) i) |>.dims
  exact {
    fair := hΦ.mulr hS.thin oJ (tm_cd cT)
    ends := ⟨tsupport T, kT, sT, fun e he => by
      have : T (e 0) = 0 := image_eq_zero_of_notMem_tsupport he
      simp only [mulr, this, zero_smul, implies_true, and_self]⟩
    a := ⟨v f.a, fun i => q i hΦ.a.1 (f.da i)⟩
    d := ⟨v f.d, fun i => q i hΦ.d.1 (f.dd i)⟩
    u := ⟨v fΦ.u, fun i => q i hΦ.u.1 (f.du i)⟩
    b := fun l => ⟨v (f.b l), fun i => q i (fun e he hz => (sm e he hz).2.2.2.1 l) (f.db i l)⟩
    s := fun i l => ⟨v (sΦ i l), fun m => by
      refine Fin.cases ?_ (fun m => ?_) m
      · exact (((d1.mul (sΦ i l)).add (d0.mul (f.st i l))).mono (m' := 2) (by omega)).congr (fun e he hz => tm_tm cT ((sm e he hz).2.2.1 i l)) |>.dims
      · exact q m (fun e he hz => (sm e he hz).2.2.1 i l) (f.ds m i l)⟩
    p := fun i => v (f.p i)
    across := fun e he j => by
      have o : Flat Z J (mulr (fun e => T (e 0)) Φ) := fun e he hz j => by
        have : ∀ i : Fin 3, D i.succ (fun z => (mulr (fun e => T (e 0)) Φ).s z i j) e = T (e 0) * D i.succ (fun z => Φ.s z i j) e := fun i => tm_sp cT ((sm e he hz).2.2.1 i j) i
        rw [Finset.sum_congr rfl fun i _ => this i, ← Finset.mul_sum, aΦ e he hz j, mul_zero]
      exact o.all hS oJ (hΦ.mulr hS.thin oJ (tm_cd cT)) he j }
end
/-! ### the law -/
/-- G is a ripple that obeys the law in time against all ripples that fade and keep the names, and G' is how fast it changes; all that is asked of them off Z -/
structure Mo (c : Par) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (J : Set ℝ) (G G' : Rip k) : Prop where
  law : ∀ Φ : Rip k, Fair Z J Φ → Fd Z J Φ → (∀ i l, De Z J 2 fun e => Φ.s e i l) → Flat Z J Φ → ∀ T : ℝ → ℝ, ContDiff ℝ ∞ T → HasCompactSupport T → tsupport T ⊆ J →
    ∫ t, T t * ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (jt Φ (pt t x)) = -∫ t, deriv T t * ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (sl0 Φ (pt t x))
  fair : Fair Z J G
  fair' : Fair Z J G'
  fd : Fd Z J G
  fd' : Fd Z J G'
  grow : ∀ e, e 0 ∈ J → place e ∉ Z → swell S G e = 0
  across : ∀ e, e 0 ∈ J → place e ∉ Z → ∀ j, ∑ i : Fin 3, D i.succ (fun z => G.s z i j) e = 0
  ra : ∀ e, e 0 ∈ J → place e ∉ Z → G'.a e = D 0 G.a e ∧ G'.d e = D 0 G.d e ∧ G'.u e = D 0 G.u e
  rs : ∀ e, e 0 ∈ J → place e ∉ Z → ∀ i j, G'.s e i j = D 0 (fun z => G.s z i j) e
  rb : ∀ e, e 0 ∈ J → place e ∉ Z → ∀ i, G'.b e i = D 0 (fun z => G.b z i) e ∧ G'.p e i = D 0 (fun z => G.p z i) e
  rx : ∀ e, e 0 ∈ J → place e ∉ Z → ∀ j i, G'.x j e i = D 0 (fun z => G.x j z i) e

section
variable (E : Env c K S Z) (oJ : IsOpen J) (oc : J.OrdConnected) (hG : Fair Z J G) (fG : Fd Z J G)
include E oJ oc hG fG
/-- the sums over space and time, slice by slice -/
lemma halves (hΦ : Fair Z J Φ) (fΦ : Fd Z J Φ) (sΦ : ∀ i l, De Z J 2 fun e => Φ.s e i l) {T : ℝ → ℝ} (cT : ContDiff ℝ ∞ T) (kT : HasCompactSupport T) (sT : tsupport T ⊆ J) :
    ∫ e, (T (e 0) * pol (QQ c K S (place e)) (jt G e) (jt Φ e) + deriv T (e 0) * pol (QQ c K S (place e)) (jt G e) (sl0 Φ e)) = (∫ t, T t * ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (jt Φ (pt t x))) + ∫ t, deriv T t * ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (sl0 Φ (pt t x)) := by
  have hS := E.home
  have P := E.pol_De fG.j fΦ.j; have P0 := E.pol_De fG.j (sl0_Fad hS oJ hΦ fΦ sΦ)
  have cT' : Continuous (deriv T) := (contDiff_infty_iff_deriv.1 cT).2.continuous
  have b := P.fub hS.closed oJ hS.thin le_rfl cT.continuous kT sT oc
  have b0 := P0.fub hS.closed oJ hS.thin le_rfl cT' kT.deriv ((tsupport_deriv_subset (f := T)).trans sT) oc
  simp only [place_pt] at b b0
  rw [integral_add b.1 b0.1, b.2, b0.2]
/-- against a ripple times a function of time -/
lemma form (grow : ∀ e, e 0 ∈ J → place e ∉ Z → swell S G e = 0) (hΦ : Fair Z J Φ) {T : ℝ → ℝ} (cT : ContDiff ℝ ∞ T) (sT : tsupport T ⊆ J) (hz : place e ∉ Z) :
    two c K S G (mulr (fun e => T (e 0)) Φ) e = T (e 0) * pol (QQ c K S (place e)) (jt G e) (jt Φ e) + deriv T (e 0) * pol (QQ c K S (place e)) (jt G e) (sl0 Φ e) := by
  have hS := E.home
  by_cases he : e 0 ∈ J
  · have q := quad_at (c := c) (K := K) hS oJ hG he hz
    have h0 : HasD 0 (fun z : Event => T (z 0)) (deriv T (e 0)) e := by
      have := HasD.tm (c := 0) (cT.differentiable (by simp) (e 0)).hasDerivAt (HasD.const (c := 0) (e := e) 1); simpa using this
    have hi : ∀ i : Fin 3, HasD i.succ (fun z : Event => T (z 0)) 0 e := fun i => by
      have := HasD.tm (c := i.succ) (cT.differentiable (by simp) (e 0)).hasDerivAt (HasD.const (c := i.succ) (e := e) 1); simpa using this
    unfold two; rw [grow e he hz, jt_mulr hS oJ hΦ (tm_cd cT) he hz, h0.v]
    simp only [(hi _).v, zero_smul, Finset.sum_const_zero, add_zero, zero_mul, mul_zero, zero_div, sub_zero]
    rw [q.pol_add, q.pol_smul, q.pol_smul]
  · have t0 : T (e 0) = 0 := image_eq_zero_of_notMem_tsupport fun k => he (sT k)
    have t1 : deriv T (e 0) = 0 := image_eq_zero_of_notMem_tsupport fun k => he (sT (tsupport_deriv_subset (f := T) k))
    rw [t0, t1, two_off' (C := {e : Event | e 0 ∈ tsupport T}) ((isClosed_tsupport T).preimage (continuous_apply 0)) (fun e he => ?_) fun k => he (sT k)]
    · ring
    · have : T (e 0) = 0 := image_eq_zero_of_notMem_tsupport he
      simp only [mulr, this, zero_smul, implies_true, and_self]
end
section
variable {G' : Rip k} (E : Env c K S Z) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Mo c K S Z J G G')
include E oJ oc A
/-- slice by slice, for changes that neither shape the slices nor move matter -/
theorem law_slice (hΦ : Fair Z J Φ) (fΦ : Fd Z J Φ) (s0 : ∀ e, Φ.s e = 0) (x0 : ∀ j e, Φ.x j e = 0) (ht : t ∈ J) : ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (jt Φ (pt t x)) = 0 := by
  have hS := E.home
  have P := E.pol_De A.fd.j fΦ.j
  have cP := P.cont hS.closed oJ hS.thin le_rfl; simp only [place_pt] at cP
  refine still0 oJ (g := fun t => ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (jt Φ (pt t x))) cP (fun T cT kT sT => ?_) t ht
  rw [A.law Φ hΦ fΦ (fun i l => De.zero.congr fun e _ _ => by rw [s0]; rfl) (fun e _ _ j => Finset.sum_eq_zero fun i _ => by simp only [s0]; exact (HasD.const 0).v) T cT kT sT, neg_eq_zero]
  refine (integral_congr_ae (.of_forall fun t => ?_)).trans (integral_zero _ _)
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using hS.thin
  have : ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (sl0 Φ (pt t x)) = 0 := by
    refine (integral_congr_ae (nz.mono fun x hx => ?_)).trans (integral_zero _ _)
    have z : sl0 Φ (pt t x) = 0 := by unfold sl0; rw [s0]; simp only [x0]; rfl
    have t := two_diff hS hx
    simp only [z]; exact (QQ_quad c K S t.1 t.2).pol_zero _
  simp only [this, mul_zero]
end
end LCC16
