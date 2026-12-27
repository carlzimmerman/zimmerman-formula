import LCC15_Later3
import LCC15_FamOf
import LCC15_Rate5
import LCC15_State
/-! ONE MOTION told by its slices: its rates in the names of the family; and TWO motions in one state at one moment: the differences of their moving data are small near that moment, alike everywhere. -/
open MeasureTheory Set Filter Topology
set_option linter.unusedSectionVars false
namespace LCC15.Later
open LCC1 LCC2 LCC3 LCC13 LCC15.Fm
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
/-- the slices of one story at the times J -/
noncomputable abbrev G (w : Law) (J : Set ℝ) (S : Story k) : Fm J k := fam w (fun _ => S) Subtype.val
/-- mean charge, and the threshold's slope there -/
noncomputable def Mu (J : Set ℝ) (S : Story k) (i : J) : ℝ := S.F.mu (pt i 0)
noncomputable def Th (w : Law) (J : Set ℝ) (S : Story k) (i : J) : ℝ := deriv w.thr (Mu J S i)

section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Flat K J S)
include oJ hA hK M F
lemma b_is (i : J) (x : ℝ) : (G w J S).b i x = Lb S i x := (slc oJ hA hK M F i.2).b.2 x
lemma p_is (i : J) (x : ℝ) : (G w J S).p i x = LP S i x / Lb S i x ^ 2 := by unfold Fm.p; rw [b_is oJ hA hK M F]; rfl
lemma ga_is (i : J) (j : Fin k) (q : ℝ) : (G w J S).ga i j q = Lg S j i q := by unfold Fm.ga; rw [b_is oJ hA hK M F]; rfl
lemma Y_is (i : J) (x : ℝ) : deriv (LY S i) x = Y' w.c (G w J S) i x := by
  rw [(flat_push oJ hA hK M F i.2 x).deriv]; unfold Y' Fm.g; rw [p_is oJ hA hK M F, b_is oJ hA hK M F]; rfl
lemma r_is (i : J) (x : ℝ) : HasDerivAt (fun s => Lr S s x) (Rr (G w J S) i x) i := by
  refine (rate_r oJ hA hK M F i.2 x).congr_deriv ?_
  unfold Rr; rw [b_is oJ hA hK M F]; rfl
lemma V_is (i : J) : HasDerivAt (LV S A) (RV A (G w J S) (fun i => Lk S i) i) i := by
  refine (rate_V oJ hA hK M F i.2).congr_deriv ?_
  unfold RV; simp only [b_is oJ hA hK M F]; rfl
lemma v_is (i : J) : Rd A ((G w J S).v i) = LV S A i := by unfold LV; exact Rd_congr fun x => by unfold Fm.v; rw [b_is oJ hA hK M F]; rfl
lemma V_pos (i : J) : 0 < LV S A i := by
  rw [← v_is (w := w) oJ hA hK M F]
  have E := fam_eqs (w := w) (S := fun _ : J => S) (s := Subtype.val) hA hK fun i => ⟨J, oJ, i.2, M, F⟩
  exact intervalIntegral.intervalIntegral_pos_of_pos ((E.cv i).intervalIntegrable _ _) (E.v0 i) hA
lemma k_is (i : J) : HasDerivAt (Lk S) (Rk A w.c (G w J S) (Th w J S) (Mu J S) i) i := by
  refine (rate_k oJ hA hK M F i.2).congr_deriv ?_
  have V := V_pos oJ hA hK M F i
  have e : S.kp (pt i 0) = kap A w.c (G w J S) (Th w J S) i := by
    unfold kap; rw [v_is oJ hA hK M F, eq_div_iff V.ne', flat_kp oJ hA hK M F i.2]
    refine Rd_congr fun x => ?_
    unfold TT; rw [p_is oJ hA hK M F, b_is oJ hA hK M F]; rfl
  rw [e]; rfl
lemma X_is (i : J) (j : Fin k) (q : ℝ) : HasDerivAt (fun s => LX S j s q) (RX (G w J S) i j q) i := by
  refine (rate_X oJ hA hK M F i.2 j q).congr_deriv ?_
  unfold RX; rw [b_is oJ hA hK M F, ga_is oJ hA hK M F]; rfl
lemma w_is (i : J) (j : Fin k) (q : ℝ) (h : Km K j q ≠ 0) : HasDerivAt (fun s => Lw S j s q) (Rw w.c (Km K) (Kh K) (G w J S) i j q) i := by
  refine (rate_w oJ hA hK M F i.2 j q h).congr_deriv ?_
  unfold Rw; rw [Y_is oJ hA hK M F, b_is oJ hA hK M F, ga_is oJ hA hK M F]; rfl
lemma Q_is (i : J) : HasDerivAt (fun s => Rd A (LQ S s)) (RQ A w.c (Km K) (G w J S) i) i := by
  refine (rate_Q oJ hA hK M F i.2).congr_deriv ?_
  unfold RQ Q1 Q2 Fm.W; simp only [b_is oJ hA hK M F, ga_is oJ hA hK M F, p_is oJ hA hK M F]
  exact congrArg₂ (· + ·) rfl (congrArg _ (Finset.sum_congr rfl fun j _ => Rd_congr fun q => mul_assoc _ _ _))
/-- what is nowhere steep near t -/
lemma stp (ht : t ∈ J) : Stp (comap Subtype.val (𝓝 t)) (G w J S) := by
  have g : ∀ {f : ℝ → ℝ → ℝ}, Steep t f → Lp (comap (Subtype.val : J → ℝ) (𝓝 t)) fun i => f i := fun ⟨L, L0, h⟩ => ⟨L, L0, tendsto_comap.eventually h⟩
  exact ⟨g (near_r oJ hA hK M F ht).2, g (near_Q oJ hA hK M F ht).2, g (near_B' oJ hA hK M F ht).2, g (near_N' oJ hA hK M F ht).2⟩
/-- the mean charge has no jump -/
lemma mu_to (ht : t ∈ J) : ContinuousAt (fun s => S.F.mu (pt s 0)) t := by
  have c : ContinuousAt (fun s => (∑ j, Rd A (Kc K j)) / LV S A s) t := continuousAt_const.div (V_is (w := w) oJ hA hK M F ⟨t, ht⟩).continuousAt (V_pos oJ hA hK M F ⟨t, ht⟩).ne'
  refine c.congr ((oJ.eventually_mem ht).mono fun s hs => ?_)
  exact ((eq_div_iff (V_pos oJ hA hK M F ⟨s, hs⟩).ne').2 (flat_mu oJ hA hK M F hs)).symm
end one

section two
/-- one number per time with no jump: bounded near t -/
lemma bd_num {f : ℝ → ℝ} (c : ContinuousAt f t) : Bd (comap (Subtype.val : J → ℝ) (𝓝 t)) fun i (_ : ℝ) => f i := by
  refine ⟨|f t| + 1, by positivity, tendsto_comap.eventually (p := fun s => ∀ _ : ℝ, |f s| ≤ |f t| + 1) ?_⟩
  have := (c.abs.tendsto).eventually (gt_mem_nhds (lt_add_one |f t|))
  exact this.mono fun s h _ => h.le
/-- equal at t and without jumps: near each other -/
lemma un_num {f g : ℝ → ℝ} (cf : ContinuousAt f t) (cg : ContinuousAt g t) (h : f t = g t) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ s in 𝓝 t, |f s - g s| ≤ ε := by
  have c := (cf.sub cg).abs.tendsto
  simp only [Pi.sub_apply, h, sub_self, abs_zero] at c
  exact (c.eventually (gt_mem_nhds hε)).mono fun s h => h.le
lemma un_two {f g : ℝ → ℝ → ℝ} (cf : Unif t f) (cg : Unif t g) {P : ℝ → Prop} (h : ∀ x, P x → f t x = g t x) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ s in 𝓝 t, ∀ x, P x → |f s x - g s x| ≤ ε := by
  filter_upwards [cf (ε / 2) (by linarith), cg (ε / 2) (by linarith)] with s a b x p
  have e : f s x - g s x = f s x - f t x - (g s x - g t x) := by rw [h x p]; ring
  rw [e]; exact (abs_sub _ _).trans (by linarith [a x, b x])

/-- the moving data as one family: ratio of lengths at every height, places and momenta of the bits with rest mass, three numbers -/
abbrev Ix (K : Fin k → Kind) := ℝ ⊕ Bit (Km K) ⊕ Bit (Km K) ⊕ Fin 3
noncomputable def mv (A : ℝ) (S S' : Story k) : Ix K → ℝ → ℝ
  | .inl x => fun s => Lr S' s x - Lr S s x
  | .inr (.inl p) => fun s => LX S' p.1.1 s p.1.2 - LX S p.1.1 s p.1.2
  | .inr (.inr (.inl p)) => fun s => Lw S' p.1.1 s p.1.2 - Lw S p.1.1 s p.1.2
  | .inr (.inr (.inr n)) => fun s => ![Lk S' s - Lk S s, LV S' A s - LV S A s, Rd A (LQ S' s) - Rd A (LQ S s)] n
/-- at a time -/
lemma mv_all {s : ℝ} {P : ℝ → Prop} : (∀ n : Ix K, P (mv A S S' n s)) ↔ (∀ x, P (Lr S' s x - Lr S s x)) ∧ (∀ p : Bit (Km K), P (LX S' p.1.1 s p.1.2 - LX S p.1.1 s p.1.2)) ∧
    (∀ p : Bit (Km K), P (Lw S' p.1.1 s p.1.2 - Lw S p.1.1 s p.1.2)) ∧ P (Lk S' s - Lk S s) ∧ P (LV S' A s - LV S A s) ∧ P (Rd A (LQ S' s) - Rd A (LQ S s)) := by
  constructor
  · intro h
    exact ⟨fun x => h (.inl x), fun p => h (.inr (.inl p)), fun p => h (.inr (.inr (.inl p))), h (.inr (.inr (.inr 0))), h (.inr (.inr (.inr 1))), h (.inr (.inr (.inr 2)))⟩
  · rintro ⟨a, b, c, d, e, f⟩ (x | p | p | n)
    · exact a x
    · exact b p
    · exact c p
    · fin_cases n
      · exact d
      · exact e
      · exact f
/-- their rates -/
noncomputable def mr (w : Law) (J : Set ℝ) (A : ℝ) (S S' : Story k) : Ix K → J → ℝ
  | .inl x => fun i => Rr (G w J S') i x - Rr (G w J S) i x
  | .inr (.inl p) => fun i => RX (G w J S') i p.1.1 p.1.2 - RX (G w J S) i p.1.1 p.1.2
  | .inr (.inr (.inl p)) => fun i => Rw w.c (Km K) (Kh K) (G w J S') i p.1.1 p.1.2 - Rw w.c (Km K) (Kh K) (G w J S) i p.1.1 p.1.2
  | .inr (.inr (.inr n)) => fun i => ![Rk A w.c (G w J S') (Th w J S') (Mu J S') i - Rk A w.c (G w J S) (Th w J S) (Mu J S) i, RV A (G w J S') (fun i => Lk S' i) i - RV A (G w J S) (fun i => Lk S i) i,
      RQ A w.c (Km K) (G w J S') i - RQ A w.c (Km K) (G w J S) i] n

variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Flat K J S) (F' : Flat K J S')
include oJ hA hK M M' F F'
lemma mv_d (n : Ix K) (i : J) : HasDerivAt (mv A S S' n) (mr w J A S S' n i) i := by
  rcases n with x | p | p | n
  · exact (r_is oJ hA hK M' F' i x).sub (r_is oJ hA hK M F i x)
  · exact (X_is oJ hA hK M' F' i _ _).sub (X_is oJ hA hK M F i _ _)
  · exact (w_is oJ hA hK M' F' i _ _ p.2).sub (w_is oJ hA hK M F i _ _ p.2)
  · fin_cases n
    · exact (k_is oJ hA hK M' F' i).sub (k_is oJ hA hK M F i)
    · exact (V_is oJ hA hK M' F' i).sub (V_is oJ hA hK M F i)
    · exact (Q_is oJ hA hK M' F' i).sub (Q_is oJ hA hK M F i)
/-- the same at t: as near as one likes, near t -/
lemma mv_u (ht : t ∈ J) (m : Mov K A t S S') (ε : ℝ) (hε : 0 < ε) : ∀ᶠ s in 𝓝 t, ∀ n : Ix K, |mv A S S' n s| ≤ ε := by
  have a := un_two (P := fun _ => True) (near_r oJ hA hK M' F' ht).1 (near_r oJ hA hK M F ht).1 (fun x _ => m.r x) hε
  have b := eventually_all.2 fun j => un_two (near_X oJ hA hK M' F' ht j) (near_X oJ hA hK M F ht j) (m.X j) hε
  have c := eventually_all.2 fun j => un_two (near_w oJ hA hK M' F' ht j) (near_w oJ hA hK M F ht j) (m.w j) hε
  have d := un_num (k_is oJ hA hK M' F' ⟨t, ht⟩).continuousAt (k_is oJ hA hK M F ⟨t, ht⟩).continuousAt m.k hε
  have e := un_num (V_is oJ hA hK M' F' ⟨t, ht⟩).continuousAt (V_is oJ hA hK M F ⟨t, ht⟩).continuousAt m.V hε
  have f := un_num (Q_is oJ hA hK M' F' ⟨t, ht⟩).continuousAt (Q_is oJ hA hK M F ⟨t, ht⟩).continuousAt m.Q hε
  filter_upwards [a, b, c, d, e, f] with s a b c d e f
  exact (mv_all (P := fun y => |y| ≤ ε)).2 ⟨fun x => a x trivial, fun p => b _ _ p.2, fun p => c _ _ p.2, d, e, f⟩
/-- mean charges, and the threshold's slopes there, are as near as the volumes -/
lemma mu_near (ht : t ∈ J) (hthr : ContDiffAt ℝ 2 w.thr (S.F.mu (pt t 0))) (V0 : LV S' A t = LV S A t) {e : J → ℝ} (e1 : On (comap Subtype.val (𝓝 t)) (fun _ => 1) e)
    (hV : On (comap Subtype.val (𝓝 t)) e fun i => LV S' A i - LV S A i) :
    (Tw (comap Subtype.val (𝓝 t)) e (fun i (_ : ℝ) => Mu J S' i) fun i _ => Mu J S i) ∧ Tw (comap Subtype.val (𝓝 t)) e (fun i (_ : ℝ) => Th w J S' i) fun i _ => Th w J S i := by
  have cV := (V_is (w := w) oJ hA hK M F ⟨t, ht⟩).continuousAt
  have cV' := (V_is (w := w) oJ hA hK M' F' ⟨t, ht⟩).continuousAt
  have p := V_pos oJ hA hK M F ⟨t, ht⟩
  have p' := V_pos oJ hA hK M' F' ⟨t, ht⟩
  have lo : ∀ {f : ℝ → ℝ}, ContinuousAt f t → 0 < f t → Lo (comap (Subtype.val : J → ℝ) (𝓝 t)) fun i (_ : ℝ) => f i := fun {f} c h =>
    ⟨f t / 2, by linarith, tendsto_comap.eventually ((c.tendsto.eventually (lt_mem_nhds (half_lt_self h))).mono fun s h _ => h.le)⟩
  have tV : Tw (comap Subtype.val (𝓝 t)) e (fun i (_ : ℝ) => LV S' A i) fun i _ => LV S A i := .of (bd_num cV) hV.fn e1
  have tm : Tw (comap Subtype.val (𝓝 t)) e (fun i (_ : ℝ) => Mu J S' i) fun i _ => Mu J S i := by
    have q := (Tw.const (l := comap (Subtype.val : J → ℝ) (𝓝 t)) (e := e) (α := ℝ) (∑ j, Rd A (Kc K j))).div tV (lo cV' p') (lo cV p)
    have x : ∀ i, Mu J S i = (∑ j, Rd A (Kc K j)) / LV S A i := fun i => (eq_div_iff (V_pos oJ hA hK M F i).ne').2 (flat_mu oJ hA hK M F i.2)
    have x' : ∀ i, Mu J S' i = (∑ j, Rd A (Kc K j)) / LV S' A i := fun i => (eq_div_iff (V_pos oJ hA hK M' F' i).ne').2 (flat_mu oJ hA hK M' F' i.2)
    simp only [x, x']; exact q
  refine ⟨tm, ?_⟩
  have mt : S'.F.mu (pt t 0) = S.F.mu (pt t 0) := by
    have a := flat_mu oJ hA hK M F ht; have b := flat_mu oJ hA hK M' F' ht
    rw [V0] at b; exact mul_right_cancel₀ p.ne' (b.trans a.symm)
  have d : ContDiffAt ℝ 1 (deriv w.thr) (S.F.mu (pt t 0)) := (hthr.fderiv_right (m := 1) (by norm_num)).clm_apply contDiffAt_const
  obtain ⟨L, U, hU, lip⟩ := d.exists_lipschitzOnWith
  have c1 := mu_to oJ hA hK M F ht
  have c2 := mu_to oJ hA hK M' F' ht
  have in1 : ∀ᶠ i : J in comap Subtype.val (𝓝 t), Mu J S i ∈ U := tendsto_comap.eventually (c1.tendsto.eventually hU)
  have in2 : ∀ᶠ i : J in comap Subtype.val (𝓝 t), Mu J S' i ∈ U := tendsto_comap.eventually (c2.tendsto.eventually (by rw [mt]; exact hU))
  refine .of (bd_num (f := fun s => deriv w.thr (S.F.mu (pt s 0))) (d.continuousAt.comp (f := fun s => S.F.mu (pt s 0)) c1)) ?_ e1
  obtain ⟨C, C0, h⟩ := tm.d
  refine ⟨L * C, by positivity, ?_⟩
  filter_upwards [h, in1, in2] with i h a b x
  have l := lip.dist_le_mul _ b _ a
  rw [Real.dist_eq, Real.dist_eq] at l
  exact l.trans ((mul_le_mul_of_nonneg_left (h x) L.coe_nonneg).trans_eq (by ring))
/-- THE RATES ARE AT MOST A FIXED NUMBER TIMES THE LARGEST DIFFERENCE -/
theorem mr_e (ht : t ∈ J) (hthr : ContDiffAt ℝ 2 w.thr (S.F.mu (pt t 0))) (V0 : LV S' A t = LV S A t) {e o : J → ℝ} (D : Duo A w.c (Km K) (Kh K) (comap Subtype.val (𝓝 t)) e o (G w J S) (G w J S'))
    (H : Cl w.c (comap Subtype.val (𝓝 t)) e (G w J S) (G w J S')) (hk : On (comap Subtype.val (𝓝 t)) e fun i => Lk S' i - Lk S i) (hV : On (comap Subtype.val (𝓝 t)) e fun i => LV S' A i - LV S A i) :
    Od (comap Subtype.val (𝓝 t)) e fun i (n : Ix K) => mr w J A S S' n i := by
  have P := stp oJ hA hK M F ht
  obtain ⟨tm, tT⟩ := mu_near oJ hA hK M M' F F' ht hthr V0 D.e1 hV
  have tk : Tw (comap Subtype.val (𝓝 t)) e (fun i (_ : ℝ) => Lk S' i) fun i _ => Lk S i := .of (bd_num (k_is (w := w) oJ hA hK M F ⟨t, ht⟩).continuousAt) hk.fn D.e1
  obtain ⟨C1, p1, h1⟩ := dRr D H
  obtain ⟨C2, p2, h2⟩ := dRX D H P
  obtain ⟨C3, p3, h3⟩ := dRw D H P
  obtain ⟨C4, p4, h4⟩ := dRk D H tT tm
  obtain ⟨C5, p5, h5⟩ := dRV D H tk
  obtain ⟨C6, p6, h6⟩ := dRQ D H P
  refine ⟨C1 + C2 + C3 + C4 + C5 + C6, by positivity, ?_⟩
  filter_upwards [h1, h2, h3, h4, h5, h6] with i h1 h2 h3 h4 h5 h6 n
  have up : ∀ {C y : ℝ}, C ≤ C1 + C2 + C3 + C4 + C5 + C6 → |y| ≤ C * |e i| → |y| ≤ (C1 + C2 + C3 + C4 + C5 + C6) * |e i| := fun a b => b.trans (mul_le_mul_of_nonneg_right a (abs_nonneg _))
  rcases n with x | p | p | n
  · exact up (by linarith) (h1 x)
  · exact up (by linarith) (h2 p)
  · exact up (by linarith) (h3 p)
  · fin_cases n
    · exact up (by linarith) h4
    · exact up (by linarith) h5
    · exact up (by linarith) h6
end two
end LCC15.Later
