import LCC15_DuoLater3
import LCC15_State
import LCC15_Coer
/-! The slices of one story at the times near t are near that at t. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
namespace DuoL
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
lemma ev {p : ℝ → Prop} (h : ∀ᶠ s in 𝓝 t, p s) : ∀ᶠ i : J in LCC15.nearJ J t, p i := h.comap _
lemma sm_of {f : ℝ → ℝ → ℝ} (h : Unif t f) : Sm (LCC15.nearJ J t) fun (i : J) x => f i x - f t x := fun ε hε => ev (h ε hε)
/-- a number of the slice without jumps in time -/
lemma lim {z : ℝ → ℝ} (h : ContinuousAt z t) : Tendsto (fun i : J => z i) (LCC15.nearJ J t) (𝓝 (z t)) := h.tendsto.comp tendsto_comap
lemma sm_num {z : ℝ → ℝ} (h : ContinuousAt z t) : Sm (LCC15.nearJ J t) fun (i : J) (_ : ℝ) => z i - z t := .num (by simpa using (lim (J := J) h).sub_const (z t))
lemma on_num {ι : Type*} {l : Filter ι} {z : ι → ℝ} {a : ℝ} (h : Tendsto z l (𝓝 a)) : On l (fun _ => 1) z :=
  ⟨|a| + 1, by positivity, (h.abs.eventually (gt_mem_nhds (lt_add_one _))).mono fun i hi => by rw [abs_one, mul_one]; exact hi.le⟩
lemma at0 {f : Event → ℝ} (h : ContinuousAt f (pt t 0)) : ContinuousAt (fun s => f (pt s 0)) t :=
  ContinuousAt.comp (f := fun s => pt s 0) h (pt_cd.continuous.comp (by fun_prop : Continuous fun s : ℝ => (s, (0 : ℝ)))).continuousAt
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J)
lemma c_mu (M : Motion w K J A S) (ht : t ∈ J) : ContinuousAt (fun s => S.F.mu (pt s 0)) t := at0 (M.even.2.2 (pt t 0) ht).continuousAt
lemma c_nu (M : Motion w K J A S) (ht : t ∈ J) : ContinuousAt (fun s => S.F.nu (pt s 0)) t := at0 (M.even.1 (pt t 0) ht).continuousAt
lemma c_k (M : Motion w K J A S) (ht : t ∈ J) : ContinuousAt (Lk S) t := at0 (f := S.grow) (grow_c1 M (e := pt t 0) ht).continuousAt
lemma c_c1 (M : Motion w K J A S) (ht : t ∈ J) : ContinuousAt (S.c1 w) t := by
  have he : (pt t 0) 0 ∈ J := ht
  have a : ContinuousAt (fun e => -2 * D 0 S.grow e - 24 * Real.pi * w.c.G * S.kp e * S.F.mu e) (pt t 0) :=
    (continuousAt_const.mul (D_ca (grow_c1 M he) 0)).sub ((continuousAt_const.mul (kp_c1 M he).continuousAt).mul (M.even.2.2 _ he).continuousAt)
  have b := at0 a
  simp only [pt_zero] at b
  exact b
include oJ hA hK M F
lemma eqsJ : (ofJ w J S).Eqs A w.c (Km K) (Kh K) := fam_eqs hA hK fun i => ⟨J, oJ, i.2, M, F⟩
lemma bJ (i : J) (x : ℝ) : (ofJ w J S).b i x = Lb S i x := (slc oJ hA hK M F i.2).b.2 x
include ht
theorem exNr : ∃ o : J → ℝ, (∀ i, 0 ≤ o i) ∧ Nr A w.c (Km K) (Kh K) (LCC15.nearJ J t) o (ofJ w J S) ⟨t, ht⟩ := by
  have cth : ContinuousAt (fun s => w.thr (S.F.mu (pt s 0))) t := ContinuousAt.comp (f := fun s => S.F.mu (pt s 0)) (M.thr (pt t 0) ht).continuousAt (c_mu M ht)
  have cka : ContinuousAt (fun s => Lk S s ^ 2 / 3 - w.Lam) t := (((c_k M ht).pow 2).div_const 3).sub continuousAt_const
  obtain ⟨o1, p1, l1, a⟩ := gather (l := LCC15.nearJ J t) (f := ![fun (i : J) x => Lr S i x - Lr S t x, fun (i : J) x => LB S i x - LB S t x, fun (i : J) x => deriv (LB S i) x - deriv (LB S t) x, fun (i : J) x => LN S i x - LN S t x,
      fun (i : J) x => deriv (LN S i) x - deriv (LN S t) x, fun (i : J) x => LQ S i x - LQ S t x, fun (i : J) x => LP S i x - LP S t x, fun (i : J) x => LY S i x - LY S t x,
      fun (i : J) (_ : ℝ) => w.thr (S.F.mu (pt i 0)) - w.thr (S.F.mu (pt t 0)), fun (i : J) (_ : ℝ) => S.F.nu (pt i 0) - S.F.nu (pt t 0), fun (i : J) (_ : ℝ) => S.c1 w i - S.c1 w t,
      fun (i : J) (_ : ℝ) => (Lk S i ^ 2 / 3 - w.Lam) - (Lk S t ^ 2 / 3 - w.Lam)]) (by
    intro j; fin_cases j
    · exact sm_of (near_r oJ hA hK M F ht).1
    · exact sm_of (near_B oJ hA hK M F ht).1
    · exact sm_of (near_B' oJ hA hK M F ht).1
    · exact sm_of (near_N oJ hA hK M F ht).1
    · exact sm_of (near_N' oJ hA hK M F ht).1
    · exact sm_of (near_Q oJ hA hK M F ht).1
    · exact sm_of (near_P oJ hA hK M F ht)
    · exact sm_of (near_Y oJ hA hK M F ht)
    · exact sm_num cth
    · exact sm_num (c_nu M ht)
    · exact sm_num (c_c1 M ht)
    · exact sm_num cka)
  exact ⟨o1, p1, hA, eqsJ oJ hA hK M F, l1, a 0, a 1, a 2, a 3, a 4, a 5, a 6, a 7, a 8, a 9, a 10, a 11⟩
/-- momenta are bounded -/
lemma bwJ : Bd (LCC15.nearJ J t) fun (i : J) (p : Bit (Km K)) => (ofJ w J S).w i p.1.1 p.1.2 := by
  have sl := slc oJ hA hK M F ht
  choose m m0 hm using fun j => Coer.above hA (sl.w j).1 (sl.w j).2
  refine ⟨(∑ j, m j) + 1, by have := Finset.sum_nonneg fun j (_ : j ∈ Finset.univ) => m0 j; linarith, ?_⟩
  filter_upwards [ev (J := J) (eventually_all.2 fun j => near_w oJ hA hK M F ht j 1 one_pos)] with i hi p
  have a := hi p.1.1 p.1.2
  have b := hm p.1.1 p.1.2
  have c := Finset.single_le_sum (fun j _ => m0 j) (Finset.mem_univ p.1.1)
  have d := abs_sub_abs_le_abs_sub (Lw S p.1.1 i p.1.2) (Lw S p.1.1 t p.1.2)
  show |Lw S p.1.1 i p.1.2| ≤ _
  linarith
lemma densJ : ∃ R, 0 ≤ R ∧ ∀ᶠ i in LCC15.nearJ J t, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => Km K j q * φ ((ofJ w J S).X i j q)) ≤ R * Rd A φ := by
  obtain ⟨R, R0, h⟩ := near_dens oJ hA hK M F ht
  exact ⟨R, R0, ev h⟩
omit ht in
lemma VJ (i : J) : Rd A ((ofJ w J S).v i) = LV S A i := Rd_congr fun x => by unfold Fm.v; rw [bJ oJ hA hK M F]; rfl
/-- the volume is bounded from below -/
lemma lowV : ∃ c > 0, ∀ᶠ i : J in LCC15.nearJ J t, c ≤ LV S A i := by
  have E := eqsJ oJ hA hK M F
  have p : 0 < LV S A t := by
    rw [← VJ oJ hA hK M F ⟨t, ht⟩]
    exact intervalIntegral.intervalIntegral_pos_of_pos (ii (E.cv _) _ _) (E.v0 _) hA
  exact ⟨LV S A t / 2, half_pos p, ((lim (rate_V oJ hA hK M F ht).continuousAt).eventually (lt_mem_nhds (half_lt_self p))).mono fun i hi => hi.le⟩
/-- both forms have one sign -/
lemma forms (W : Within w K A t S) : CoerN A w.c.G ((ofJ w J S).r ⟨t, ht⟩) ((ofJ w J S).b ⟨t, ht⟩) ((ofJ w J S).N ⟨t, ht⟩) ((ofJ w J S).Y ⟨t, ht⟩) ((ofJ w J S).c1 ⟨t, ht⟩) ((ofJ w J S).nu ⟨t, ht⟩) ∧
    CoerB A w.c.G ((ofJ w J S).r ⟨t, ht⟩) ((ofJ w J S).b ⟨t, ht⟩) ((ofJ w J S).N ⟨t, ht⟩) ((ofJ w J S).Y ⟨t, ht⟩) ((ofJ w J S).H w.c ⟨t, ht⟩) ((ofJ w J S).ka ⟨t, ht⟩) ((ofJ w J S).c1 ⟨t, ht⟩) ((ofJ w J S).nu ⟨t, ht⟩) := by
  obtain ⟨lo, hi, d, C, R, Sh⟩ := W
  have b : (ofJ w J S).b ⟨t, ht⟩ = Lb S t := funext (bJ oJ hA hK M F ⟨t, ht⟩)
  have h : (ofJ w J S).H w.c ⟨t, ht⟩ = fun x => Hs w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2) := funext fun x => by unfold Fm.H Fm.p; rw [b]; rfl
  rw [b, h]
  exact ⟨coer_clock oJ hA hK M F ht R, coer_shape oJ hA hK M F ht R Sh⟩
end eqs
end DuoL
end LCC15
