import LCC18_State
import LCC19_Statement
import LCC19_p18State1
import LCC19_p18Rate1
/-! For the wider class of motions: what LCC18_State proves of a motion, changed in 7 places where the wider class asks for it. One state, the same moving data; the same matter, the same box and the same wave, the same moving data; and back: the moving data with lengths, clock and unequal growth tell that two motions are one. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC18
open LCC2 hiding Box
open LCC15 hiding Box LB LQ LV La_pos La_r La_sq Lb Lb_pos Lr Lr_pos Lw Mov bulk_flat grow_one h_diag mb_diff mb_flat mb_lane mov_of_box mov_of_look one_of_even pace_flat rate_V skew
open LCC1 LCC3
open LCC13
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up sD)
open LCC15.State (spread_out speed_back)
open LCC19.State
open LCC18.State hiding along_two beat_flat logs low mom_speed pace_pos pace_sum skew_flat stretch_mb stuff_same
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
/-- places and momenta by the statement's names -/
lemma State.stuff_same (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (r : ∀ x, Lr S' t x = Lr S t x) (m : Matter K t S S') :
    (∀ j q, Km K j q ≠ 0 → LX S' j t q = LX S j t q) ∧ ∀ j q, Km K j q ≠ 0 → Lw S' j t q = Lw S j t q := by
  have X : ∀ j q, Km K j q ≠ 0 → LX S' j t q = LX S j t q := fun j q h => by
    unfold LX; rw [m.spots j (pt t q) rfl (by rw [place_pt t 0]; exact h)]
  refine ⟨X, fun j q h => ?_⟩
  unfold Lw; rw [X j q h, r, mom_carry M j (e := pt t q) ht, mom_carry M' j (e := pt t q) ht, m.carry j (pt t q) rfl (by rw [place_pt t 0]; exact h)]
/-- the rates of growth along two axes differ as the parts of the bending do -/
lemma State.stretch_mb (oJ : IsOpen J) (M : Motion w K J A S) (F : Sheets K J S) {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : stretch S e i - stretch S e j = S.mb e i i - S.mb e j j := by
  rw [mb_diff oJ M F he, ← div_div _ (2 * S.N e) (S.h e i i), ← div_div _ (2 * S.N e) (S.h e j j)]; rfl
/-- the beat is that of the statement -/
lemma State.beat_flat (oJ : IsOpen J) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J) (x : ℝ) : LZ S t x = side S (pt t x) ^ 3 * (stretch S (pt t x) 1 - stretch S (pt t x) 2) / 2 := by
  rw [stretch_mb oJ M F (e := pt t x) ht]; unfold LZ Lb; ring
/-- the box's unequal growth is that of the flat world's names -/
lemma State.skew_flat (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J) : LCC18.skew A t S = A ^ 2 * (3 * Rd A (LQ S t)) := by
  have a : LCC18.skew A t S = LCC13.Sum A t fun e => side S e ^ 3 * (((S.mb e 0 0 - S.mb e 1 1) + (S.mb e 0 0 - S.mb e 2 2)) / 2) := by
    refine Sum_congr (f := fun e => side S e ^ 3 * (stretch S e 0 - (stretch S e 1 + stretch S e 2) / 2)) fun e he => ?_
    rw [← stretch_mb oJ M F (he ▸ ht) 0 1, ← stretch_mb oJ M F (he ▸ ht) 0 2]; ring
  have c : Cs t fun e => side S e ^ 3 * (((S.mb e 0 0 - S.mb e 1 1) + (S.mb e 0 0 - S.mb e 2 2)) / 2) := fun e he =>
    ((((((th M ht 1 1).cs e he).mul ((th M ht 2 2).cs e he)).sqrt).sqrt).pow 3).mul ((((tmb M ht oJ hA hK 0 0).cs e he).sub ((tmb M ht oJ hA hK 1 1).cs e he)).add (((tmb M ht oJ hA hK 0 0).cs e he).sub ((tmb M ht oJ hA hK 2 2).cs e he)) |>.div_const 2)
  rw [a, Sum_flat hA (fun e he => by unfold side; rw [mb_lane oJ M F (he ▸ ht) 0 1, mb_lane oJ M F (he ▸ ht) 0 2, F.shape e (he ▸ ht)]) c, ← Rd_mul 3]
  congr 1; exact Rd_congr fun x => by unfold LQ Lb; ring
/-- the two lengths along the sheets by b and psi -/
lemma State.along_two (M : Motion w K J A S) (ht : t ∈ J) (x : ℝ) : S.h (pt t x) 1 1 = Lb S t x ^ 2 * Real.exp (2 * Lz S t x) ∧ S.h (pt t x) 2 2 = Lb S t x ^ 2 * Real.exp (-(2 * Lz S t x)) := by
  have p1 := h_pos M (e := pt t x) ht 1; have p2 := h_pos M (e := pt t x) ht 2
  set u := S.h (pt t x) 1 1
  set v := S.h (pt t x) 2 2
  have b2 : Lb S t x ^ 2 = √u * √v := by
    show √(√(u * v)) ^ 2 = _
    rw [Real.sq_sqrt (Real.sqrt_nonneg _), Real.sqrt_mul p1.le]
  have z : 2 * Lz S t x = Real.log √u - Real.log √v := by
    show 2 * (Real.log (u / v) / 4) = _
    rw [Real.log_div p1.ne' p2.ne', Real.log_sqrt p1.le, Real.log_sqrt p2.le]; ring
  have s1 := Real.sqrt_pos.2 p1; have s2 := Real.sqrt_pos.2 p2
  have q1 := Real.mul_self_sqrt p1.le; have q2 := Real.mul_self_sqrt p2.le
  constructor
  · rw [b2, z, Real.exp_sub, Real.exp_log s1, Real.exp_log s2]; field_simp; nlinarith
  · rw [b2, z, neg_sub, Real.exp_sub, Real.exp_log s1, Real.exp_log s2]; field_simp; nlinarith
section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Sheets K J S) (F' : Sheets K J S') (ht : t ∈ J) (pc : Pace A t S S')
include oJ hA hK hC M M' F F' ht pc
set_option linter.unusedSectionVars false in
/-- one state: the same moving data, and all lengths -/
theorem mov_of_look (W : Within w K A t S) (L : Look K t S S') : Mov K A t S S' ∧ ∀ x, LB S' t x = LB S t x := by
  obtain ⟨T, sp⟩ := look_told oJ ht hA hK hC M M' pc W L
  have a : ∀ x, La S' t x = La S t x := fun x => by unfold La; rw [L.shape (pt t x) rfl]
  have b : ∀ x, Lb S' t x = Lb S t x := fun x => by unfold Lb side; rw [L.shape (pt t x) rfl]
  have r : ∀ x, Lr S' t x = Lr S t x := fun x => by unfold Lr; rw [a, b]
  have bend : ∀ e, e 0 = t → S'.bend e = S.bend e := fun e he => by
    funext i j
    rw [bend_usual, bend_usual, L.usual e he, L.shape e he, T.clock e he]
    unfold Story.sig Story.root; rw [sp e he, L.shape e he]
  have mb : ∀ e, e 0 = t → S'.mb e = S.mb e := fun e he => by unfold Story.mb Story.q; rw [bend e he, L.shape e he]
  have m : Matter K t S S' := ⟨L.spots, fun j e he h => by
    have z : spot (S'.F.v j) e = spot (S.F.v j) e := by unfold spot; rw [L.spots j e he h]
    unfold carry; rw [z, L.speed j e he h, L.shape (spot (S.F.v j) e) he]⟩
  obtain ⟨X, q⟩ := State.stuff_same M M' ht r m
  refine ⟨⟨r, fun x => by unfold Lz wave; rw [L.shape (pt t x) rfl], fun x => by unfold LZ; rw [mb (pt t x) rfl, b], X, q, ?_, ?_, ?_⟩, fun x => by unfold LB; rw [b]⟩
  · unfold Lk; rw [grow_tr, grow_tr, mb (pt t 0) rfl]
  · unfold LV; exact Rd_congr fun x => by rw [r, b]
  · exact Rd_congr fun x => by unfold LQ; rw [mb (pt t x) rfl, b]
/-- the same matter, the same box and the same wave: the same moving data -/
theorem mov_of_box (m : Matter K t S S') (b : LCC18.Box A t S S') (W : Wave t S S') : Mov K A t S S' := by
  have A2 : A ^ 2 ≠ 0 := by positivity
  have r : ∀ x, Lr S' t x = Lr S t x := fun x => by
    have p := Lb_pos M ht x; have p' := Lb_pos M' ht x; have a := La_pos M ht x; have a' := La_pos M' ht x
    have n : La S' t x ^ 2 * Lb S t x ^ 2 = La S t x ^ 2 * Lb S' t x ^ 2 := by rw [La_sq M ht, La_sq M' ht]; exact b.names (pt t x) rfl
    unfold Lr
    rw [div_eq_div_iff p'.ne' p.ne']
    exact (sq_eq_sq₀ (by positivity) (by positivity)).1 (by rw [mul_pow, mul_pow]; exact n)
  have z : ∀ x, Lz S' t x = Lz S t x := fun x => by
    have p := h_pos M (e := pt t x) ht 2; have p' := h_pos M' (e := pt t x) ht 2
    unfold Lz wave; rw [(div_eq_div_iff p'.ne' p.ne').2 (W.ratio (pt t x) rfl)]
  have Z : ∀ x, LZ S' t x = LZ S t x := fun x => by rw [State.beat_flat oJ M F ht, State.beat_flat oJ M' F' ht, W.beat (pt t x) rfl]
  obtain ⟨X, q⟩ := State.stuff_same M M' ht r m
  have grow : ∀ {S : Story k}, Motion w K J A S → Sheets K J S → deriv (fun s => bulk A s S) t = A ^ 2 * (Lk S t * Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x) := fun M F => by
    refine (((rate_V oJ hA hK M F ht).const_mul (A ^ 2)).congr_of_eventuallyEq ?_).deriv
    filter_upwards [oJ.mem_nhds ht] with s hs using bulk_flat hA M F hs
  refine ⟨r, z, Z, X, q, ?_, ?_, ?_⟩
  · have g := b.grow
    rw [grow M F, grow M' F', pace_flat oJ hA hK hC M M' F F' ht pc] at g
    exact mul_right_cancel₀ (pace_pos hA M F ht).ne' (mul_left_cancel₀ A2 g)
  · have g := b.size
    rw [bulk_flat hA M F ht, bulk_flat hA M' F' ht] at g
    exact mul_left_cancel₀ A2 g
  · have g := b.skew
    rw [State.skew_flat oJ hA hK M F ht, State.skew_flat oJ hA hK M' F' ht] at g
    have := mul_left_cancel₀ A2 g
    linarith
/-- the same moving data, the same lengths, clock and unequal growth: one -/
theorem one_of_even (W : Within w K A t S) (m : Mov K A t S S') (hB : ∀ x, LB S' t x = LB S t x) (hN : ∀ x, LN S' t x = LN S t x) (hQ : ∀ x, LQ S' t x = LQ S t x) (hR : ∀ x, deriv (fun s => LB S' s x) t = deriv (fun s => LB S s x) t) : One w K t S S' := by
  have b : ∀ x, Lb S' t x = Lb S t x := fun x => Real.log_injOn_pos (Lb_pos M' ht x) (Lb_pos M ht x) (hB x)
  have a : ∀ x, La S' t x = La S t x := fun x => by rw [La_r M' ht, La_r M ht, m.r, b]
  -- shape
  have h : ∀ e, e 0 = t → S'.h e = S.h e := fun e he => by
    refine spread_out F'.shape F.shape ht (fun x => ?_) he
    rw [h_diag F' (e := pt t x) ht, h_diag F (e := pt t x) ht, ← La_sq M ht, ← La_sq M' ht, (along_two M ht x).1, (along_two M ht x).2, (along_two M' ht x).1, (along_two M' ht x).2, a, b, m.z]
  have N : ∀ e, e 0 = t → S'.N e = S.N e := fun e he => spread_out F'.clock F.clock ht hN he
  -- bending
  have mb : ∀ e, e 0 = t → S'.mb e = S.mb e := fun e he => by
    have hJ : e 0 ∈ J := he ▸ ht
    have o := (mb_flat oJ M F hJ).1
    have o' := (mb_flat oJ M' F' hJ).1
    have g : S'.grow e = S.grow e := by rw [grow_one oJ hA hK M ht he, grow_one oJ hA hK M' ht he, m.k]
    rw [grow_tr, grow_tr, Fin.sum_univ_three, Fin.sum_univ_three] at g
    have p := Lb_pos M ht (e 1)
    have p3 : Lb S t (e 1) ^ 3 ≠ 0 := by positivity
    have q1 := hQ (e 1); have q2 := m.Z (e 1)
    unfold LQ at q1; unfold LZ at q2; rw [b] at q1 q2
    have q1 := mul_right_cancel₀ p3 q1; have q2 := mul_right_cancel₀ p3 q2
    have l : ∀ i j, S.mb e i i - S.mb e j j = S.mb (pt t (e 1)) i i - S.mb (pt t (e 1)) j j := fun i j => by rw [mb_lane oJ M F hJ, lane_pt, he]
    have l' : ∀ i j, S'.mb e i i - S'.mb e j j = S'.mb (pt t (e 1)) i i - S'.mb (pt t (e 1)) j j := fun i j => by rw [mb_lane oJ M' F' hJ, lane_pt, he]
    have u1 := l 0 1; have u2 := l 1 2; have v1 := l' 0 1; have v2 := l' 1 2
    have x0 : S'.mb e 0 0 = S.mb e 0 0 := by linarith
    have x1 : S'.mb e 1 1 = S.mb e 1 1 := by linarith
    have x2 : S'.mb e 2 2 = S.mb e 2 2 := by linarith
    funext i j
    by_cases n : i = j
    · subst n; fin_cases i
      · exact x0
      · exact x1
      · exact x2
    · rw [o i j n, o' i j n]
  have bend : ∀ e, e 0 = t → S'.bend e = S.bend e := fun e he => by
    funext i j
    have H := M.h.2 e (he ▸ ht)
    have z := mb e he
    unfold Story.mb Story.q at z; rw [h e he] at z
    rw [← low_up H (fun n => S'.bend e n j) i, ← low_up H (fun n => S.bend e n j) i]
    exact Finset.sum_congr rfl fun l _ => congrArg _ (congrFun (congrFun z l) j)
  -- places
  have v : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.F.v j e = S.F.v j e := fun j e he n => by
    rw [Km_at F] at n
    obtain ⟨p0, p1, p2⟩ := F.places j e (he ▸ ht)
    obtain ⟨q0, q1, q2⟩ := F'.places j e (he ▸ ht)
    ext i; fin_cases i
    · have x := m.X j (e 1) n
      unfold LX at x
      show S'.F.v j e 0 = S.F.v j e 0
      rw [p0, q0, lane_pt, he]; linarith
    · exact q1.trans p1.symm
    · exact q2.trans p2.symm
  -- speeds
  have u : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → S'.speed j e = S.speed j e := fun j e he n => by
    rw [Km_at F] at n
    rw [speed_lane oJ F j (he ▸ ht), speed_lane oJ F' j (he ▸ ht), lane_pt, he]
    obtain ⟨p1, p2, p3, p4⟩ := mom_speed oJ M F ht j (e 1)
    obtain ⟨q1, q2, q3, q4⟩ := mom_speed oJ M' F' ht j (e 1)
    have x := m.w j (e 1) n
    unfold Lw at x
    rw [m.X j _ n] at x q3 q4
    rw [m.r] at x; rw [a] at q3 q4
    have x := (div_left_inj' (Lr_pos M ht _).ne').1 x
    rw [p4, q4] at x
    have l := La_pos M ht (LX S j t (e 1))
    funext i; fin_cases i
    · exact speed_back (by positivity) q3 p3 x
    · exact q1.trans p1.symm
    · exact q2.trans p2.symm
  have sg : ∀ e, e 0 = t → S'.sig e = S.sig e := fun e he => by
    have hJ : e 0 ∈ J := he ▸ ht
    have r : ∀ {S : Story k}, Motion w K J A S → Sheets K J S → D 0 (fun z => Real.log (side S z)) e = deriv (fun s => LB S s (e 1)) t := fun {S} M F => by
      have c : ∀ z : Event, z 0 ∈ J → DifferentiableAt ℝ (fun z => Real.log (side S z)) z := fun z hz => (Rate.b_c2 M hz).log (Rate.b0 M hz).ne' |>.differentiableAt (by simp)
      have th : LCC15.Rate.Fl' J fun z => Real.log (side S z) := fun z hz => by show Real.log (side S z) = Real.log (side S (lane z)); unfold side; rw [F.shape z hz]
      rw [th.D0 oJ c e hJ, lane_pt, he]
      exact ((LCC15.Rate.d_t (c (pt t (e 1)) ht)).deriv).symm
    have a := Rate.logb_t oJ M F hJ; have a' := Rate.logb_t oJ M' F' hJ
    rw [r M F] at a; rw [r M' F', hR, N e he, mb e he] at a'
    linarith
  have L : Look K t S S' := ⟨h, fun e he => by
    funext i j
    have z := congrFun (congrFun (bend e he) i) j
    rw [bend_usual, bend_usual, h e he, N e he, sg e he] at z
    linarith, v, u⟩
  obtain ⟨T, sp⟩ := look_told oJ ht hA hK hC M M' pc W L
  exact ⟨L, T, sp⟩
end two
end LCC19
