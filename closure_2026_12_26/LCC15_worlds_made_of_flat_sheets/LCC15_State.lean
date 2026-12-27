import LCC15_State1
/-! One state, the same moving data; the same matter and the same box, the same moving data; and back: the moving data with lengths, clock and unequal growth tell that two motions are one. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up sD)
open State
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
/-- places and momenta by the statement's names -/
lemma State.stuff_same (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (r : ∀ x, Lr S' t x = Lr S t x) (m : Matter K t S S') :
    (∀ j q, Km K j q ≠ 0 → LX S' j t q = LX S j t q) ∧ ∀ j q, Km K j q ≠ 0 → Lw S' j t q = Lw S j t q := by
  have X : ∀ j q, Km K j q ≠ 0 → LX S' j t q = LX S j t q := fun j q h => by
    unfold LX; rw [m.spots j (pt t q) rfl (by rw [place_pt t 0]; exact h)]
  refine ⟨X, fun j q h => ?_⟩
  unfold Lw; rw [X j q h, r, mom_carry M j (e := pt t q) ht, mom_carry M' j (e := pt t q) ht, m.carry j (pt t q) rfl (by rw [place_pt t 0]; exact h)]
/-- the box's unequal growth is that of the flat world's names -/
lemma State.skew_flat (oJ : IsOpen J) (hA : 0 < A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J) : skew A t S = A ^ 2 * (3 * Rd A (LQ S t)) := by
  have a : skew A t S = LCC13.Sum A t fun e => √(S.h e 1 1) ^ 3 * (S.mb e 0 0 - S.mb e 1 1) := by
    refine Sum_congr (f := fun e => √(S.h e 1 1) ^ 3 * (S.usual e 0 0 / S.h e 0 0 - S.usual e 1 1 / S.h e 1 1)) fun e he => ?_
    rw [mb_diff oJ M F (he ▸ ht), ← div_div _ (2 * S.N e) (S.h e 0 0), ← div_div _ (2 * S.N e) (S.h e 1 1)]; rfl
  have c : Cs t fun e => √(S.h e 1 1) ^ 3 * (S.mb e 0 0 - S.mb e 1 1) := fun e he =>
    ((((th M ht 1 1).cs e he).sqrt).pow 3).mul (((tmb M ht 0 0).cs e he).sub ((tmb M ht 1 1).cs e he))
  rw [a, Sum_flat hA (fun e he => by rw [mb_lane oJ M F (he ▸ ht), F.shape e (he ▸ ht)]) c, ← Rd_mul 3]
  congr 1; exact Rd_congr fun x => by unfold LQ Lb; ring
section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Flat K J S) (F' : Flat K J S') (ht : t ∈ J) (pc : Pace A t S S')
include oJ hA hK hC M M' F F' ht pc
set_option linter.unusedSectionVars false in
/-- one state: the same moving data, and all lengths -/
theorem mov_of_look (W : Within w K A t S) (L : Look K t S S') : Mov K A t S S' ∧ ∀ x, LB S' t x = LB S t x := by
  obtain ⟨T, sp⟩ := look_told oJ ht hA hK hC M M' pc W L
  have a : ∀ x, La S' t x = La S t x := fun x => by unfold La; rw [L.shape (pt t x) rfl]
  have b : ∀ x, Lb S' t x = Lb S t x := fun x => by unfold Lb; rw [L.shape (pt t x) rfl]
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
  refine ⟨⟨r, X, q, ?_, ?_, ?_⟩, fun x => by unfold LB; rw [b]⟩
  · unfold Lk; rw [grow_tr, grow_tr, mb (pt t 0) rfl]
  · unfold LV; exact Rd_congr fun x => by rw [r, b]
  · exact Rd_congr fun x => by unfold LQ; rw [mb (pt t x) rfl, b]
/-- the same matter and the same box: the same moving data -/
theorem mov_of_box (m : Matter K t S S') (b : Box A t S S') : Mov K A t S S' := by
  have A2 : A ^ 2 ≠ 0 := by positivity
  have r : ∀ x, Lr S' t x = Lr S t x := fun x => by
    have p := h_pos M (e := pt t x) ht; have p' := h_pos M' (e := pt t x) ht
    unfold Lr La Lb
    rw [← Real.sqrt_div (p 0).le, ← Real.sqrt_div (p' 0).le]
    congr 1; rw [div_eq_div_iff (p' 1).ne' (p 1).ne']; exact b.names (pt t x) rfl
  obtain ⟨X, q⟩ := State.stuff_same M M' ht r m
  have grow : ∀ {S : Story k}, Motion w K J A S → Flat K J S → deriv (fun s => bulk A s S) t = A ^ 2 * (Lk S t * Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x) := fun M F => by
    refine (((rate_V oJ hA hK M F ht).const_mul (A ^ 2)).congr_of_eventuallyEq ?_).deriv
    filter_upwards [oJ.mem_nhds ht] with s hs using bulk_flat hA M F hs
  refine ⟨r, X, q, ?_, ?_, ?_⟩
  · have g := b.grow
    rw [grow M F, grow M' F', pace_flat oJ hA hK hC M M' F F' ht pc] at g
    exact mul_right_cancel₀ (pace_pos hA M F ht).ne' (mul_left_cancel₀ A2 g)
  · have g := b.size
    rw [bulk_flat hA M F ht, bulk_flat hA M' F' ht] at g
    exact mul_left_cancel₀ A2 g
  · have g := b.skew
    rw [State.skew_flat oJ hA M F ht, State.skew_flat oJ hA M' F' ht] at g
    have := mul_left_cancel₀ A2 g
    linarith
/-- the same moving data, the same lengths, clock and unequal growth: one -/
theorem one_of_even (W : Within w K A t S) (m : Mov K A t S S') (hB : ∀ x, LB S' t x = LB S t x) (hN : ∀ x, LN S' t x = LN S t x) (hQ : ∀ x, LQ S' t x = LQ S t x) : One w K t S S' := by
  have b : ∀ x, Lb S' t x = Lb S t x := fun x => Real.log_injOn_pos (Lb_pos M' ht x) (Lb_pos M ht x) (hB x)
  have a : ∀ x, La S' t x = La S t x := fun x => by rw [La_r M' ht, La_r M ht, m.r, b]
  -- shape
  have h : ∀ e, e 0 = t → S'.h e = S.h e := fun e he => by
    refine spread_out F'.shape F.shape ht (fun x => ?_) he
    rw [h_diag F' (e := pt t x) ht, h_diag F (e := pt t x) ht, ← La_sq M ht, ← La_sq M' ht, ← Lb_sq M ht, ← Lb_sq M' ht, a, b]
  have N : ∀ e, e 0 = t → S'.N e = S.N e := fun e he => spread_out F'.clock F.clock ht hN he
  -- bending
  have mb : ∀ e, e 0 = t → S'.mb e = S.mb e := fun e he => by
    have hJ : e 0 ∈ J := he ▸ ht
    obtain ⟨o, s, _, _⟩ := mb_flat oJ M F hJ
    obtain ⟨o', s', _, _⟩ := mb_flat oJ M' F' hJ
    have g : S'.grow e = S.grow e := by rw [grow_one oJ hA hK M ht he, grow_one oJ hA hK M' ht he, m.k]
    rw [grow_tr, grow_tr, Fin.sum_univ_three, Fin.sum_univ_three, s, s'] at g
    have d : S'.mb e 0 0 - S'.mb e 1 1 = S.mb e 0 0 - S.mb e 1 1 := by
      rw [mb_lane oJ M F hJ, mb_lane oJ M' F' hJ, lane_pt, he]
      have q := hQ (e 1); have p := Lb_pos M ht (e 1)
      unfold LQ at q; rw [b] at q
      have := mul_right_cancel₀ (by positivity : Lb S t (e 1) ^ 3 ≠ 0) q
      linarith
    have x1 : S'.mb e 1 1 = S.mb e 1 1 := by linarith
    have x0 : S'.mb e 0 0 = S.mb e 0 0 := by linarith
    funext i j
    by_cases n : i = j
    · subst n; fin_cases i
      · exact x0
      · exact x1
      · exact s'.trans (x1.trans s.symm)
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
  obtain ⟨T, sp⟩ := LCC15.bend_told oJ ht hA hK hC M M' pc W h bend v u
  refine ⟨⟨h, fun e he => ?_, v, u⟩, T, sp⟩
  funext i j
  have z := congrFun (congrFun (bend e he) i) j
  rw [bend_usual, bend_usual, h e he, N e he] at z
  unfold Story.sig Story.root at z; rw [sp e he, h e he] at z
  linarith
end two
end LCC15
