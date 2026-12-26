import LCC12_Clock
import LCC12_Grow
import LCC5_Homes
import LCC3_False
/-! F1 and F5 are false. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

lemma smul_none : (fun (r : ℝ) (_ : Event) => r • (0 : Space)) = fun _ _ => 0 := by funext r e; exact smul_zero r
lemma beat_none (q : Space) (T : Set ℝ) (i : Fin 3) : Beat q T fun _ => (0 : Space) i := ⟨fun _ => 0, fun _ => 0, fun e _ => by simp⟩
lemma D_const (x : ℝ) (c : Fin 4) (e : Event) : D c (fun _ => x) e = 0 := by simp [D]
lemma gain_none {k : ℕ} (a : ℝ → ℝ) (e : Event) : gain a (none1 k) e = 0 := by
  have t0 : tick (none1 k) = fun _ => 0 := funext fun e => by unfold tick none1; simp
  have t1 : drag (none1 k) = fun _ _ => 0 := funext fun i => funext fun e => by unfold drag none1; simp
  have t2 : swell a (none1 k) = fun _ => 0 := funext fun e => by unfold swell none1; simp
  unfold gain dive; rw [t0, t1, t2]; simp [D_const]

/-- still empty space, or empty expanding space, with nothing on it: allowed -/
lemma none_allowed {k : ℕ} {w : Law} {M m f : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) : LCC5.Allows w (spread M m f) T (lay (cosmos k a nu mu) (none1 k)) := by
  have hq : (EuclideanSpace.single 0 1 : Space) ≠ 0 := by simp
  exact ((e10 k w M m f T a nu mu (none1 k) (fun _ => 0) l0 hh kept_none (fun _ _ => contDiffAt_const) (Or.inr ⟨_, hq, beat_none _ _⟩)).1
    ((e9 k w M m f T a nu mu (none1 k) (fun _ => 0) l0 hh kept_none fun _ _ => contDiffAt_const).2 follows_none)).1

/-! ### F1: still empty space told by a clock that is read unevenly -/
theorem not_f1 : ¬ F1 := fun h => by
  let w : Law := { ones with lam := 0, Lam := 0 }
  let n0 : Fin 0 → ℝ := fun _ => 0
  let a : ℝ → ℝ := fun _ => 1
  let z0 : ℝ → ℝ := fun _ => 0
  let q : Space := EuclideanSpace.single 0 1
  have hq : q ≠ 0 := by simp [q]
  have q1 : ‖q‖ = 1 := by simp [q]
  have hh : Home w n0 n0 n0 ((⊤ : Opens ℝ) : Set ℝ) a z0 z0 := still_home n0 n0 n0 continuous_const rfl
  let ze : Event → ℝ := fun e => Real.cos (phase q e)
  have cz : ∀ e : Event, e 0 ∈ ((⊤ : Opens ℝ) : Set ℝ) → ContDiffAt ℝ ∞ ze e := fun e _ => (ph_cd q).cos.contDiffAt
  have bz : Beat q ((⊤ : Opens ℝ) : Set ℝ) ze := ⟨fun _ => 1, fun _ => 0, fun e _ => by simp [ze]⟩
  obtain ⟨hK, A, g, -⟩ := retold (T := ⊤) (ze := ze) hh rfl hq kept_none (fun _ _ => ⟨rfl, rfl⟩) (none_allowed rfl hh) cz bz
  have B := h 0 w n0 n0 n0 _ a z0 z0 _ rfl hh hK A
  rw [← smul_none] at B
  have L := ((e10 0 w n0 n0 n0 _ a z0 z0 _ (fun _ => 0) rfl hh hK (fun _ _ => contDiffAt_const) (Or.inr ⟨q, hq, beat_none _ _⟩)).1 B).2.1
  have s1 : ∀ t, stiff w n0 a q t = 1 := fun t => by unfold stiff; rw [q1]; simp [a, n0]
  have gz : ∀ e : Event, e 0 ∈ ((⊤ : Opens ℝ) : Set ℝ) → gain a (retell a z0 z0 q ze (none1 0)) e = -1 * Real.cos (phase q e) := fun e he => by rw [g e he, gain_none, s1]; ring
  let e1 : Event := pt q (Real.pi / 2) 0
  have x := L e1 trivial 0
  rw [on_D hh.op gz _ e1 trivial] at x
  have y := ((cosD (q := q) (Fin.succ 0) e1).tm (φ := fun _ => -1) (φ' := 0) (hasDerivAt_const _ _)).v
  have p : phase q e1 = Real.pi / 2 := pt_ph hq _ _
  rw [y, qsi, p, Real.sin_pi_div_two] at x
  simp [q] at x

/-! ### F5: a push the same everywhere, which a helper growing outwards without bound feeds -/
lemma place_slope (i : Fin 3) (e : Event) : HasD i.succ (fun z => place z i) 1 e := by
  have h : HasFDerivAt (fun z : Event => z i.succ) (ContinuousLinearMap.proj i.succ : Event →L[ℝ] ℝ) e := hasFDerivAt_apply i.succ e
  exact ⟨h.differentiableAt, by change fderiv ℝ (fun z : Event => z i.succ) e (Pi.single i.succ 1) = 1; rw [h.fderiv]; simp⟩
lemma div_place {φ : ℝ → ℝ} {φ' : ℝ} {e : Event} (h : HasDerivAt φ φ' (e 0)) : LCC4.div (fun z => φ (z 0) • place z) e = 3 * φ (e 0) := by
  have s : ∀ i : Fin 3, D i.succ (fun z => (φ (z 0) • place z) i) e = φ (e 0) := fun i => by
    have := ((place_slope i e).tm h).v
    simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add, mul_one] at this
    exact this
  unfold LCC4.div; simp only [s, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num
lemma time_slope {φ : ℝ → ℝ} {φ' : ℝ} {e : Event} (h : HasDerivAt φ φ' (e 0)) (c : Fin 4) : D c (fun z => φ (z 0)) e = if c = 0 then φ' else 0 := by
  have := ((HasD.of (c := c) (F := fun _ => (1 : ℝ)) (e := e) contDiffAt_const).tm h).v
  simp only [mul_one, D_const, mul_zero, add_zero] at this
  exact this

theorem not_f5 : ¬ F5 := fun h => by
  let w : Law := { ones with lam := 0, Lam := 0 }
  have hk : 0 < 1 + 3 * w.lam / 2 := by change 0 < 1 + 3 * (0 : ℝ) / 2; norm_num
  have hA : 0 < ∑ j, I1 j := ones_all.2.2
  have A1 : ∑ j, I1 j = 1 := by simp [I1]
  have hh := matter_home (w := w) (M := I1) (m := I1) (f := fun _ => 0) continuous_const hk rfl (fun _ => one_pos) hA
  have a3 : ∀ t : ℝ, 0 < t → grown w (∑ j, I1 j) t ^ 3 = 6 * Real.pi * t ^ 2 := fun t ht => by
    rw [grown_cube hk hA ht, A1]; change 6 * Real.pi * 1 * 1 / (1 + 3 * (0 : ℝ) / 2) * t ^ 2 = _; ring
  have aH : ∀ t : ℝ, 0 < t → hub (grown w (∑ j, I1 j)) t = 2 / (3 * t) := fun t ht => grown_hub hk hA ht
  have cs := hh.set1 (calm_smooth 1 _)
  have cm := cs.cm
  generalize grown w (∑ j, I1 j) = a at hh a3 aH cs cm
  have G1 : w.c.G = 1 := rfl
  have hO : IsOpen (Ioi (0 : ℝ)) := isOpen_Ioi
  let mu : ℝ → ℝ := fun t => (∑ j, I1 j) / a t ^ 3
  let G : Ripple 1 := ⟨fun _ => 0, fun _ => 0, fun _ => 1, fun _ => 0, fun _ => 0, fun _ => 3 / 2, fun e => -3 * mu (e 0), fun _ => 0, fun _ => 0, fun _ => 0, fun e => (1 / 2 : ℝ) • place e, fun _ _ => 0⟩
  let l : Event → Space := fun e => (2 * Real.pi * e 0) • place e
  have cp : ∀ e : Event, ContDiffAt ℝ ∞ place e := fun e => (contDiffAt_piLp 2).2 fun i => (contDiff_apply ℝ ℝ i.succ).contDiffAt
  have hG : Smooth (Ioi 0) G := { A := fun _ _ => contDiffAt_const, B := fun _ _ => contDiffAt_const, C := fun _ _ => contDiffAt_const, y := fun _ _ => contDiffAt_const, nu := fun _ _ => contDiffAt_const, kap := fun _ _ => contDiffAt_const,
                                  mu := fun e he => contDiffAt_const.mul (time_cd (cm _ he)), P := fun _ _ => contDiffAt_const, Q := fun _ _ => contDiffAt_const, Z := fun _ _ => contDiffAt_const, Xi := fun e _ => (contDiffAt_const (c := (1 / 2 : ℝ))).smul (cp e), v := fun _ _ _ => contDiffAt_const,
                                  bound := fun I _ _ => ⟨0, fun j e _ => by simp [G]⟩ }
  have hR := as_kept hh.smooth hG
  have hl : ∀ e : Event, e 0 ∈ Ioi (0 : ℝ) → ContDiffAt ℝ ∞ l e := fun e _ => (contDiffAt_const.mul (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt).smul (cp e)
  have dl : ∀ e : Event, LCC4.div l e = 6 * Real.pi * e 0 := fun e => by
    have := div_place (φ := fun t => 2 * Real.pi * t) (e := e) ((hasDerivAt_id (e 0)).const_mul (2 * Real.pi)); rw [show l = fun z => (2 * Real.pi * z 0) • place z from rfl, this]; ring
  -- the ripple, part by part
  have t0 : tick (asR a G) = fun _ => 0 := as_tick
  have t1 : drag (asR a G) = fun _ _ => 0 := as_drag.trans (funext fun i => funext fun e => D_const 0 i.succ e)
  have t2 : ∀ e : Event, e 0 ∈ Ioi (0 : ℝ) → swell a (asR a G) e = (fun _ => (1 : ℝ)) e := fun e he => as_swell (hh.pos _ he).ne'
  have t3 : ∀ i j e, e 0 ∈ Ioi (0 : ℝ) → skew a (asR a G) i j e = (fun _ => (0 : ℝ)) e := fun i j e he => by
    have p := (hh.pos _ he).ne'
    unfold skew; rw [t2 e he]; change bend a G.A G.B G.C e i.succ j.succ / _ - _ = 0
    by_cases ij : i = j
    · subst ij; simp [bend, G]; field_simp; ring
    · simp [bend, ij]
  have dv0 : dive (fun _ _ => (0 : ℝ)) = fun _ => 0 := funext fun e => by unfold dive; simp [D_const]
  have t4 : ∀ i e, e 0 ∈ Ioi (0 : ℝ) → comb a (asR a G) i e = (fun _ _ => (0 : ℝ)) i e := fun i e he => (on_dive hO (Y := fun _ _ => 0) (fun l => t3 l i) e he).trans (congrFun dv0 e)
  have t5 : haul a (asR a G) = fun _ _ => 0 := funext fun i => funext fun e => by unfold haul; rw [t1]; simp [D_const]
  have dd : ∀ (x : ℝ) c, D c (fun _ => x) = fun _ => 0 := fun x c => funext (D_const x c)
  have lp0 : ∀ x : ℝ, lap (fun _ => x) = fun _ => 0 := fun x => funext fun e => by unfold lap; simp [dd]
  have pf : ∀ e : Event, e 0 ∈ Ioi (0 : ℝ) → puff a l e = 1 / e 0 := fun e he => by
    have p : 0 < e 0 := he
    have := Real.pi_pos
    unfold puff; rw [dl, a3 _ p]; field_simp
  have gn0 : ∀ e : Event, e 0 ∈ Ioi (0 : ℝ) → gain a (asR a G) e = 0 := fun e he => by unfold gain; rw [t0, t1, on_D hO t2 0 e he, dv0]; simp [D_const]
  have fd : ∀ e : Event, e 0 ∈ Ioi (0 : ℝ) → feed a (asR a G) l e = -2 / e 0 := fun e he => by unfold feed; rw [t0, on_D hO t2 0 e he, pf e he]; simp only [D_const]; ring
  have rc : ∀ (x : ℝ) (e : Event), e 0 ∈ Ioi (0 : ℝ) → HasDerivAt (fun t : ℝ => x / t) (-x / e 0 ^ 2) (e 0) := fun x e he => by
    have := (hasDerivAt_const (e 0) x).fun_div (hasDerivAt_id (e 0)) (ne_of_gt he); refine this.congr_deriv ?_; simp
  have fd0 : ∀ e : Event, e 0 ∈ Ioi (0 : ℝ) → D 0 (feed a (asR a G) l) e = 2 / e 0 ^ 2 := fun e he => by
    rw [on_D hO (G := fun z => (fun t : ℝ => -2 / t) (z 0)) fd 0 e he, time_slope (rc (-2) e he)]; simp
  have fdi : ∀ (i : Fin 3) (e : Event), e 0 ∈ Ioi (0 : ℝ) → D i.succ (feed a (asR a G) l) e = 0 := fun i e he => by
    rw [on_D hO (G := fun z => (fun t : ℝ => -2 / t) (z 0)) fd i.succ e he, time_slope (rc (-2) e he)]; simp
  have fl : ∀ j i, LCC6.flow a (asR a G) j i = fun _ => 0 := fun j i => funext fun e => by
    unfold LCC6.flow; rw [show (asR a G).h e 0 i.succ = 0 from congrFun (congrFun t1 i) e]; change 0 + a (e 0) ^ 2 * D 0 (fun _ => (0 : Space) i) e = 0; rw [Dz]; ring
  have ts : ∀ e : Event, e 0 ∈ Ioi (0 : ℝ) → tick (asR a G) e + swell a (asR a G) e = (fun _ => (1 : ℝ)) e := fun e he => by rw [t0, t2 e he]; simp
  have ch : ∀ i j e, e 0 ∈ Ioi (0 : ℝ) → chime a (skew a (asR a G) i j) e = 0 := fun i j e he => by
    unfold chime
    rw [on_D hO (G := fun _ => (0 : ℝ)) (fun e he => (on_D hO (t3 i j) 0 e he).trans (D_const 0 0 e)) 0 e he, on_D hO (t3 i j) 0 e he, on_lap hO (t3 i j) e he, lp0]; simp [D_const]
  have mu0 : ∀ e : Event, e 0 ∈ Ioi (0 : ℝ) → HasDerivAt mu (deriv mu (e 0)) (e 0) := fun e he => ((cm _ he).differentiableAt (by simp)).hasDerivAt
  have F : LCC12.Follows w I1 I1 (fun _ => 0) (Ioi 0) a (fun t => (∑ j, I1 j * 0) / a t ^ 3) mu (asR a G) l := by
    refine { level := fun e he i => ?_, clock := fun e he => ?_, shift := fun e he i => ?_, space := fun e he i j => ?_, bits := fun e _ j i => ?_, no_push := fun e _ i => ⟨D_const _ _ _, D_const _ _ _⟩, even := fun e he i => ⟨D_const _ _ _, ?_⟩,
             holds := fun e _ => ⟨(div_zero' e).symm, ?_⟩, flux := fun e he => ?_, charge := fun e he => ?_ }
    · rw [on_D hO (G := fun z => (fun t : ℝ => -3 / t) (z 0)) (fun e he => by rw [gn0 e he, pf e he]; ring) i.succ e he, time_slope (rc (-3) e he)]; simp
    · have p : 0 < e 0 := he
      have := Real.pi_pos
      rw [gn0 e he, pf e he, on_lap hO t2 e he, on_dive hO (Y := fun _ _ => 0) t4 e he, dv0, lp0, aH _ p, a3 _ p, t2 e he, G1]
      have : ∀ j, LCC4.div ((asR a G).v j) e = 0 := fun j => div_zero' e
      simp only [this, I1, Finset.univ_unique, Finset.sum_singleton]; field_simp; ring
    · rw [fdi i e he, t1, on_D hO (t4 i) 0 e he, dv0]; simp only [fl, lp0, D_const]; simp
    · have p : 0 < e 0 := he
      have := Real.pi_pos
      have as0 : ask w I1 a (fun t => (∑ j, I1 j * 0) / a t ^ 3) mu (asR a G) l e = 0 := by
        unfold ask
        rw [fd0 e he, fd e he, aH _ p, t0, G1]
        change _ + _ + 8 * Real.pi * 1 * (_ * 0 + _ * 0 + (∑ j, I1 j) / a (e 0) ^ 3 * (3 / 2)) = 0
        rw [A1, a3 _ p]; field_simp; ring
      rw [on_D hO (G := fun _ => (0 : ℝ)) (fun e he => (on_D hO ts j.succ e he).trans (D_const _ _ _)) i.succ e he, t5, ch i j e he, on_D hO (t4 j) i.succ e he, on_D hO (t4 i) j.succ e he, as0, on_lap hO ts e he, on_dive hO (Y := fun _ _ => 0) t4 e he, dv0, lp0]
      simp [D_const]
    · rw [fl, t0, D_const, D_const, neg_zero]
    · have := time_slope ((mu0 e he).const_mul (-3)) i.succ
      rw [if_neg (Fin.succ_ne_zero i)] at this; exact this
    · have := div_place (φ := fun _ => (1 / 2 : ℝ)) (e := e) (hasDerivAt_const _ _)
      change (3 / 2 : ℝ) = LCC4.div (fun z => (1 / 2 : ℝ) • place z) e; rw [this]; norm_num
    · have v0 : ∀ j, LCC4.div ((asR a G).v j) e = 0 := fun j => div_zero' e
      change LCC4.div (fun _ => 0) e = 0 + _ + _; rw [div_zero']; simp
    · have v0 : ∀ j, LCC4.div ((asR a G).v j) e = 0 := fun j => div_zero' e
      change LCC4.div (fun _ => 0) e = -3 * mu (e 0) + _ + _; rw [div_zero', t2 e he]; simp only [v0, mul_zero, Finset.sum_const_zero, zero_div]; ring
  have A := (e9 1 w I1 I1 (fun _ => 0) (Ioi 0) a _ mu (asR a G) l rfl hh hR hl).2 F
  have z := h 1 w I1 I1 (fun _ => 0) (Ioi 0) a _ mu (asR a G) l rfl hh one_pos hR hl A (fun _ => 1) (mem_Ioi.2 one_pos)
  rw [dl] at z
  have := Real.pi_pos
  simp at z
end LCC12
