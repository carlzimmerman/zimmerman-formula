import LCC12_Ripples
import LCC12_Slice
import LCC12_Between
/-! E10: the helper does nothing in a small ripple. The equations of the clock, the shift and the space are not independent: a sum of their slopes says 12 pi G rho sigma - lap sigma / a^2 = something without slopes in space, sigma the helper's spreading. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

/-! ### the same for the ripples -/
section
variable {k : ℕ} {T : Opens ℝ} {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {l : Event → Space}
variable (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) R) (hl : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ l e)

lemma puff_cd (hh : Home w M m f T a nu mu) (hl : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ l e) : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ (puff a l) e := fun e he =>
  (div_cd (hl e he)).div ((time_cd (hh.smooth _ he)).pow 3) (pow_ne_zero 3 (hh.pos _ he).ne')

/-- the helper's spreading as a member of the slab -/
noncomputable def sig : S T := mk (puff a l) (puff_cd hh hl)

include hh hR hl
/-- what the equations say of the helper: kappa sigma - lap sigma has no slopes along space -/
lemma law_of_helper (l0 : w.lam = 0) (O : LCC12.Follows w M m f T a nu mu R l) (i : Fin 3) : d i.succ ((3 * ∑ j, (sky hh).g j) • ((sky hh).I * sig hh hl) - lp' (sig hh hl)) = 0 := by
  have o := sky_ok hh
  have cn : ∀ t ∈ T, ContDiffAt ℝ ∞ nu t ∧ ContDiffAt ℝ ∞ mu t := fun t ht => by
    have h := hh.set1 (core_smooth hh.smooth hh.pos hR)
    exact ⟨h.cn t ht, h.cm t ht⟩
  let N : S T := (8 * Real.pi * w.c.G) • (tm nu (fun t ht => (cn t ht).1) * mk R.y hR.y + tm mu (fun t ht => (cn t ht).2) * mk R.kap hR.kap)
  have dN : d i.succ N = 0 := by
    change d i.succ ((8 * Real.pi * w.c.G) • _) = 0
    rw [map_smul, map_add, d_time _ (d_tm i _), d_time _ (d_tm i _), d_mk, d_mk]
    refine S.ext' fun e he => ?_
    simp only [map_smul, map_add, map_mul, ev_mk, map_zero, smul_eq_mul]
    rw [(O.no_push e he i).1, (O.no_push e he i).2]; ring
  have v_s : ∀ e (he : e 0 ∈ T), ev e he (sig hh hl) = puff a l e := fun _ _ => rfl
  have v_F : ∀ e (he : e 0 ∈ T), ev e he ((2 : ℝ) • (d 0 (rip' hh hR).sw - (sky hh).H * (rip' hh hR).tk - sig hh hl)) = feed a R l e := fun e he => by
    simp only [map_smul, map_sub, map_mul, smul_eq_mul]; rw [ev_slope (v_sw hh hR), v_H, v_tk, v_s]; rfl
  have B := between o l0 (shape hh hR) (r := rip' hh hR) (s := sig hh hl) (N := N) rfl ?_ ?_ ?_
  · rw [B, map_smul, d_time _ (d_pow (o.sA i) 2), d_time _ (o.sH i), dN, mul_zero, mul_zero, smul_zero]
  · refine S.ext' fun e he => ?_
    have z := O.clock e he
    simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_sum, map_zero, smul_eq_mul]
    rw [ev_slope (v_sw hh hR), v_H, v_I, v_tk, v_sw, v_s, ev_dive (v_dr hh hR), ev_lap (v_sw hh hR), ev_dive (v_cb hh hR)]
    simp only [v_v]
    have s : ∑ j, (sky hh).g j * ((a (e 0))⁻¹ ^ 3 * (LCC4.div (R.v j) e + 3 * swell a R e)) = 4 * Real.pi * w.c.G * (∑ j, M j * (LCC4.div (R.v j) e + 3 * swell a R e)) / a (e 0) ^ 3 := by
      rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by simp only [sky]; ring
    rw [s]; unfold gain at z; linear_combination z
  · intro i; refine S.ext' fun e he => ?_
    have z := O.shift e he i
    simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_sum, smul_eq_mul]
    have q := ev_slope v_F i.succ e he
    simp only [map_sub, map_smul, smul_eq_mul] at q
    rw [q, v_I, ev_lap (v_dr hh hR i), ev_slope (ev_dive (v_dr hh hR)), ev_slope (v_cb hh hR i)]
    simp only [v_fl]
    have s : ∑ j, 2 * (sky hh).g j * ((a (e 0))⁻¹ ^ 3 * LCC6.flow a R j i e) = 8 * Real.pi * w.c.G * (∑ j, M j * LCC6.flow a R j i e) / a (e 0) ^ 3 := by
      rw [Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by simp only [sky]; ring
    rw [s]; linear_combination z
  · intro i; refine S.ext' fun e he => ?_
    have z := O.space e he i i
    simp only [ite_true] at z
    have q := ev_slope v_F 0 e he
    have q0 := v_F e he
    generalize (2 : ℝ) • (d 0 (rip' hh hR).sw - (sky hh).H * (rip' hh hR).tk - sig hh hl) = FF at q q0 ⊢
    simp only [map_add (ev e he), map_sub (ev e he), map_smul (ev e he), map_mul (ev e he), map_pow, smul_eq_mul, map_zero]
    rw [ev_slope (v_hl hh hR i), v_ch, ev_slope (v_cb hh hR i), ev_dive (v_hl hh hR), ev_dive (v_cb hh hR), v_A, v_H, v_I, v_tk, q, q0,
      ev_slope (ev_slope (v_ts hh hR) i.succ) i.succ e he, ev_lap (v_ts hh hR) e he]
    have n : ev e he N = 8 * Real.pi * w.c.G * (nu (e 0) * R.y e + mu (e 0) * R.kap e) := rfl
    have g : ∑ j, (sky hh).g j = 4 * Real.pi * w.c.G * ∑ j, M j := (Finset.mul_sum _ _ _).symm
    rw [n, g]
    unfold ask at z
    linear_combination z

/-- for a helper of one wave number -/
lemma quiet_beat (l0 : w.lam = 0) (O : LCC12.Follows w M m f T a nu mu R l) {q : Space} (hq : q ≠ 0) (b : ∀ i : Fin 3, Beat q T fun e => l e i) : ∀ e, e 0 ∈ (T : Set ℝ) → LCC4.div l e = 0 := by
  have o := sky_ok hh
  let L : Fin 3 → S T := fun i => mk (fun e => l e i) fun e he => at_coord (hl e he) i
  have bL : ∀ i, Bs q (L i) := fun i => bs_mk _ (b i)
  have hI : ∀ s ∈ T, ContDiffAt ℝ ∞ (fun t => (a t)⁻¹) s := inv_cd hh
  have es : sig hh hl = tm _ hI * (tm _ hI * (tm _ hI * LCC6.dv L)) := S.ext' fun e he => by
    rw [map_mul, map_mul, map_mul, ev_tm, ev_dive (G := fun i e => l e i) (fun _ _ _ => rfl) e he]
    change puff a l e = _
    have p := hh.pos _ he
    unfold puff; rw [show LCC4.div l e = dive (fun i e => l e i) e from rfl]; field_simp
  have bs : Bs q (sig hh hl) := by rw [es]; exact (((Bs.dv bL).time hI).time hI).time hI
  have z : sig hh hl = 0 := by
    refine Bt.zero_of bs.bt hq fun i => S.ext' fun e he => ?_
    have h := congrArg (ev e he) (law_of_helper hh hR hl l0 O i)
    rw [bs.bt.lp] at h
    simp only [map_sub, map_neg, map_smul, d_time _ (o.sI i), map_mul, smul_eq_mul, map_zero, v_I] at h
    rw [map_zero]
    have g0 : 0 ≤ ∑ j, (sky hh).g j := Finset.sum_nonneg fun j _ => by
      have := hh.mass j; have := w.c.hG; have := Real.pi_pos; simp only [sky]; positivity
    have p := hh.pos _ he
    have c : 0 < 3 * (∑ j, (sky hh).g j) * (a (e 0))⁻¹ + qq q := by have := qq_pos hq; positivity
    have : (3 * (∑ j, (sky hh).g j) * (a (e 0))⁻¹ + qq q) * ev e he (d i.succ (sig hh hl)) = 0 := by linear_combination h
    exact (mul_eq_zero.1 this).resolve_left c.ne'
  intro e he
  have := congrArg (ev e he) z
  rw [map_zero] at this
  change puff a l e = 0 at this
  unfold puff at this
  exact (div_eq_zero_iff.1 this).resolve_right (pow_ne_zero 3 (hh.pos _ he).ne')

omit hh hR hl in
/-- slopes twice in space, on a slice -/
lemma slice_lap {F : Event → ℝ} {t : ℝ} (h : ∀ e : Event, e 0 = t → ContDiffAt ℝ ∞ F e) (c : ℝ) (x : Space) : lap3 (fun z => F (pin t z) - c) x = lap F (pin t x) := by
  unfold lap3 lap
  refine Finset.sum_congr rfl fun i _ => ?_
  have e1 : (fun z => fderiv ℝ (fun z => F (pin t z) - c) z (EuclideanSpace.single i 1)) = fun z => D i.succ F (pin t z) := funext fun z => by
    rw [fderiv_sub_const, slice_fd ((h _ (pin_time t z)).differentiableAt (by simp)) i]
  rw [e1]
  exact slice_fd ((cd_D (h _ (pin_time t x)) i.succ).differentiableAt (by simp)) i

/-- for any shape, in a universe with matter, if the helper and its spreading are bounded on every slice -/
lemma quiet_bounded (l0 : w.lam = 0) (O : LCC12.Follows w M m f T a nu mu R l) (hk : 0 < k) (b : ∀ t ∈ (T : Set ℝ), ∃ B : ℝ, ∀ e : Event, e 0 = t → ‖l e‖ ≤ B ∧ |LCC4.div l e| ≤ B) : ∀ e, e 0 ∈ (T : Set ℝ) → LCC4.div l e = 0 := by
  intro e he
  obtain ⟨t, rfl⟩ : ∃ t, t = e 0 := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ := b _ he
  have p := hh.pos _ he
  have g0 : 0 < ∑ j, (sky hh).g j := Finset.sum_pos (fun j _ => by
      have := hh.mass j; have := w.c.hG; have := Real.pi_pos; simp only [sky]; positivity) ⟨⟨0, hk⟩, Finset.mem_univ _⟩
  obtain ⟨K, hK⟩ : ∃ K : ℝ, K = 3 * (∑ j, (sky hh).g j) * (a (e 0))⁻¹ := ⟨_, rfl⟩
  have K0 : 0 < K := by rw [hK]; positivity
  have sT : ∀ z : Event, z 0 = e 0 → z 0 ∈ (T : Set ℝ) := fun z hz => hz ▸ he
  have cs := fun z (hz : z 0 = e 0) => puff_cd hh hl z (sT z hz)
  -- what has no slopes on the slice
  let W : S T := (3 * ∑ j, (sky hh).g j) • ((sky hh).I * sig hh hl) - lp' (sig hh hl)
  have vW : ∀ z (hz : z 0 = e 0), fill W.1 z = K * puff a l z - lap (puff a l) z := fun z hz => by
    rw [← ev_fill W (sT z hz)]
    change ev z _ ((3 * ∑ j, (sky hh).g j) • ((sky hh).I * sig hh hl) - lp' (sig hh hl)) = _
    rw [map_sub, map_smul, map_mul, v_I, ev_lap (G := puff a l) (fun _ _ => rfl), smul_eq_mul, hK, hz]
    change _ * (_ * puff a l z) - _ = _; ring
  have W0 : ∀ z (hz : z 0 = e 0), fill W.1 z = fill W.1 e := fun z hz => slice_const (t := e 0) (fun z hz => (W.2 z (sT z hz)).of_le (by simp)) (fun z hz i => by
    rw [← ev_d i.succ W (sT z hz)]
    exact (congrArg (ev z (sT z hz)) (law_of_helper hh hR hl l0 O i)).trans (map_zero _)) hz rfl
  obtain ⟨c, hc⟩ : ∃ c : ℝ, c = fill W.1 e / K := ⟨_, rfl⟩
  have L : ∀ z (hz : z 0 = e 0), lap (puff a l) z = K * (puff a l z - c) := fun z hz => by
    have := (vW z hz).symm.trans (W0 z hz)
    rw [hc]; field_simp; linarith
  have Z := calm_zero' (u := fun x => puff a l (pin (e 0) x) - c) ((slice_cd fun z hz => (cs z hz).of_le (by simp)).sub contDiff_const) K0 (B := B / a (e 0) ^ 3 + |c|) (fun x => by
    refine (abs_sub _ _).trans (add_le_add_left ?_ _)
    unfold puff; rw [pin_time, abs_div, abs_of_pos (show 0 < a (e 0) ^ 3 by positivity)]
    exact div_le_div_of_nonneg_right (hB _ (pin_time _ _)).2 (by positivity)) (fun x => by rw [slice_lap cs, L _ (pin_time _ _)])
  have C : ∀ z (hz : z 0 = e 0), LCC4.div l z = c * a (e 0) ^ 3 := fun z hz => by
    have := Z (place z)
    rw [← hz, pin_place] at this
    unfold puff at this
    rw [hz] at this
    field_simp at this; linarith
  have c0 := slice_even (L := l) (t := e 0) (fun z hz => (hl z (sT z hz)).of_le (by simp)) (fun z hz => (hB z hz).1) C
  rw [C e rfl, c0]

omit hR hl in
/-- without spreading the equations are those of LCC6 without clock, and the level -/
lemma six_iff (l0 : w.lam = 0) (z : ∀ e, e 0 ∈ (T : Set ℝ) → LCC4.div l e = 0) : LCC12.Follows w M m f T a nu mu R l ↔ LCC6.Follows w M m f T a nu mu R ∧ ∀ e, e 0 ∈ (T : Set ℝ) → ∀ i : Fin 3, D i.succ (gain a R) e = 0 := by
  have p0 : ∀ e, e 0 ∈ (T : Set ℝ) → puff a l e = 0 := fun e he => by unfold puff; rw [z e he, zero_div]
  have f0 : ∀ e, e 0 ∈ (T : Set ℝ) → feed a R l e = spin w.lam a R e := fun e he => by unfold feed spin; rw [p0 e he, l0]; ring
  have df : ∀ c e, e 0 ∈ (T : Set ℝ) → D c (feed a R l) e = D c (spin w.lam a R) e := fun c e he => D_near ((nearT he).mono fun z hz => f0 z hz) c
  have dg : ∀ c e, e 0 ∈ (T : Set ℝ) → D c (fun z => gain a R z - 3 * puff a l z) e = D c (gain a R) e := fun c e he => D_near ((nearT he).mono fun z hz => by simp only [p0 z hz, mul_zero, sub_zero]) c
  have ak : ∀ e, e 0 ∈ (T : Set ℝ) → ask w M a nu mu R l e = LCC6.bulk w M a nu mu R e := fun e he => by unfold ask LCC6.bulk; rw [df 0 e he, f0 e he]
  constructor
  · intro O
    refine ⟨{ clock := fun e he => ?_, shift := fun e he i => ?_, space := fun e he i j => ?_, bits := O.bits, no_push := O.no_push, even := O.even, holds := O.holds, flux := O.flux, charge := O.charge }, fun e he i => by rw [← dg _ e he]; exact O.level e he i⟩
    · have := O.clock e he
      rw [p0 e he] at this; unfold gain at this; rw [l0]; linear_combination this
    · rw [← df _ e he]; exact O.shift e he i
    · rw [← ak e he]; exact O.space e he i j
  · rintro ⟨O, L⟩
    refine { level := fun e he i => by rw [dg _ e he]; exact L e he i, clock := fun e he => ?_, shift := fun e he i => ?_, space := fun e he i j => ?_, bits := O.bits, no_push := O.no_push, even := O.even, holds := O.holds, flux := O.flux, charge := O.charge }
    · have := O.clock e he
      rw [l0] at this
      rw [p0 e he]; unfold gain; linear_combination this
    · rw [df _ e he]; exact O.shift e he i
    · rw [ak e he]; exact O.space e he i j
end

theorem e10 : E10 := by
  intro k w M m f T a nu mu R l l0 hh hR hl hc
  obtain ⟨T, rfl⟩ : ∃ U : Opens ℝ, (U : Set ℝ) = T := ⟨⟨T, hh.op⟩, rfl⟩
  rw [e9 k w M m f T a nu mu R l l0 hh hR hl, n1 k w M m f T a nu mu R hh hR]
  constructor
  · intro O
    have z : ∀ e, e 0 ∈ (T : Set ℝ) → LCC4.div l e = 0 := by
      rcases hc with ⟨hk, b⟩ | ⟨q, hq, b⟩
      · exact quiet_bounded hh hR hl l0 O hk b
      · exact quiet_beat hh hR hl l0 O hq b
    obtain ⟨O6, L⟩ := (six_iff hh l0 z).1 O
    exact ⟨O6, L, z⟩
  · rintro ⟨O6, L, z⟩
    exact (six_iff hh l0 z).2 ⟨O6, L⟩
end LCC12
