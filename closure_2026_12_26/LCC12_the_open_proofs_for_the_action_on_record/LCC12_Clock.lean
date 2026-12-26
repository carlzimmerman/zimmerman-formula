import LCC12_Else
import LCC12_Waves
/-! E11: the even clock takes no ripple away. Any ripple of one wave number can be told on evenly expanding slices, by exactly one smooth reading of the clock with that wave number. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

section
variable {k : ℕ} {T : Opens ℝ} {q : Space}

lemma norm_qq (q : Space) : LCC6.qq q = ‖q‖ ^ 2 := by rw [EuclideanSpace.norm_sq_eq]; unfold LCC6.qq; exact Finset.sum_congr rfl fun i _ => by rw [Real.norm_eq_abs, sq_abs]

/-- the slope in time of a function of one wave number is one too -/
lemma bs_d0 (hq : q ≠ 0) {F : S T} (h : Bs q F) : Bs q (d 0 F) := by
  obtain ⟨c, s, h⟩ := h
  have ph : ∀ t (x : Event), phase q (spotAt t x) = phase q x := fun t x => rfl
  let x0 : Event := pt q 0 0
  let x1 : Event := pt q (Real.pi / 2) 0
  have p0 : phase q x0 = 0 := pt_ph hq 0 0
  have p1 : phase q x1 = Real.pi / 2 := pt_ph hq _ 0
  refine ⟨fun t => fill (d 0 F).1 (spotAt t x0), fun t => fill (d 0 F).1 (spotAt t x1), fun e he => ?_⟩
  have l := line F e (t := e 0) he
  have l0 := line F x0 (t := e 0) he
  have l1 := line F x1 (t := e 0) he
  have E : (fun s => fill F.1 (spotAt s e)) =ᶠ[𝓝 (e 0)] fun s => fill F.1 (spotAt s x0) * Real.cos (phase q e) + fill F.1 (spotAt s x1) * Real.sin (phase q e) := by
    filter_upwards [T.isOpen.mem_nhds he] with t ht
    have m : ∀ x, spotAt t x 0 ∈ T := fun _ => ht
    rw [← ev_fill F (m e), ← ev_fill F (m x0), ← ev_fill F (m x1), h _ (m e), h _ (m x0), h _ (m x1), ph, ph, ph, p0, p1]
    simp [spotAt_0]
  have u := (l.congr_of_eventuallyEq E.symm).unique ((l0.mul_const (Real.cos (phase q e))).add (l1.mul_const (Real.sin (phase q e))))
  rw [spotAt_self] at u
  rw [ev_fill]; exact u

/-- theta's ripple under other names of places and times: only the time counts -/
lemma gn_names {u : Sky k T} (o : u.Ok) {r : Rip k T} {X : Fin 3 → S T} {Z : S T} {g : Fin 3 → Fin 3 → S T} (N : Named u X Z g r) : gn u r = (3 : ℝ) • (d 0 u.H * Z) + u.I ^ 2 * lp' Z := by
  have e : r.dr = fun i => u.A ^ 2 * d 0 (X i) - d i.succ Z := funext N.dr
  unfold gn
  rw [e, N.sw, N.tk, dv_sub, dv_time (fun i => d_pow (o.sA i) 2), ← d_dv, dv_grad, map_add, map_smul, d_mul]
  refine S.ext' fun e he => ?_
  have q2 := AI2 o e he
  simp only [map_add, map_sub, map_smul, map_mul, map_pow, smul_eq_mul]
  linear_combination -ev e he (d 0 (LCC6.dv X)) * q2
end

section
variable {k : ℕ} {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {q : Space} {ze : Event → ℝ}

/-- nothing but another reading of the clock -/
noncomputable def nam (k : ℕ) (a nu mu : ℝ → ℝ) (q : Space) (ze : Event → ℝ) : Small k :=
  ⟨name a (fun _ => 0) ze, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun e => (-(3 * nu (e 0) * hub a (e 0) / ‖q‖ ^ 2)) • LCC9.grad ze e, fun e => (-(3 * mu (e 0) * hub a (e 0) / ‖q‖ ^ 2)) • LCC9.grad ze e, fun _ => 0, fun _ => 0, fun _ _ => 0⟩

lemma D_neg (F : Event → ℝ) (c : Fin 4) (e : Event) : D c (fun z => -F z) e = -D c F e := by simp [D]
lemma Dz (c : Fin 4) (j : Fin 3) (e : Event) : D c (fun _ => (0 : Space) j) e = 0 := by simp [D]
lemma name_neg (a : ℝ → ℝ) (ze : Event → ℝ) (e : Event) : name a (fun _ => 0) (fun z => -ze z) e = -name a (fun _ => 0) ze e := by
  ext i j
  rw [Matrix.neg_apply]
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
  · change -(2 * D 0 (fun z => -ze z) e) = -(-(2 * D 0 ze e)); rw [D_neg]; ring
  · change a (e 0) ^ 2 * D 0 (fun z => (0 : Space) j) e - D j.succ (fun z => -ze z) e = -(a (e 0) ^ 2 * D 0 (fun z => (0 : Space) j) e - D j.succ ze e); rw [D_neg, Dz]; ring
  · change a (e 0) ^ 2 * D 0 (fun z => (0 : Space) i) e - D i.succ (fun z => -ze z) e = -(a (e 0) ^ 2 * D 0 (fun z => (0 : Space) i) e - D i.succ ze e); rw [D_neg, Dz]; ring
  · change a (e 0) ^ 2 * (D i.succ (fun z => (0 : Space) j) e + D j.succ (fun z => (0 : Space) i) e) + (if i = j then 2 * a (e 0) * deriv a (e 0) * -ze e else 0) = -(a (e 0) ^ 2 * (D i.succ (fun z => (0 : Space) j) e + D j.succ (fun z => (0 : Space) i) e) + if i = j then 2 * a (e 0) * deriv a (e 0) * ze e else 0)
    rw [Dz, Dz]; split_ifs <;> ring

lemma retell_less (a nu mu : ℝ → ℝ) (q : Space) (ze : Event → ℝ) (R : Small k) : retell a nu mu q ze R = less R (nam k a nu mu q fun e => -ze e) := by
  have g : ∀ e, LCC9.grad (fun z => -ze z) e = -LCC9.grad ze e := fun e => by
    ext i; change D i.succ (fun z => -ze z) e = -D i.succ ze e; exact D_neg _ _ _
  unfold retell less nam
  simp only [name_neg, g, sub_neg_eq_add, sub_zero, neg_smul, smul_neg, neg_neg]

lemma cross0 {T : Set ℝ} : Cross T fun _ _ _ => 0 := ⟨fun _ _ _ _ => contDiffAt_const, fun _ _ _ _ => rfl, fun _ _ => by simp, fun _ _ _ => by simp [D0]⟩
lemma waves0 {T : Set ℝ} {a : ℝ → ℝ} : Waves T a fun _ _ _ => 0 := fun e _ i j => by
  have dd : ∀ c, D c (fun _ => (0 : ℝ)) = fun _ => 0 := fun c => funext (D0 c)
  rw [dd, dd]; unfold lap; simp [dd]

variable {T : Opens ℝ}
lemma cd_nm (hh : Home w M m f T a nu mu) : (∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ nu t) ∧ ∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ mu t := by
  have h := hh.set1 (calm_smooth k T)
  exact ⟨h.cn, h.cm⟩

lemma nam_kept (hh : Home w M m f T a nu mu) (hz : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ ze e) : Kept (T : Set ℝ) (nam k a nu mu q ze) := by
  have gr : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ (LCC9.grad ze) e := fun e he => (contDiffAt_piLp 2).2 fun i => cd_D (hz e he) i.succ
  have cf : ∀ {n : ℝ → ℝ}, (∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ n t) → ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ (fun e : Event => -(3 * n (e 0) * hub a (e 0) / ‖q‖ ^ 2)) e := fun hn e he =>
    (((contDiffAt_const.mul (time_cd (hn _ he))).mul (time_cd (hub_cd hh _ he))).div_const _).neg
  refine ⟨fun e he i j => ?_, fun i j e he => ?_, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun e he => (cf (cd_nm hh).1 e he).smul (gr e he), fun e he => (cf (cd_nm hh).2 e he).smul (gr e he),
    fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ _ => contDiffAt_const, fun I _ _ => ⟨0, fun j e _ => by simp [nam]⟩⟩
  · refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
    · rfl
    · rfl
    · rfl
    · change a (e 0) ^ 2 * (D i.succ (fun z => (0 : Space) j) e + D j.succ (fun z => (0 : Space) i) e) + (if i = j then 2 * a (e 0) * deriv a (e 0) * ze e else 0) = a (e 0) ^ 2 * (D j.succ (fun z => (0 : Space) i) e + D i.succ (fun z => (0 : Space) j) e) + (if j = i then 2 * a (e 0) * deriv a (e 0) * ze e else 0)
      simp only [eq_comm (a := i)]; ring
  · have ca := time_cd (hh.smooth _ he)
    have da := time_cd (cd_deriv (hh.smooth _ he))
    have c0 : ∀ (c : Fin 4) (l : Fin 3), ContDiffAt ℝ ∞ (D c fun _ => (0 : Space) l) e := fun c l => cd_D contDiffAt_const c
    change ContDiffAt ℝ ∞ (fun z => name a (fun _ => 0) ze z i j) e
    refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
    · exact (contDiffAt_const.mul (cd_D (hz e he) 0)).neg
    · exact ((ca.pow 2).mul (c0 0 j)).sub (cd_D (hz e he) j.succ)
    · exact ((ca.pow 2).mul (c0 0 i)).sub (cd_D (hz e he) i.succ)
    · refine ((ca.pow 2).mul ((c0 i.succ j).add (c0 j.succ i))).add ?_
      by_cases ij : i = j
      · simp only [ij, ite_true]; exact ((contDiffAt_const.mul ca).mul da).mul (hz e he)
      · simp only [ij, ite_false]; exact contDiffAt_const

lemma nam_only (hh : Home w M m f T a nu mu) (hq : q ≠ 0) (hz : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ ze e) (bz : Beat q T ze) :
    Only (T : Set ℝ) a nu mu (fun _ => 0) ze (fun _ _ _ => 0) (nam k a nu mu q ze) := by
  have L : ∀ e : Event, e 0 ∈ (T : Set ℝ) → lap ze e = -(‖q‖ ^ 2 * ze e) := fun e he => by
    rw [← ev_lap (F := mk ze hz) (fun _ _ => rfl) e he, (bs_mk hz bz).bt.lp, map_neg, map_smul, norm_qq]; rfl
  have q0 : ‖q‖ ^ 2 ≠ 0 := pow_ne_zero 2 (norm_ne_zero_iff.2 hq)
  have fl : ∀ {n : ℝ → ℝ} {c : ℝ}, (∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ n t) → (∀ t ∈ (T : Set ℝ), n t = c / a t ^ 3) → ∀ e : Event, e 0 ∈ (T : Set ℝ) → LCC4.div (fun e => (-(3 * n (e 0) * hub a (e 0) / ‖q‖ ^ 2)) • LCC9.grad ze e) e = 0 - ze e * deriv n (e 0) := fun {n c} cn hn e he => by
    have dφ := ((((contDiffAt_const (c := (3 : ℝ))).mul (cn _ he)).mul (hub_cd hh _ he)).div_const (‖q‖ ^ 2)).neg.differentiableAt (by simp : (∞ : WithTop ℕ∞) ≠ 0)
    have p := hh.pos _ he
    have s : ∀ i : Fin 3, D i.succ (fun z : Event => ((-(3 * n (z 0) * hub a (z 0) / ‖q‖ ^ 2)) • LCC9.grad ze z) i) e = -(3 * n (e 0) * hub a (e 0) / ‖q‖ ^ 2) * D i.succ (D i.succ ze) e := fun i => by
      have := ((HasD.of (c := i.succ) (cd_D (hz e he) i.succ)).tm dφ.hasDerivAt).v
      simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add] at this
      exact this
    unfold LCC4.div
    simp only [s, ← Finset.mul_sum]
    rw [show ∑ i : Fin 3, D i.succ (D i.succ ze) e = lap ze e from rfl, L e he, thin hh hn he, hn _ he]
    field_simp; ring
  refine ⟨fun e he => ?_, fun _ _ => ⟨rfl, rfl⟩, fun e _ i => ⟨D0 _ _, D0 _ _⟩, fun e _ => ⟨div_zero' e, div_zero' e⟩, fun e he => ⟨fl (cd_nm hh).1 hh.ex.nu e he, fl (cd_nm hh).2 hh.ex.mu e he⟩, fun e _ j i => ?_, fun e _ j => ?_⟩
  · have : tilt a (fun _ _ _ => 0) e = 0 := by
      ext i j
      refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j <;> first | rfl | exact mul_zero _
    rw [this, zero_add]; rfl
  · change D 0 (fun z => (0 : Space) i + (0 : Space) i) e = 0; exact (congrArg (fun F => D 0 F e) (funext fun z => by simp)).trans (D0 0 e)
  · change LCC4.div (fun _ => 0) e + LCC4.div (fun _ => 0) e = 0; rw [div_zero', add_zero]

/-- 1/a^2 times: how strongly another reading of the clock changes theta -/
noncomputable def stiff (w : Law) (M : Fin k → ℝ) (a : ℝ → ℝ) (q : Space) (t : ℝ) : ℝ := ‖q‖ ^ 2 / a t ^ 2 + 12 * Real.pi * w.c.G * (∑ j, M j) / a t ^ 3
lemma stiff_pos (hh : Home w M m f T a nu mu) (hq : q ≠ 0) {t : ℝ} (ht : t ∈ (T : Set ℝ)) : 0 < stiff w M a q t := by
  have p := hh.pos t ht
  have g : 0 ≤ ∑ j, M j := Finset.sum_nonneg fun j _ => (hh.mass j).le
  have := w.c.hG; have := Real.pi_pos; have := norm_pos_iff.2 hq
  unfold stiff; positivity

/-- told with another reading of the clock the ripple is allowed as before, and theta's ripple is less by stiff times ze -/
lemma retold (hh : Home w M m f T a nu mu) (l0 : w.lam = 0) (hq : q ≠ 0) (hR : Kept (T : Set ℝ) R) (hy : ∀ e, e 0 ∈ (T : Set ℝ) → R.y e = 0 ∧ R.kap e = 0) (A : LCC5.Allows w (spread M m f) T (lay (cosmos k a nu mu) R))
    (hz : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ ze e) (bz : Beat q T ze) :
    ∃ hK : Kept (T : Set ℝ) (retell a nu mu q ze R), LCC5.Allows w (spread M m f) T (lay (cosmos k a nu mu) (retell a nu mu q ze R)) ∧ (∀ e, e 0 ∈ (T : Set ℝ) → gain a (retell a nu mu q ze R) e = gain a R e - stiff w M a q (e 0) * ze e) ∧
      (Tone q (rip' hh hR) → Bt q (gn (sky hh) (rip' hh hK))) := by
  have hz' : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ (fun z => -ze z) e := fun e he => (hz e he).neg
  have bz' : Beat q T fun z => -ze z := by obtain ⟨c, s, h⟩ := bz; exact ⟨fun t => -c t, fun t => -s t, fun e he => by change -ze e = _; rw [h e he]; ring⟩
  have hN := nam_kept (q := q) (k := k) hh hz'
  have ON := nam_only (k := k) hh hq hz' bz'
  have hF : Fair (T : Set ℝ) (fun _ => (0 : Space)) (fun z => -ze z) := fun e he => ⟨contDiffAt_const, hz' e he⟩
  have AN := names_allowed hh hN hF cross0 (Or.inl l0) waves0 ON
  have EN := (eqs_iff hh hN ON.no_push).1 ((n1 k w M m f T a nu mu _ hh hN).1 AN)
  have ER := (eqs_iff hh hR hy).1 ((n1 k w M m f T a nu mu _ hh hR).1 A)
  have Nm := ((only_iff hh hN hF cross0 ON.no_push).1 ON).N
  have E := eqs_sub ER EN
  have o := sky_ok hh
  rw [← rip_less hh hR hN] at E
  have gN := gn_names o Nm
  have bZ : Bt q (sz hF) := (bs_mk hz' bz').bt
  rw [retell_less]
  refine ⟨kept_less hR hN, (n1 k w M m f T a nu mu _ hh (kept_less hR hN)).2 ((eqs_iff hh (kept_less hR hN) fun e he => ?_).2 E), fun e he => ?_, fun B => ?_⟩
  · change R.y e - 0 = 0 ∧ R.kap e - 0 = 0; rw [(hy e he).1, (hy e he).2]; simp
  · rw [← v_gn hh (kept_less hR hN) e he, rip_less hh hR hN, gn_sub, map_sub, v_gn, gN, bZ.lp]
    have dH : ev e he (d 0 (sky hh).H) = -((∑ j, (sky hh).g j) * (a (e 0))⁻¹ ^ 3) := by
      have := congrArg (ev e he) o.dH
      rw [show (sky hh).lam = 0 from l0] at this
      simpa [v_I] using this
    have g : ∑ j, (sky hh).g j = 4 * Real.pi * w.c.G * ∑ j, M j := (Finset.mul_sum _ _ _).symm
    simp only [map_add, map_smul, map_mul, map_neg, map_pow, smul_eq_mul, dH, v_I, g, norm_qq]
    rw [show ev e he (sz hF) = -ze e from rfl]
    have p := (hh.pos _ he).ne'
    unfold stiff; field_simp; ring
  · rw [rip_less hh hR hN, gn_sub]
    refine (gn_tone o B).sub ?_
    rw [gN, bZ.lp]
    have t1 : ∀ i : Fin 3, d i.succ (d 0 (sky hh).H) = 0 := fun i => by rw [d_comm, o.sH, map_zero]
    exact ((bZ.time t1).smul _).add ((bZ.smul _).neg.time fun i => d_pow (o.sI i) 2)
end

theorem e11 : E11 := by
  intro k w M m f T a nu mu q R l0 hh hq hR h1 A z
  obtain ⟨T, rfl⟩ : ∃ U : Opens ℝ, (U : Set ℝ) = T := ⟨⟨T, hh.op⟩, rfl⟩
  have h := hh.set1 (core_smooth hh.smooth hh.pos hR)
  have sz' : ∀ e : Event, z e = gain a R e / stiff w M a q (e 0) := fun e => rfl
  have cs : ∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ (stiff w M a q) t := fun t ht => by
    have c := hh.smooth t ht
    have p := (hh.pos t ht).ne'
    exact (contDiffAt_const.div (c.pow 2) (pow_ne_zero 2 p)).add (contDiffAt_const.div (c.pow 3) (pow_ne_zero 3 p))
  have hz : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ContDiffAt ℝ ∞ z e := fun e he => (gain_cd h hR he).div (time_cd (cs _ he)) (stiff_pos hh hq he).ne'
  have B' := tone' hh hR h1
  have o := sky_ok hh
  have bg : Bs q (gn (sky hh) (rip' hh hR)) := by
    have hI : ∀ s ∈ T, ContDiffAt ℝ ∞ (fun t => (a t)⁻¹) s := inv_cd hh
    have e1 : gn (sky hh) (rip' hh hR) = (3 : ℝ) • (d 0 (rip' hh hR).sw - tm (hub a) (hub_cd hh) * (rip' hh hR).tk) - tm _ hI * (tm _ hI * LCC6.dv (rip' hh hR).dr) := by
      unfold gn; rw [pow_two, mul_assoc]; rfl
    rw [e1]
    exact (((bs_d0 hq B'.sw).sub (B'.tk.time (hub_cd hh))).smul _).sub (((Bs.dv B'.dr).time hI).time hI)
  have bz : Beat q T z := by
    obtain ⟨c, s, b⟩ := bg.beat (f := gain a R) (v_gn hh hR)
    exact ⟨fun t => c t / stiff w M a q t, fun t => s t / stiff w M a q t, fun e he => by rw [sz', b e he]; ring⟩
  refine ⟨hz, bz, fun ze cz b => ?_⟩
  have hy := no_push_zero hR hq h1 ((n1 k w M m f T a nu mu R hh hR).1 A)
  obtain ⟨hK, A', g', B⟩ := retold (ze := ze) hh l0 hq hR hy A cz b
  have e2 : (fun (r : ℝ) (_ : Event) => r • (0 : Space)) = fun _ _ => 0 := by funext r e; exact smul_zero r
  have T10 := e10 k w M m f T a nu mu (retell a nu mu q ze R) (fun _ => 0) l0 hh hK (fun _ _ => contDiffAt_const) (Or.inr ⟨q, hq, fun i => ⟨fun _ => 0, fun _ => 0, fun e _ => by simp⟩⟩)
  rw [e2] at T10
  rw [T10]
  constructor
  · rintro ⟨-, L, -⟩ e he
    have z0 : gn (sky hh) (rip' hh hK) = 0 := Bt.zero_of (B B'.tone) hq fun i => S.ext' fun e he => by rw [ev_slope (v_gn hh hK) i.succ e he, map_zero]; exact L e he i
    have g0 : gain a (retell a nu mu q ze R) e = 0 := by rw [← v_gn hh hK e he, z0, map_zero]
    rw [g' e he] at g0
    have p := (stiff_pos hh hq he).ne'
    rw [sz']; field_simp; linarith
  · intro E
    have g0 : ∀ e, e 0 ∈ (T : Set ℝ) → gain a (retell a nu mu q ze R) e = (fun _ => (0 : ℝ)) e := fun e he => by
      have p := (stiff_pos hh hq he).ne'
      rw [g' e he, E e he, sz']; field_simp; ring
    exact ⟨A', fun e he i => (on_D hh.op g0 i.succ e he).trans (D0 _ _), fun e _ => div_zero' e⟩
end LCC12
