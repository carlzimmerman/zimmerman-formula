import LCC6_Total
import LCC6_Drag
import LCC6_Tens
import LCC4_R1
/-! N1: the equations of every small ripple. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {R : Small k}

/-- LCC4's ten parts, LCC5's and the shift's -/
noncomputable def xe (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (R : Small k) : Tens := ⟨a00 w M m st a nu mu (core a R), b00 w a (core a R), c00 w M a (core a R), a0 w M a (core a R), b0 w a (core a R), c0 w a (core a R), as w a nu mu (core a R), bs w a (core a R), cs w a (core a R)⟩
noncomputable def xw (w : Law) (a : ℝ → ℝ) (R : Small k) : Tens := ⟨fun _ => 0, fun _ => 0, h00 w a (bent a R), x0 w a (bent a R), fun _ _ => 0, z0 w a (bent a R), xs w a (bent a R), ys w a (bent a R), zs w a (bent a R)⟩
noncomputable def xd (w : Law) (a : ℝ → ℝ) (R : Small k) : Tens := ⟨sa00 w a R, sb00 w a R, sc00 w a R, sa0 w a R, fun _ _ => 0, sc0 w a R, sas w a R, sbs w a R, scs w a R⟩
noncomputable def xx (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (R : Small k) : Tens := ((xe w M m st a nu mu R).add (xw w a R)).add (xd w a R)

variable (h : Set1 w M m st T a nu mu (core a R)) (hR : Kept T R)
include h hR
lemma xe_ok : (xe w M m st a nu mu R).Good T := ⟨sm_a00 h, sm_b00 h, sm_c00 h, sm_a0 h, sm_b0 h, sm_c0 h, sm_as h, sm_bs h, sm_cs h⟩
lemma xw_ok : (xw w a R).Good T := by
  obtain ⟨s1, s2, s3, s4, s5, s6⟩ := wsm h (bent_ok h.ca h.pa hR)
  exact ⟨fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, s1, s2, fun _ _ _ => contDiffAt_const, s3, s4, s5, s6⟩
lemma xd_ok : (xd w a R).Good T := by
  obtain ⟨s1, s2, s3, s4, s5, s6, s7, s8⟩ := ssm h hR
  exact ⟨s1, s2, s3, s4, fun _ _ _ => contDiffAt_const, s5, s6, s7, s8⟩
lemma xx_ok : (xx w M m st a nu mu R).Good T := ((xe_ok h hR).add (xw_ok h hR)).add (xd_ok h hR)

/-- under a change of the metric the three sets of ten parts, and nothing else -/
lemma run_eq {H : Event → Tab} (hs : ∀ e, (H e).IsSymm) (hH : ∀ i j, Bump T fun e => H e i j) (e : Event) : mixN w M m st a nu mu R { nil k with H := H } e = (xx w M m st a nu mu R).run H e := by
  by_cases he : e 0 ∈ T
  · have b : bitS M R { nil k with H := H } e = 0 := by simp [bitS, nil, D]
    unfold xx mixN mixW
    rw [Tens.run_add, Tens.run_add, b, add_zero]
    congr 1
    · congr 1
      · exact ten h hs he
      · exact ten_w h (bent_ok h.ca h.pa hR) he
    · exact ten_s h hs he
  · have z := tally_far (A := (xx w M m st a nu mu R).A) (B := (xx w M m st a nu mu R).B) (C := (xx w M m st a nu mu R).C) (A0 := (xx w M m st a nu mu R).A0) (B0 := (xx w M m st a nu mu R).B0) (C0 := (xx w M m st a nu mu R).C0)
      (As := (xx w M m st a nu mu R).As) (Bs := (xx w M m st a nu mu R).Bs) (Cs := (xx w M m st a nu mu R).Cs) hH he
    exact (mixN_far (z.2.mono fun z hz => by simp [nil, hz])).trans z.1.symm

/-! ### what the ten parts ask -/

lemma skew_symm {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : skew a R i j e = skew a R j i e := (bent_ok h.ca h.pa hR).symm e he i j

omit hR h in
lemma zeroD (c d : Fin 4) (e : Event) : D c (D d fun _ : Event => (0 : ℝ)) e = 0 := by
  have : D d (fun _ : Event => (0 : ℝ)) = fun _ => 0 := by funext z; exact LCC4.D0' _ _
  rw [this]; exact LCC4.D0' _ _

omit hR h in
lemma spin_eq : spin w.lam a R = fun z => turn w.lam a (core a R) z + spinS w a R z := by
  funext z
  have : lap (fun _ : Event => (0 : ℝ)) z = 0 := by simp [lap, zeroD]
  simp only [spin, turn, spinS, core, this, div_eq_mul_inv]; ring

lemma turn_cd {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (turn w.lam a (core a R)) e := by
  have : turn w.lam a (core a R) = fun z => (2 + 3 * w.lam) * (D 0 (swell a R) z - hub a (z 0) * tick R z) := by
    funext z
    have : lap (fun _ : Event => (0 : ℝ)) z = 0 := by simp [lap, zeroD]
    simp only [turn, core, this]; ring
  rw [this]
  have s := sm h he
  have b : ContDiffAt ℝ ∞ (fun z : Event => hub a (z 0)) e := s.cp.div s.ca (h.pa _ he).ne'
  exact contDiffAt_const.mul ((cd_D (swell_cd h.ca h.pa hR he) 0).sub (b.mul (tick_cd hR he)))
lemma spinS_cd {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (spinS w a R) e := by
  have s := sm h he
  exact contDiffAt_const.mul (((s.ca.pow 2).inv (pow_ne_zero 2 (h.pa _ he).ne')).mul (divd_cd hR he))
lemma spin_D {e : Event} (he : e 0 ∈ T) (c : Fin 4) : D c (spin w.lam a R) e = D c (turn w.lam a (core a R)) e + D c (spinS w a R) e := by
  rw [spin_eq]; exact ((HasD.of (turn_cd h hR he)).add (HasD.of (spinS_cd h hR he))).v

lemma x00 {e : Event} (he : e 0 ∈ T) : (xx w M m st a nu mu R).d00 e = -(a (e 0) ^ 3 / (8 * Real.pi * w.c.G)) *
    ((1 + 3 * w.lam / 2) * hub a (e 0) * (3 * (D 0 (swell a R) e - hub a (e 0) * tick R e) - dive (drag R) e / a (e 0) ^ 2) - lap (swell a R) e / a (e 0) ^ 2 + dive (comb a R) e / (4 * a (e 0) ^ 2)
      + 4 * Real.pi * w.c.G * (∑ j, M j * (div (R.v j) e + 3 * swell a R e)) / a (e 0) ^ 3) := by
  have p := h.pa _ he
  have g := w.c.hG
  unfold xx
  rw [Tens.d00_add ((xe_ok h hR).add (xw_ok h hR)) (xd_ok h hR) he, Tens.d00_add (xe_ok h hR) (xw_ok h hR) he]
  have e1 : (xe w M m st a nu mu R).d00 e = _ := due00 h he
  have e2 : (xw w a R).d00 e = _ := due00w h (bent_ok h.ca h.pa hR) he
  have e3 : (xd w a R).d00 e = _ := due00s h hR he
  have c : ∑ l : Fin 3, D l.succ (dg (bent a R) l) e = dive (comb a R) e := rfl
  have l0 : lap (core a R).B e = 0 := by simp [lap, zeroD, core]
  rw [e1, e2, e3, c, l0]
  simp only [core, kp, hub]
  field_simp; ring

lemma x01 {e : Event} (he : e 0 ∈ T) (i : Fin 3) : (xx w M m st a nu mu R).d0 i e = -(a (e 0) / (8 * Real.pi * w.c.G)) *
    (D i.succ (spin w.lam a R) e + (lap (drag R i) e - D i.succ (dive (drag R)) e) / (2 * a (e 0) ^ 2) - D 0 (comb a R i) e / 2 - 8 * Real.pi * w.c.G * (∑ j, M j * flow a R j i e) / a (e 0) ^ 3) := by
  have p := h.pa _ he
  have g := w.c.hG
  unfold xx
  rw [Tens.d0_add ((xe_ok h hR).add (xw_ok h hR)) (xd_ok h hR) he, Tens.d0_add (xe_ok h hR) (xw_ok h hR) he]
  have e1 : (xe w M m st a nu mu R).d0 i e = _ := due0 h he i
  have e2 : (xw w a R).d0 i e = _ := due0w h (bent_ok h.ca h.pa hR) he i
  have e3 : (xd w a R).d0 i e = _ := due0s h hR he i
  have c : D 0 (dg (bent a R) i) e = D 0 (comb a R i) e := rfl
  have b : D i.succ (core a R).B e = 0 := LCC4.D0' _ _
  have t : D i.succ (spinS w a R) e = -(w.lam * (D i.succ (dive (drag R)) e / a (e 0) ^ 2)) := by
    obtain ⟨-, -, -, -, -, t6⟩ := clocks h he
    have q : D i.succ (spinS w a R) e = _ := (((HasD.of (c := i.succ) (divd_cd hR he)).tm t6).cmul (-w.lam)).v
    rw [q]; simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add, div_eq_mul_inv]; ring
  have fl : ∑ j, M j * flow a R j i e = (∑ j, M j) * drag R i e + ∑ j, M j * (0 + a (e 0) ^ 2 * D 0 (fun z => R.v j z i) e) := by
    rw [Finset.sum_mul, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun j _ => by simp only [flow, drag]; ring
  rw [e1, e2, e3, c, b, spin_D h hR he, t, fl]
  simp only [core, kp]
  field_simp; ring

lemma sum_cd {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (fun z => tick R z + swell a R z) e := (tick_cd hR he).add (swell_cd h.ca h.pa hR he)

lemma x11 {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : (xx w M m st a nu mu R).ds i j e = kp w / a (e 0) *
    (D i.succ (D j.succ fun z => tick R z + swell a R z) e + (D i.succ (haul a R j) e + D j.succ (haul a R i) e) / 2
      - a (e 0) ^ 2 * chime a (skew a R i j) e / 2 - (D i.succ (comb a R j) e + D j.succ (comb a R i) e) / 2
      + (if i = j then a (e 0) ^ 2 * bulk w M a nu mu R e - lap (fun z => tick R z + swell a R z) e - dive (haul a R) e + dive (comb a R) e / 2 else 0)) := by
  have p := h.pa _ he
  unfold xx
  rw [Tens.ds_add ((xe_ok h hR).add (xw_ok h hR)) (xd_ok h hR) he, Tens.ds_add (xe_ok h hR) (xw_ok h hR) he]
  have e1 : (xe w M m st a nu mu R).ds i j e = _ := dueS h he i j
  have e2 : (xw w a R).ds i j e = _ := duesw h (bent_ok h.ca h.pa hR) he i j
  have e3 : (xd w a R).ds i j e = _ := duess h hR he i j
  have c : ∑ l : Fin 3, D l.succ (dg (bent a R) l) e = dive (comb a R) e := rfl
  have c1 : ∀ i j : Fin 3, D i.succ (dg (bent a R) j) e = D i.succ (comb a R j) e := fun _ _ => rfl
  have c2 : LCC5.ring a (bent a R) i j e = chime a (skew a R i j) e := rfl
  have sl : slip a (core a R) = fun z => tick R z + swell a R z := by
    funext z; simp only [slip, core]; rw [LCC4.D0']; ring
  have bk : bulk w M a nu mu R e = LCC4.bulk w M a nu mu (core a R) e + (D 0 (spinS w a R) e + 3 * hub a (e 0) * spinS w a R e) := by
    unfold bulk LCC4.bulk
    rw [spin_D h hR he, show spin w.lam a R e = turn w.lam a (core a R) e + spinS w a R e from congrFun spin_eq e]
    simp only [core]; ring
  rw [e1, e2, e3, c, c1, c1, c2, sl, bk]
  split_ifs <;> (field_simp; ring)

lemma xsy (i j : Fin 3) (e : Event) (he : e 0 ∈ T) : (xx w M m st a nu mu R).ds i j e = (xx w M m st a nu mu R).ds j i e := by
  have q : skew a R i j =ᶠ[𝓝 e] skew a R j i := (near h.op he).mono fun z hz => skew_symm h hR hz i j
  have q1 : ∀ c, D c (skew a R i j) =ᶠ[𝓝 e] D c (skew a R j i) := fun c => q.eventuallyEq_nhds.mono fun z hz => D_near hz c
  have r : chime a (skew a R i j) e = chime a (skew a R j i) e := by simp only [chime, lap, D_near (q1 _), (q1 0).self_of_nhds]
  rw [x11 h hR he, x11 h hR he, r, D_comm (sum_cd h hR he) i.succ j.succ]
  by_cases o : i = j
  · subst o; rfl
  · simp only [o, Ne.symm o, ite_false]; ring

/-! ### the bits -/

omit hR in
lemma v_iffN (j : Fin k) (hR : Kept T R) : (∀ V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with V := LCC4.one j V } e = 0) ↔
    ∀ e, e 0 ∈ T → ∀ i : Fin 3, M j * (D 0 (flow a R j i) e + D i.succ (tick R) e) + m j * (st j * D i.succ R.y e + D i.succ R.kap e) = 0 := by
  let χ : Fin 3 → Event → ℝ := fun i e => -(M j * D i.succ (tick R) e + m j * (st j * D i.succ R.y e + D i.succ R.kap e))
  have cu : ∀ i, ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ (flow a R j i) e := fun i e he => (drag_cd hR he i).add (((time_cd (h.ca _ he)).pow 2).mul (cd_D (at_coord (hR.v j e he) i) 0))
  have e1 : ∀ V e, mixN w M m st a nu mu R { nil k with V := LCC4.one j V } e = ∑ i : Fin 3, (χ i e * V e i + (fun i e => M j * flow a R j i e) i e * D 0 (fun z => V z i) e) := fun V e => by
    have s : slopes (nil k).H e = 0 := by funext c i j; simp [slopes, nil, D]
    unfold mixN gravS bitS
    rw [mixW_nil _ rfl, mix_flat rfl]
    simp only [show ({ nil k with V := LCC4.one j V } : Test k).H = (nil k).H from rfl, s, show (nil k).H e = 0 from rfl, grav_none]
    simp only [nil, LCC4.D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, zero_sub, zero_div]
    rw [Finset.sum_eq_single j (fun l _ hl => by simp [LCC4.one, hl, D]) (by simp), Finset.sum_eq_single j (fun l _ hl => by simp [LCC4.one, hl, D]) (by simp)]
    simp only [LCC4.one, ite_true, χ, core, LCC4.D0', flow, Fin.sum_univ_three]; ring
  simp only [e1]
  rw [vec_iff h.op (fun i e he => sm1 ((contDiffAt_const.mul (cd_D (tick_cd hR he) _)).add (contDiffAt_const.mul ((contDiffAt_const.mul (cd_D (hR.y e he) _)).add (cd_D (hR.kap e he) _)))).neg)
    (fun i e he => sm1 (contDiffAt_const.mul (cu i e he)))]
  refine forall₂_congr fun e he => forall_congr' fun i => ?_
  rw [((HasD.of (c := 0) (cu i e he)).cmul (M j)).v]
  constructor <;> intro z <;> simp only [χ] at * <;> linarith

omit hR h in
/-- a change that touches neither metric nor paths -/
lemma mixN_plain (t : Test k) (ht : t.H = fun _ => 0) (hv : t.V = fun _ _ => 0) (e : Event) : mixN w M m st a nu mu R t e = mix w M m st a nu mu (core a R) t e := by
  have s : slopes t.H e = 0 := by rw [ht]; funext c i j; simp [slopes, D]
  unfold mixN gravS bitS
  rw [mixW_nil t ht, s, ht, hv, grav_none]
  simp [D]
omit hR h in
lemma plain_iff (t : Test k) (ht : t.H = fun _ => 0) (hv : t.V = fun _ _ => 0) : ∫ e, mixN w M m st a nu mu R t e = 0 ↔ ∫ e, mix w M m st a nu mu (core a R) t e = 0 := by
  rw [integral_congr_ae (ae_of_all _ fun e => mixN_plain t ht hv e)]
end

theorem n1 : N1 := by
  intro k w M m f T a nu mu R hh hR
  have h : Set1 w M m f T a nu mu (core a R) := hh.set1 (core_smooth hh.smooth hh.pos hR)
  have g := w.c.hG
  have pi := Real.pi_pos
  have kpos : 0 < kp w := by unfold kp; positivity
  rw [allowsN_iff hh hR]
  have X := (xx_ok h hR).iff h.op (xsy h hR)
  have m1 : (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, mixN w M m f a nu mu R { nil k with H := H } e = 0) ↔
      (∀ e, e 0 ∈ T → (xx w M m f a nu mu R).d00 e = 0) ∧ (∀ i, ∀ e, e 0 ∈ T → (xx w M m f a nu mu R).d0 i e = 0) ∧ ∀ i j, ∀ e, e 0 ∈ T → (xx w M m f a nu mu R).ds i j e = 0 := by
    refine Iff.trans ?_ X
    refine forall_congr' fun H => forall_congr' fun hs => forall_congr' fun hH => ?_
    rw [integral_congr_ae (ae_of_all _ fun e => run_eq h hR hs hH e)]
  rw [m1]
  have p1 := fun f' : Event → ℝ => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with y := f' } rfl rfl
  have p2 := fun f' : Event → ℝ => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with nu := f' } rfl rfl
  have p3 := fun f' : Event → ℝ => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with kap := f' } rfl rfl
  have p4 := fun f' : Event → ℝ => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with mu := f' } rfl rfl
  have p5 := fun f' : Event → Space => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with P := f' } rfl rfl
  have p6 := fun f' : Event → Space => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with Q := f' } rfl rfl
  have p7 := fun f' : Event → Space => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with Z := f' } rfl rfl
  have p8 := fun f' : Event → Space => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with Xi := f' } rfl rfl
  simp only [p1, p2, p3, p4, p5, p6, p7, p8]
  rw [y_iff h, nu_iff h, kap_iff h, mu_iff h, P_iff h, Q_iff h, Z_iff h, Xi_iff h]
  simp only [v_iffN h _ hR]
  constructor
  · rintro ⟨⟨z1, z2, z3⟩, z4, z5, z6, z7, z8, z9, z10, z11, z12⟩
    refine { clock := fun e he => ?_, shift := fun e he i => ?_, space := fun e he i j => ?_, bits := fun e he j i => ?_, no_push := fun e he i => ⟨z8 e he i, z9 e he i⟩, even := fun e he i => ⟨z10 e he i, z11 e he i⟩,
             holds := fun e he => ⟨z5 e he, z7 e he⟩, flux := z4, charge := z6 }
    · have p := h.pa _ he
      have := z1 e he; rw [x00 h hR he] at this
      have := (mul_eq_zero.1 this).resolve_left (neg_ne_zero.2 (by positivity))
      linarith
    · have p := h.pa _ he
      have := z2 i e he; rw [x01 h hR he] at this
      have := (mul_eq_zero.1 this).resolve_left (neg_ne_zero.2 (by positivity))
      linarith
    · have p := h.pa _ he
      have := z3 i j e he; rw [x11 h hR he] at this
      exact (mul_eq_zero.1 this).resolve_left (by positivity)
    · have y := z12 j e he i
      have a1 : D i.succ R.y e = 0 := z8 e he i
      have a2 : D i.succ R.kap e = 0 := z9 e he i
      rw [a1, a2, mul_zero, add_zero, mul_zero, add_zero] at y
      linarith [(mul_eq_zero.1 y).resolve_left (h.pM j).ne']
  · intro O
    refine ⟨⟨fun e he => ?_, fun i e he => ?_, fun i j e he => ?_⟩, O.flux, fun e he => (O.holds e he).1, O.charge, fun e he => (O.holds e he).2,
      fun e he i => (O.no_push e he i).1, fun e he i => (O.no_push e he i).2, fun e he i => (O.even e he i).1, fun e he i => (O.even e he i).2, fun j e he i => ?_⟩
    · rw [x00 h hR he, mul_eq_zero]; right; linarith [O.clock e he]
    · rw [x01 h hR he, mul_eq_zero]; right; linarith [O.shift e he i]
    · rw [x11 h hR he, O.space e he i j, mul_zero]
    · rw [O.bits e he j i, (O.no_push e he i).1, (O.no_push e he i).2]; ring
end LCC6
