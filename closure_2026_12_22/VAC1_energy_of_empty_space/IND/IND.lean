import Mathlib
/-! # IND: kappa cannot follow from the theory
The adopted action (QX17 (A), stress as corrected in QX17D) is written as ONE structure, `Theory C f kappa k rho W`, with a0 = kappa c sqrt(G rho_f) put in at every place where a0
stands in the action, also where it drops out later. `f` is the footing (canonical or alt), `W` a world: an expanding background, a ripple on it, a round body with its light, a sheet of matter.
* `every_kappa`: for every kappa > 0, on both footings, for any given round matter, there is such a world; expansion and growth are the very same functions for all kappa.
* `no_consequence`: every statement about kappa that follows from the theory holds for all kappa > 0.  `half_undecided`: 1/2 can be neither proved nor refuted.
* `one_world_one_kappa`: the theory is not blind to kappa; a galaxy field with its extra pull belongs to one kappa only.
* `with_V`, `with_H`: with one extra statement kappa is unique.  `must_name_all_four`, `same_as_the_answer`: which extra statements can do that.
REGIME, read this first: background exact for even space; growth linear, slow, inside the horizon; body and sheet static, weak field (`body`: no stiffness, no vacuum push, no density of the cold part;
`sheet`: stiffness on); light in the weak field. NOT here: the full equations for a general metric, strong static fields, nonlinear growth, structure acting back, the clock's own dust term near a body.
Lean certifies that conclusions follow from the written equations, not that these are the right equations. kappa = 1/2 stays FITTED. -/
open Real Set MeasureTheory Filter Topology
noncomputable section
namespace IND


/-! ## 1. What the theory says -/

abbrev Space := EuclideanSpace ℝ (Fin 3)

/-- the constants of the action besides kappa. `rb, rn, rL`: ordinary matter, cold part and dark energy today (mass per volume); `mu`: the clock's constant (a rate);
`L`: the stiffness length; `Fs`: the stiffness energy, a pure sixth power for small arguments (`y ≤ y1`), as in the adopted blend. -/
structure Consts where
  (c G mu rb rn rL L A y1 : ℝ)
  Fs : ℝ → ℝ
  c_pos : 0 < c
  G_pos : 0 < G
  mu_pos : 0 < mu
  rb_pos : 0 < rb
  rn_pos : 0 < rn
  rL_pos : 0 < rL
  L_pos : 0 < L
  A_pos : 0 < A
  y1_pos : 0 < y1
  Fs_near : ∀ y ≤ y1, Fs y = A * (max y 0) ^ 6
  Fs_nonneg : ∀ y, 0 ≤ Fs y
  Fs_convex : ConvexOn ℝ univ Fs

/-- the clock: conserved charge, energy and pressure (mass units) at clock rate Q; QX17 (E3), (E4) for even space -/
def charge (C : Consts) (Q : ℝ) : ℝ := C.mu ^ 2 * (Q - 1) / (4 * π * C.G)
def rhoQ (C : Consts) (Q : ℝ) : ℝ := C.mu ^ 2 * (Q ^ 2 - 1) / (8 * π * C.G)
def pQ (C : Consts) (Q : ℝ) : ℝ := C.mu ^ 2 * (Q - 1) ^ 2 / (8 * π * C.G)

/-- the two readings of the density that goes with a0; never pooled -/
inductive Footing | canonical | alt

/-- dark-energy density, or the critical density today -/
def rhoF (C : Consts) : Footing → ℝ
  | .canonical => C.rL
  | .alt => C.rb + rhoQ C (1 + 4 * π * C.G * C.rn / C.mu ^ 2) + C.rL

/-- the law's scale -/
def a0 (C : Consts) (f : Footing) (κ : ℝ) : ℝ := κ * C.c * √(C.G * rhoF C f)

/-- F has divergence d at x -/
def HasDiv (F : Space → Space) (d : ℝ) (x : Space) : Prop :=
  ∃ F' : Space →L[ℝ] Space, HasFDerivAt F F' x ∧ LinearMap.trace ℝ Space (F' : Space →ₗ[ℝ] Space) = d

/-- the law, K W'(K|P|) along P, as a function of the extra pull q = K P (K = 4 pi G). For g = resp q this is |g|^2/(a0+|g|) = |g| - |q|. -/
def resp (a : ℝ) (q : Space) : Space := (1 - ‖q‖ / a)⁻¹ • q
/-- its size along a line -/
def respS (a s : ℝ) : ℝ := s / (1 - |s| / a)
/-- the law's energy, K W -/
def Wen (a s : ℝ) : ℝ := a ^ 2 * (-(s / a) - log (1 - s / a))

/-- QX17 (E2), weak field, with the stiffness: g is the pull (gradient of the potential, or the clock's acceleration), d = div q, e = grad S(d), S = Fs'. -/
structure LawStiff (C : Consts) (a : ℝ) (g q : Space → Space) (d : Space → ℝ) (e : Space → Space) : Prop where
  div : ∀ x, HasDiv q (d x) x
  gradS : ∀ x, HasGradientAt (fun y => deriv C.Fs (d y)) (e x) x
  sub : ∀ x, ‖q x‖ < a
  law : ∀ x, g x + C.L ^ 2 • e x = resp a (q x)

/-- mass density and pressure (over c^2) of the law and stiffness sector, QX17D (K5) and the space trace of its stress at zero clock acceleration -/
def rhoLaw (C : Consts) (a : ℝ) (q : Space) (d : ℝ) : ℝ := (Wen a ‖q‖ / C.c ^ 2 + d + C.L ^ 2 * C.Fs d / C.c ^ 2) / (4 * π * C.G)
def pLaw (C : Consts) (a : ℝ) (q : Space) (d : ℝ) : ℝ :=
  (-Wen a ‖q‖ + ‖q‖ * ‖resp a q‖ / 3 + C.L ^ 2 * (d * deriv C.Fs d - C.Fs d)) / (4 * π * C.G * C.c ^ 2)

/-- an expanding even space: size a, rate H, clock rate Q, ordinary matter rb, extra pull q with its d and e; t0 is today -/
structure Bg where
  t0 : ℝ
  (a H Q rb d : ℝ → ℝ)
  (q e : ℝ → Space)

def rhoTot (C : Consts) (al : ℝ) (B : Bg) (t : ℝ) : ℝ := B.rb t + rhoQ C (B.Q t) + C.rL + rhoLaw C al (B.q t) (B.d t)
def pTot (C : Consts) (al : ℝ) (B : Bg) (t : ℝ) : ℝ := pQ C (B.Q t) - C.rL + pLaw C al (B.q t) (B.d t)

/-- the expanding background -/
structure BgEqs (C : Consts) (al : ℝ) (B : Bg) : Prop where
  t0_pos : 0 < B.t0
  today_a : B.a B.t0 = 1
  today_b : B.rb B.t0 = C.rb
  today_n : charge C (B.Q B.t0) = C.rn
  a_pos : ∀ t, 0 < t → 0 < B.a t
  H_pos : ∀ t, 0 < t → 0 < B.H t
  Q_gt : ∀ t, 0 < t → 1 < B.Q t
  size : ∀ t, 0 < t → HasDerivAt B.a (B.a t * B.H t) t
  friedmann : ∀ t, 0 < t → 3 * B.H t ^ 2 = 8 * π * C.G * rhoTot C al B t
  accel : ∀ t, 0 < t → HasDerivAt B.H (-(4 * π * C.G) * (rhoTot C al B t + pTot C al B t)) t
  matter : ∀ t, 0 < t → HasDerivAt B.rb (-3 * B.H t * B.rb t) t
  clock : ∀ t, 0 < t → HasDerivAt (fun s => charge C (B.Q s)) (-3 * B.H t * charge C (B.Q t)) t
  energy : ∀ t, 0 < t → HasDerivAt (rhoTot C al B) (-3 * B.H t * (rhoTot C al B t + pTot C al B t)) t
  /-- the clock's acceleration is the gradient of -c^2 ln Q, and Q is the same everywhere -/
  extra : ∀ t, 0 < t → ∃ g : Space → Space, (∀ x, HasGradientAt (fun _ : Space => -C.c ^ 2 * log (B.Q t)) (g x) x) ∧
    LawStiff C al g (fun _ => B.q t) (fun _ => B.d t) (fun _ => B.e t)

/-- one ripple of wave number k: contrast and its rate for ordinary matter (db, ub) and for the clock's charge (dn, un), change of ln Q (th), extra pull (p) -/
structure Gr where
  (db ub dn un th p : ℝ → ℝ)

/-- slow ripples inside the horizon. `deriv (respS al) 0` is the law's slope at zero pull: here a0 stands in the equation. -/
structure GrEqs (C : Consts) (al k : ℝ) (B : Bg) (R : Gr) : Prop where
  db : ∀ t, 0 < t → HasDerivAt R.db (R.ub t) t
  dn : ∀ t, 0 < t → HasDerivAt R.dn (R.un t) t
  ub : ∀ t, 0 < t → HasDerivAt R.ub (-2 * B.H t * R.ub t + 4 * π * C.G * (B.rb t * R.db t + charge C (B.Q t) * R.dn t)) t
  un : ∀ t, 0 < t → HasDerivAt R.un (-2 * B.H t * R.un t + 4 * π * C.G * (B.rb t * R.db t + charge C (B.Q t) * R.dn t)
        - C.c ^ 2 * k ^ 2 / B.a t ^ 2 * R.th t) t
  law : ∀ t, 0 < t → C.c ^ 2 * (k / B.a t) * R.th t = deriv (respS al) 0 * R.p t
  charge : ∀ t, 0 < t → 4 * π * C.G * (charge C (B.Q t) * R.dn t) = C.mu ^ 2 * B.Q t ^ 2 * R.th t + k / B.a t * R.p t

/-- a round body: potentials Phi and Psi, the pull g = grad Phi, gpsi = grad Psi, extra pull q; `bend b` is the bending of light that passes at distance b -/
structure Gal where
  (Phi Psi : Space → ℝ)
  (g gpsi q : Space → Space)
  bend : ℝ → ℝ

/-- the point at height b above the centre, a distance z along the line of sight -/
def ray (b z : ℝ) : Space := b • EuclideanSpace.single 0 1 + z • EuclideanSpace.single 1 1

/-- Poisson with the extra pull, the law outside the stiffness length, equal potentials, bending of light -/
structure GalEqs (C : Consts) (al : ℝ) (ρ : ℝ → ℝ) (Y : Gal) : Prop where
  grad : ∀ x, HasGradientAt Y.Phi (Y.g x) x
  gradpsi : ∀ x, HasGradientAt Y.Psi (Y.gpsi x) x
  sub : ∀ x, ‖Y.q x‖ < al
  law : ∀ x, Y.g x = resp al (Y.q x)
  poisson : ∀ x, HasDiv (fun y => Y.g y - Y.q y) (4 * π * C.G * ρ ‖x‖) x
  noslip : ∀ x, Y.Psi x = Y.Phi x
  light : ∀ b, 0 < b → Integrable (fun z => inner ℝ (Y.g (ray b z) + Y.gpsi (ray b z)) (EuclideanSpace.single 0 1 : Space)) ∧
    Y.bend b = (∫ z, inner ℝ (Y.g (ray b z) + Y.gpsi (ray b z)) (EuclideanSpace.single 0 1 : Space)) / C.c ^ 2

/-- a wide flat sheet of ordinary matter, density rs at height x 0, with the stiffness ON -/
structure Sheet where
  rs : ℝ → ℝ
  Phi : Space → ℝ
  (g q e : Space → Space)
  d : Space → ℝ

structure SheetEqs (C : Consts) (al : ℝ) (Z : Sheet) : Prop where
  nonneg : ∀ z, 0 ≤ Z.rs z
  some : 0 < Z.rs 0
  grad : ∀ x, HasGradientAt Z.Phi (Z.g x) x
  law : LawStiff C al Z.g Z.q Z.d Z.e
  poisson : ∀ x, HasDiv (fun y => Z.g y - Z.q y) (4 * π * C.G * Z.rs (x 0)) x
  on : ∃ x, 0 < deriv C.Fs (Z.d x) ∧ Z.e x ≠ 0

/-- the extra pull that belongs to a total pull g -/
def pull (al g : ℝ) : ℝ := al * g / (al + g)
/-- SHO18's angle formula: C2 = cos^2 of the angle between wave and pull; the clock's waves are bounded where it lies between 0 and 2 -/
def Aang (al g C2 : ℝ) : ℝ := 2 * (pull al g / g * (1 - C2) + deriv (pull al) g * C2)
/-- square of the speed of the cold part's pressure waves -/
def cs2 (C : Consts) (al k : ℝ) (B : Bg) (t : ℝ) : ℝ :=
  C.c ^ 2 * (4 * π * C.G * charge C (B.Q t)) / (C.mu ^ 2 * B.Q t ^ 2 + C.c ^ 2 * (k / B.a t) ^ 2 / deriv (respS al) 0)

structure Health (C : Consts) (al k : ℝ) (B : Bg) : Prop where
  slope : ∀ s, 0 ≤ s → s < al → 1 ≤ deriv (respS al) s
  energy_law : ∀ s, 0 ≤ s → s < al → 0 ≤ Wen al s
  convex_law : ConvexOn ℝ (Ico 0 al) (Wen al)
  convex_stiff : ConvexOn ℝ univ C.Fs
  angle : ∀ g C2, 0 < g → 0 ≤ C2 → C2 ≤ 1 → 0 < Aang al g C2 ∧ Aang al g C2 < 2
  sound : ∀ t, 0 < t → 0 < cs2 C al k B t ∧ cs2 C al k B t < C.c ^ 2

structure World where
  B : Bg
  R : Gr
  Y : Gal
  Z : Sheet

/-- **The theory**, for constants C, footing f, kappa, one wave number k, given round ordinary matter ρ. -/
structure Theory (C : Consts) (f : Footing) (κ k : ℝ) (ρ : ℝ → ℝ) (W : World) : Prop where
  bg : BgEqs C (a0 C f κ) W.B
  growth : GrEqs C (a0 C f κ) k W.B W.R
  body : GalEqs C (a0 C f κ) ρ W.Y
  sheet : SheetEqs C (a0 C f κ) W.Z
  health : Health C (a0 C f κ) k W.B

/-! ## A tool -/

section tool
open intervalIntegral


/-! ### A linear equation y' = A(t) y has a solution for all times (Mathlib has it only for short times) -/
section ode
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] [CompleteSpace F]

def it (A : ℝ → F →L[ℝ] F) (x0 : F) : ℕ → ℝ → F
  | 0 => fun _ => x0
  | n + 1 => fun t => ∫ s in (0:ℝ)..t, A s (it A x0 n s)

omit [CompleteSpace F] in
lemma it_cont {A : ℝ → F →L[ℝ] F} (hA : Continuous A) (x0 : F) : ∀ n, Continuous (it A x0 n)
  | 0 => continuous_const
  | n + 1 => intervalIntegral.continuous_primitive
      (fun a b => (hA.clm_apply (it_cont hA x0 n)).intervalIntegrable a b) 0

lemma it_deriv {A : ℝ → F →L[ℝ] F} (hA : Continuous A) (x0 : F) (n : ℕ) (t : ℝ) :
    HasDerivAt (it A x0 (n + 1)) (A t (it A x0 n t)) t := by
  have h := hA.clm_apply (it_cont hA x0 n)
  exact intervalIntegral.integral_hasDerivAt_right (h.intervalIntegrable _ _)
    (h.stronglyMeasurableAtFilter _ _) h.continuousAt

omit [CompleteSpace F] in
lemma it_bound {A : ℝ → F →L[ℝ] F} (hA : Continuous A) (x0 : F) {M T : ℝ} (hM : 0 ≤ M)
    (hb : ∀ s, |s| ≤ T → ‖A s‖ ≤ M) : ∀ n t, |t| ≤ T → ‖it A x0 n t‖ ≤ ‖x0‖ * ((M * |t|) ^ n / n.factorial)
  | 0, t, _ => by simp [it]
  | n + 1, t, ht => by
      have ih := it_bound hA x0 hM hb n
      have hc := hA.clm_apply (it_cont hA x0 n)
      have hs : ∀ s ∈ uIoc 0 t, |s| ≤ T := fun s hs => by
        rcases le_total 0 t with h | h
        · rw [uIoc_of_le h] at hs; rw [abs_of_pos hs.1]; rw [abs_of_nonneg h] at ht; exact hs.2.trans ht
        · rw [uIoc_of_ge h] at hs; rw [abs_of_nonpos hs.2]; rw [abs_of_nonpos h] at ht; linarith [hs.1]
      have e1 : ∀ s ∈ uIoc 0 t, ‖A s (it A x0 n s)‖ ≤ (M * (‖x0‖ * M ^ n / n.factorial)) * |s - 0| ^ n := by
        intro s h
        calc ‖A s (it A x0 n s)‖ ≤ ‖A s‖ * ‖it A x0 n s‖ := (A s).le_opNorm _
          _ ≤ M * (‖x0‖ * ((M * |s|) ^ n / n.factorial)) :=
              mul_le_mul (hb s (hs s h)) (ih s (hs s h)) (norm_nonneg _) hM
          _ = _ := by rw [sub_zero, mul_pow]; ring
      have m := measurableSet_uIoc (a := (0:ℝ)) (b := t)
      have e2 : ‖it A x0 (n + 1) t‖ ≤ ∫ s in uIoc 0 t, (M * (‖x0‖ * M ^ n / n.factorial)) * |s - 0| ^ n := by
        refine (norm_integral_le_integral_norm_uIoc).trans (setIntegral_mono_on ?_ ?_ m e1)
        · exact (intervalIntegrable_iff.1 (hc.intervalIntegrable 0 t)).norm
        · exact intervalIntegrable_iff.1 ((by fun_prop : Continuous fun s : ℝ => (M * (‖x0‖ * M ^ n / n.factorial)) * |s - 0| ^ n).intervalIntegrable 0 t)
      rw [MeasureTheory.integral_const_mul, integral_pow_abs_sub_uIoc, sub_zero] at e2
      refine e2.trans (le_of_eq ?_)
      rw [Nat.factorial_succ]; push_cast
      have : ((n:ℝ) + 1) ≠ 0 := by positivity
      have h2 : (n.factorial : ℝ) ≠ 0 := by positivity
      field_simp
      try ring

theorem linear_global {A : ℝ → F →L[ℝ] F} (hA : Continuous A) (x0 : F) :
    ∃ y : ℝ → F, y 0 = x0 ∧ ∀ t, HasDerivAt y (A t (y t)) t := by
  have key : ∀ T : ℝ, 0 < T → ∃ M, 0 ≤ M ∧ ∀ s, |s| ≤ T → ‖A s‖ ≤ M := fun T hT => by
    obtain ⟨M, hM⟩ := (isCompact_Icc (a := -T) (b := T)).exists_bound_of_continuousOn hA.continuousOn
    exact ⟨M, (norm_nonneg _).trans (hM 0 ⟨by linarith, hT.le⟩), fun s hs => hM s (abs_le.1 hs)⟩
  have summ : ∀ (M T : ℝ), Summable fun n : ℕ => ‖x0‖ * ((M * T) ^ n / n.factorial) := fun M T =>
    (Real.summable_pow_div_factorial _).mul_left _
  have hsum : ∀ t, Summable fun n => it A x0 n t := fun t => by
    obtain ⟨M, hM, hb⟩ := key (|t| + 1) (by positivity)
    exact Summable.of_norm_bounded (summ M |t|) fun n => it_bound hA x0 hM hb n t (by linarith)
  refine ⟨fun t => ∑' n, it A x0 n t, ?_, fun t => ?_⟩
  · dsimp only
    rw [tsum_eq_single 0]
    · rfl
    · intro n hn; obtain ⟨m, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hn; simp [it]
  · obtain ⟨M, hM, hb⟩ := key (|t| + 1) (by positivity)
    have hd := hasDerivAt_tsum_of_isPreconnected
      (g := fun n => it A x0 (n + 1)) (g' := fun n s => A s (it A x0 n s))
      (t := Ioo (-(|t| + 1)) (|t| + 1)) (y₀ := t) (y := t) ((summ M (|t| + 1)).mul_left M) isOpen_Ioo isPreconnected_Ioo
      (fun n s _ => it_deriv hA x0 n s)
      (fun n s hs => by
        have hs' : |s| ≤ |t| + 1 := (abs_lt.2 hs).le
        calc ‖A s (it A x0 n s)‖ ≤ ‖A s‖ * ‖it A x0 n s‖ := (A s).le_opNorm _
          _ ≤ M * (‖x0‖ * ((M * |s|) ^ n / n.factorial)) := mul_le_mul (hb s hs') (it_bound hA x0 hM hb n s hs') (norm_nonneg _) hM
          _ ≤ _ := by gcongr)
      (abs_lt.1 (by linarith)) ((summable_nat_add_iff 1).2 (hsum t)) (abs_lt.1 (by linarith))
    have e : (fun s => ∑' n, it A x0 n s) = fun s => x0 + ∑' n, it A x0 (n + 1) s := by
      funext s; rw [(hsum s).tsum_eq_zero_add]; rfl
    have e2 : A t (∑' n, it A x0 n t) = ∑' n, A t (it A x0 n t) := (A t).map_tsum (hsum t)
    rw [e2, e]
    exact hd.const_add x0

/-- the same on (0, infinity), with the value given at any time t0 > 0 -/
theorem linear_halfline {A : ℝ → F →L[ℝ] F} (hA : ContinuousOn A (Ioi 0)) {t0 : ℝ} (h0 : 0 < t0) (x0 : F) :
    ∃ y : ℝ → F, y t0 = x0 ∧ ∀ t, 0 < t → HasDerivAt y (A t (y t)) t := by
  have hB : Continuous fun s : ℝ => (t0 * exp s) • A (t0 * exp s) := by
    refine (show Continuous fun s : ℝ => t0 * exp s by fun_prop).smul ?_
    exact hA.comp_continuous (f := fun s : ℝ => t0 * exp s) (by fun_prop) fun s => by simp only [mem_Ioi]; positivity
  obtain ⟨z, z0, hz⟩ := linear_global hB x0
  refine ⟨fun t => z (log (t / t0)), by simp [h0.ne', z0], fun t ht => ?_⟩
  have hl : HasDerivAt (fun t : ℝ => log (t / t0)) (1 / t) t := by
    refine (((hasDerivAt_id t).div_const t0).log (by simp only [id]; positivity)).congr_deriv ?_
    simp only [id]; field_simp
  have h := (hz (log (t / t0))).scomp t hl
  refine h.congr_deriv ?_
  rw [exp_log (by positivity), mul_div_cancel₀ _ h0.ne']
  simp only [_root_.smul_apply, smul_smul]
  rw [one_div, inv_mul_cancel₀ ht.ne', one_smul]
end ode
end tool


/-! ## 2. The expanding background, the same for every kappa -/

lemma charge_pos_iff (C : Consts) (Q : ℝ) : 0 < charge C Q ↔ 1 < Q := by
  have := C.G_pos; have := C.mu_pos; have := pi_pos
  unfold charge
  constructor
  · intro h; by_contra h'; push Not at h'
    have : C.mu ^ 2 * (Q - 1) / (4 * π * C.G) ≤ 0 := div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos (by positivity) (by linarith)) (by positivity)
    linarith
  · intro h; have : 0 < Q - 1 := by linarith
    positivity

lemma today_Q {C : Consts} {Q : ℝ} (h : charge C Q = C.rn) : Q = 1 + 4 * π * C.G * C.rn / C.mu ^ 2 := by
  have := C.G_pos; have := C.mu_pos; have := pi_pos
  rw [← h]; unfold charge; field_simp; ring

lemma rhoF_pos (C : Consts) (f : Footing) : 0 < rhoF C f := by
  have := C.G_pos; have := C.mu_pos; have := pi_pos; have h1 := C.rL_pos; have h2 := C.rb_pos; have h3 := C.rn_pos
  cases f
  · exact h1
  · have : 0 < rhoQ C (1 + 4 * π * C.G * C.rn / C.mu ^ 2) := by
      unfold rhoQ
      have h : 0 < 4 * π * C.G * C.rn / C.mu ^ 2 := by positivity
      have : 0 < (1 + 4 * π * C.G * C.rn / C.mu ^ 2) ^ 2 - 1 := by nlinarith
      positivity
    unfold rhoF; positivity

lemma a0_pos (C : Consts) (f : Footing) {κ : ℝ} (hk : 0 < κ) : 0 < a0 C f κ := by
  have := C.c_pos; have := C.G_pos; have := rhoF_pos C f
  unfold a0; positivity

lemma Fs_zero (C : Consts) : C.Fs 0 = 0 := by rw [C.Fs_near 0 C.y1_pos.le]; simp

lemma law_off (C : Consts) (al : ℝ) : rhoLaw C al 0 0 = 0 ∧ pLaw C al 0 0 = 0 := by
  constructor <;> simp [rhoLaw, pLaw, Wen, Fs_zero, resp]

lemma hasDiv_unique {F : Space → Space} {d d' : ℝ} {x : Space} (h : HasDiv F d x) (h' : HasDiv F d' x) : d = d' := by
  obtain ⟨A, hA, rfl⟩ := h; obtain ⟨B, hB, rfl⟩ := h'; rw [hA.unique hB]

lemma hasDiv_const (v x : Space) : HasDiv (fun _ => v) 0 x := ⟨0, hasFDerivAt_const v x, by simp⟩

lemma hasGradientAt_unique {f : Space → ℝ} {g g' x : Space} (h : HasGradientAt f g x) (h' : HasGradientAt f g' x) : g = g' := h.unique h'

lemma hasGradientAt_zero (r : ℝ) (x : Space) : HasGradientAt (fun _ : Space => r) 0 x := hasGradientAt_const x r

lemma resp_eq_zero {al : ℝ} (ha : 0 < al) {q : Space} (hq : ‖q‖ < al) (h : resp al q = 0) : q = 0 := by
  have : 0 < 1 - ‖q‖ / al := by rw [sub_pos, div_lt_one ha]; exact hq
  rcases smul_eq_zero.1 h with h | h
  · exact absurd h (inv_ne_zero this.ne')
  · exact h

/-- even space: the extra pull vanishes. This is derived from the law's own equation, for every a0. -/
theorem even_space_no_pull {C : Consts} {al r : ℝ} (ha : 0 < al) {q e : Space} {d : ℝ}
    (h : ∃ g : Space → Space, (∀ x, HasGradientAt (fun _ : Space => r) (g x) x) ∧ LawStiff C al g (fun _ => q) (fun _ => d) (fun _ => e)) :
    q = 0 ∧ d = 0 ∧ e = 0 := by
  obtain ⟨g, hg, H⟩ := h
  have g0 : g 0 = 0 := hasGradientAt_unique (hg 0) (hasGradientAt_zero r 0)
  have e0 : e = 0 := hasGradientAt_unique (H.gradS 0) (hasGradientAt_zero _ 0)
  have d0 : d = 0 := hasDiv_unique (H.div 0) (hasDiv_const q 0)
  have := H.law 0
  rw [g0, e0, smul_zero, add_zero] at this
  exact ⟨resp_eq_zero ha (H.sub 0) this.symm, d0, e0⟩

lemma even_space_ok (C : Consts) {al : ℝ} (ha : 0 < al) (r : ℝ) :
    ∃ g : Space → Space, (∀ x, HasGradientAt (fun _ : Space => r) (g x) x) ∧ LawStiff C al g (fun _ => 0) (fun _ => 0) (fun _ => 0) :=
  ⟨fun _ => 0, fun x => hasGradientAt_zero r x, fun x => hasDiv_const 0 x, fun x => hasGradientAt_zero _ x, fun _ => by simpa using ha, fun _ => by simp [resp]⟩

/-- **The background equations are the same equations for every a0 > 0.** -/
theorem bg_blind {C : Consts} {al al' : ℝ} (ha : 0 < al) (ha' : 0 < al') {B : Bg} (h : BgEqs C al B) : BgEqs C al' B := by
  have z := fun t ht => even_space_no_pull ha (h.extra t ht)
  have r : ∀ t, 0 < t → rhoTot C al B t = rhoTot C al' B t := fun t ht => by
    obtain ⟨q, d, -⟩ := z t ht; simp only [rhoTot, q, d, law_off]
  have p : ∀ t, 0 < t → pTot C al B t = pTot C al' B t := fun t ht => by
    obtain ⟨q, d, -⟩ := z t ht; simp only [pTot, q, d, law_off]
  refine { h with friedmann := fun t ht => by rw [← r t ht]; exact h.friedmann t ht
                  accel := fun t ht => by rw [← r t ht, ← p t ht]; exact h.accel t ht
                  energy := fun t ht => ?_
                  extra := fun t ht => ?_ }
  · rw [← r t ht, ← p t ht]
    exact (h.energy t ht).congr_of_eventuallyEq (by filter_upwards [lt_mem_nhds ht] with s hs using (r s hs).symm)
  · obtain ⟨q, d, e⟩ := z t ht
    rw [q, d, e]; exact even_space_ok C ha' _

/-- a volume v(t) that obeys v'' = w^2 (v + b), v'^2 = w^2 (v^2 + 2 b v + D^2), in closed form -/
lemma volume_law (w b D : ℝ) (hw : 0 < w) (hb : 0 < b) (hD : 0 < D) :
    ∃ v v' : ℝ → ℝ, (∀ t, HasDerivAt v (v' t) t) ∧ (∀ t, HasDerivAt v' (w ^ 2 * (v t + b)) t) ∧
      (∀ t, v' t ^ 2 = w ^ 2 * (v t ^ 2 + 2 * b * v t + D ^ 2)) ∧ (∀ t, 0 < t → 0 < v t ∧ 0 < v' t) ∧ ∃ t0, 0 < t0 ∧ v t0 = 1 := by
  have hl : ∀ t, HasDerivAt (fun t : ℝ => w * t) w t := fun t => by simpa using (hasDerivAt_id t).const_mul w
  have hs : ∀ t, HasDerivAt (fun t => sinh (w * t)) (cosh (w * t) * w) t := fun t => (hl t).sinh
  have hc : ∀ t, HasDerivAt (fun t => cosh (w * t)) (sinh (w * t) * w) t := fun t => (hl t).cosh
  have hv : ∀ t, HasDerivAt (fun t => b * (cosh (w * t) - 1) + D * sinh (w * t)) (w * (b * sinh (w * t) + D * cosh (w * t))) t := fun t =>
    ((((hc t).sub_const 1).const_mul b).add ((hs t).const_mul D)).congr_deriv (by ring)
  have pos : ∀ t, 0 < t → 0 < b * (cosh (w * t) - 1) + D * sinh (w * t) := fun t ht => by
    have h1 := one_le_cosh (w * t); have h2 := sinh_pos_iff.2 (mul_pos hw ht)
    have : 0 ≤ b * (cosh (w * t) - 1) := mul_nonneg hb.le (by linarith)
    have := mul_pos hD h2; linarith
  refine ⟨_, _, hv, fun t => ((((hs t).const_mul b).add ((hc t).const_mul D)).const_mul w).congr_deriv (by ring), fun t => ?_, fun t ht => ⟨pos t ht, ?_⟩, ?_⟩
  · have := cosh_sq (w * t); linear_combination (w ^ 2 * D ^ 2 - w ^ 2 * b ^ 2) * this
  · have h2 := sinh_pos_iff.2 (mul_pos hw ht); have := cosh_pos (w * t); positivity
  · have hbig : 1 ≤ b * (cosh (w * (1 / (D * w))) - 1) + D * sinh (w * (1 / (D * w))) := by
      have e : w * (1 / (D * w)) = 1 / D := by field_simp
      rw [e]
      have h1 := one_le_cosh (1 / D); have h2 : 1 / D ≤ sinh (1 / D) := self_le_sinh_iff.2 (by positivity)
      have h3 : D * (1 / D) ≤ D * sinh (1 / D) := mul_le_mul_of_nonneg_left h2 hD.le
      rw [mul_one_div_cancel hD.ne'] at h3
      have : 0 ≤ b * (cosh (1 / D) - 1) := mul_nonneg hb.le (by linarith)
      linarith
    have hT : (0:ℝ) ≤ 1 / (D * w) := by positivity
    obtain ⟨t0, ht0, h1⟩ := intermediate_value_Icc hT (f := fun t => b * (cosh (w * t) - 1) + D * sinh (w * t)) (by fun_prop)
      (show (1:ℝ) ∈ Icc _ _ from ⟨by simp, hbig⟩)
    refine ⟨t0, lt_of_le_of_ne ht0.1 fun h => ?_, h1⟩
    rw [← h] at h1; simp at h1

/-- **An expanding universe with ordinary matter, the cold part and dark energy, in closed form; one and the same for every a0.** -/
theorem background (C : Consts) : ∃ B : Bg, ContinuousOn B.a (Ioi 0) ∧ ContinuousOn B.H (Ioi 0) ∧ ContinuousOn B.Q (Ioi 0) ∧ ContinuousOn B.rb (Ioi 0) ∧
    ∀ al, 0 < al → BgEqs C al B := by
  have hG := C.G_pos; have hm := C.mu_pos; have hp := pi_pos; have hL := C.rL_pos; have hb := C.rb_pos; have hn := C.rn_pos
  have hw2 : √(24 * π * C.G * C.rL) ^ 2 = 24 * π * C.G * C.rL := sq_sqrt (by positivity)
  have hD2 : √(2 * π * C.G * C.rn ^ 2 / (C.mu ^ 2 * C.rL)) ^ 2 = 2 * π * C.G * C.rn ^ 2 / (C.mu ^ 2 * C.rL) := sq_sqrt (by positivity)
  obtain ⟨v, v', hv, hv', hsq, hpos, t0, ht0, hv0⟩ := volume_law (√(24 * π * C.G * C.rL)) ((C.rb + C.rn) / (2 * C.rL)) (√(2 * π * C.G * C.rn ^ 2 / (C.mu ^ 2 * C.rL)))
    (by positivity) (by positivity) (by positivity)
  rw [hw2] at hv' hsq; rw [hD2] at hsq
  let B : Bg := ⟨t0, fun t => v t ^ (1 / 3 : ℝ), fun t => v' t / (3 * v t), fun t => 1 + 4 * π * C.G * C.rn / (C.mu ^ 2 * v t), fun t => C.rb / v t, fun _ => 0, fun _ => 0, fun _ => 0⟩
  have cv : Continuous v := continuous_iff_continuousAt.2 fun t => (hv t).continuousAt
  have cv' : Continuous v' := continuous_iff_continuousAt.2 fun t => (hv' t).continuousAt
  have ne : ∀ t ∈ Ioi (0:ℝ), v t ≠ 0 := fun t ht => (hpos t ht).1.ne'
  have hch : ∀ t, 0 < t → charge C (B.Q t) = C.rn / v t := fun t ht => by
    have := (hpos t ht).1; simp only [B, charge]; field_simp; ring
  have hrQ : ∀ t, 0 < t → rhoQ C (B.Q t) = C.rn / v t + 2 * π * C.G * C.rn ^ 2 / (C.mu ^ 2 * v t ^ 2) := fun t ht => by
    have := (hpos t ht).1; simp only [B, rhoQ]; field_simp; ring
  have hpQ : ∀ t, 0 < t → pQ C (B.Q t) = 2 * π * C.G * C.rn ^ 2 / (C.mu ^ 2 * v t ^ 2) := fun t ht => by
    have := (hpos t ht).1; simp only [B, pQ]; field_simp; ring
  have hinv : ∀ t, 0 < t → ∀ r : ℝ, HasDerivAt (fun s => r / v s) (-3 * B.H t * (r / v t)) t := fun t ht r => by
    have := (hpos t ht).1
    refine ((hasDerivAt_const t r).div (hv t) this.ne').congr_deriv ?_
    simp only [B]; field_simp; ring
  refine ⟨B, cv.continuousOn.rpow_const fun t ht => Or.inl (ne t ht), cv'.continuousOn.div (by fun_prop) fun t ht => by simpa using ne t ht,
    continuousOn_const.add (continuousOn_const.div (by fun_prop) fun t ht => mul_ne_zero (by positivity) (ne t ht)), continuousOn_const.div cv.continuousOn ne, fun al ha => ?_⟩
  have rT : ∀ t, 0 < t → rhoTot C al B t = C.rb / v t + (C.rn / v t + 2 * π * C.G * C.rn ^ 2 / (C.mu ^ 2 * v t ^ 2)) + C.rL := fun t ht => by
    rw [rhoTot, hrQ t ht]; simp only [B, law_off, add_zero]
  have pT : ∀ t, 0 < t → pTot C al B t = 2 * π * C.G * C.rn ^ 2 / (C.mu ^ 2 * v t ^ 2) - C.rL := fun t ht => by
    rw [pTot, hpQ t ht]; simp only [B, law_off, add_zero]
  refine ⟨ht0, by simp [B, hv0], by simp [B, hv0], by rw [hch t0 ht0, hv0, div_one], fun t ht => rpow_pos_of_pos (hpos t ht).1 _,
    fun t ht => by have := hpos t ht; have := this.1; have := (hpos t ht).2; simp only [B]; positivity,
    fun t ht => by have := (hpos t ht).1; simp only [B]; have : 0 < 4 * π * C.G * C.rn / (C.mu ^ 2 * v t) := by positivity
                   linarith, ?_, ?_, ?_, ?_, ?_, ?_, fun t _ => even_space_ok C ha _⟩
  · intro t ht
    have h := (hpos t ht).1
    refine ((hv t).rpow_const (p := (1 / 3 : ℝ)) (Or.inl h.ne')).congr_deriv ?_
    simp only [B]; rw [rpow_sub_one h.ne']; field_simp
  · intro t ht
    have h := (hpos t ht).1
    rw [rT t ht]; simp only [B]; rw [div_pow, hsq t]; field_simp; ring
  · intro t ht
    have h := (hpos t ht).1
    rw [rT t ht, pT t ht]
    refine ((hv' t).div ((hv t).const_mul 3) (by positivity)).congr_deriv ?_
    have e : ∀ x, x * (3 * v t) - v' t * (3 * v' t) = x * (3 * v t) - 3 * v' t ^ 2 := fun x => by ring
    rw [e, hsq t]; field_simp; ring
  · intro t ht; exact hinv t ht C.rb
  · intro t ht
    rw [hch t ht]
    exact (hinv t ht C.rn).congr_of_eventuallyEq (by filter_upwards [lt_mem_nhds ht] with s hs using hch s hs)
  · intro t ht
    have h := (hpos t ht).1
    rw [rT t ht, pT t ht]
    have h1 := hinv t ht C.rb; have h2 := hinv t ht C.rn; have h3 := hinv t ht 1
    have h4 := (h1.add (h2.add ((h3.pow 2).const_mul (2 * π * C.G * C.rn ^ 2 / C.mu ^ 2)))).add_const C.rL
    refine (h4.congr_of_eventuallyEq ?_).congr_deriv ?_
    · filter_upwards [lt_mem_nhds ht] with s hs
      have := (hpos s hs).1
      rw [rT s hs]; simp only [Pi.add_apply, Pi.pow_apply]; field_simp
    · simp only [show (2:ℕ) - 1 = 1 from rfl, pow_one]; push_cast; field_simp; ring

/-! ## 3. Growth, the same for every kappa -/

lemma respS_deriv {al s : ℝ} (ha : 0 < al) (h0 : 0 ≤ s) (h1 : s < al) : HasDerivAt (respS al) ((1 - s / al)⁻¹ ^ 2) s := by
  have hp : 0 < 1 - s / al := by rw [sub_pos, div_lt_one ha]; exact h1
  rcases h0.eq_or_lt with rfl | h
  · have hc : ContinuousAt (fun s : ℝ => (1 - |s| / al)⁻¹) 0 := by
      refine ContinuousAt.inv₀ (by fun_prop) (by simp)
    have := (hasDerivAt_iff_tendsto_slope.2 (by
      have h2 := hc.tendsto.mono_left (nhdsWithin_le_nhds (s := {(0:ℝ)}ᶜ))
      refine h2.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with s hs
      have : s ≠ 0 := hs
      simp only [slope, respS, vsub_eq_sub, sub_zero, smul_eq_mul, abs_zero, zero_div, div_one]
      field_simp) : HasDerivAt (respS al) ((1 - |(0:ℝ)| / al)⁻¹) 0)
    simpa using this
  · have e : respS al =ᶠ[𝓝 s] fun s => s / (1 - s / al) := by
      filter_upwards [lt_mem_nhds h] with u hu
      simp [respS, abs_of_pos hu]
    refine (((hasDerivAt_id s).div (((hasDerivAt_id s).div_const al).const_sub 1) hp.ne').congr_of_eventuallyEq e).congr_deriv ?_
    have := hp.ne'
    simp only [id]; field_simp; ring

/-- the law's slope at zero pull is 1, whatever a0 is -/
lemma slope_zero {al : ℝ} (ha : 0 < al) : deriv (respS al) 0 = 1 := by
  rw [(respS_deriv ha le_rfl ha).deriv]; simp

/-- **The growth equations are the same equations for every a0 > 0.** -/
theorem growth_blind {C : Consts} {al al' k : ℝ} (ha : 0 < al) (ha' : 0 < al') {B : Bg} {R : Gr} (h : GrEqs C al k B R) : GrEqs C al' k B R :=
  { h with law := fun t ht => by rw [slope_zero ha', ← slope_zero ha]; exact h.law t ht }

abbrev V4 := ℝ × ℝ × ℝ × ℝ

/-- the growth equations as one linear system for (db, ub, dn, un) -/
def growthOp (h b n s : ℝ) : V4 →L[ℝ] V4 :=
  let p1 := ContinuousLinearMap.fst ℝ ℝ (ℝ × ℝ × ℝ)
  let p2 := (ContinuousLinearMap.fst ℝ ℝ (ℝ × ℝ)).comp (ContinuousLinearMap.snd ℝ ℝ (ℝ × ℝ × ℝ))
  let p3 := (ContinuousLinearMap.fst ℝ ℝ ℝ).comp ((ContinuousLinearMap.snd ℝ ℝ (ℝ × ℝ)).comp (ContinuousLinearMap.snd ℝ ℝ (ℝ × ℝ × ℝ)))
  let p4 := (ContinuousLinearMap.snd ℝ ℝ ℝ).comp ((ContinuousLinearMap.snd ℝ ℝ (ℝ × ℝ)).comp (ContinuousLinearMap.snd ℝ ℝ (ℝ × ℝ × ℝ)))
  p2.prod ((h • p2 + b • p1 + n • p3).prod (p4.prod (h • p4 + b • p1 + (n - s) • p3)))

lemma growthOp_apply (h b n s : ℝ) (y : V4) :
    growthOp h b n s y = (y.2.1, h * y.2.1 + b * y.1 + n * y.2.2.1, y.2.2.2, h * y.2.2.2 + b * y.1 + (n - s) * y.2.2.1) := by
  simp [growthOp]

lemma growthOp_cont {h b n s : ℝ → ℝ} {S : Set ℝ} (h1 : ContinuousOn h S) (h2 : ContinuousOn b S) (h3 : ContinuousOn n S) (h4 : ContinuousOn s S) :
    ContinuousOn (fun t => growthOp (h t) (b t) (n t) (s t)) S := by
  have e : ∀ {f g : ℝ → V4 →L[ℝ] ℝ}, ContinuousOn f S → ContinuousOn g S → ContinuousOn (fun t => f t + g t) S := fun hf hg => hf.add hg
  have pr : ∀ {E1 E2 : Type} [NormedAddCommGroup E1] [NormedSpace ℝ E1] [NormedAddCommGroup E2] [NormedSpace ℝ E2] {f : ℝ → V4 →L[ℝ] E1} {g : ℝ → V4 →L[ℝ] E2},
      ContinuousOn f S → ContinuousOn g S → ContinuousOn (fun t => (f t).prod (g t)) S := by
    intro E1 E2 _ _ _ _ f g hf hg
    exact (ContinuousLinearMap.prodₗᵢ ℝ : (V4 →L[ℝ] E1) × (V4 →L[ℝ] E2) ≃ₗᵢ[ℝ] (V4 →L[ℝ] E1 × E2)).continuous.comp_continuousOn (hf.prodMk hg)
  unfold growthOp
  exact pr continuousOn_const (pr (e (e (h1.smul continuousOn_const) (h2.smul continuousOn_const)) (h3.smul continuousOn_const))
    (pr continuousOn_const (e (e (h1.smul continuousOn_const) (h2.smul continuousOn_const)) ((h3.sub h4).smul continuousOn_const))))

/-- **Growth of ordinary matter and cold part for all times, from any starting values, for any wave number; one and the same for every a0.** -/
theorem growth (C : Consts) (B : Bg) (ca : ContinuousOn B.a (Ioi 0)) (cH : ContinuousOn B.H (Ioi 0)) (cQ : ContinuousOn B.Q (Ioi 0)) (cb : ContinuousOn B.rb (Ioi 0))
    (ht0 : 0 < B.t0) (hap : ∀ t, 0 < t → 0 < B.a t) (hQp : ∀ t, 0 < t → 1 < B.Q t) (k : ℝ) (x : V4) :
    ∃ R : Gr, (R.db B.t0, R.ub B.t0, R.dn B.t0, R.un B.t0) = x ∧ ∀ al, 0 < al → GrEqs C al k B R := by
  have hG := C.G_pos; have hm := C.mu_pos; have hc := C.c_pos; have hp := pi_pos
  let n : ℝ → ℝ := fun t => 4 * π * C.G * charge C (B.Q t)
  let D : ℝ → ℝ := fun t => C.mu ^ 2 * B.Q t ^ 2 + C.c ^ 2 * (k / B.a t) ^ 2
  have hD : ∀ t, 0 < t → 0 < D t := fun t ht => by
    have : 0 < B.Q t := by linarith [hQp t ht]
    simp only [D]; positivity
  have cn : ContinuousOn n (Ioi 0) := by simp only [n, charge]; fun_prop
  have cka : ContinuousOn (fun t => k / B.a t) (Ioi 0) := continuousOn_const.div ca fun t ht => (hap t ht).ne'
  have cD : ContinuousOn D (Ioi 0) := by simp only [D]; fun_prop
  have cs : ContinuousOn (fun t => C.c ^ 2 * (k / B.a t) ^ 2 * (n t / D t)) (Ioi 0) :=
    (by fun_prop : ContinuousOn (fun t => C.c ^ 2 * (k / B.a t) ^ 2) (Ioi 0)).mul (cn.div cD fun t ht => (hD t ht).ne')
  obtain ⟨y, y0, hy⟩ := linear_halfline (growthOp_cont (h := fun t => -2 * B.H t) (b := fun t => 4 * π * C.G * B.rb t) (n := n)
    (s := fun t => C.c ^ 2 * (k / B.a t) ^ 2 * (n t / D t)) (by fun_prop) (by fun_prop) cn cs) ht0 x
  refine ⟨⟨fun t => (y t).1, fun t => (y t).2.1, fun t => (y t).2.2.1, fun t => (y t).2.2.2, fun t => n t / D t * (y t).2.2.1,
    fun t => C.c ^ 2 * (k / B.a t) * (n t / D t * (y t).2.2.1)⟩, by dsimp only; rw [y0], fun al ha => ?_⟩
  have c1 : ∀ t, 0 < t → HasDerivAt (fun t => (y t).1) _ t := fun t ht => (ContinuousLinearMap.fst ℝ ℝ (ℝ × ℝ × ℝ)).hasFDerivAt.comp_hasDerivAt t (hy t ht)
  have c0 : ∀ t, 0 < t → HasDerivAt (fun t => (y t).2) _ t := fun t ht => (ContinuousLinearMap.snd ℝ ℝ (ℝ × ℝ × ℝ)).hasFDerivAt.comp_hasDerivAt t (hy t ht)
  have c2 : ∀ t, 0 < t → HasDerivAt (fun t => (y t).2.1) _ t := fun t ht => (ContinuousLinearMap.fst ℝ ℝ (ℝ × ℝ)).hasFDerivAt.comp_hasDerivAt t (c0 t ht)
  have c0' : ∀ t, 0 < t → HasDerivAt (fun t => (y t).2.2) _ t := fun t ht => (ContinuousLinearMap.snd ℝ ℝ (ℝ × ℝ)).hasFDerivAt.comp_hasDerivAt t (c0 t ht)
  have c3 : ∀ t, 0 < t → HasDerivAt (fun t => (y t).2.2.1) _ t := fun t ht => (ContinuousLinearMap.fst ℝ ℝ ℝ).hasFDerivAt.comp_hasDerivAt t (c0' t ht)
  have c4 : ∀ t, 0 < t → HasDerivAt (fun t => (y t).2.2.2) _ t := fun t ht => (ContinuousLinearMap.snd ℝ ℝ ℝ).hasFDerivAt.comp_hasDerivAt t (c0' t ht)
  refine ⟨fun t ht => (c1 t ht).congr_deriv (by rw [growthOp_apply]; rfl), fun t ht => (c3 t ht).congr_deriv (by rw [growthOp_apply]; rfl),
    fun t ht => (c2 t ht).congr_deriv (by rw [growthOp_apply]; simp only [n, ContinuousLinearMap.coe_fst', ContinuousLinearMap.coe_snd']; ring),
    fun t ht => (c4 t ht).congr_deriv (by rw [growthOp_apply]; simp only [n, ContinuousLinearMap.coe_fst', ContinuousLinearMap.coe_snd']; ring),
    fun t _ => by rw [slope_zero ha, one_mul], fun t ht => ?_⟩
  have := hD t ht
  have e : 4 * π * C.G * (charge C (B.Q t) * (y t).2.2.1) = D t * (n t / D t * (y t).2.2.1) := by
    simp only [n]; field_simp
  dsimp only
  rw [e]; simp only [D]; ring


/-! ## 4. The field of a round body of any given matter, and light -/

/-- given ordinary matter: density as a function of the radius, continuous, not negative, not zero everywhere, finite mass -/
structure RoundMatter (ρ : ℝ → ℝ) : Prop where
  cont : Continuous ρ
  nonneg : ∀ r, 0 ≤ ρ r
  some : ∃ r, 0 ≤ r ∧ 0 < ρ r
  finite : ∃ M, ∀ r, 0 ≤ r → ∫ s in (0:ℝ)..r, ρ s * s ^ 2 ≤ M

/-- G times the mass inside r -/
def gm (C : Consts) (ρ : ℝ → ℝ) (r : ℝ) : ℝ := 4 * π * C.G * ∫ s in (0:ℝ)..r, ρ s * s ^ 2

/-- the total pull that belongs to Newton's pull y: the solution of g^2 = y (g + a0) -/
def tot (al y : ℝ) : ℝ := (y + √(y ^ 2 + 4 * al * y)) / 2

lemma tot_nonneg {al y : ℝ} (hy : 0 ≤ y) : 0 ≤ tot al y := by unfold tot; positivity

lemma tot_law {al y : ℝ} (ha : 0 < al) (hy : 0 ≤ y) : tot al y ^ 2 = y * (tot al y + al) := by
  have := sq_sqrt (show 0 ≤ y ^ 2 + 4 * al * y by positivity)
  unfold tot; linear_combination this / 4

lemma tot_ge {al y : ℝ} (ha : 0 < al) (hy : 0 ≤ y) : y ≤ tot al y := by
  have : y ≤ √(y ^ 2 + 4 * al * y) := le_sqrt_of_sq_le (by nlinarith [mul_nonneg ha.le hy])
  unfold tot; linarith

lemma tot_extra {al y : ℝ} (ha : 0 < al) (hy : 0 ≤ y) : tot al y - y = al * tot al y / (al + tot al y) := by
  have h := tot_law ha hy; have := tot_nonneg (al := al) hy
  rw [eq_div_iff (by positivity)]; linear_combination h

lemma tot_le {al y : ℝ} (ha : 0 < al) (hy : 0 ≤ y) : tot al y ≤ y + √(al * y) := by
  have h1 : √(y ^ 2 + 4 * al * y) ≤ y + 2 * √(al * y) := by
    rw [sqrt_le_left (by positivity)]
    have := sq_sqrt (show 0 ≤ al * y by positivity)
    nlinarith [mul_nonneg hy (sqrt_nonneg (al * y))]
  unfold tot; linarith

section round
variable (C : Consts) {ρ : ℝ → ℝ}

lemma gm_deriv (h : Continuous ρ) (r : ℝ) : HasDerivAt (gm C ρ) (4 * π * C.G * (ρ r * r ^ 2)) r := by
  have hc : Continuous fun s => ρ s * s ^ 2 := by fun_prop
  exact (intervalIntegral.integral_hasDerivAt_right (hc.intervalIntegrable _ _) (hc.stronglyMeasurableAtFilter _ _) hc.continuousAt).const_mul _

lemma gm_nonneg (h : ∀ r, 0 ≤ ρ r) {r : ℝ} (hr : 0 ≤ r) : 0 ≤ gm C ρ r := by
  have := C.G_pos; have := pi_pos
  exact mul_nonneg (by positivity) (intervalIntegral.integral_nonneg hr fun s _ => mul_nonneg (h s) (sq_nonneg s))

/-- near the centre the mass grows like the density there times the volume -/
lemma gm_centre (h : Continuous ρ) : Tendsto (fun r => gm C ρ r / r ^ 3) (𝓝[>] 0) (𝓝 (4 * π * C.G * ρ 0 / 3)) := by
  have hc : Continuous fun s => ρ s * s ^ 2 := by fun_prop
  have hp : 0 < 4 * π * C.G := by have := C.G_pos; have := pi_pos; positivity
  rw [Metric.tendsto_nhdsWithin_nhds]
  intro ε hε
  obtain ⟨δ, hδ, hd⟩ := Metric.continuous_iff.1 h 0 (ε / (2 * (4 * π * C.G))) (by positivity)
  refine ⟨δ, hδ, fun {r} hr hr' => ?_⟩
  have hr : (0:ℝ) < r := hr
  rw [Real.dist_eq, sub_zero, abs_of_pos hr] at hr'
  have e1 : ∫ s in (0:ℝ)..r, (ρ s - ρ 0) * s ^ 2 = (∫ s in (0:ℝ)..r, ρ s * s ^ 2) - ρ 0 * (r ^ 3 / 3) := by
    have : (fun s => (ρ s - ρ 0) * s ^ 2) = fun s => ρ s * s ^ 2 - ρ 0 * s ^ 2 := by funext s; ring
    rw [this, intervalIntegral.integral_sub (hc.intervalIntegrable _ _) ((by fun_prop : Continuous fun s : ℝ => ρ 0 * s ^ 2).intervalIntegrable _ _),
      intervalIntegral.integral_const_mul, integral_pow]
    norm_num
  have e2 : ‖∫ s in (0:ℝ)..r, (ρ s - ρ 0) * s ^ 2‖ ≤ (ε / (2 * (4 * π * C.G)) * r ^ 2) * |r - 0| := by
    refine intervalIntegral.norm_integral_le_of_norm_le_const fun s hs => ?_
    rw [uIoc_of_le hr.le] at hs
    have h1 := (hd s (by rw [Real.dist_eq, sub_zero, abs_of_pos hs.1]; linarith [hs.2])).le
    rw [Real.dist_eq] at h1
    rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (sq_nonneg s)]
    have : s ^ 2 ≤ r ^ 2 := pow_le_pow_left₀ hs.1.le hs.2 2
    gcongr
  rw [e1, sub_zero, abs_of_pos hr, Real.norm_eq_abs] at e2
  have e3 : gm C ρ r / r ^ 3 - 4 * π * C.G * ρ 0 / 3 = 4 * π * C.G / r ^ 3 * ((∫ s in (0:ℝ)..r, ρ s * s ^ 2) - ρ 0 * (r ^ 3 / 3)) := by
    unfold gm; field_simp
  rw [Real.dist_eq, e3, abs_mul, abs_of_pos (by positivity)]
  calc _ ≤ 4 * π * C.G / r ^ 3 * (ε / (2 * (4 * π * C.G)) * r ^ 2 * r) := by gcongr
    _ = ε / 2 := by have := C.G_pos.ne'; have := pi_pos.ne'; field_simp
    _ < ε := by linarith

lemma trace_id_smul (r : ℝ) : LinearMap.trace ℝ Space ((r • ContinuousLinearMap.id ℝ Space : Space →L[ℝ] Space) : Space →ₗ[ℝ] Space) = 3 * r := by
  have e : ((r • ContinuousLinearMap.id ℝ Space : Space →L[ℝ] Space) : Space →ₗ[ℝ] Space) = r • LinearMap.id := by ext; simp
  rw [e, map_smul, LinearMap.trace_id]; simp; ring

lemma trace_rank_one (l : Space →L[ℝ] ℝ) (v : Space) : LinearMap.trace ℝ Space ((l.smulRight v : Space →L[ℝ] Space) : Space →ₗ[ℝ] Space) = l v := by
  have e : ((l.smulRight v : Space →L[ℝ] Space) : Space →ₗ[ℝ] Space) = (l : Space →ₗ[ℝ] ℝ).smulRight v := by ext; simp
  rw [e]; exact LinearMap.trace_smulRight _ _

/-- divergence of a radial field -/
lemma div_radial {h : ℝ → ℝ} {h' : ℝ} {x : Space} (hh : HasDerivAt h h' (‖x‖ ^ 2)) :
    HasDiv (fun y => h (‖y‖ ^ 2) • y) (3 * h (‖x‖ ^ 2) + 2 * h' * ‖x‖ ^ 2) x := by
  have h1 := (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have h2 := (hh.comp_hasFDerivAt x h1).smul (hasFDerivAt_id x)
  refine ⟨_, h2, ?_⟩
  rw [ContinuousLinearMap.toLinearMap_add, map_add]
  simp only [Function.comp, id]
  rw [trace_id_smul, trace_rank_one]
  simp [real_inner_self_eq_norm_sq]; ring

/-- divergence at the centre -/
lemma div_centre {h : Space → ℝ} {h0 : ℝ} (hh : Tendsto h (𝓝[≠] 0) (𝓝 h0)) : HasDiv (fun y => h y • y) (3 * h0) 0 := by
  refine ⟨h0 • ContinuousLinearMap.id ℝ Space, ?_, trace_id_smul h0⟩
  rw [hasFDerivAt_iff_isLittleO_nhds_zero, Asymptotics.isLittleO_iff]
  intro c hc
  have := (Metric.tendsto_nhdsWithin_nhds.1 hh) c hc
  obtain ⟨δ, hδ, hd⟩ := this
  filter_upwards [Metric.ball_mem_nhds (0:Space) hδ] with y hy
  rcases eq_or_ne y 0 with rfl | hn
  · simp
  · have h1 := (hd hn hy).le
    rw [Real.dist_eq] at h1
    simp only [zero_add, smul_zero, sub_zero, ContinuousLinearMap.coe_smul', ContinuousLinearMap.coe_id', Pi.smul_apply, id]
    rw [← sub_smul, norm_smul, Real.norm_eq_abs]
    gcongr

/-- Newton's field of the given matter obeys Poisson's equation at every point, the centre included -/
lemma newton_div (h : Continuous ρ) (x : Space) : HasDiv (fun y : Space => (gm C ρ ‖y‖ / ‖y‖ ^ 3) • y) (4 * π * C.G * ρ ‖x‖) x := by
  rcases eq_or_ne x 0 with rfl | hx
  · have h1 : Tendsto (fun y : Space => gm C ρ ‖y‖ / ‖y‖ ^ 3) (𝓝[≠] 0) (𝓝 (4 * π * C.G * ρ 0 / 3)) :=
      (gm_centre C h).comp tendsto_norm_nhdsNE_zero
    have := div_centre h1
    rw [norm_zero]
    convert this using 1; ring
  · have hr : 0 < ‖x‖ := norm_pos_iff.2 hx
    have hs : HasDerivAt (fun u : ℝ => √u) (1 / (2 * ‖x‖)) (‖x‖ ^ 2) := by
      have := hasDerivAt_sqrt (x := ‖x‖ ^ 2) (by positivity)
      rwa [sqrt_sq hr.le] at this
    have hg : HasDerivAt (fun u : ℝ => gm C ρ √u) (4 * π * C.G * (ρ ‖x‖ * ‖x‖ ^ 2) * (1 / (2 * ‖x‖))) (‖x‖ ^ 2) := by
      have := gm_deriv C h (√(‖x‖ ^ 2))
      have h2 := this.comp (‖x‖ ^ 2) hs
      rwa [sqrt_sq hr.le] at h2
    have hq := hg.div (hs.pow 3) (pow_ne_zero 3 (by rw [sqrt_sq hr.le]; exact hr.ne') : (√(‖x‖ ^ 2)) ^ 3 ≠ 0)
    have := div_radial (x := x) hq
    have e : (fun y : Space => ((fun u : ℝ => gm C ρ √u) / (fun u : ℝ => √u) ^ 3) (‖y‖ ^ 2) • y) = fun y : Space => (gm C ρ ‖y‖ / ‖y‖ ^ 3) • y := by
      funext y; simp [sqrt_sq (norm_nonneg y)]
    rw [e] at this
    convert this using 1
    simp only [Pi.div_apply, Pi.pow_apply, sqrt_sq hr.le]
    field_simp; ring

/-- size of the total pull at distance r -/
def size (al : ℝ) (ρ : ℝ → ℝ) (r : ℝ) : ℝ := tot al (gm C ρ |r| / |r| ^ 2)

lemma newton_cont (h : Continuous ρ) : Continuous fun r : ℝ => gm C ρ |r| / |r| ^ 2 := by
  have hg : Continuous (gm C ρ) := continuous_iff_continuousAt.2 fun r => (gm_deriv C h r).continuousAt
  rw [continuous_iff_continuousAt]
  intro r
  rcases eq_or_ne r 0 with rfl | hr
  · have h1 : Tendsto (fun r : ℝ => |r| * (gm C ρ |r| / |r| ^ 3)) (𝓝[≠] 0) (𝓝 (0 * (4 * π * C.G * ρ 0 / 3))) := by
      refine Tendsto.mul ?_ ((gm_centre C h).comp ?_)
      · exact (continuous_abs.tendsto' 0 0 abs_zero).mono_left nhdsWithin_le_nhds
      · exact tendsto_norm_nhdsNE_zero (E := ℝ)
    rw [zero_mul] at h1
    rw [continuousAt_iff_punctured_nhds]
    simp only [abs_zero]
    rw [show gm C ρ 0 / 0 ^ 2 = 0 by simp]
    refine h1.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have : |s| ≠ 0 := abs_ne_zero.2 hs
    field_simp
  · exact (hg.comp continuous_abs).continuousAt.div (by fun_prop) (by simpa using hr)

lemma tot_cont (al : ℝ) : Continuous (tot al) := by unfold tot; fun_prop

lemma size_cont (al : ℝ) (h : Continuous ρ) : Continuous (size C al ρ) := (tot_cont al).comp (newton_cont C h)

lemma norm_deriv {x : Space} (hx : x ≠ 0) : HasFDerivAt (fun y : Space => ‖y‖) (‖x‖⁻¹ • innerSL ℝ x) x := by
  have hr : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h1 := (hasStrictFDerivAt_norm_sq x).hasFDerivAt.sqrt (by positivity)
  have e : (fun y : Space => √(‖y‖ ^ 2)) = fun y => ‖y‖ := by funext y; exact sqrt_sq (norm_nonneg y)
  rw [e, sqrt_sq hr.le] at h1
  refine h1.congr_fderiv ?_
  ext v; simp; field_simp

/-- a potential made from a continuous radial pull -/
lemma radial_potential {S : ℝ → ℝ} (hS : Continuous S) (h0 : S 0 = 0) (x : Space) :
    HasGradientAt (fun y : Space => ∫ s in (0:ℝ)..‖y‖, S s) ((S ‖x‖ / ‖x‖) • x) x := by
  have hd : ∀ r, HasDerivAt (fun r => ∫ s in (0:ℝ)..r, S s) (S r) r := fun r =>
    intervalIntegral.integral_hasDerivAt_right (hS.intervalIntegrable _ _) (hS.stronglyMeasurableAtFilter _ _) hS.continuousAt
  rw [hasGradientAt_iff_hasFDerivAt]
  rcases eq_or_ne x 0 with rfl | hx
  · have h1 := (hd 0).isLittleO
    rw [h0] at h1
    simp only [smul_zero, map_zero]
    rw [hasFDerivAt_iff_isLittleO_nhds_zero]
    have h2 := h1.comp_tendsto (show Tendsto (fun y : Space => ‖y‖) (𝓝 0) (𝓝 0) from tendsto_norm_zero)
    simp only [Function.comp_def, smul_zero, sub_zero] at h2
    have h3 := h2.of_norm_right
    simpa using h3
  · refine ((hd ‖x‖).comp_hasFDerivAt x (norm_deriv hx)).congr_fderiv ?_
    ext v; simp; ring

lemma ray_norm (b z : ℝ) : ‖ray b z‖ ^ 2 = b ^ 2 + z ^ 2 := by
  simp [ray, EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]

lemma ray_inner (b z : ℝ) : inner ℝ (ray b z) (EuclideanSpace.single 0 1 : Space) = b := by
  simp [ray, inner_add_left, real_inner_smul_left, EuclideanSpace.inner_single_right]

/-- **For any given round matter and every a0 > 0 there is a field that obeys all the equations of a body, light included.** -/
theorem body (hρ : RoundMatter ρ) {al : ℝ} (ha : 0 < al) : ∃ Y : Gal, GalEqs C al ρ Y ∧ ∀ x : Space, ‖Y.g x‖ = tot al (gm C ρ ‖x‖ / ‖x‖ ^ 2) := by
  have hp := pi_pos; have hG := C.G_pos
  let y : ℝ → ℝ := fun r => gm C ρ |r| / |r| ^ 2
  let S := size C al ρ
  have yn : ∀ r, 0 ≤ y r := fun r => div_nonneg (gm_nonneg C hρ.nonneg (abs_nonneg r)) (by positivity)
  have S0 : S 0 = 0 := by simp [S, size, tot]
  have Sn : ∀ r, 0 ≤ S r := fun r => tot_nonneg (yn r)
  have Sc : Continuous S := size_cont C al hρ.cont
  let g : Space → Space := fun x => (S ‖x‖ / ‖x‖) • x
  let q : Space → Space := fun x => ((S ‖x‖ - y ‖x‖) / ‖x‖) • x
  have ns : ∀ (t : ℝ) (x : Space), 0 ≤ t → (x = 0 → t = 0) → ‖(t / ‖x‖) • x‖ = t := fun t x ht h => by
    rcases eq_or_ne x 0 with rfl | hx
    · simp [h rfl]
    · have : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
      rw [norm_smul, norm_div, norm_norm, Real.norm_of_nonneg ht]; field_simp
  have y0 : y 0 = 0 := by simp [y]
  have ng : ∀ x, ‖g x‖ = S ‖x‖ := fun x => ns _ x (Sn _) (by rintro rfl; simpa using S0)
  have nq : ∀ x, ‖q x‖ = S ‖x‖ - y ‖x‖ := fun x => ns _ x (sub_nonneg.2 (tot_ge ha (yn _))) (by rintro rfl; simp [S0, y0])
  have ex : ∀ r, S r - y r = al * S r / (al + S r) := fun r => tot_extra ha (yn r)
  refine ⟨⟨fun x => ∫ s in (0:ℝ)..‖x‖, S s, fun x => ∫ s in (0:ℝ)..‖x‖, S s, g, g, q,
    fun b => (∫ z, inner ℝ (g (ray b z) + g (ray b z)) (EuclideanSpace.single 0 1 : Space)) / C.c ^ 2⟩,
    ⟨fun x => radial_potential Sc S0 x, fun x => radial_potential Sc S0 x, fun x => ?_, fun x => ?_, fun x => ?_, fun _ => rfl, fun b hb => ⟨?_, rfl⟩⟩, fun x => ?_⟩
  · dsimp only
    rw [nq, ex, div_lt_iff₀ (by have := Sn ‖x‖; positivity)]
    nlinarith [Sn ‖x‖, mul_pos ha ha]
  · dsimp only
    have hs := Sn ‖x‖
    rw [resp, nq]; simp only [g, q]; rw [ex, smul_smul]; congr 1
    have : 1 - al * S ‖x‖ / (al + S ‖x‖) / al = al / (al + S ‖x‖) := by field_simp; ring
    rw [this]; field_simp
  · have e : (fun z => g z - q z) = fun z : Space => (gm C ρ ‖z‖ / ‖z‖ ^ 3) • z := by
      funext z; simp only [g, q]; rw [← sub_smul]; congr 1
      simp only [y, abs_norm]
      rcases eq_or_ne ‖z‖ 0 with h | h
      · simp [h]
      · field_simp; ring
    dsimp only; rw [e]; exact newton_div C hρ.cont x
  · dsimp only
    obtain ⟨M, hM⟩ := hρ.finite
    set M' : ℝ := 4 * π * C.G * M with hM'
    have rp : ∀ z, 0 < ‖ray b z‖ := fun z => by
      have := ray_norm b z
      by_contra h
      have h0 : ‖ray b z‖ = 0 := le_antisymm (not_lt.1 h) (norm_nonneg _)
      rw [h0] at this; nlinarith [sq_nonneg z, mul_pos hb hb]
    have rb : ∀ z, b ≤ ‖ray b z‖ := fun z => le_of_sq_le_sq (by rw [ray_norm]; nlinarith [sq_nonneg z]) (norm_nonneg _)
    have rc : Continuous fun z => ‖ray b z‖ := by unfold ray; fun_prop
    have ie : (fun z => inner ℝ (g (ray b z) + g (ray b z)) (EuclideanSpace.single 0 1 : Space)) = fun z => 2 * b * (S ‖ray b z‖ / ‖ray b z‖) := by
      funext z; simp only [g]; rw [inner_add_left, real_inner_smul_left, ray_inner]; ring
    rw [ie]
    have mn : 0 < min (b ^ 2) 1 := lt_min (by positivity) one_pos
    have M0 : 0 ≤ M' := by
      have := hM 0 le_rfl; simp at this; positivity
    refine Integrable.mono' (g := fun z => 2 * b * ((M' / b + √(al * M')) / min (b ^ 2) 1) * (1 + z ^ 2)⁻¹) (integrable_inv_one_add_sq.const_mul _) ?_ ?_
    · exact (continuous_const.mul ((Sc.comp rc).div rc fun z => (rp z).ne')).aestronglyMeasurable
    · refine Filter.Eventually.of_forall fun z => ?_
      have r0 := rp z
      set r := ‖ray b z‖ with hr
      have hyr : y r ≤ M' / r ^ 2 := by
        simp only [y, abs_of_pos r0]
        have : gm C ρ r ≤ M' := mul_le_mul_of_nonneg_left (hM r r0.le) (by positivity)
        gcongr
      have h1 : S r ≤ M' / r ^ 2 + √(al * M') / r := by
        refine (tot_le ha (yn r)).trans (add_le_add hyr ?_)
        have : √(al * M') / r = √(al * (M' / r ^ 2)) := by
          rw [show al * (M' / r ^ 2) = al * M' / r ^ 2 by ring, sqrt_div (by positivity), sqrt_sq r0.le]
        rw [this]; exact sqrt_le_sqrt (by gcongr)
      have h2 : S r / r ≤ (M' / b + √(al * M')) / r ^ 2 := by
        have : M' / r ^ 2 ≤ M' / b / r := by
          rw [div_div, pow_two]; gcongr; exact rb z
        calc S r / r ≤ (M' / b / r + √(al * M') / r) / r := by gcongr; linarith
          _ = _ := by field_simp
      have h3 : min (b ^ 2) 1 * (1 + z ^ 2) ≤ r ^ 2 := by
        rw [hr, ray_norm]
        nlinarith [min_le_left (b ^ 2) 1, min_le_right (b ^ 2) 1, sq_nonneg z]
      rw [Real.norm_of_nonneg (by have := Sn r; positivity)]
      calc 2 * b * (S r / r) ≤ 2 * b * ((M' / b + √(al * M')) / (min (b ^ 2) 1 * (1 + z ^ 2))) := by
            refine mul_le_mul_of_nonneg_left (h2.trans ?_) (by positivity)
            exact div_le_div_of_nonneg_left (by positivity) (by positivity) h3
        _ = _ := by field_simp
  · dsimp only; rw [ng]; simp only [S, size, abs_norm]
end round


/-! ## 5. A sheet of ordinary matter with the stiffness on -/

lemma slab_div {f : ℝ → ℝ} {f' : ℝ} {x : Space} (h : HasDerivAt f f' (x 0)) :
    HasDiv (fun y => f (y 0) • (EuclideanSpace.single 0 1 : Space)) f' x := by
  have h1 : HasFDerivAt (fun y : Space => y 0) (EuclideanSpace.proj (𝕜 := ℝ) (0 : Fin 3) : Space →L[ℝ] ℝ) x :=
    (EuclideanSpace.proj (𝕜 := ℝ) (0 : Fin 3) : Space →L[ℝ] ℝ).hasFDerivAt
  refine ⟨_, (h.comp_hasFDerivAt x h1).smul_const (EuclideanSpace.single 0 1 : Space), ?_⟩
  rw [trace_rank_one]; simp

lemma slab_grad {f : ℝ → ℝ} {f' : ℝ} {x : Space} (h : HasDerivAt f f' (x 0)) :
    HasGradientAt (fun y : Space => f (y 0)) (f' • (EuclideanSpace.single 0 1 : Space)) x := by
  have h1 : HasFDerivAt (fun y : Space => y 0) (EuclideanSpace.proj (𝕜 := ℝ) (0 : Fin 3) : Space →L[ℝ] ℝ) x :=
    (EuclideanSpace.proj (𝕜 := ℝ) (0 : Fin 3) : Space →L[ℝ] ℝ).hasFDerivAt
  rw [hasGradientAt_iff_hasFDerivAt]
  refine (h.comp_hasFDerivAt x h1).congr_fderiv ?_
  ext v; simp [real_inner_smul_left, EuclideanSpace.inner_single_left]

lemma tanh_deriv (z : ℝ) : HasDerivAt tanh (1 - tanh z ^ 2) z := by
  have h := (hasDerivAt_sinh z).div (hasDerivAt_cosh z) (cosh_pos z).ne'
  have e : tanh = fun z => sinh z / cosh z := by funext z; exact tanh_eq_sinh_div_cosh z
  rw [e]; refine h.congr_deriv ?_
  have := (cosh_pos z).ne'; dsimp only; field_simp

lemma tanh_sq_lt (z : ℝ) : tanh z ^ 2 < 1 := by
  rw [tanh_eq_sinh_div_cosh, div_pow, div_lt_one (by have := cosh_pos z; positivity)]
  have := cosh_sq z; linarith

lemma stiff_deriv (C : Consts) {y : ℝ} (h0 : 0 < y) (h1 : y < C.y1) : deriv C.Fs y = 6 * C.A * y ^ 5 := by
  have e : C.Fs =ᶠ[𝓝 y] fun u => C.A * u ^ 6 := by
    filter_upwards [lt_mem_nhds h0, gt_mem_nhds h1] with u hu hu'
    rw [C.Fs_near u hu'.le, max_eq_left hu.le]
  rw [e.deriv_eq]
  have := ((hasDerivAt_pow 6 y).const_mul C.A).deriv
  rw [this]; push_cast; ring

/-- the law's own part of the flux, s|s|/(a0-|s|) -/
def fl (al s : ℝ) : ℝ := s * |s| / (al - |s|)

lemma fl_deriv {al s : ℝ} (hs : |s| < al) : HasDerivAt (fl al) ((2 * al * |s| - |s| ^ 2) / (al - |s|) ^ 2) s := by
  have hne : al - |s| ≠ 0 := by linarith
  rcases lt_trichotomy s 0 with h | rfl | h
  · have e : fl al =ᶠ[𝓝 s] fun u => u * (-u) / (al - (-u)) := by
      filter_upwards [gt_mem_nhds h] with u hu; simp [fl, abs_of_neg hu]
    rw [abs_of_neg h] at hne ⊢
    refine ((((hasDerivAt_id s).mul (hasDerivAt_id s).neg).div ((hasDerivAt_id s).neg.const_sub al) hne).congr_of_eventuallyEq e).congr_deriv ?_
    simp only [id, Pi.mul_apply, Pi.neg_apply]; congr 1; ring
  · rw [abs_zero] at hne ⊢
    have hc : ContinuousAt (fun u : ℝ => |u| / (al - |u|)) 0 := ContinuousAt.div (by fun_prop) (by fun_prop) (by simpa using hne)
    have : HasDerivAt (fl al) (|(0:ℝ)| / (al - |(0:ℝ)|)) 0 := hasDerivAt_iff_tendsto_slope.2 (by
      refine (hc.tendsto.mono_left (nhdsWithin_le_nhds (s := {(0:ℝ)}ᶜ))).congr' ?_
      filter_upwards [self_mem_nhdsWithin] with u hu
      have : u ≠ 0 := hu
      simp only [slope, fl, vsub_eq_sub, sub_zero, smul_eq_mul, abs_zero, mul_zero, zero_div]
      field_simp)
    simpa using this
  · have e : fl al =ᶠ[𝓝 s] fun u => u * u / (al - u) := by
      filter_upwards [lt_mem_nhds h] with u hu; simp [fl, abs_of_pos hu]
    rw [abs_of_pos h] at hne ⊢
    refine ((((hasDerivAt_id s).mul (hasDerivAt_id s)).div ((hasDerivAt_id s).const_sub al) hne).congr_of_eventuallyEq e).congr_deriv ?_
    simp only [id, Pi.mul_apply]; congr 1; ring

/-- **With the stiffness on: for every a0 > 0 there is a sheet of ordinary matter whose field solves the full static law.** -/
theorem sheet (C : Consts) {al : ℝ} (ha : 0 < al) : ∃ Z : Sheet, SheetEqs C al Z := by
  have hp := pi_pos; have hG := C.G_pos; have hA := C.A_pos; have hy := C.y1_pos; have hL := C.L_pos
  set P : ℝ := 660 * C.A * C.L ^ 2 * al with hP
  have P0 : 0 ≤ P := by positivity
  obtain ⟨ε, he0, he1, hea, hey, heP⟩ : ∃ ε : ℝ, 0 < ε ∧ ε ≤ 1 ∧ ε < al ∧ ε < C.y1 ∧ P * ε ^ 3 ≤ 1 := by
    refine ⟨min 1 (min (al / 2) (min (C.y1 / 2) (1 / (P + 1)))), by positivity, min_le_left _ _, ?_, ?_, ?_⟩
    · exact lt_of_le_of_lt ((min_le_right _ _).trans (min_le_left _ _)) (by linarith)
    · exact lt_of_le_of_lt ((min_le_right _ _).trans ((min_le_right _ _).trans (min_le_left _ _))) (by linarith)
    · set ε := min 1 (min (al / 2) (min (C.y1 / 2) (1 / (P + 1))))
      have h0 : 0 < ε := by positivity
      have h1 : ε ≤ 1 := min_le_left _ _
      have h2 : ε ≤ 1 / (P + 1) := (min_le_right _ _).trans ((min_le_right _ _).trans (min_le_right _ _))
      rw [le_div_iff₀ (by positivity)] at h2
      have h3 : ε ^ 3 ≤ ε := by nlinarith [mul_nonneg h0.le (sub_nonneg.2 h1), sq_nonneg ε]
      nlinarith
  let e0 : Space := EuclideanSpace.single 0 1
  have ne0 : ‖e0‖ = 1 := by simp [e0]
  let T : ℝ → ℝ := tanh
  have T1 : ∀ z, 0 < 1 - T z ^ 2 := fun z => by have := tanh_sq_lt z; simp only [T]; linarith
  have Ta : ∀ z, |T z| < 1 := fun z => by have := T1 z; rw [← sq_abs] at this; nlinarith [abs_nonneg (T z)]
  have dT : ∀ z, HasDerivAt T (1 - T z ^ 2) z := tanh_deriv
  have dU : ∀ z, HasDerivAt (fun z => 1 - T z ^ 2) (-2 * T z * (1 - T z ^ 2)) z := fun z =>
    (((dT z).pow 2).const_sub 1).congr_deriv (by push_cast; ring)
  -- extra pull, its divergence, the stiffness term, the total pull, the matter
  let qz : ℝ → ℝ := fun z => ε * T z
  let dz : ℝ → ℝ := fun z => ε * (1 - T z ^ 2)
  let ez : ℝ → ℝ := fun z => -(60 * C.A * ε ^ 5) * (T z * (1 - T z ^ 2) ^ 5)
  let gz : ℝ → ℝ := fun z => respS al (qz z) - C.L ^ 2 * ez z
  let mz : ℝ → ℝ := fun z => (2 * al * |qz z| - |qz z| ^ 2) / (al - |qz z|) ^ 2 * dz z + C.L ^ 2 * (60 * C.A * ε ^ 5) * ((1 - T z ^ 2) ^ 5 * (1 - 11 * T z ^ 2))
  have qa : ∀ z, |qz z| < al := fun z => by
    simp only [qz]; rw [abs_mul, abs_of_pos he0]; nlinarith [Ta z, abs_nonneg (T z)]
  have dq : ∀ z, HasDerivAt qz (dz z) z := fun z => (dT z).const_mul ε
  have dpos : ∀ z, 0 < dz z := fun z => mul_pos he0 (T1 z)
  have dlt : ∀ z, dz z < C.y1 := fun z => by simp only [dz]; nlinarith [sq_nonneg (T z)]
  have Sd : (fun z => deriv C.Fs (dz z)) = fun z => 6 * C.A * (dz z) ^ 5 := by funext z; exact stiff_deriv C (dpos z) (dlt z)
  have dS : ∀ z, HasDerivAt (fun z => deriv C.Fs (dz z)) (ez z) z := fun z => by
    rw [Sd]
    refine ((((dU z).const_mul ε).pow 5).const_mul (6 * C.A)).congr_deriv ?_
    simp only [ez]; push_cast; ring
  have de : ∀ z, HasDerivAt ez (-(60 * C.A * ε ^ 5) * ((1 - T z ^ 2) ^ 5 * (1 - 11 * T z ^ 2))) z := fun z => by
    refine (((dT z).mul ((dU z).pow 5)).const_mul _).congr_deriv ?_
    push_cast; simp only [Pi.pow_apply]; ring
  have rq : ∀ z, respS al (qz z) - qz z = fl al (qz z) := fun z => by
    have := qa z; have h1 : al - |qz z| ≠ 0 := by linarith
    have h2 : 1 - |qz z| / al ≠ 0 := by rw [one_sub_div ha.ne']; exact div_ne_zero h1 ha.ne'
    unfold respS fl; field_simp; ring
  have dm : ∀ z, HasDerivAt (fun z => gz z - qz z) (mz z) z := fun z => by
    have e : (fun z => gz z - qz z) = fun z => fl al (qz z) - C.L ^ 2 * ez z := by funext z; rw [← rq]; simp only [gz]; ring
    rw [e]
    refine (((fl_deriv (qa z)).comp z (dq z)).sub ((de z).const_mul (C.L ^ 2))).congr_deriv ?_
    simp only [mz]; ring
  have m0 : ∀ z, 0 ≤ mz z := fun z => by
    have h1 : |qz z| / al ≤ (2 * al * |qz z| - |qz z| ^ 2) / (al - |qz z|) ^ 2 := by
      have := qa z; have h0 := abs_nonneg (qz z)
      have h2 : 0 < al - |qz z| := by linarith
      rw [div_le_div_iff₀ ha (by positivity)]
      have h3 : (al - |qz z|) ^ 2 ≤ al ^ 2 := pow_le_pow_left₀ h2.le (by linarith) 2
      nlinarith [mul_le_mul_of_nonneg_left h3 h0, mul_nonneg (mul_nonneg ha.le h0) h2.le]
    have hq : |qz z| = ε * |T z| := by simp only [qz]; rw [abs_mul, abs_of_pos he0]
    have h5 : ε * |T z| / al * dz z ≤ (2 * al * |qz z| - |qz z| ^ 2) / (al - |qz z|) ^ 2 * dz z := by
      rw [← hq]; exact mul_le_mul_of_nonneg_right h1 (dpos z).le
    have t0 := abs_nonneg (T z); have t1 := (Ta z).le
    have u0 := T1 z
    have h6 : -(11 * |T z|) ≤ 1 - 11 * T z ^ 2 := by rw [← sq_abs]; nlinarith
    have h7 : (1 - T z ^ 2) ^ 5 ≤ 1 - T z ^ 2 := by
      have : (1 - T z ^ 2) ^ 4 ≤ 1 := pow_le_one₀ u0.le (by nlinarith [sq_nonneg (T z)])
      calc (1 - T z ^ 2) ^ 5 = (1 - T z ^ 2) ^ 4 * (1 - T z ^ 2) := by ring
        _ ≤ 1 * (1 - T z ^ 2) := by gcongr
        _ = _ := one_mul _
    have h8 : -(11 * |T z| * (1 - T z ^ 2)) ≤ (1 - T z ^ 2) ^ 5 * (1 - 11 * T z ^ 2) := by
      have a1 := mul_le_mul_of_nonneg_left h6 (pow_pos u0 5).le
      have a2 := mul_le_mul_of_nonneg_left h7 (show 0 ≤ 11 * |T z| by positivity)
      linarith
    have h9 := mul_le_mul_of_nonneg_left h8 (show 0 ≤ C.L ^ 2 * (60 * C.A * ε ^ 5) by positivity)
    have h10 : C.L ^ 2 * (60 * C.A * ε ^ 5) * (11 * |T z| * (1 - T z ^ 2)) ≤ ε * |T z| / al * dz z := by
      have : C.L ^ 2 * (60 * C.A * ε ^ 5) * (11 * |T z| * (1 - T z ^ 2)) = (P * ε ^ 3) * (ε * |T z| / al * dz z) := by
        simp only [dz, hP]; field_simp; ring
      rw [this]
      have : 0 ≤ ε * |T z| / al * dz z := by have := (dpos z).le; positivity
      nlinarith
    simp only [mz] at h5 ⊢; linarith
  have gc : Continuous gz := by
    have c1 : Continuous fun z => gz z - qz z := continuous_iff_continuousAt.2 fun z => (dm z).continuousAt
    have c2 : Continuous qz := continuous_iff_continuousAt.2 fun z => (dq z).continuousAt
    have : gz = fun z => gz z - qz z + qz z := by funext z; ring
    rw [this]; exact c1.add c2
  have hk : 4 * π * C.G ≠ 0 := by positivity
  refine ⟨⟨fun z => mz z / (4 * π * C.G), fun x => ∫ s in (0:ℝ)..x 0, gz s, fun x => gz (x 0) • e0, fun x => qz (x 0) • e0, fun x => ez (x 0) • e0, fun x => dz (x 0)⟩,
    fun z => div_nonneg (m0 z) (by positivity), ?_, fun x => ?_, ⟨fun x => slab_div (dq _), fun x => slab_grad (f := fun z => deriv C.Fs (dz z)) (dS _), fun x => ?_, fun x => ?_⟩, fun x => ?_, ?_⟩
  · have t0 : T 0 = 0 := tanh_zero
    simp only [mz, qz, dz, t0]; norm_num; positivity
  · exact slab_grad (intervalIntegral.integral_hasDerivAt_right (gc.intervalIntegrable _ _) (gc.stronglyMeasurableAtFilter _ _) gc.continuousAt)
  · dsimp only; rw [norm_smul, ne0, mul_one]; exact qa _
  · dsimp only [resp]; rw [norm_smul, ne0, mul_one, smul_smul, smul_smul, ← add_smul]; congr 1
    simp only [gz, respS, Real.norm_eq_abs]; ring
  · have e : (fun y : Space => gz (y 0) • e0 - qz (y 0) • e0) = fun y : Space => (gz (y 0) - qz (y 0)) • e0 := by funext y; exact (sub_smul _ _ _).symm
    dsimp only; rw [e, mul_div_cancel₀ _ hk]; exact slab_div (f := fun z => gz z - qz z) (dm _)
  · refine ⟨e0, ?_, ?_⟩
    · dsimp only; rw [stiff_deriv C (dpos _) (dlt _)]; have := dpos (e0 0); positivity
    · have h1 : e0 0 = 1 := by simp [e0]
      have h2 : 0 < T 1 := by simp only [T]; rw [tanh_eq_sinh_div_cosh]; exact div_pos (sinh_pos_iff.2 one_pos) (cosh_pos 1)
      have h3 := T1 1
      dsimp only; rw [h1]
      refine smul_ne_zero ?_ (by rw [← norm_ne_zero_iff, ne0]; exact one_ne_zero)
      simp only [ez]; rw [neg_mul, neg_ne_zero]; positivity


/-! ## 6. Health, for every kappa -/

lemma Wen_deriv {al s : ℝ} (ha : 0 < al) (h0 : 0 ≤ s) (h1 : s < al) : HasDerivAt (Wen al) (respS al s) s := by
  have hp : 0 < 1 - s / al := by rw [sub_pos, div_lt_one ha]; exact h1
  refine ((((hasDerivAt_id s).div_const al).neg.sub ((((hasDerivAt_id s).div_const al).const_sub 1).log hp.ne')).const_mul (al ^ 2)).congr_deriv ?_
  unfold respS; rw [abs_of_nonneg h0]
  have h2 : al - s ≠ 0 := by linarith
  have h3 : 1 - s / al = (al - s) / al := by field_simp
  simp only [id]; rw [h3]; field_simp; ring

lemma pull_deriv {al g : ℝ} (ha : 0 < al) (hg : 0 < g) : HasDerivAt (pull al) ((al / (al + g)) ^ 2) g := by
  have h : al + g ≠ 0 := by positivity
  refine (((hasDerivAt_id g).const_mul al).div ((hasDerivAt_id g).const_add al) h).congr_deriv ?_
  simp only [id]; field_simp; ring

theorem health {C : Consts} {al : ℝ} (ha : 0 < al) (k : ℝ) {B : Bg} (hQ : ∀ t, 0 < t → 1 < B.Q t) : Health C al k B := by
  have hp := pi_pos; have hG := C.G_pos; have hm := C.mu_pos; have hc := C.c_pos
  refine ⟨fun s h0 h1 => ?_, fun s h0 h1 => ?_, ?_, C.Fs_convex, fun g C2 hg h0 h1 => ?_, fun t ht => ?_⟩
  · rw [(respS_deriv ha h0 h1).deriv]
    have : 0 < 1 - s / al := by rw [sub_pos, div_lt_one ha]; exact h1
    have h3 : 0 ≤ s / al := by positivity
    have h2 : 1 ≤ (1 - s / al)⁻¹ := (one_le_inv₀ this).2 (by linarith)
    exact one_le_pow₀ h2
  · have : 0 < 1 - s / al := by rw [sub_pos, div_lt_one ha]; exact h1
    have := log_le_sub_one_of_pos this
    unfold Wen; exact mul_nonneg (sq_nonneg _) (by linarith)
  · refine MonotoneOn.convexOn_of_deriv (convex_Ico 0 al) (fun s hs => (Wen_deriv ha hs.1 hs.2).continuousAt.continuousWithinAt) (fun s hs => ?_) ?_
    · rw [interior_Ico] at hs; exact (Wen_deriv ha hs.1.le hs.2).differentiableAt.differentiableWithinAt
    · rw [interior_Ico]; intro s hs u hu hsu
      rw [(Wen_deriv ha hs.1.le hs.2).deriv, (Wen_deriv ha hu.1.le hu.2).deriv]
      unfold respS; rw [abs_of_pos hs.1, abs_of_pos hu.1]
      have h1 : 0 < 1 - u / al := by rw [sub_pos, div_lt_one ha]; exact hu.2
      have := hu.1
      gcongr
  · unfold Aang; rw [(pull_deriv ha hg).deriv]
    have e : pull al g / g = al / (al + g) := by unfold pull; field_simp
    rw [e]
    have w0 : 0 < al / (al + g) := by positivity
    have w1 : al / (al + g) < 1 := by rw [div_lt_one (by positivity)]; linarith
    set w := al / (al + g)
    have h2 : w ^ 2 ≤ w := by nlinarith
    have h3 : 0 < w ^ 2 := by positivity
    constructor
    · have : w ^ 2 * (1 - C2) ≤ w * (1 - C2) := mul_le_mul_of_nonneg_right h2 (by linarith)
      nlinarith
    · have : w ^ 2 * C2 ≤ w * C2 := mul_le_mul_of_nonneg_right h2 h0
      nlinarith
  · have hq := hQ t ht
    have e : 4 * π * C.G * charge C (B.Q t) = C.mu ^ 2 * (B.Q t - 1) := by unfold charge; field_simp
    unfold cs2; rw [e, slope_zero ha, div_one]
    have h1 : 0 < B.Q t - 1 := by linarith
    have h2 : 0 < B.Q t := by linarith
    refine ⟨by positivity, ?_⟩
    rw [div_lt_iff₀ (by positivity)]
    have h3 : C.mu ^ 2 * (B.Q t - 1) < C.mu ^ 2 * B.Q t ^ 2 := by
      have : B.Q t - 1 < B.Q t ^ 2 := by nlinarith
      gcongr
    have h4 : 0 ≤ C.c ^ 2 * (k / B.a t) ^ 2 := by positivity
    have : 0 < C.c ^ 2 := by positivity
    nlinarith


/-! ## 7. The theorem: the theory has a world for every kappa -/

/-- **Main theorem.** Given: the constants, a wave number, starting values of a ripple, and any round ordinary matter.
There is ONE expanding universe and ONE growing ripple, such that for both footings and every kappa > 0 they are part of a world in which the whole theory holds
for the given matter. -/
theorem every_kappa (C : Consts) (k : ℝ) (x : V4) {ρ : ℝ → ℝ} (hρ : RoundMatter ρ) :
    ∃ (B : Bg) (R : Gr), (R.db B.t0, R.ub B.t0, R.dn B.t0, R.un B.t0) = x ∧
      ∀ (f : Footing) (κ : ℝ), 0 < κ → ∃ W : World, W.B = B ∧ W.R = R ∧ Theory C f κ k ρ W := by
  obtain ⟨B, ca, cH, cQ, cb, hB⟩ := background C
  have h1 := hB 1 one_pos
  obtain ⟨R, hx, hR⟩ := growth C B ca cH cQ cb h1.t0_pos h1.a_pos h1.Q_gt k x
  refine ⟨B, R, hx, fun f κ hk => ?_⟩
  have ha := a0_pos C f hk
  obtain ⟨Y, hY, -⟩ := body C hρ ha
  obtain ⟨Z, hZ⟩ := sheet C ha
  exact ⟨⟨B, R, Y, Z⟩, rfl, rfl, hB _ ha, hR _ ha, hY, hZ, health ha k h1.Q_gt⟩

/-- **What follows from the theory about kappa alone holds for every kappa.** So nothing about its value follows. -/
theorem no_consequence (C : Consts) (f : Footing) (k : ℝ) {ρ : ℝ → ℝ} (hρ : RoundMatter ρ) (P : ℝ → Prop)
    (h : ∀ κ W, 0 < κ → Theory C f κ k ρ W → P κ) : ∀ κ, 0 < κ → P κ := by
  intro κ hk
  obtain ⟨B, R, -, H⟩ := every_kappa C k (1, 0, 1, 0) hρ
  obtain ⟨W, -, -, hW⟩ := H f κ hk
  exact h κ W hk hW

/-- in particular kappa = 1/2 can neither be proved nor refuted from it -/
theorem half_undecided (C : Consts) (f : Footing) (k : ℝ) {ρ : ℝ → ℝ} (hρ : RoundMatter ρ) :
    ¬ (∀ κ W, 0 < κ → Theory C f κ k ρ W → κ = 1 / 2) ∧ ¬ (∀ κ W, 0 < κ → Theory C f κ k ρ W → κ ≠ 1 / 2) :=
  ⟨fun h => by have := no_consequence C f k hρ _ h 1 one_pos; norm_num at this,
   fun h => no_consequence C f k hρ _ h (1 / 2) (by norm_num) rfl⟩

/-! ### It is not empty talk: kappa really stands in it -/

lemma a0_inj {C : Consts} {f : Footing} {κ κ' : ℝ} (h : a0 C f κ = a0 C f κ') : κ = κ' := by
  have h1 := C.c_pos; have h2 := C.G_pos; have h3 := rhoF_pos C f
  have : 0 < C.c * √(C.G * rhoF C f) := by positivity
  unfold a0 at h; rw [mul_assoc, mul_assoc] at h; exact mul_right_cancel₀ this.ne' h

lemma some_pull {C : Consts} {al : ℝ} {ρ : ℝ → ℝ} (hρ : RoundMatter ρ) {Y : Gal} (h : GalEqs C al ρ Y) : ∃ x, Y.q x ≠ 0 := by
  by_contra hn; push Not at hn
  obtain ⟨r, hr, h1⟩ := hρ.some
  let x : Space := r • EuclideanSpace.single 0 1
  have hx : ‖x‖ = r := by simp [x, norm_smul, abs_of_nonneg hr]
  have e : (fun y => Y.g y - Y.q y) = fun _ => 0 := by funext y; rw [h.law, hn]; simp [resp]
  have := h.poisson x
  rw [e, hx] at this
  have := hasDiv_unique this (hasDiv_const 0 x)
  have hG := C.G_pos; have := pi_pos
  have : 0 < 4 * π * C.G * ρ r := by positivity
  linarith

/-- **One world belongs to one kappa only.** So the theory is not blind to kappa: every kappa has its own galaxies. -/
theorem one_world_one_kappa {C : Consts} {f : Footing} {κ κ' k : ℝ} (hk : 0 < κ) (hk' : 0 < κ') {ρ : ℝ → ℝ} (hρ : RoundMatter ρ) {W : World}
    (h : Theory C f κ k ρ W) (h' : Theory C f κ' k ρ W) : κ = κ' := by
  obtain ⟨x, hx⟩ := some_pull hρ h.body
  have e := (h.body.law x).symm.trans (h'.body.law x)
  have e2 := smul_left_injective ℝ hx e
  have ha := a0_pos C f hk; have ha' := a0_pos C f hk'
  have hn := norm_pos_iff.2 hx
  have e3 : ‖W.Y.q x‖ / a0 C f κ = ‖W.Y.q x‖ / a0 C f κ' := by have := inv_injective e2; linarith
  refine a0_inj (f := f) (C := C) ?_
  field_simp at e3; exact e3.symm

/-- there are constants, and there is matter: nothing above is about an empty set -/
def someConsts : Consts :=
  ⟨1, 1, 1, 1, 1, 1, 1, 1, 1, fun y => 1 * (max y 0) ^ 6, one_pos, one_pos, one_pos, one_pos, one_pos, one_pos, one_pos, one_pos, one_pos, fun _ _ => rfl,
    fun _ => by positivity, by
      have h1 : ConvexOn ℝ univ fun y : ℝ => max y 0 := (convexOn_id convex_univ).sup (convexOn_const 0 convex_univ)
      exact (h1.pow (fun _ _ => le_max_right _ _) 6).congr fun y _ => by simp⟩

theorem some_matter : RoundMatter fun r => max (1 - |r|) 0 := by
  have hc : Continuous fun r : ℝ => max (1 - |r|) 0 := by fun_prop
  have hi : ∀ a b : ℝ, IntervalIntegrable (fun s : ℝ => max (1 - |s|) 0 * s ^ 2) volume a b := fun a b =>
    (by fun_prop : Continuous fun s : ℝ => max (1 - |s|) 0 * s ^ 2).intervalIntegrable a b
  have k0 : ∀ s : ℝ, 0 ≤ s → s ≤ 1 → max (1 - |s|) 0 * s ^ 2 ≤ 1 := fun s h0 h1 => by
    rw [abs_of_nonneg h0, max_eq_left (by linarith)]
    have : s ^ 2 ≤ 1 := by nlinarith
    nlinarith [mul_nonneg h0 (sq_nonneg s)]
  refine ⟨hc, fun _ => le_max_right _ _, ⟨0, le_rfl, by simp⟩, ⟨1, fun r hr => ?_⟩⟩
  rcases le_total r 1 with h | h
  · calc _ ≤ ∫ _ in (0:ℝ)..r, (1:ℝ) := intervalIntegral.integral_mono_on hr (hi _ _) intervalIntegrable_const fun s hs => k0 s hs.1 (hs.2.trans h)
      _ ≤ 1 := by simp [h]
  · rw [← intervalIntegral.integral_add_adjacent_intervals (hi 0 1) (hi 1 r)]
    have h1 : ∫ s in (0:ℝ)..1, max (1 - |s|) 0 * s ^ 2 ≤ ∫ _ in (0:ℝ)..1, (1:ℝ) :=
      intervalIntegral.integral_mono_on zero_le_one (hi _ _) intervalIntegrable_const fun s hs => k0 s hs.1 hs.2
    have h2 : ∫ s in (1:ℝ)..r, max (1 - |s|) 0 * s ^ 2 = 0 := by
      rw [intervalIntegral.integral_congr (g := fun _ => (0:ℝ))]
      · simp
      · intro s hs; rw [uIcc_of_le h] at hs
        dsimp only; rw [abs_of_nonneg (by linarith [hs.1]), max_eq_right (by linarith [hs.1]), zero_mul]
    simp only [intervalIntegral.integral_const, smul_eq_mul, sub_zero, mul_one] at h1; linarith

/-- a world exists for the record's kappa and for another one -/
theorem not_vacuous : ∃ W W', Theory someConsts .canonical (1 / 2) 1 (fun r => max (1 - |r|) 0) W ∧ Theory someConsts .canonical 7 1 (fun r => max (1 - |r|) 0) W' := by
  obtain ⟨B, R, -, H⟩ := every_kappa someConsts 1 (1, 0, 1, 0) some_matter
  obtain ⟨W, -, -, h⟩ := H .canonical (1 / 2) (by norm_num)
  obtain ⟨W', -, -, h'⟩ := H .canonical 7 (by norm_num)
  exact ⟨W, W', h, h'⟩

/-! ## 8. One extra statement, and kappa is fixed (altered copies of the theory) -/

/-- V: energy density of empty space in units of a0^2/(8 pi G) -/
def V (C : Consts) (f : Footing) (κ : ℝ) : ℝ := rhoF C f * C.c ^ 2 / (a0 C f κ ^ 2 / (8 * π * C.G))
/-- the expansion rate that belongs to the footing's density -/
def Hf (C : Consts) (f : Footing) : ℝ := √(8 * π * C.G * rhoF C f / 3)

lemma V_eq (C : Consts) (f : Footing) {κ : ℝ} (hk : 0 < κ) : V C f κ = 8 * π / κ ^ 2 := by
  have h1 := C.c_pos; have h2 := C.G_pos; have h3 := rhoF_pos C f; have := pi_pos
  unfold V a0; rw [mul_pow, mul_pow, sq_sqrt (by positivity)]; field_simp

/-- the theory with the extra statement V = 32 pi has exactly one kappa, 1/2 -/
theorem with_V (C : Consts) (f : Footing) (k : ℝ) {ρ : ℝ → ℝ} (hρ : RoundMatter ρ) (κ : ℝ) :
    (0 < κ ∧ (∃ W, Theory C f κ k ρ W) ∧ V C f κ = 32 * π) ↔ κ = 1 / 2 := by
  have hp := pi_pos
  constructor
  · rintro ⟨hk, -, h⟩
    rw [V_eq C f hk, div_eq_iff (by positivity)] at h
    have h2 : π * ((κ - 1 / 2) * (κ + 1 / 2)) = 0 := by linear_combination -h / 32
    rcases mul_eq_zero.1 ((mul_eq_zero.1 h2).resolve_left hp.ne') with h | h <;> linarith
  · rintro rfl
    refine ⟨by norm_num, ?_, by rw [V_eq C f (by norm_num)]; ring⟩
    obtain ⟨B, R, -, H⟩ := every_kappa C k (1, 0, 1, 0) hρ
    obtain ⟨W, -, -, h⟩ := H f (1 / 2) (by norm_num); exact ⟨W, h⟩

/-- the theory with the extra statement a0 = c H/6 has exactly one kappa, sqrt(8 pi/3)/6 -/
theorem with_H (C : Consts) (f : Footing) (k : ℝ) {ρ : ℝ → ℝ} (hρ : RoundMatter ρ) (κ : ℝ) :
    (0 < κ ∧ (∃ W, Theory C f κ k ρ W) ∧ a0 C f κ = C.c * Hf C f / 6) ↔ κ = √(8 * π / 3) / 6 := by
  have hp := pi_pos; have h1 := C.c_pos; have h2 := C.G_pos; have h3 := rhoF_pos C f
  have e : C.c * Hf C f / 6 = a0 C f (√(8 * π / 3) / 6) := by
    unfold Hf a0; rw [show 8 * π * C.G * rhoF C f / 3 = 8 * π / 3 * (C.G * rhoF C f) by ring, sqrt_mul (by positivity)]; ring
  rw [e]
  constructor
  · rintro ⟨-, -, h⟩; exact a0_inj h
  · rintro rfl
    refine ⟨by positivity, ?_, rfl⟩
    obtain ⟨B, R, -, H⟩ := every_kappa C k (1, 0, 1, 0) hρ
    obtain ⟨W, -, -, h⟩ := H f (√(8 * π / 3) / 6) (by positivity); exact ⟨W, h⟩

/-- the two extra statements contradict each other: each is a choice, not a consequence -/
theorem extras_differ : √(8 * π / 3) / 6 < 1 / 2 := by
  have h : √(8 * π / 3) < 3 := by rw [sqrt_lt' (by norm_num)]; linarith [pi_lt_d2]
  linarith

/-! ## 9. Which extra statements can fix kappa -/

/-- a statement about a0, c, G and a density that does not depend on the units of length, time and mass -/
def UnitFree (R : ℝ → ℝ → ℝ → ℝ → Prop) : Prop :=
  ∀ l t m, 0 < l → 0 < t → 0 < m → ∀ a c G r, R a c G r ↔ R (l / t ^ 2 * a) (l / t * c) (l ^ 3 / (m * t ^ 2) * G) (m / l ^ 3 * r)

/-- such a statement says something about kappa and nothing else -/
theorem only_through_kappa {R : ℝ → ℝ → ℝ → ℝ → Prop} (hR : UnitFree R) {κ c G r : ℝ} (hc : 0 < c) (hG : 0 < G) (hr : 0 < r) :
    R (κ * c * √(G * r)) c G r ↔ R κ 1 1 1 := by
  have hs : 0 < √(G * r) := by positivity
  have h2 : √(G * r) ^ 2 = G * r := sq_sqrt (by positivity)
  set t := √(G * r)
  rw [hR (t / c) t ((t / c) ^ 3 / r) (by positivity) hs (by positivity)]
  have e1 : t / c / t ^ 2 * (κ * c * t) = κ := by field_simp
  have e2 : t / c / t * c = 1 := by field_simp
  have e3 : (t / c) ^ 3 / ((t / c) ^ 3 / r * t ^ 2) * G = 1 := by rw [h2]; field_simp
  have e4 : (t / c) ^ 3 / r / (t / c) ^ 3 * r = 1 := by field_simp
  rw [e1, e2, e3, e4]

/-- **It must name all four.** If one of a0, c, G and the density does not matter for it, it is true for every kappa or for none. -/
theorem must_name_all_four {R : ℝ → ℝ → ℝ → ℝ → Prop} (hR : UnitFree R)
    (h : (∀ a a' c G r, 0 < a → 0 < a' → (R a c G r ↔ R a' c G r)) ∨ (∀ a c c' G r, 0 < c → 0 < c' → (R a c G r ↔ R a c' G r)) ∨
      (∀ a c G G' r, 0 < G → 0 < G' → (R a c G r ↔ R a c G' r)) ∨ (∀ a c G r r', 0 < r → 0 < r' → (R a c G r ↔ R a c G r')))
    {κ κ' : ℝ} (hk : 0 < κ) (hk' : 0 < κ') : R κ 1 1 1 ↔ R κ' 1 1 1 := by
  have hq : 0 < κ / κ' := by positivity
  have e : κ' * (κ / κ') = κ := by field_simp
  rcases h with h | h | h | h
  · exact h _ _ _ _ _ hk hk'
  · rw [h κ 1 (κ / κ') 1 1 one_pos hq, ← only_through_kappa hR hq one_pos one_pos (κ := κ')]
    rw [mul_one, sqrt_one, mul_one, e]
  · rw [h κ 1 1 ((κ / κ') ^ 2) 1 one_pos (by positivity), ← only_through_kappa hR one_pos (by positivity : 0 < (κ / κ') ^ 2) one_pos (κ := κ')]
    rw [mul_one, mul_one, sqrt_sq hq.le, e]
  · rw [h κ 1 1 1 ((κ / κ') ^ 2) one_pos (by positivity), ← only_through_kappa hR one_pos one_pos (by positivity : 0 < (κ / κ') ^ 2) (κ := κ')]
    rw [mul_one, one_mul, sqrt_sq hq.le, e]

/-- **An extra statement that fixes kappa is the answer itself in other words.** If only κ0 passes it, it says a0 = κ0 c sqrt(G rho) for all values. -/
theorem same_as_the_answer {R : ℝ → ℝ → ℝ → ℝ → Prop} (hR : UnitFree R) {κ0 : ℝ} (h : ∀ κ, 0 < κ → (R κ 1 1 1 ↔ κ = κ0))
    {a c G r : ℝ} (ha : 0 < a) (hc : 0 < c) (hG : 0 < G) (hr : 0 < r) : R a c G r ↔ a = κ0 * c * √(G * r) := by
  have hs : 0 < c * √(G * r) := by positivity
  have e : a = a / (c * √(G * r)) * c * √(G * r) := by field_simp
  have h1 : R a c G r ↔ a / (c * √(G * r)) = κ0 := by
    rw [← h _ (by positivity), ← only_through_kappa hR hc hG hr, ← e]
  rw [h1, div_eq_iff hs.ne', mul_assoc]

/-- the theory with such a statement: the kappas left over are exactly those that pass it -/
theorem with_statement (C : Consts) (f : Footing) (k : ℝ) {ρ : ℝ → ℝ} (hρ : RoundMatter ρ) {R : ℝ → ℝ → ℝ → ℝ → Prop} (hR : UnitFree R) (κ : ℝ) :
    (0 < κ ∧ (∃ W, Theory C f κ k ρ W) ∧ R (a0 C f κ) C.c C.G (rhoF C f)) ↔ 0 < κ ∧ R κ 1 1 1 := by
  have e : R (a0 C f κ) C.c C.G (rhoF C f) ↔ R κ 1 1 1 := only_through_kappa hR C.c_pos C.G_pos (rhoF_pos C f)
  rw [e]
  constructor
  · rintro ⟨h, -, h'⟩; exact ⟨h, h'⟩
  · rintro ⟨h, h'⟩
    obtain ⟨B, R', -, H⟩ := every_kappa C k (1, 0, 1, 0) hρ
    obtain ⟨W, -, -, hW⟩ := H f κ h; exact ⟨h, ⟨W, hW⟩, h'⟩

/-- **With a fifth quantity, a length, it links kappa to a second number** and fixes kappa only if that number is known. -/
theorem fifth_quantity {R : ℝ → ℝ → ℝ → ℝ → ℝ → Prop}
    (hR : ∀ l t m, 0 < l → 0 < t → 0 < m → ∀ a c G r L, R a c G r L ↔ R (l / t ^ 2 * a) (l / t * c) (l ^ 3 / (m * t ^ 2) * G) (m / l ^ 3 * r) (l * L))
    {κ c G r L : ℝ} (hc : 0 < c) (hG : 0 < G) (hr : 0 < r) :
    R (κ * c * √(G * r)) c G r L ↔ R κ 1 1 1 (L * √(G * r) / c) := by
  have hs : 0 < √(G * r) := by positivity
  have h2 : √(G * r) ^ 2 = G * r := sq_sqrt (by positivity)
  set t := √(G * r)
  rw [hR (t / c) t ((t / c) ^ 3 / r) (by positivity) hs (by positivity)]
  have e1 : t / c / t ^ 2 * (κ * c * t) = κ := by field_simp
  have e2 : t / c / t * c = 1 := by field_simp
  have e3 : (t / c) ^ 3 / ((t / c) ^ 3 / r * t ^ 2) * G = 1 := by rw [h2]; field_simp
  have e4 : (t / c) ^ 3 / r / (t / c) ^ 3 * r = 1 := by field_simp
  have e5 : t / c * L = L * t / c := by ring
  rw [e1, e2, e3, e4, e5]

/-- a condition that sees a0 only through field over a0, asked at every field strength (or at some), is met for every a0 or for none -/
theorem ratio_blind (r : ℝ → Prop) {al al' : ℝ} (ha : 0 < al) (ha' : 0 < al') :
    ((∀ g, 0 < g → r (g / al)) ↔ ∀ g, 0 < g → r (g / al')) ∧ ((∃ g, 0 < g ∧ r (g / al)) ↔ ∃ g, 0 < g ∧ r (g / al')) := by
  have key : ∀ {b b' g : ℝ}, 0 < b → 0 < b' → g * b / b' / b = g / b' := fun h h' => by field_simp
  refine ⟨⟨fun h g hg => ?_, fun h g hg => ?_⟩, ⟨fun ⟨g, hg, h⟩ => ⟨g * al' / al, by positivity, ?_⟩, fun ⟨g, hg, h⟩ => ⟨g * al / al', by positivity, ?_⟩⟩⟩
  · rw [← key ha ha']; exact h _ (by positivity)
  · rw [← key ha' ha]; exact h _ (by positivity)
  · rwa [key ha' ha]
  · rwa [key ha ha']

/-! ## 10. How kappa can be seen -/

/-- with the masses known, one pull gives a0 -/
theorem pull_gives_a0 {al al' y : ℝ} (ha : 0 < al) (ha' : 0 < al') (hy : 0 < y) (h : tot al y = tot al' y) : al = al' := by
  have h1 := tot_law ha hy.le; have h2 := tot_law ha' hy.le
  rw [h] at h1
  have : y * al = y * al' := by linarith
  exact mul_left_cancel₀ hy.ne' this

/-- a0 and all masses times s: all pulls times s -/
theorem pull_scales {al y s : ℝ} (hs : 0 < s) : tot (s * al) (s * y) = s * tot al y := by
  unfold tot
  rw [show (s * y) ^ 2 + 4 * (s * al) * (s * y) = s ^ 2 * (y ^ 2 + 4 * al * y) by ring, sqrt_mul (by positivity), sqrt_sq hs.le]; ring

/-- **Without the masses there is no lower limit.** If a pull g(r) comes from a mass that nowhere falls with r at a0, then at every smaller a0' the very same pull comes from
another mass that nowhere falls and is nowhere smaller: unseen matter can take the place of the law. `r^2 g^2/(g+a0)` is G times the mass inside r. -/
theorem hide_by_matter {g : ℝ → ℝ} (hg : ∀ r, 0 < r → 0 < g r) {al al' : ℝ} (h0 : 0 ≤ al') (hle : al' ≤ al)
    (h : MonotoneOn (fun r => r ^ 2 * (g r ^ 2 / (g r + al))) (Ioi 0)) :
    MonotoneOn (fun r => r ^ 2 * (g r ^ 2 / (g r + al'))) (Ioi 0) ∧ ∀ r, 0 < r → r ^ 2 * (g r ^ 2 / (g r + al)) ≤ r ^ 2 * (g r ^ 2 / (g r + al')) := by
  have p : ∀ {G : ℝ}, 0 < G → 0 < G + al' ∧ 0 < G + al := fun hG => ⟨by linarith, by linarith⟩
  refine ⟨fun r hr s hs hrs => ?_, fun r hr => ?_⟩
  · have hr : (0:ℝ) < r := hr
    have hs : (0:ℝ) < s := hs
    have g1 := hg r hr; have g2 := hg s hs
    have p1 := p g1; have p2 := p g2
    have e : ∀ u G : ℝ, 0 < G → u ^ 2 * (G ^ 2 / (G + al')) = u ^ 2 * (G ^ 2 / (G + al)) * ((G + al) / (G + al')) := fun u G hG => by
      have h1 := (p hG).1.ne'; have h2 := (p hG).2.ne'
      field_simp
    dsimp only
    rcases le_total (g r) (g s) with hc | hc
    · have h1 : g r ^ 2 / (g r + al') ≤ g s ^ 2 / (g s + al') := by
        rw [div_le_div_iff₀ p1.1 p2.1]
        nlinarith [mul_nonneg (mul_nonneg g1.le g2.le) (sub_nonneg.2 hc), mul_nonneg h0 (mul_nonneg (sub_nonneg.2 hc) (add_pos g1 g2).le)]
      have h2 : r ^ 2 ≤ s ^ 2 := pow_le_pow_left₀ hr.le hrs 2
      exact mul_le_mul h2 h1 (div_nonneg (sq_nonneg _) p1.1.le) (sq_nonneg _)
    · rw [e r _ g1, e s _ g2]
      have h1 : (g r + al) / (g r + al') ≤ (g s + al) / (g s + al') := by
        rw [div_le_div_iff₀ p1.1 p2.1]; nlinarith [mul_nonneg (sub_nonneg.2 hc) (sub_nonneg.2 hle)]
      exact mul_le_mul (h hr hs hrs) h1 (div_nonneg p1.2.le p1.1.le) (mul_nonneg (sq_nonneg s) (div_nonneg (sq_nonneg _) p2.2.le))
  · have p1 := p (hg r hr)
    exact mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_left (sq_nonneg _) p1.1 (by linarith)) (sq_nonneg _)

/-! ## 11. Two offers from the sister routes SBV and REL -/

/-- what a vacuum variable q with energy e(q) weighs (Volovik's sense; SBV) -/
def weight (e : ℝ → ℝ) (q : ℝ) : ℝ := e q - q * deriv e q

lemma weight_add (e : ℝ → ℝ) (K q : ℝ) : weight (fun x => e x + K) q = weight e q + K := by
  unfold weight; rw [deriv_add_const]; ring

/-- a rule that settles q by looking at the slope of the energy only (edge, critical point, given potential, ...): an added constant moves the weight one for one -/
theorem slope_rule_shifts (N : (ℝ → ℝ) → ℝ → Prop) (e : ℝ → ℝ) (K q : ℝ) : N (deriv fun x => e x + K) q ↔ N (deriv e) q := by
  have : (deriv fun x => e x + K) = deriv e := by funext x; exact deriv_add_const K
  rw [this]

/-- balance (total pressure zero, the second sector's P does not depend on q): the weight is P for every energy function and every added constant, so kappa^2 = 4 pi -/
theorem balance_rule (e : ℝ → ℝ) {K q P κ : ℝ} (hP : 0 < P) (b : -weight (fun x => e x + K) q + P = 0)
    (h : κ ^ 2 = 4 * π * P / weight (fun x => e x + K) q) : κ ^ 2 = 4 * π := by
  rw [show weight (fun x => e x + K) q = P by linarith] at h; rw [h]; field_simp

/-- **But balance is not the only rule that cancels a constant.** For every kappa > 0 the rule "the weight is 4 pi/kappa^2 times P" can be met whatever constant is added.
So the choice "shifted by a constant, or kappa^2 = 4 pi" is NOT a theorem: a third kind of rule exists, and it carries one free number, which is kappa again. -/
theorem third_kind {κ P : ℝ} (hk : 0 < κ) (hP : 0 < P) : ∃ e : ℝ → ℝ, ∀ K : ℝ, ∃ q : ℝ,
    weight (fun x => e x + K) q = 4 * π / κ ^ 2 * P ∧ κ ^ 2 = 4 * π * P / weight (fun x => e x + K) q := by
  have hp := pi_pos
  refine ⟨fun x => x ^ 3, fun K => ?_⟩
  have hs : Function.Surjective fun x : ℝ => x ^ 3 := by
    intro y
    rcases le_total 0 y with h | h
    · exact ⟨y ^ (1 / 3 : ℝ), by dsimp only; rw [← rpow_natCast, ← rpow_mul h]; norm_num⟩
    · refine ⟨-((-y) ^ (1 / 3 : ℝ)), ?_⟩
      have : ((-y) ^ (1 / 3 : ℝ)) ^ 3 = -y := by rw [← rpow_natCast, ← rpow_mul (by linarith)]; norm_num
      dsimp only; rw [Odd.neg_pow (by decide), this, neg_neg]
  obtain ⟨q, hq⟩ := hs ((K - 4 * π / κ ^ 2 * P) / 2)
  have e : weight (fun x => x ^ 3 + K) q = 4 * π / κ ^ 2 * P := by
    rw [weight_add (fun x : ℝ => x ^ 3)]
    have d : deriv (fun x : ℝ => x ^ 3) q = 3 * q ^ 2 := by simpa using (hasDerivAt_pow 3 q).deriv
    unfold weight; rw [d]; dsimp only at hq ⊢; linear_combination -2 * hq
  exact ⟨q, e, by rw [e]; field_simp⟩

/-- **No trigger in even space.** Whatever a trigger T reads off the expanding universe, the universes of the theory in which it goes off are the same for every a0.
So the adopted action marks no value of c H/a0 on an even background, neither of order one nor any other. -/
theorem no_trigger (C : Consts) (T : Bg → Prop) {al al' : ℝ} (ha : 0 < al) (ha' : 0 < al') :
    {B | BgEqs C al B ∧ T B} = {B | BgEqs C al' B ∧ T B} :=
  Set.ext fun _ => ⟨fun h => ⟨bg_blind ha ha' h.1, h.2⟩, fun h => ⟨bg_blind ha' ha h.1, h.2⟩⟩

/-! ## 12. Altered copies, each proved false: what the theorem needs -/

/-- altered law: some energy s a0^2 left at zero pull. Then one expanding universe cannot serve two values of a0. The adopted law has none (`law_off`). -/
theorem altered_offset {H ρ s G al al' : ℝ} (hG : 0 < G) (hs : s ≠ 0) (ha : 0 < al) (ha' : 0 < al')
    (h : 3 * H ^ 2 = 8 * π * G * (ρ + s * al ^ 2)) (h' : 3 * H ^ 2 = 8 * π * G * (ρ + s * al' ^ 2)) : al = al' := by
  have hp : 8 * π * G ≠ 0 := by have := pi_pos; positivity
  have h1 := mul_left_cancel₀ hp (h.symm.trans h')
  have h2 : al ^ 2 = al' ^ 2 := mul_left_cancel₀ hs (by linarith)
  exact (pow_left_inj₀ ha.le ha'.le two_ne_zero).1 h2

/-- altered range: kappa = 0 has no world at all -/
theorem altered_zero (C : Consts) (f : Footing) (k : ℝ) (ρ : ℝ → ℝ) : ¬ ∃ W, Theory C f 0 k ρ W := by
  rintro ⟨W, h⟩
  have := h.body.sub 0
  simp [a0] at this
  exact absurd this (not_lt.2 (norm_nonneg _))

/-- altered matter: with a negative density there is no sheet of the kind asked for -/
theorem altered_matter (C : Consts) (al : ℝ) (Z : Sheet) (h : ∀ z, Z.rs z < 0) : ¬ SheetEqs C al Z :=
  fun H => absurd (H.nonneg 0) (not_le.2 (h 0))

/-- altered class: without freedom of units a statement that names a0 alone can pick one kappa (here in units with c = G = rho = 1) -/
theorem altered_units : ∃ R : ℝ → ℝ → ℝ → ℝ → Prop, (∀ a c G r r', R a c G r ↔ R a c G r') ∧ R 1 1 1 1 ∧ ¬ R 2 1 1 1 :=
  ⟨fun a _ _ _ => a = 1, fun _ _ _ _ _ => Iff.rfl, rfl, by norm_num⟩

/-- altered direction: a LARGER a0 cannot always be hidden by matter. A pull like that of a point mass would need negative matter. -/
theorem altered_hide : ∃ g : ℝ → ℝ, (∀ r, 0 < r → 0 < g r) ∧ MonotoneOn (fun r => r ^ 2 * (g r ^ 2 / (g r + 0))) (Ioi 0) ∧
    ¬ MonotoneOn (fun r => r ^ 2 * (g r ^ 2 / (g r + 1))) (Ioi 0) := by
  refine ⟨fun r => 1 / r ^ 2, fun r hr => by positivity, fun r hr s hs _ => le_of_eq ?_, fun h => ?_⟩
  · have hr : (0:ℝ) < r := hr
    have hs : (0:ℝ) < s := hs
    dsimp only; field_simp; ring
  · have := h (show (1:ℝ) ∈ Ioi 0 by norm_num) (show (2:ℝ) ∈ Ioi 0 by norm_num) (by norm_num)
    norm_num at this

end IND

#print axioms IND.linear_global
#print axioms IND.linear_halfline
#print axioms IND.even_space_no_pull
#print axioms IND.bg_blind
#print axioms IND.background
#print axioms IND.growth_blind
#print axioms IND.growth
#print axioms IND.body
#print axioms IND.sheet
#print axioms IND.health
#print axioms IND.every_kappa
#print axioms IND.no_consequence
#print axioms IND.half_undecided
#print axioms IND.one_world_one_kappa
#print axioms IND.some_matter
#print axioms IND.not_vacuous
#print axioms IND.with_V
#print axioms IND.with_H
#print axioms IND.extras_differ
#print axioms IND.only_through_kappa
#print axioms IND.must_name_all_four
#print axioms IND.same_as_the_answer
#print axioms IND.with_statement
#print axioms IND.fifth_quantity
#print axioms IND.ratio_blind
#print axioms IND.pull_gives_a0
#print axioms IND.pull_scales
#print axioms IND.hide_by_matter
#print axioms IND.slope_rule_shifts
#print axioms IND.balance_rule
#print axioms IND.third_kind
#print axioms IND.no_trigger
#print axioms IND.altered_offset
#print axioms IND.altered_zero
#print axioms IND.altered_matter
#print axioms IND.altered_units
#print axioms IND.altered_hide
