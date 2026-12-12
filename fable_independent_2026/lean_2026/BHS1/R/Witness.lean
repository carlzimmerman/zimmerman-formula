import BHS1.Stationary
import BHS1.H.Stationary
import BHS1.R.Stationary
import BHS1.RH.Interior
import BHS1.Reduced
import BHS1.H.Bifurcation

/-!
# BHS1 A11: the record's variation class is the zero class; the repaired class has content

Criteria: `closure_2026_12_10/BHS1_black_hole_solution/FROZEN_CRITERIA_A11.md`.

* V: every field of a `BHS1.A7.VarOK` or `BHS1H.A7.VarOK` variation is identically zero (the four smoothness fields
  ask `ContDiff ℝ ⊤`, the analytic level in the pinned Mathlib; `hKD` keeps the support off the origin, where
  sin(theta) = 0); the cited premise `HilbertIntegrated` of each copy then holds for the zero functional and for a
  point-evaluation functional (record answer first given by HIL1 and NVA1; re-proved here on the lane's files).
* W: the repaired classes `BHS1R.A7.VarOK` (between the horizons) and `BHS1RH.A7.VarOK` (r > 0, f < 1) contain
  variations whose metric entry (0,0) and clock are non-zero at a chosen point; the repaired premise rejects the
  evaluation functional; one explicit tuple meets every hypothesis of the repaired main theorems at once.
* S: witnesses for the other hypothesis-shaped definitions of A4-A10.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
open scoped ContDiff

namespace BHS1.A11

open BHS1.A5 BHS1.A6

/-! ## V: the record's classes -/

/-- a function at the analytic level with support in a set that misses the origin's angle line is zero. -/
theorem analytic_field_zero {K : Set X} {f : X → ℝ} (hf : ContDiff ℝ ⊤ f) (hs : tsupport f ⊆ K)
    (h0 : (0 : X) ∉ K) (x : X) : f x = 0 := by
  have ha : AnalyticOnNhd ℝ f Set.univ := hf.analyticOnNhd
  have hev : f =ᶠ[nhds (0 : X)] 0 :=
    notMem_tsupport_iff_eventuallyEq.mp fun h' => h0 (hs h')
  exact ha.eqOn_zero_of_preconnected_of_eventuallyEq_zero isPreconnected_univ (Set.mem_univ 0) hev
    (Set.mem_univ x)

theorem zero_notin_D6 {U : Set ℝ} {K : Set X} (hKD : K ⊆ D6 U) : (0 : X) ∉ K := fun hk => by
  have h2 := (hKD hk).2
  simp at h2

/-- V1: the record's A7 class (between the horizons) is the zero variation. -/
theorem old_varOK_zero {M Lam : ℝ} {δ : BHS1.A7.Var} {K : Set X} (h : BHS1.A7.VarOK M Lam δ K) :
    (∀ a b x, δ.G a b x = 0) ∧ (∀ x, δ.T x = 0) ∧ (∀ c x, δ.P c x = 0) ∧ ∀ x, δ.lam x = 0 :=
  have h0 := zero_notin_D6 h.hKD
  ⟨fun a b x => analytic_field_zero (h.cG a b) (h.sG a b) h0 x, fun x => analytic_field_zero h.cT h.sT h0 x,
    fun c x => analytic_field_zero (h.cP c) (h.sP c) h0 x, fun x => analytic_field_zero h.cl h.sl h0 x⟩

/-- V2: the record's A9 copy (wide domain) is the zero variation. -/
theorem oldH_varOK_zero {M Lam : ℝ} {δ : BHS1H.A7.Var} {K : Set BHS1H.A5.X} (h : BHS1H.A7.VarOK M Lam δ K) :
    (∀ a b x, δ.G a b x = 0) ∧ (∀ x, δ.T x = 0) ∧ (∀ c x, δ.P c x = 0) ∧ ∀ x, δ.lam x = 0 := by
  have h0 : (0 : BHS1H.A5.X) ∉ K := fun hk => by
    have h2 := (h.hKD hk).2
    simp at h2
  exact ⟨fun a b x => analytic_field_zero (h.cG a b) (h.sG a b) h0 x, fun x => analytic_field_zero h.cT h.sT h0 x,
    fun c x => analytic_field_zero (h.cP c) (h.sP c) h0 x, fun x => analytic_field_zero h.cl h.sl h0 x⟩

/-- V3: the record's premise holds for the zero functional and for a point evaluation of the variation. -/
theorem old_premise_zero (s M Lam K : ℝ) (x0 : X) :
    BHS1.A7.HilbertIntegrated s M Lam K (fun _ => 0) ∧
      BHS1.A7.HilbertIntegrated s M Lam K (fun δ => δ.G 0 0 x0) := by
  constructor <;>
  · intro δ Kset hok _
    have hz := (old_varOK_zero hok).1
    simp [hz]

theorem oldH_premise_zero (s M Lam K : ℝ) (x0 : BHS1H.A5.X) :
    BHS1H.A7.HilbertIntegrated s M Lam K (fun _ => 0) ∧
      BHS1H.A7.HilbertIntegrated s M Lam K (fun δ => δ.G 0 0 x0) := by
  constructor <;>
  · intro δ Kset hok _
    have hz := (oldH_varOK_zero hok).1
    simp [hz]

/-! ## W: the repaired classes have content -/

/-- the variation used as witness: the bump f on the (0,0) metric entry and on the clock, P = 0, lambda = 0. -/
def wvar (f : X → ℝ) : BHS1R.A7.Var where
  G := fun a b => if a = 0 ∧ b = 0 then f else 0
  T := f
  P := fun _ => 0
  lam := 0

def wvarH (f : BHS1H.A5.X → ℝ) : BHS1RH.A7.Var where
  G := fun a b => if a = 0 ∧ b = 0 then f else 0
  T := f
  P := fun _ => 0
  lam := 0

theorem wvar_symm (f : X → ℝ) : ∀ a b x, (wvar f).G a b x = (wvar f).G b a x := by
  intro a b x; simp only [wvar, and_comm]

theorem wvarH_symm (f : BHS1H.A5.X → ℝ) : ∀ a b x, (wvarH f).G a b x = (wvarH f).G b a x := by
  intro a b x; simp only [wvarH, and_comm]

/-- W1: between the horizons, at every point of the chart domain there is a repaired-admissible variation whose
metric entry (0,0) and clock are both 1 there. -/
theorem varOK_nonvacuous {M Lam : ℝ} {x0 : X} (hx0 : x0 ∈ D6 (US M Lam)) :
    ∃ (δ : BHS1R.A7.Var) (K : Set X), BHS1R.A7.VarOK M Lam δ K ∧ (∀ a b x, δ.G a b x = δ.G b a x) ∧
      δ.G 0 0 x0 = 1 ∧ δ.T x0 = 1 := by
  obtain ⟨f, hfs, hfc, hfd, -, hf1⟩ :=
    exists_contDiff_tsupport_subset (n := ⊤) ((isOpen_D6 isOpen_US).mem_nhds hx0)
  refine ⟨wvar f, tsupport f, ⟨?_, hfd, fun _ => contDiff_const, contDiff_const, hfc.isCompact, hfs, ?_,
    subset_rfl, ?_, ?_⟩, wvar_symm f, by simp [wvar, hf1], hf1⟩
  · intro a b; simp only [wvar]; split_ifs
    · exact hfd
    · exact contDiff_const
  · intro a b; simp only [wvar]; split_ifs
    · exact subset_rfl
    · simp
  · intro c; simp [wvar]
  · simp [wvar]

/-- W2: the same on the wide domain r > 0, f < 1 (through the horizon). -/
theorem varOK_nonvacuous_wide {M Lam : ℝ} {x0 : BHS1H.A5.X} (hx0 : x0 ∈ BHS1H.A6.D6 (BHS1H.A5.US M Lam)) :
    ∃ (δ : BHS1RH.A7.Var) (K : Set BHS1H.A5.X), BHS1RH.A7.VarOK M Lam δ K ∧
      (∀ a b x, δ.G a b x = δ.G b a x) ∧ δ.G 0 0 x0 = 1 ∧ δ.T x0 = 1 := by
  obtain ⟨f, hfs, hfc, hfd, -, hf1⟩ :=
    exists_contDiff_tsupport_subset (n := ⊤) ((BHS1H.A6.isOpen_D6 BHS1H.A5.isOpen_US).mem_nhds hx0)
  refine ⟨wvarH f, tsupport f, ⟨?_, hfd, fun _ => contDiff_const, contDiff_const, hfc.isCompact, hfs, ?_,
    subset_rfl, ?_, ?_⟩, wvarH_symm f, by simp [wvarH, hf1], hf1⟩
  · intro a b; simp only [wvarH]; split_ifs
    · exact hfd
    · exact contDiff_const
  · intro a b; simp only [wvarH]; split_ifs
    · exact subset_rfl
    · simp
  · intro c; simp [wvarH]
  · simp [wvarH]

/-- the chart points: r = 4 (between the horizons, M = 1, Lam = 0); r = 2 (horizon) and r = 1 (inside) on the
wide domain; theta = pi/2. -/
def pt (r : ℝ) : X := ![0, r, Real.pi / 2, 0]

/-- W3: (0, 4, pi/2, 0) lies in the chart domain between the horizons for M = 1, Lam = 0. -/
theorem chart_point : pt 4 ∈ D6 (US 1 0) := by
  refine ⟨?_, ?_⟩
  · simp only [pt, US, fS, Set.mem_setOf_eq, Matrix.cons_val_one, Matrix.head_cons]; norm_num
  · simp [pt]

theorem horizon_point : pt 2 ∈ BHS1H.A6.D6 (BHS1H.A5.US 1 0) ∧ BHS1H.A5.fS 1 0 2 = 0 := by
  refine ⟨⟨?_, ?_⟩, by norm_num [BHS1H.A5.fS]⟩
  · simp only [pt, BHS1H.A5.US, BHS1H.A5.fS, Set.mem_setOf_eq, Matrix.cons_val_one, Matrix.head_cons]; norm_num
  · simp [pt]

theorem interior_point : pt 1 ∈ BHS1H.A6.D6 (BHS1H.A5.US 1 0) ∧ BHS1H.A5.fS 1 0 1 < 0 := by
  refine ⟨⟨?_, ?_⟩, by norm_num [BHS1H.A5.fS]⟩
  · simp only [pt, BHS1H.A5.US, BHS1H.A5.fS, Set.mem_setOf_eq, Matrix.cons_val_one, Matrix.head_cons]; norm_num
  · simp [pt]

/-- the right side of the repaired premise vanishes on the hole for every repaired-admissible variation. -/
theorem rhs_zero {s M Lam K : ℝ} (hs : s ^ 2 = 1) {δ : BHS1R.A7.Var} {Kset : Set X}
    (hok : BHS1R.A7.VarOK M Lam δ Kset) :
    (∫ x, ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) * δ.G m n x) = 0 := by
  have : (fun x => ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) * δ.G m n x) =
      fun _ => 0 := by
    funext x
    by_cases hxD : x ∈ D6 (US M Lam)
    · simp [sds_einstein hs (D6_sub hxD)]
    · have hxK : x ∉ Kset := fun h => hxD (hok.hKD h)
      simp [(BHS1R.A7.ev_zero (hok.sG _ _) hxK).self_of_nhds]
  simp [this]

/-- the repaired premise holds for the zero functional on the hole (Ein = 0 there): a functional exists. -/
theorem new_premise_zero {s M Lam K : ℝ} (hs : s ^ 2 = 1) :
    BHS1R.A7.HilbertIntegrated s M Lam K (fun _ => 0) := by
  intro δ Kset hok _
  rw [rhs_zero hs hok]

/-- W4: the repaired premise rejects the evaluation functional that the record's premise accepts (V3). -/
theorem new_premise_rejects_eval (K : ℝ) :
    ¬ BHS1R.A7.HilbertIntegrated 1 1 0 K (fun δ => δ.G 0 0 (pt 4)) := by
  intro hH
  obtain ⟨δ, Kset, hok, hsym, hG, -⟩ := varOK_nonvacuous chart_point
  have h := hH δ Kset hok hsym
  rw [rhs_zero (by norm_num) hok] at h
  have h' : δ.G 0 0 (pt 4) = 0 := h
  rw [hG] at h'
  exact one_ne_zero h'

/-- W5 (joint inhabitation, GCW1 method): one explicit tuple meets every hypothesis of the repaired A7 main theorem
`BHS1R.A7.stealth_action_stationary` at once (s = 1, M = 1, Lam = 0, W = F = 0, the zero functional, the W1
variation), and its conclusion then speaks about a variation whose metric entry and clock are 1 at (0, 4, pi/2, 0). -/
theorem a7r_hypotheses_inhabited (mu gam K' : ℝ) :
    ∃ (δ : BHS1R.A7.Var) (Kset : Set X) (dSgrav : BHS1R.A7.Var → ℝ),
      (1 : ℝ) ^ 2 = 1 ∧ Continuous (fun _ : ℝ => (0 : ℝ)) ∧ HasDerivAt (fun _ : ℝ => (0 : ℝ)) 0 0 ∧
      BHS1R.A7.HilbertIntegrated 1 1 0 K' dSgrav ∧ BHS1R.A7.VarOK 1 0 δ Kset ∧
      (∀ a b x, δ.G a b x = δ.G b a x) ∧ δ.G 0 0 (pt 4) = 1 ∧ δ.T (pt 4) = 1 ∧
      deriv (fun ε => ∫ x, BHS1R.A7.Phi mu gam K' (fun _ => 0) (fun _ => 0) (vS 1 1 0) δ (ε, x)) 0 = 0 := by
  obtain ⟨δ, Kset, hok, hsym, hG, hT⟩ := varOK_nonvacuous chart_point
  have hH : BHS1R.A7.HilbertIntegrated 1 1 0 K' (fun _ => 0) := new_premise_zero (by norm_num)
  have hc : Continuous (fun _ : ℝ => (0 : ℝ)) := continuous_const
  have hd : HasDerivAt (fun _ : ℝ => (0 : ℝ)) 0 0 := hasDerivAt_const 0 0
  have main := BHS1R.A7.stealth_action_stationary (gam := gam) (dF0 := 0) (s := 1) (M := 1) (Lam := 0)
    (by norm_num) mu K' hc hc hd rfl hd rfl (fun _ => 0) hH hok hsym
  refine ⟨δ, Kset, fun _ => 0, by norm_num, hc, hd, hH, hok, hsym, hG, hT, ?_⟩
  simpa using main.2.2

/-- the same for the repaired A9 theorem on the wide domain, at the horizon point (0, 2, pi/2, 0). -/
theorem a9r_hypotheses_inhabited (mu gam K' : ℝ) :
    ∃ (δ : BHS1RH.A7.Var) (Kset : Set BHS1H.A5.X) (dSgrav : BHS1RH.A7.Var → ℝ),
      BHS1RH.A7.HilbertIntegrated 1 1 0 K' dSgrav ∧ BHS1RH.A7.VarOK 1 0 δ Kset ∧
      (∀ a b x, δ.G a b x = δ.G b a x) ∧ δ.G 0 0 (pt 2) = 1 ∧ δ.T (pt 2) = 1 ∧
      dSgrav δ + deriv (fun ε => ∫ x, BHS1RH.A7.Phi mu gam K' (fun _ => 0) (fun _ => 0)
        (BHS1H.A5.vS 1 1 0) δ (ε, x)) 0 = 0 := by
  obtain ⟨δ, Kset, hok, hsym, hG, hT⟩ := varOK_nonvacuous_wide horizon_point.1
  have hH : BHS1RH.A7.HilbertIntegrated 1 1 0 K' (fun _ => 0) := by
    intro δ' Kset' hok' _
    have : (fun x => ∑ m, ∑ n, BHS1H.A6.Sg (BHS1H.A6.j0 (BHS1H.A5.vS 1 1 0) x).G *
        BHS1H.A5.Ein (BHS1H.A5.vS 1 1 0) 0 m n x / (4 * K') * δ'.G m n x) = fun _ => 0 := by
      funext x
      by_cases hxD : x ∈ BHS1H.A6.D6 (BHS1H.A5.US 1 0)
      · simp [BHS1H.A5.sds_einstein (s := 1) (by norm_num) (BHS1H.A6.D6_sub hxD)]
      · have hxK : x ∉ Kset' := fun h => hxD (hok'.hKD h)
        simp [(BHS1RH.A7.ev_zero (hok'.sG _ _) hxK).self_of_nhds]
    simp [this]
  have hc : Continuous (fun _ : ℝ => (0 : ℝ)) := continuous_const
  have hd : HasDerivAt (fun _ : ℝ => (0 : ℝ)) 0 0 := hasDerivAt_const 0 0
  exact ⟨δ, Kset, fun _ => 0, hH, hok, hsym, hG, hT,
    BHS1RH.A9.stationary_on_wide_domain (gam := gam) (dF0 := 0) (s := 1) (M := 1) (Lam := 0)
      (by norm_num) mu hc hc hd rfl hd rfl (fun _ => 0) hH hok hsym⟩

/-! ## S: the other hypothesis-shaped definitions of A4-A10 are inhabited -/

/-- S1: A6's premise `HilbertVariation` has a member (ELgrav := its right side). -/
theorem hilbertVariation_inhabited (s M Lam K : ℝ) : ∃ ELgrav, HilbertVariation s M Lam K ELgrav :=
  ⟨fun m n x => Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K), fun _ _ _ _ => rfl⟩

/-- S2: A5's premise `CovariantELForm` holds with SolvesA := True ... -/
theorem covariantELForm_inhabited (s M Lam mu gam K : ℝ) (W F dF dW : ℝ → ℝ) (e : Fin 4 → X → ℝ) :
    CovariantELForm s M Lam mu gam K W F dF dW e True := fun _ => trivial

/-- S2': ... and fails with SolvesA := False on the hole, so it is not trivially true for every SolvesA. -/
theorem covariantELForm_false_fails {s M Lam : ℝ} (hs : s ^ 2 = 1) (mu gam K : ℝ) (hK : K ≠ 0)
    (W F dF dW : ℝ → ℝ) (hW0 : W 0 = 0) (hF0 : F 0 = 0) (hdW0 : dW 0 = 0) (e : Fin 4 → X → ℝ) :
    ¬ CovariantELForm s M Lam mu gam K W F dF dW e False := fun h =>
  stealth_solves_A_covariant hs mu gam K hK W F dF dW hW0 hF0 hdW0 e h

/-- S3: A4's premise `PalaisStaticSpherical` has a member. -/
theorem palais_inhabited (K Lam mu gam : ℝ) (W F : ℝ → ℝ) :
    BHS1.A4.PalaisStaticSpherical K Lam mu gam W F (fun _ _ _ _ _ => True) := fun _ _ _ _ _ _ => trivial

/-- S4: A4's domain predicate has a member (M = 1, Lam = 0, r = 4). -/
theorem dom_inhabited : BHS1.A4.Dom 1 0 4 := by
  unfold BHS1.A4.Dom BHS1.A4.f; norm_num

/-- S5: A10's hypotheses (0 < M, 2M < r) are met (M = 1, r = 4), and the Kruskal identity applies there. -/
theorem a10_instance :
    BHS1H.A10.Uk 1 0 4 * BHS1H.A10.Vk 1 0 4 = -((4 / (2 * 1) - 1) * Real.exp (4 / (2 * 1))) :=
  BHS1H.A10.kruskal_UV one_pos 0 (by norm_num)

/-- S1H, S2H: the same premises in the wide-domain copies (A9) are inhabited. -/
theorem hilbertVariationH_inhabited (s M Lam K : ℝ) : ∃ ELgrav, BHS1H.A6.HilbertVariation s M Lam K ELgrav :=
  ⟨fun m n x => BHS1H.A6.Sg (BHS1H.A6.j0 (BHS1H.A5.vS s M Lam) x).G * BHS1H.A5.Ein (BHS1H.A5.vS s M Lam) Lam m n x /
    (4 * K), fun _ _ _ _ => rfl⟩

theorem covariantELFormH_inhabited (s M Lam mu gam K : ℝ) (W F dF dW : ℝ → ℝ) (e : Fin 4 → BHS1H.A5.X → ℝ) :
    BHS1H.A5.CovariantELForm s M Lam mu gam K W F dF dW e True := fun _ => trivial

end BHS1.A11
end
