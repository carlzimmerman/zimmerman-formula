import GRD1_Statement
import Mathlib.Analysis.SpecialFunctions.PolarCoord
import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace

/-! GRD1, target 2, first file: the change of variables. The cylinder R < X, |z| < Z is the image of (R, z, theta) and (R, -z, theta) with weight R. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PS

/-- the open cylinder -/
def Cy (X Z : ℝ) : Set Space := {x | √(x 0 ^ 2 + x 1 ^ 2) < X ∧ |x 2| < Z}
/-- the point with coordinates a, b, c -/
def pt (a b c : ℝ) : Space := !₂[a, b, c]
/-- angles -/
def ang : Measure ℝ := volume.restrict (Ioo (-Real.pi) Real.pi)
/-- (R, z, theta) in space; s = 1 above the plane, s = -1 below -/
def Ps (s : ℝ) (q : (ℝ × ℝ) × ℝ) : Space := pt (q.1.1 * Real.cos q.2) (q.1.1 * Real.sin q.2) (s * q.1.2)
/-- R dR dz dtheta -/
def nu (X Z : ℝ) : Measure ((ℝ × ℝ) × ℝ) := (mu X Z).prod ang

@[simp] theorem pt0 (a b c : ℝ) : pt a b c 0 = a := rfl
@[simp] theorem pt1 (a b c : ℝ) : pt a b c 1 = b := rfl
@[simp] theorem pt2 (a b c : ℝ) : pt a b c 2 = c := rfl

theorem continuous_pt : Continuous fun q : ℝ × ℝ × ℝ => pt q.1 q.2.1 q.2.2 := by
  refine (PiLp.continuous_toLp 2 (fun _ : Fin 3 => ℝ)).comp (continuous_pi fun i => ?_)
  fin_cases i
  · exact continuous_fst
  · exact continuous_fst.comp continuous_snd
  · exact continuous_snd.comp continuous_snd

theorem continuous_Ps (s : ℝ) : Continuous (Ps s) := by
  have h : Continuous fun q : (ℝ × ℝ) × ℝ => (q.1.1 * Real.cos q.2, q.1.1 * Real.sin q.2, s * q.1.2) := by fun_prop
  exact continuous_pt.comp h

theorem continuous_coord (i : Fin 3) : Continuous fun x : Space => x i := by fun_prop

theorem isOpen_Cy (X Z : ℝ) : IsOpen (Cy X Z) := by
  have h0 := continuous_coord 0; have h1 := continuous_coord 1; have h2 := continuous_coord 2
  have c1 : Continuous fun x : Space => √(x 0 ^ 2 + x 1 ^ 2) := by fun_prop
  have c2 : Continuous fun x : Space => |x 2| := by fun_prop
  exact (isOpen_lt c1 continuous_const).inter (isOpen_lt c2 continuous_const)

theorem measurableSet_Cy (X Z : ℝ) : MeasurableSet (Cy X Z) := (isOpen_Cy X Z).measurableSet

instance (X : ℝ) : SFinite (muR X) := by unfold muR; infer_instance
instance (X Z : ℝ) : SFinite (mu X Z) := by unfold mu; infer_instance
instance : IsFiniteMeasure ang := by unfold ang; infer_instance

/-- space is z times the plane -/
theorem mp_coord : MeasurePreserving (fun x : Space => (x 2, (x 0, x 1))) volume volume := by
  have h1 := PiLp.volume_preserving_ofLp (Fin 3)
  have h2 := volume_preserving_piFinSuccAbove (fun _ : Fin 3 => ℝ) 2
  have h3 := (MeasurePreserving.id (volume : Measure ℝ)).prod (volume_preserving_finTwoArrow ℝ)
  exact (h3.comp h2).comp h1

theorem lintegral_space {F : Space → ENNReal} (hF : Measurable F) :
    ∫⁻ x, F x = ∫⁻ z : ℝ, ∫⁻ q : ℝ × ℝ, F (pt q.1 q.2 z) := by
  have hm : Measurable fun q : ℝ × (ℝ × ℝ) => F (pt q.2.1 q.2.2 q.1) := by
    refine hF.comp (Continuous.measurable ?_)
    have h : Continuous fun q : ℝ × (ℝ × ℝ) => (q.2.1, q.2.2, q.1) := by fun_prop
    exact continuous_pt.comp h
  have h := mp_coord.lintegral_comp hm
  rw [Measure.volume_eq_prod, lintegral_prod _ hm.aemeasurable] at h
  rw [← h]
  refine lintegral_congr fun x => ?_
  congr 1
  ext i; fin_cases i <;> rfl

theorem lintegral_plane {h : ℝ × ℝ → ENNReal} (hh : Measurable h) :
    ∫⁻ q, h q = ∫⁻ r in Ioi (0:ℝ), ENNReal.ofReal r * ∫⁻ t, h (r * Real.cos t, r * Real.sin t) ∂ang := by
  have hm : Measurable fun p : ℝ × ℝ => h (p.1 * Real.cos p.2, p.1 * Real.sin p.2) := hh.comp (by fun_prop)
  rw [← lintegral_comp_polarCoord_symm]
  change ∫⁻ p in Ioi (0:ℝ) ×ˢ Ioo (-Real.pi) Real.pi, ENNReal.ofReal p.1 * h (p.1 * Real.cos p.2, p.1 * Real.sin p.2) = _
  rw [Measure.volume_eq_prod, ← Measure.prod_restrict, lintegral_prod _ (by fun_prop)]
  refine lintegral_congr fun r => ?_
  have hmr : Measurable fun t : ℝ => h (r * Real.cos t, r * Real.sin t) := hh.comp (by fun_prop)
  exact lintegral_const_mul (ENNReal.ofReal r) hmr

theorem lintegral_symm {Z : ℝ} {k : ℝ → ENNReal} (hk : Measurable k) (hZ : 0 < Z) :
    ∫⁻ z in Ioo (-Z) Z, k z = ∫⁻ z in Ioo 0 Z, (k z + k (-z)) := by
  have h1 : ∫⁻ z in Ioo 0 Z, k (-z) = ∫⁻ z in Ioo (-Z) 0, k z := by
    have h := (Measure.measurePreserving_neg (volume : Measure ℝ)).setLIntegral_comp_preimage
      (measurableSet_Ioo (a := -Z) (b := 0)) hk
    rw [← h]
    congr 2
    ext z; simp only [mem_preimage, mem_Ioo]; constructor <;> rintro ⟨a, b⟩ <;> constructor <;> linarith
  have h2 : ∫⁻ z in Ioo (-Z) 0, k z = ∫⁻ z in Ioc (-Z) 0, k z := setLIntegral_congr Ioo_ae_eq_Ioc
  rw [lintegral_add_left hk, h1, add_comm, h2,
    ← lintegral_union measurableSet_Ioo]
  · rw [Ioc_union_Ioo_eq_Ioo (by linarith) hZ]
  · rw [Set.disjoint_left]; rintro z ⟨_, h⟩ ⟨h', _⟩; linarith

theorem Ps_mem {X Z R z t s : ℝ} (hs : |s| = 1) (hR : 0 < R) :
    pt (R * Real.cos t) (R * Real.sin t) (s * z) ∈ Cy X Z ↔ R < X ∧ |z| < Z := by
  have e : √((R * Real.cos t) ^ 2 + (R * Real.sin t) ^ 2) = R := by
    rw [show (R * Real.cos t) ^ 2 + (R * Real.sin t) ^ 2 = R ^ 2 * (Real.sin t ^ 2 + Real.cos t ^ 2) by ring,
      Real.sin_sq_add_cos_sq, mul_one, Real.sqrt_sq hR.le]
  simp only [Cy, mem_ofPred_eq, pt0, pt1, pt2, e, abs_mul, hs, one_mul]

/-- the angle integral -/
def ka (F : Space → ENNReal) (R z : ℝ) : ENNReal := ∫⁻ t, F (pt (R * Real.cos t) (R * Real.sin t) z) ∂ang

theorem measurable_ka {F : Space → ENNReal} (hF : Measurable F) : Measurable fun p : ℝ × ℝ => ka F p.1 p.2 := by
  have hFs : Measurable fun q : (ℝ × ℝ) × ℝ => F (pt (q.1.1 * Real.cos q.2) (q.1.1 * Real.sin q.2) q.1.2) := by
    have := hF.comp (continuous_Ps 1).measurable
    simpa [Function.comp_def, Ps] using this
  exact hFs.lintegral_prod_right'

theorem measurable_ofReal_id : Measurable fun R : ℝ => ENNReal.ofReal R := ENNReal.measurable_ofReal

theorem lintegral_nu {X Z : ℝ} {F : Space → ENNReal} (hF : Measurable F) (s : ℝ) :
    ∫⁻ q, F (Ps s q) ∂nu X Z = ∫⁻ R in Ioo 0 X, ENNReal.ofReal R * ∫⁻ z in Ioo 0 Z, ka F R (s * z) := by
  have hsw : Measurable fun p : ℝ × ℝ => (p.1, s * p.2) := by fun_prop
  have hms : Measurable fun p : ℝ × ℝ => ka F p.1 (s * p.2) := (measurable_ka hF).comp hsw
  have h1 : Measurable fun q => F (Ps s q) := hF.comp (continuous_Ps s).measurable
  unfold nu mu muR
  rw [lintegral_prod _ h1.aemeasurable]
  change ∫⁻ p : ℝ × ℝ, ka F p.1 (s * p.2) ∂_ = _
  rw [lintegral_prod _ hms.aemeasurable, lintegral_withDensity_eq_lintegral_mul _ measurable_ofReal_id hms.lintegral_prod_right']
  rfl

theorem ka_indicator {X Z : ℝ} (F : Space → ENNReal) {R : ℝ} (hR : 0 < R) (z : ℝ) :
    ka ((Cy X Z).indicator F) R z = if R < X then (Ioo (-Z) Z).indicator (ka F R) z else 0 := by
  have hm : ∀ t, pt (R * Real.cos t) (R * Real.sin t) z ∈ Cy X Z ↔ R < X ∧ |z| < Z := fun t => by
    have := Ps_mem (X := X) (Z := Z) (z := z) (t := t) (s := 1) (by simp) hR
    rwa [one_mul] at this
  have h0 : ¬ (R < X ∧ |z| < Z) → ka ((Cy X Z).indicator F) R z = 0 := fun h => by
    unfold ka
    rw [lintegral_congr fun t => indicator_of_notMem (fun h' => h ((hm t).1 h')) F, lintegral_zero]
  by_cases h1 : R < X
  · by_cases h2 : |z| < Z
    · rw [ite_eq_left h1, indicator_of_mem (show z ∈ Ioo (-Z) Z from abs_lt.1 h2)]
      exact lintegral_congr fun t => indicator_of_mem ((hm t).2 ⟨h1, h2⟩) F
    · rw [ite_eq_left h1, indicator_of_notMem (show z ∉ Ioo (-Z) Z from fun h => h2 (abs_lt.2 h)), h0 fun h => h2 h.2]
  · rw [ite_eq_right h1, h0 fun h => h1 h.1]

theorem lintegral_space_ka {G : Space → ENNReal} (hG : Measurable G) :
    ∫⁻ x, G x = ∫⁻ R in Ioi (0:ℝ), ∫⁻ z : ℝ, ENNReal.ofReal R * ka G R z := by
  have hl : ∀ z : ℝ, ∫⁻ q : ℝ × ℝ, G (pt q.1 q.2 z) = ∫⁻ R in Ioi (0:ℝ), ENNReal.ofReal R * ka G R z := by
    intro z
    have h : Continuous fun q : ℝ × ℝ => (q.1, q.2, z) := by fun_prop
    have h' : Measurable fun q : ℝ × ℝ => G (pt q.1 q.2 z) := hG.comp (continuous_pt.comp h).measurable
    exact lintegral_plane h'
  have hsw : Measurable fun p : ℝ × ℝ => ENNReal.ofReal p.2 * ka G p.2 p.1 :=
    (measurable_ofReal_id.comp measurable_snd).mul ((measurable_ka hG).comp measurable_swap)
  have h2 : ∫⁻ z : ℝ, ∫⁻ R in Ioi (0:ℝ), ENNReal.ofReal R * ka G R z = ∫⁻ R in Ioi (0:ℝ), ∫⁻ z : ℝ, ENNReal.ofReal R * ka G R z :=
    lintegral_lintegral_swap (f := fun z R => ENNReal.ofReal R * ka G R z) hsw.aemeasurable
  rw [lintegral_space hG, lintegral_congr hl, h2]

theorem ka_layer {X Z : ℝ} {F : Space → ENNReal} (hF : Measurable F) {R : ℝ} (hR : 0 < R) :
    ∫⁻ z : ℝ, ENNReal.ofReal R * ka ((Cy X Z).indicator F) R z
      = (Iio X).indicator (fun R => ENNReal.ofReal R * ∫⁻ z in Ioo (-Z) Z, ka F R z) R := by
  have hk : Measurable (ka F R) := (measurable_ka hF).comp measurable_prodMk_left
  by_cases h1 : R < X
  · rw [indicator_of_mem (show R ∈ Iio X from h1), ← lintegral_indicator measurableSet_Ioo,
      ← lintegral_const_mul _ (hk.indicator measurableSet_Ioo)]
    exact lintegral_congr fun z => by rw [ka_indicator F hR z, ite_eq_left h1]
  · rw [indicator_of_notMem (show R ∉ Iio X from h1), ← lintegral_zero (μ := (volume : Measure ℝ))]
    exact lintegral_congr fun z => by rw [ka_indicator F hR z, ite_eq_right h1, mul_zero]

theorem lintegral_left {X Z : ℝ} {F : Space → ENNReal} (hF : Measurable F) :
    ∫⁻ x in Cy X Z, F x = ∫⁻ R in Ioo 0 X, ENNReal.ofReal R * ∫⁻ z in Ioo (-Z) Z, ka F R z := by
  rw [← lintegral_indicator (measurableSet_Cy X Z), lintegral_space_ka (hF.indicator (measurableSet_Cy X Z)),
    setLIntegral_congr_fun measurableSet_Ioi (fun R hR => ka_layer hF hR), lintegral_indicator measurableSet_Iio,
    Measure.restrict_restrict measurableSet_Iio, inter_comm, Ioi_inter_Iio]

theorem lintegral_Cy {X Z : ℝ} (hZ : 0 < Z) {F : Space → ENNReal} (hF : Measurable F) :
    ∫⁻ x in Cy X Z, F x = (∫⁻ q, F (Ps 1 q) ∂nu X Z) + ∫⁻ q, F (Ps (-1) q) ∂nu X Z := by
  have hk : ∀ R, Measurable (ka F R) := fun R => (measurable_ka hF).comp measurable_prodMk_left
  have hsw : Measurable fun p : ℝ × ℝ => (p.1, 1 * p.2) := by fun_prop
  have hms : Measurable fun p : ℝ × ℝ => ka F p.1 (1 * p.2) := (measurable_ka hF).comp hsw
  have hm1 : Measurable fun R : ℝ => ENNReal.ofReal R * ∫⁻ z in Ioo 0 Z, ka F R (1 * z) :=
    measurable_ofReal_id.mul hms.lintegral_prod_right'
  rw [lintegral_left hF, lintegral_nu hF, lintegral_nu hF, ← lintegral_add_left hm1]
  refine lintegral_congr fun R => ?_
  rw [lintegral_symm (hk R) hZ, lintegral_add_left (hk R), mul_add]
  simp only [one_mul, neg_one_mul]

/-- THE CHANGE OF VARIABLES -/
theorem restrict_Cy {X Z : ℝ} (hZ : 0 < Z) :
    volume.restrict (Cy X Z) = (nu X Z).map (Ps 1) + (nu X Z).map (Ps (-1)) := by
  refine Measure.ext_of_lintegral _ fun F hF => ?_
  rw [lintegral_Cy hZ hF, lintegral_add_measure, lintegral_map hF (continuous_Ps _).measurable,
    lintegral_map hF (continuous_Ps _).measurable]

end GRD1.PS
#print axioms GRD1.PS.restrict_Cy
