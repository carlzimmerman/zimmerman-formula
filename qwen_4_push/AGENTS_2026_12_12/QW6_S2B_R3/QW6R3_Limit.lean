import QW6R3_Bound
import SOB1.Exhaust

/-!
# QW6_S2B_R3 — E3: weak compactness, Minty's trick, and the limit flux

Lane QW6_S2B_R3, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word.

On a fixed ball the gradients of the renormalised minimisers live in the Hilbert space
`L^2(ball; E)`. This module proves:

* `DfLpMap`: form B's flux as a map of `L^2` (monotone, `kappa`-Lipschitz);
* `weak_seq_compact`: sequential weak compactness of bounded sequences (the QW5_S2bMulti engine,
  reused verbatim for the `L^2` space);
* `minty_flux`: Minty's trick identifies the weak limit of the flux with the flux of the weak
  limit (the record's `SOB1.EX.minty_trick`, instantiated);
* `limit_equation`: a weak equation against every test that holds along the sequence holds at the
  limit;
* `TightOn`: the one genuinely missing analytic input — the local energy tightness
  `limsup <T b_n, b_n> <= <chi, b>` (this is what the cutoff/localisation step of A8/A9 would
  supply), named here, never assumed silently.

The diagonal extraction of one subsequence converging on every ball, the C^1 regularity of the
limit and its membership in the SOB1 decay class are named in REPORT.md, not proved here.
-/

noncomputable section

open MeasureTheory Filter Topology
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW6.S2bR3

open QW5.S2bMulti

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E}

/-! ## Form B's flux as a map of `L^2` -/

/-- `Df (g x)` is `L^2` along an `L^2` field `g`. -/
theorem memLp_Df_comp (K : SOB1.Coef) {g : Lp E 2 (μΩ Ω)} :
    MemLp (fun x => K.Df (g x)) 2 (μΩ Ω) := by
  exact MemLp.of_le_mul (Lp.memLp g)
    (K.Df_continuous.comp_aestronglyMeasurable (Lp.aestronglyMeasurable g))
    (Filter.Eventually.of_forall fun x => K.Df_bound _)

/-- Form B's flux as a map of the gradient Hilbert space. -/
def DfLpMap (K : SOB1.Coef) (g : Lp E 2 (μΩ Ω)) : Lp E 2 (μΩ Ω) :=
  (memLp_Df_comp K (g := g)).toLp (fun x => K.Df (g x))

theorem DfLpMap_coeFn (K : SOB1.Coef) (g : Lp E 2 (μΩ Ω)) :
    (DfLpMap K g : E → E) =ᵐ[μΩ Ω] fun x => K.Df (g x) :=
  MemLp.coeFn_toLp _

/-- The flux map is monotone: `⟪T a - T b, a - b⟫ >= 0`. -/
theorem DfLpMap_mono (K : SOB1.Coef) (a b : Lp E 2 (μΩ Ω)) :
    0 ≤ ⟪DfLpMap K a - DfLpMap K b, a - b⟫_ℝ := by
  rw [L2.inner_def]
  refine integral_nonneg_of_ae ?_
  filter_upwards [DfLpMap_coeFn K a, DfLpMap_coeFn K b, Lp.coeFn_sub a b,
    Lp.coeFn_sub (DfLpMap K a) (DfLpMap K b)] with x h1 h2 h4 h3
  rw [Pi.zero_apply, h3, Pi.sub_apply, h1, h2, h4, Pi.sub_apply]
  have h := SOB1.formB_coco (E := E) K.a0_pos (a x) (b x)
  rw [one_mul] at h
  have hD : K.Df (a x) - K.Df (b x)
      = kappa K • (SOB1.gB K.a0 (a x) - SOB1.gB K.a0 (b x)) := by
    rw [Df_eq_kappa K, Df_eq_kappa K, smul_sub]
  rw [hD, real_inner_smul_left]
  have hnn : 0 ≤ ⟪SOB1.gB K.a0 (a x) - SOB1.gB K.a0 (b x), a x - b x⟫_ℝ :=
    (sq_nonneg _).trans h
  exact mul_nonneg (kappa_pos K).le hnn

/-- The flux map is `kappa`-Lipschitz. -/
theorem DfLpMap_lip (K : SOB1.Coef) (a b : Lp E 2 (μΩ Ω)) :
    ‖DfLpMap K a - DfLpMap K b‖ ≤ kappa K * ‖a - b‖ := by
  have h : ∀ᵐ x ∂(μΩ Ω),
      ‖((DfLpMap K a - DfLpMap K b : Lp E 2 (μΩ Ω)) : E → E) x‖
        ≤ ‖((kappa K • (a - b) : Lp E 2 (μΩ Ω)) : E → E) x‖ := by
    filter_upwards [DfLpMap_coeFn K a, DfLpMap_coeFn K b, Lp.coeFn_sub a b,
      Lp.coeFn_smul (kappa K) (a - b), Lp.coeFn_sub (DfLpMap K a) (DfLpMap K b)]
      with x h1 h2 h4 h5 h3
    rw [h3, Pi.sub_apply, h1, h2, h5, Pi.smul_apply, h4, Pi.sub_apply]
    have hD : K.Df (a x) - K.Df (b x)
        = kappa K • (SOB1.gB K.a0 (a x) - SOB1.gB K.a0 (b x)) := by
      rw [Df_eq_kappa K, Df_eq_kappa K, smul_sub]
    rw [hD, norm_smul, Real.norm_eq_abs, abs_of_pos (kappa_pos K),
      norm_smul, Real.norm_eq_abs, abs_of_pos (kappa_pos K)]
    exact mul_le_mul_of_nonneg_left (gB_lipschitz K.a0_pos (a x) (b x)) (kappa_pos K).le
  have hnorm := Lp.norm_le_norm_of_ae_le h
  simpa only [norm_smul, Real.norm_eq_abs, abs_of_pos (kappa_pos K)] using hnorm

/-- Continuity of the flux map along every affine line through a point (hemicontinuity). -/
theorem DfLpMap_continuousAt_line (K : SOB1.Coef) (a w : Lp E 2 (μΩ Ω)) :
    ContinuousAt (fun t : ℝ => DfLpMap K (a - t • w)) 0 := by
  rw [ContinuousAt]
  have hsub : (fun t : ℝ => DfLpMap K (a - t • w)) = fun t => DfLpMap K a +
      (DfLpMap K (a - t • w) - DfLpMap K a) := by
    funext t; abel
  rw [hsub]
  have hlip : ∀ t, ‖DfLpMap K (a - t • w) - DfLpMap K a‖ ≤ kappa K * (|t| * ‖w‖) := by
    intro t
    have h := DfLpMap_lip K (a - t • w) a
    have h1 : ‖(a - t • w) - a‖ = |t| * ‖w‖ := by
      have e : (a - t • w) - a = -(t • w) := by abel
      rw [e, norm_neg, norm_smul, Real.norm_eq_abs, mul_comm]
    rwa [h1] at h
  have hcont : Tendsto (fun t : ℝ => DfLpMap K (a - t • w) - DfLpMap K a) (𝓝 0) (𝓝 0) := by
    have hnorm : Tendsto (fun t : ℝ => kappa K * (|t| * ‖w‖)) (𝓝 0) (𝓝 0) := by
      have h1 : Tendsto (fun t : ℝ => |t|) (𝓝 0) (𝓝 0) := by
        simpa using continuous_abs.tendsto (0 : ℝ)
      have := (h1.mul_const ‖w‖).const_mul (kappa K)
      simpa using this
    exact squeeze_zero_norm' (Eventually.of_forall hlip) hnorm
  have := hcont.const_add (DfLpMap K a)
  simpa [sub_eq_add_neg, add_comm, add_left_comm, add_assoc] using this

/-! ## Weak sequential compactness in `L^2` on a ball -/

/-- Sequential weak compactness of bounded sequences in `L^2(Omega; E)`, reusing the QW5 engine
(`QW5.S2bMulti.exists_pairing_tendsto_subseq`). -/
theorem weak_seq_compact_Lp (xn : ℕ → Lp E 2 (μΩ Ω)) (C : ℝ) (hC : ∀ n, ‖xn n‖ ≤ C) :
    ∃ (x : Lp E 2 (μΩ Ω)) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ z : Lp E 2 (μΩ Ω), Tendsto (fun k => ⟪xn (phi k), z⟫_ℝ) atTop (𝓝 ⟪x, z⟫_ℝ) := by
  haveI : TopologicalSpace.SeparableSpace (Lp E 2 (μΩ Ω)) := separableSpace_lp_vec Ω
  obtain ⟨x, phi, hphi, h⟩ := QW5.S2bMulti.exists_pairing_tendsto_subseq xn C hC
  exact ⟨x, phi, hphi, fun z => by simpa only [real_inner_comm] using h z⟩

/-! ## Minty's trick on the flux -/

/-- The local energy tightness required by Minty's trick: along the sequence, the energy pairing
does not jump above the limit pairing. -/
def TightOn (K : SOB1.Coef) (bn : ℕ → Lp E 2 (μΩ Ω)) (b χ : Lp E 2 (μΩ Ω)) : Prop :=
  ∀ ε > 0, ∀ᶠ n in atTop, ⟪DfLpMap K (bn n), bn n⟫_ℝ ≤ ⟪χ, b⟫_ℝ + ε

/-- **Minty's trick on form B's flux**: if `b_n ⇀ b`, `T b_n ⇀ chi` and the energy pairings are
tight, then `T b = chi`. -/
theorem minty_flux (K : SOB1.Coef) {bn : ℕ → Lp E 2 (μΩ Ω)} {b χ : Lp E 2 (μΩ Ω)}
    (hb : ∀ z : Lp E 2 (μΩ Ω), Tendsto (fun n => ⟪bn n, z⟫_ℝ) atTop (𝓝 ⟪b, z⟫_ℝ))
    (hχ : ∀ z : Lp E 2 (μΩ Ω), Tendsto (fun n => ⟪DfLpMap K (bn n), z⟫_ℝ) atTop (𝓝 ⟪χ, z⟫_ℝ))
    (htight : TightOn K bn b χ) :
    DfLpMap K b = χ :=
  SOB1.EX.minty_trick (T := DfLpMap K) (fun u v => DfLpMap_mono K u v)
    (fun w => DfLpMap_continuousAt_line K b w) hb hχ htight

/-- **The limit equation**: a weak equation that holds along the sequence against every test holds
at the limit. -/
theorem limit_equation (K : SOB1.Coef) {bn : ℕ → Lp E 2 (μΩ Ω)} {χ : Lp E 2 (μΩ Ω)}
    (L : Lp E 2 (μΩ Ω) →L[ℝ] ℝ)
    (hχ : ∀ z : Lp E 2 (μΩ Ω), Tendsto (fun n => ⟪DfLpMap K (bn n), z⟫_ℝ) atTop (𝓝 ⟪χ, z⟫_ℝ))
    (heq : ∀ n (w : Lp E 2 (μΩ Ω)), ⟪DfLpMap K (bn n), w⟫_ℝ = L w) :
    ∀ w : Lp E 2 (μΩ Ω), ⟪χ, w⟫_ℝ = L w := by
  intro w
  have h1 := hχ w
  have h2 : (fun n => ⟪DfLpMap K (bn n), w⟫_ℝ) = fun _ => L w := funext fun n => heq n w
  rw [h2] at h1
  exact (tendsto_const_nhds_iff.mp h1).symm

/-- The limit flux is the flux of the limit gradient and satisfies the same weak equation: the
combined E3 statement on one fixed ball, modulo the named tightness. -/
theorem limit_of_tight (K : SOB1.Coef) {bn : ℕ → Lp E 2 (μΩ Ω)} {b χ : Lp E 2 (μΩ Ω)}
    (L : Lp E 2 (μΩ Ω) →L[ℝ] ℝ)
    (hb : ∀ z : Lp E 2 (μΩ Ω), Tendsto (fun n => ⟪bn n, z⟫_ℝ) atTop (𝓝 ⟪b, z⟫_ℝ))
    (hχ : ∀ z : Lp E 2 (μΩ Ω), Tendsto (fun n => ⟪DfLpMap K (bn n), z⟫_ℝ) atTop (𝓝 ⟪χ, z⟫_ℝ))
    (htight : TightOn K bn b χ)
    (heq : ∀ n (w : Lp E 2 (μΩ Ω)), ⟪DfLpMap K (bn n), w⟫_ℝ = L w) :
    DfLpMap K b = χ ∧ ∀ w : Lp E 2 (μΩ Ω), ⟪χ, w⟫_ℝ = L w :=
  ⟨minty_flux K hb hχ htight, limit_equation K L hχ heq⟩

/-- Non-vacuity of the tightness class: a constant sequence satisfies it. -/
theorem tightOn_const (K : SOB1.Coef) (b χ : Lp E 2 (μΩ Ω)) (h : DfLpMap K b = χ) :
    TightOn K (fun _ => b) b χ := by
  intro ε hε
  filter_upwards with n
  rw [h]
  linarith

end QW6.S2bR3

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
