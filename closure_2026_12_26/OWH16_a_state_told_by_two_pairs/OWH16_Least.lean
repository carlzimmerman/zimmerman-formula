import OWH16_Point
import OWH16_Good
/-! OWH16, proofs, part 4: the state has the least volume (W2). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH16
open OWH15

variable {Ω : Type} [MeasurableSpace Ω] {K : ℕ} {S : Shape Ω} {r : Rule} {G : Given S K}

/-- what stands beside the test function in the energy condition -/
noncomputable def Held.src (Z : Held S r G) (x : Ω) : ℝ := S.R x * (Z.phi : Ω → ℝ) x - ‖Z.bend x‖ ^ 2 / (Z.phi : Ω → ℝ) x ^ 7 + G.be * (Z.phi : Ω → ℝ) x ^ 5
  - (4 * r.a ^ 2 * (‖Z.p1 x‖ * ‖Z.F x‖ - Z.law.wt ‖Z.F x‖) + 2 * G.rho ((Z.phi : Ω → ℝ) x) x) * (Z.phi : Ω → ℝ) x ^ 5

lemma Held.gsrc (Z : Held S r G) : Good Z.src := by
  have a1 := gR S; have a2 := Z.gphi; have a3 := Z.gA; have a4 := Z.iphi; have a5 := Z.gp1.norm; have a6 := Z.gF.norm; have a7 := Z.gwt; have a8 := Z.grho
  have e : Z.src = fun x => S.R x * (Z.phi : Ω → ℝ) x - ‖Z.bend x‖ ^ 2 * (((Z.phi : Ω → ℝ) x)⁻¹) ^ 7 + G.be * (Z.phi : Ω → ℝ) x ^ 5
      - (4 * r.a ^ 2 * (‖Z.p1 x‖ * ‖Z.F x‖ - Z.law.wt ‖Z.F x‖) + 2 * G.rho ((Z.phi : Ω → ℝ) x) x) * (Z.phi : Ω → ℝ) x ^ 5 := by
    funext x; rw [Held.src, inv_pow, div_eq_mul_inv]
  rw [e]; good

lemma Held.energy1 (Z : Held S r G) (f : S.Fn) : Good (fun x => 8 * ⟪S.grad Z.phi x, S.grad f x⟫ + Z.src x * (f : Ω → ℝ) x) ∧ ∫ x, (8 * ⟪S.grad Z.phi x, S.grad f x⟫ + Z.src x * (f : Ω → ℝ) x) ∂S.vol = 0 := by
  have g1 := good_cmul 8 ((S.goodg Z.phi).inner (S.goodg f))
  have g2 := Z.gsrc.mul (S.good f)
  refine ⟨g1.add g2, ?_⟩
  rw [integral_add g1.int g2.int, integral_const_mul]; exact Z.energy f

lemma Held.gauss1 (Z : Held S r G) (f : S.Fn) : Good (fun x => ⟪Z.P x, S.grad f x⟫ + (G.s x - Z.nu * (Z.phi : Ω → ℝ) x ^ 6) * (f : Ω → ℝ) x) ∧ ∫ x, (⟪Z.P x, S.grad f x⟫ + (G.s x - Z.nu * (Z.phi : Ω → ℝ) x ^ 6) * (f : Ω → ℝ) x) ∂S.vol = 0 := by
  have g1 := Z.gP.inner (S.goodg f)
  have g2 : Good fun x => (G.s x - Z.nu * (Z.phi : Ω → ℝ) x ^ 6) * (f : Ω → ℝ) x := ((gs G).sub (good_cmul _ (good_pow Z.gphi 6))).mul (S.good f)
  refine ⟨g1.add g2, ?_⟩
  rw [integral_add g1.int g2.int, Z.gauss f]; exact neg_add_cancel _

/-- what stands beside clock and test function in the clock's condition -/
noncomputable def Held.well (X : Held S r G) (x : Ω) : ℝ := 2 * ‖X.bend x‖ ^ 2 / (X.phi : Ω → ℝ) x ^ 12 + G.be + G.rho ((X.phi : Ω → ℝ) x) x + G.str ((X.phi : Ω → ℝ) x) x + 4 * r.a ^ 2 * X.law.wt ‖X.F x‖

lemma Held.gwell (X : Held S r G) : Good X.well := by
  have a3 := X.gA; have a4 := X.iphi; have a7 := X.gwt; have a8 := X.grho; have a9 := X.gstr
  have e : X.well = fun x => 2 * ‖X.bend x‖ ^ 2 * (((X.phi : Ω → ℝ) x)⁻¹) ^ 12 + G.be + G.rho ((X.phi : Ω → ℝ) x) x + G.str ((X.phi : Ω → ℝ) x) x + 4 * r.a ^ 2 * X.law.wt ‖X.F x‖ := by
    funext x; rw [Held.well, inv_pow, div_eq_mul_inv]
  rw [e]; good

lemma State.clock1 (X : State S r G) (f : S.Fn) :
    Good (fun x => 2 * (X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, S.grad f x⟫ + (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * (X.Y : Ω → ℝ) x) * (f : Ω → ℝ) x) ∧
    ∫ x, (2 * (X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, S.grad f x⟫ + (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * (X.Y : Ω → ℝ) x) * (f : Ω → ℝ) x) ∂S.vol = X.c1 * ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (f : Ω → ℝ) x ∂S.vol := by
  have a1 := X.gphi; have a2 := X.gwell; have a3 := S.good X.N; have a4 := S.good X.Y; have a5 := S.good f; have a6 := (S.goodg X.N).inner (S.goodg f)
  have g1 : Good fun x => (X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, S.grad f x⟫ := by good
  have g2 : Good fun x => (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * (X.Y : Ω → ℝ) x) * (f : Ω → ℝ) x := by good
  have e : ∀ x, 2 * (X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, S.grad f x⟫ = 2 * ((X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, S.grad f x⟫) := fun x => by ring
  simp only [e]
  refine ⟨(good_cmul 2 g1).add g2, ?_⟩
  rw [integral_add (good_cmul 2 g1).int g2.int, integral_const_mul]; exact X.clock f

/-- the potential may be counted from its highest value -/
lemma State.shift (X : State S r G) {m M y : ℝ} (h : X.Calm m M y) : ∃ X' : State S r G, X'.toHeld = X.toHeld ∧ X'.N = X.N ∧ ∀ x, -y ≤ (X'.Y : Ω → ℝ) x ∧ (X'.Y : Ω → ℝ) x ≤ 0 := by
  obtain ⟨-, d, hd⟩ := h
  have Yx : ∀ x, ((X.Y - algebraMap ℝ S.Fn (d + y) : S.Fn) : Ω → ℝ) x = (X.Y : Ω → ℝ) x - (d + y) := fun x => rfl
  refine ⟨{ X with
    Y := X.Y - algebraMap ℝ S.Fn (d + y), c1 := X.c1 - 6 * r.a * X.nu * (d + y)
    slope := fun x => by rw [S.grad_shift]; exact X.slope x
    clock := fun f => ?_ }, rfl, rfl, fun x => ?_⟩
  · have a1 := X.gphi; have a2 := X.gwell; have a3 := S.good X.N; have a4 := S.good X.Y; have a5 := S.good f
    have g1 : Good fun x => (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * (X.Y : Ω → ℝ) x) * (f : Ω → ℝ) x := by good
    have g2 : Good fun x => (X.phi : Ω → ℝ) x ^ 6 * (f : Ω → ℝ) x := by good
    have e : ∀ x, (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * ((X.Y - algebraMap ℝ S.Fn (d + y) : S.Fn) : Ω → ℝ) x) * (f : Ω → ℝ) x
        = (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * (X.Y : Ω → ℝ) x) * (f : Ω → ℝ) x - 6 * r.a * X.nu * (d + y) * ((X.phi : Ω → ℝ) x ^ 6 * (f : Ω → ℝ) x) := fun x => by rw [Yx]; ring
    have c := X.clock f
    show 2 * ∫ x, (X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, S.grad f x⟫ ∂S.vol + ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * ((X.Y - algebraMap ℝ S.Fn (d + y) : S.Fn) : Ω → ℝ) x) * (f : Ω → ℝ) x ∂S.vol = _
    have c' : 2 * ∫ x, (X.phi : Ω → ℝ) x ^ 2 * ⟪S.grad X.N x, S.grad f x⟫ ∂S.vol + ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (X.well x * (X.N : Ω → ℝ) x + 6 * r.a * X.nu * (X.Y : Ω → ℝ) x) * (f : Ω → ℝ) x ∂S.vol = X.c1 * ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (f : Ω → ℝ) x ∂S.vol := c
    simp only [e]
    rw [integral_sub g1.int (good_cmul _ g2).int, integral_const_mul]; linarith
  · have := hd x
    show -y ≤ (X.Y : Ω → ℝ) x - (d + y) ∧ (X.Y : Ω → ℝ) x - (d + y) ≤ 0
    constructor <;> linarith

/-- matter's energy lies above its tangent -/
lemma matter (G : Given S K) {f g u : ℝ} (hf : 0 < f) (hg : g = Real.exp u) (x : Ω) : G.rho f x - g ^ 4 * G.rho (f * g) x ≤ 2 * (G.rho f x + G.str f x) * u := by
  have g0 : 0 < g := by rw [hg]; exact Real.exp_pos _
  rw [Given.rho, Given.rho, Given.str, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib, Finset.mul_sum, Finset.sum_mul]
  refine Finset.sum_le_sum fun j _ => ?_
  have t := tangent (sq_nonneg (G.m j)) (show 0 ≤ G.p j x ^ 2 / f ^ 4 by positivity) u
  have e2 : Real.exp (-(2 * u)) = (g ^ 2)⁻¹ := by rw [Real.exp_neg, hg, ← Real.exp_nat_mul]; push_cast; rfl
  have e4 : Real.exp (-(4 * u)) = (g ^ 4)⁻¹ := by rw [Real.exp_neg, hg, ← Real.exp_nat_mul]; push_cast; rfl
  rw [e2, e4] at t
  have k : G.p j x ^ 2 / f ^ 4 * (g ^ 4)⁻¹ = G.p j x ^ 2 / (f * g) ^ 4 := by field_simp
  rw [k] at t
  have w : 0 ≤ G.n j x / f ^ 6 := div_nonneg (G.hn j x) (by positivity)
  have := mul_le_mul_of_nonneg_left t w
  have k2 : g ^ 4 * (G.n j x / (f * g) ^ 6 * √(G.m j ^ 2 + G.p j x ^ 2 / (f * g) ^ 4)) = G.n j x / f ^ 6 * ((g ^ 2)⁻¹ * √(G.m j ^ 2 + G.p j x ^ 2 / (f * g) ^ 4)) := by field_simp
  rw [k2]
  calc _ = G.n j x / f ^ 6 * (√(G.m j ^ 2 + G.p j x ^ 2 / f ^ 4) - (g ^ 2)⁻¹ * √(G.m j ^ 2 + G.p j x ^ 2 / (f * g) ^ 4)) := by ring
    _ ≤ _ := this
    _ = _ := by ring

/-- the numbers at the end -/
lemma last {be m M mean n6 Q l c I V J U t Kk : ℝ} (hI : 0 ≤ I) (hV : 0 ≤ V) (hK : 0 ≤ Kk) (hbe : 0 ≤ be) (hM : 0 ≤ M) (hQ : 0 ≤ Q) (hl : 0 ≤ l) (htl : t ≤ l)
    (hc : m * be + m * mean - n6 ≤ c) (hd : be * (M - m) + n6 + Q * (1 + 2 * l) < m * mean) (hU : U ≤ -(2 / 3) * V - I) (hJ : J ≤ (1 + t) * I + l * V) (hE : -(c * U) ≤ be * M * I + Q * J - Kk) : I = 0 ∧ Kk = 0 := by
  have c1 : be * M + Q * (1 + 2 * l) < c := by linarith
  have q1 : 0 ≤ Q * (1 + 2 * l) := by positivity
  have q2 : 0 ≤ be * M := by positivity
  have c0 : 0 < c := by linarith
  have a1 := mul_le_mul_of_nonneg_left hU c0.le
  have a2 := mul_le_mul_of_nonneg_left hJ hQ
  have a3 : Q * ((1 + t) * I) ≤ Q * (1 + 2 * l) * I := by
    have : (1 + t) * I ≤ (1 + 2 * l) * I := mul_le_mul_of_nonneg_right (by linarith) hI
    calc _ ≤ Q * ((1 + 2 * l) * I) := mul_le_mul_of_nonneg_left this hQ
      _ = _ := by ring
  have a4 : Q * (l * V) ≤ 2 / 3 * c * V := by
    have : Q * l ≤ 2 / 3 * c := by nlinarith
    calc _ = Q * l * V := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right this hV
  have a5 : (c - be * M - Q * (1 + 2 * l)) * I + Kk ≤ 0 := by nlinarith
  have a6 : 0 ≤ (c - be * M - Q * (1 + 2 * l)) * I := mul_nonneg (by linarith) hI
  refine ⟨?_, by linarith⟩
  have a7 : (c - be * M - Q * (1 + 2 * l)) * I = 0 := by linarith
  exact (mul_eq_zero.1 a7).resolve_left (by linarith : (0 : ℝ) < c - be * M - Q * (1 + 2 * l)).ne'

end OWH16
