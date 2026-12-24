import LCC2_Metric
/-! Gravity's first-slope action and the clock's rate at flat space-time, written out. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC2
open LCC1

lemma eta_det : eta.det = -1 := by simp [eta, Matrix.det_diagonal, Fin.prod_univ_four]
lemma eta_inv : eta⁻¹ = eta := by
  refine Matrix.inv_eq_left_inv ?_
  ext i j; fin_cases i <;> fin_cases j <;> simp [eta, Matrix.mul_apply, Matrix.diagonal]
lemma eta_vol : vol eta = 1 := by simp [vol, eta_det]
lemma eta_lapse : lapse eta = 1 := by rw [lapse, eta_inv]; simp [eta, Matrix.diagonal]

/-- signs -/
def sg (a : Fin 4) : ℝ := ![-1, 1, 1, 1] a
lemma eta_apply (a b : Fin 4) : eta a b = if a = b then sg a else 0 := by simp [eta, Matrix.diagonal, sg]

lemma gam_eta (k : Slopes) (c a b : Fin 4) : Gam eta k c a b = 1 / 2 * (sg c * (k a c b + k b c a - k c a b)) := by
  simp [Gam, eta_inv, eta_apply]

/-- slopes of a bending at rest, symmetric -/
structure Calm (k : Slopes) : Prop where
  rest : k 0 = 0
  symm : ∀ c a b, k c a b = k c b a

lemma theta_eta {k : Slopes} (h : Calm k) : Theta eta k = -(k 1 0 1 + k 2 0 2 + k 3 0 3) := by
  have r : ∀ a b, k 0 a b = 0 := fun a b => by rw [h.rest]; rfl
  simp [Theta, clock, dinv, eta_lapse, eta_inv, eta_apply, gam_eta, Fin.sum_univ_four, sg, r]
  linarith [h.symm 1 1 0, h.symm 2 2 0, h.symm 3 3 0]

lemma lag_eta (k : Slopes) : Lag eta k = ∑ a, ∑ c, ∑ d, sg a * (Gam eta k c a d * Gam eta k d a c - Gam eta k c a a * Gam eta k d c d) := by
  simp [Lag, eta_vol, eta_inv, eta_apply]

/-- all four directions bent alike: slopes d c times the unit table -/
def one (d : Fin 4 → ℝ) : Slopes := fun c => d c • (1 : Tab)

lemma one_apply (d : Fin 4 → ℝ) (c a b : Fin 4) : one d c a b = if a = b then d c else 0 := by simp [one, Matrix.one_apply]

lemma gam_add (k k' : Slopes) (c a b : Fin 4) : Gam eta (k + k') c a b = Gam eta k c a b + Gam eta k' c a b := by
  simp only [gam_eta, Pi.add_apply, Matrix.add_apply]; ring

set_option maxHeartbeats 1600000 in
/-- bending all four directions alike couples to the clock's rate alone -/
lemma lag_one {k : Slopes} (h : Calm k) {d : Fin 4 → ℝ} (d0 : d 0 = 0) :
    Lag eta (k + one d) = Lag eta k - (d 1 * k 1 0 0 + d 2 * k 2 0 0 + d 3 * k 3 0 0) - (d 1 ^ 2 + d 2 ^ 2 + d 3 ^ 2) / 2 := by
  have r : ∀ a b, k 0 a b = 0 := fun a b => by rw [h.rest]; rfl
  have s1 : ∀ c, k c 1 0 = k c 0 1 := fun c => h.symm c 1 0
  have s2 : ∀ c, k c 2 0 = k c 0 2 := fun c => h.symm c 2 0
  have s3 : ∀ c, k c 3 0 = k c 0 3 := fun c => h.symm c 3 0
  have s4 : ∀ c, k c 2 1 = k c 1 2 := fun c => h.symm c 2 1
  have s5 : ∀ c, k c 3 1 = k c 1 3 := fun c => h.symm c 3 1
  have s6 : ∀ c, k c 3 2 = k c 2 3 := fun c => h.symm c 3 2
  simp only [lag_eta, gam_add]
  simp only [gam_eta, one_apply, Fin.sum_univ_four, r, s1, s2, s3, s4, s5, s6, d0, sg]
  simp
  ring

lemma theta_one {k : Slopes} (h : Calm k) {d : Fin 4 → ℝ} (d0 : d 0 = 0) : Theta eta (k + one d) = Theta eta k := by
  have h' : Calm (k + one d) := ⟨by ext a b; simp [h.rest, one, d0], fun c a b => by
    simp only [Pi.add_apply, Matrix.add_apply, one_apply, h.symm c a b, eq_comm]⟩
  rw [theta_eta h, theta_eta h']; simp [one_apply]

lemma calm_zero : Calm 0 := ⟨rfl, fun _ _ _ => rfl⟩
lemma lag_zero : Lag eta 0 = 0 := by simp [lag_eta, gam_eta]
lemma theta_zero : Theta eta 0 = 0 := by simp [theta_eta calm_zero]

lemma lag_one' {d : Fin 4 → ℝ} (d0 : d 0 = 0) : Lag eta (one d) = -(d 1 ^ 2 + d 2 ^ 2 + d 3 ^ 2) / 2 := by
  have := lag_one calm_zero d0; rw [zero_add, lag_zero] at this; rw [this]; simp; ring
lemma theta_one' {d : Fin 4 → ℝ} (d0 : d 0 = 0) : Theta eta (one d) = 0 := by
  have := theta_one calm_zero d0; rwa [zero_add, theta_zero] at this

/-- Gam, Lag and Theta scale with the slopes -/
lemma gam_smul (g : Tab) (s : ℝ) (k : Slopes) (c a b : Fin 4) : Gam g (s • k) c a b = s * Gam g k c a b := by
  simp only [Gam, Pi.smul_apply, Matrix.smul_apply, smul_eq_mul, Finset.mul_sum]
  exact Finset.sum_congr rfl fun d _ => by ring
lemma lag_smul (g : Tab) (s : ℝ) (k : Slopes) : Lag g (s • k) = s ^ 2 * Lag g k := by
  simp only [Lag, gam_smul, Finset.mul_sum]
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun d _ => by ring
lemma theta_smul (g : Tab) (s : ℝ) (k : Slopes) : Theta g (s • k) = s * Theta g k := by
  have e : ∀ c a b, dinv g (s • k) c a b = s * dinv g k c a b := fun c a b => by
    simp only [dinv, Pi.smul_apply, Matrix.smul_apply, smul_eq_mul, mul_neg, Finset.mul_sum]
    congr 1; exact Finset.sum_congr rfl fun d _ => Finset.sum_congr rfl fun d _ => by ring
  simp only [Theta, gam_smul, e, mul_add, Finset.mul_sum]
  congr 1
  · exact Finset.sum_congr rfl fun a _ => by ring
  · exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring

/-- the two are a square and a line -/
lemma theta_add (k k' : Slopes) (h : Calm k) (h' : Calm k') : Theta eta (k + k') = Theta eta k + Theta eta k' := by
  have : Calm (k + k') := ⟨by rw [Pi.add_apply, h.rest, h'.rest, add_zero], fun c a b => by simp only [Pi.add_apply, Matrix.add_apply, h.symm c a b, h'.symm c a b]⟩
  rw [theta_eta h, theta_eta h', theta_eta this]; simp only [Pi.add_apply, Matrix.add_apply]; ring

end LCC2
