/-
HCK1 A2: P18M health, finite-dimensional reduction (frozen criteria FROZEN_CRITERIA_A2.md).
Homogeneous modes: L = a (td - 1)^2 - s a (tpd - 1)^2 + s lam (tau - tau'), a = mu_K^2/(2K) > 0, switch s > 0.
Phase space z = (tau, tau', lam, p, p', plam). Hamilton's vector field is written out (sympy S1 checks it is the
symplectic gradient of H). Linear constraints are coefficient vectors; their bracket is the symplectic form.
-/
import Mathlib

namespace HCK1A2

structure Pt where
  t : ℝ
  tp : ℝ
  lam : ℝ
  p : ℝ
  pp : ℝ
  pl : ℝ

/-- Canonical Hamiltonian. -/
noncomputable def H (a s : ℝ) (z : Pt) : ℝ :=
  z.p ^ 2 / (4 * a) + z.p - z.pp ^ 2 / (4 * a * s) + z.pp - s * z.lam * (z.t - z.tp)

/-- Lagrangian in velocities. -/
def L (a s : ℝ) (t tp lam td tpd : ℝ) : ℝ :=
  a * (td - 1) ^ 2 - s * a * (tpd - 1) ^ 2 + s * lam * (t - tp)

/-- Legendre identity: with p = 2a(td-1), p' = -2sa(tpd-1), H = p td + p' tpd - L. -/
theorem legendre (a s t tp lam td tpd pl : ℝ) (_ha : a ≠ 0) (_hs : s ≠ 0) :
    H a s ⟨t, tp, lam, 2 * a * (td - 1), -2 * s * a * (tpd - 1), pl⟩
      = (2 * a * (td - 1)) * td + (-2 * s * a * (tpd - 1)) * tpd - L a s t tp lam td tpd := by
  unfold H L; field_simp; ring

/-- Hamilton's vector field (u = the free multiplier of the primary constraint plam = 0). -/
noncomputable def V (a s u : ℝ) (z : Pt) : Pt :=
  ⟨z.p / (2 * a) + 1, 1 - z.pp / (2 * s * a), u, s * z.lam, -s * z.lam, s * (z.t - z.tp)⟩

/-- A linear function c . z and its derivative along V. -/
def lin (c z : Pt) : ℝ := c.t * z.t + c.tp * z.tp + c.lam * z.lam + c.p * z.p + c.pp * z.pp + c.pl * z.pl

/-- Poisson bracket of two linear functions = symplectic form on coefficient vectors. -/
def br (c d : Pt) : ℝ :=
  (c.t * d.p - c.p * d.t) + (c.tp * d.pp - c.pp * d.tp) + (c.lam * d.pl - c.pl * d.lam)

def phi1 : Pt := ⟨0, 0, 0, 0, 0, 1⟩          -- plam
def phi2 : Pt := ⟨1, -1, 0, 0, 0, 0⟩         -- tau - tau'
def phi3 (s : ℝ) : Pt := ⟨0, 0, 0, s, 1, 0⟩  -- s p + p'
def phi4 : Pt := ⟨0, 0, 1, 0, 0, 0⟩          -- lam

/-- The Dirac chain along Hamilton's flow. -/
theorem chain (a s u : ℝ) (z : Pt) (ha : a ≠ 0) (hs : s ≠ 0) :
    lin phi1 (V a s u z) = s * lin phi2 z ∧
    lin phi2 (V a s u z) = lin (phi3 s) z / (2 * a * s) ∧
    lin (phi3 s) (V a s u z) = s * (s - 1) * lin phi4 z ∧
    lin phi4 (V a s u z) = u := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp only [lin, V, phi1, phi2, phi3, phi4] <;> field_simp <;> ring

/-- At s = 1: phi1, phi2, phi3 are pairwise in involution and the chain closes (phi3 is conserved, u and lam free):
all first class, 6 - 2*3 = 0 propagating modes. -/
theorem first_class_at_one (a u : ℝ) (z : Pt) :
    br phi1 phi2 = 0 ∧ br phi1 (phi3 1) = 0 ∧ br phi2 (phi3 1) = 0 ∧
    lin (phi3 1) (V a 1 u z) = 0 ∧ (6 : ℤ) - 2 * 3 = 0 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> simp [br, lin, V, phi1, phi2, phi3]

/-- At s ≠ 1: the brackets {phi1, phi4} = 1, {phi2, phi3} = s - 1 are nonzero, the 4x4 matrix has determinant
(s - 1)^2 ≠ 0: all second class, (6 - 4)/2 = 1 propagating mode. -/
theorem second_class_off_one (s : ℝ) (hs : s ≠ 1) :
    br phi1 phi4 = -1 ∧ br phi2 (phi3 s) = s - 1 ∧ br phi2 (phi3 s) ≠ 0 ∧
    Matrix.det !![0, 0, 0, br phi1 phi4; 0, 0, br phi2 (phi3 s), 0;
                  0, -br phi2 (phi3 s), 0, 0; -br phi1 phi4, 0, 0, 0] = (s - 1) ^ 2 ∧
    ((6 : ℤ) - 4) / 2 = 1 := by
  have h1 : s - 1 ≠ 0 := sub_ne_zero.mpr hs
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · simp [br, phi1, phi4]
  · simp [br, phi2, phi3]; ring
  · simp [br, phi2, phi3]; intro h; exact h1 (by linarith)
  · rw [Matrix.det_succ_row_zero]
    simp [br, phi1, phi2, phi3, phi4, Fin.sum_univ_succ, Matrix.det_fin_three, Matrix.submatrix, Fin.succAbove]
    ring
  · norm_num

/-- H on the constraint surface (tau' = tau, p' = -s p): (1 - s)(p^2/(4a) + p). -/
theorem H_surface (a s t lam p pl : ℝ) (ha : a ≠ 0) (hs : s ≠ 0) :
    H a s ⟨t, t, lam, p, -s * p, pl⟩ = (1 - s) * (p ^ 2 / (4 * a) + p) := by
  unfold H; field_simp; ring

/-- At s = 1 it vanishes identically; for s ≤ 1 it is bounded below by -(1 - s) a. -/
theorem H_surface_bounded (a s t lam p pl : ℝ) (ha : 0 < a) (hs0 : 0 < s) (hs : s ≤ 1) :
    -(1 - s) * a ≤ H a s ⟨t, t, lam, p, -s * p, pl⟩ ∧ H a 1 ⟨t, t, lam, p, -p, pl⟩ = 0 := by
  constructor
  · rw [H_surface a s t lam p pl ha.ne' hs0.ne']
    have h4 : p ^ 2 / (4 * a) + p + a = (p + 2 * a) ^ 2 / (4 * a) := by field_simp; ring
    have hq : 0 ≤ (p + 2 * a) ^ 2 / (4 * a) := by positivity
    nlinarith [mul_nonneg (sub_nonneg.mpr hs) hq]
  · have := H_surface a 1 t lam p pl ha.ne' one_ne_zero; simpa using this

/-- Reduced (tau' = tau) Lagrangian: L = (1 - s) a (td - 1)^2 + 0; kinetic coefficient (1 - s) a ≥ 0 iff s ≤ 1. -/
theorem reduced (a s t lam td : ℝ) : L a s t t lam td td = (1 - s) * a * (td - 1) ^ 2 := by
  unfold L; ring

theorem no_ghost_iff (a s : ℝ) (ha : 0 < a) : 0 ≤ (1 - s) * a ↔ s ≤ 1 := by
  constructor
  · intro h; by_contra hc; have hc' : 1 < s := lt_of_not_ge hc; nlinarith
  · intro h; exact mul_nonneg (by linarith) ha.le

/-- Gauge at s = 1: shifting tau and tau' together leaves H unchanged; shifting lam changes H by a multiple of phi2. -/
theorem gauge_at_one (a e : ℝ) (z : Pt) :
    H a 1 ⟨z.t + e, z.tp + e, z.lam, z.p, z.pp, z.pl⟩ = H a 1 z ∧
    H a 1 ⟨z.t, z.tp, z.lam + e, z.p, z.pp, z.pl⟩ = H a 1 z - e * lin phi2 z := by
  constructor <;> simp [H, lin, phi2] <;> ring

/-- Junction: layer strength L_K = a (Q - 1)^2 vanishes iff Q = 1. -/
theorem layer_zero_iff (a Q : ℝ) (ha : 0 < a) : a * (Q - 1) ^ 2 = 0 ↔ Q = 1 := by
  constructor
  · intro h
    have : (Q - 1) ^ 2 = 0 := by
      rcases mul_eq_zero.mp h with h' | h'
      · exact absurd h' ha.ne'
      · exact h'
    have := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this; linarith
  · intro h; subst h; ring

/-- Junction: normal stress N^m T^Q_mn = L_K N_n + Q L_K' (N.n) n_n with N, n independent vanishes iff
L_K = 0 and Q L_K' (N.n) = 0; at Q = 1 both coefficients are 0. -/
theorem normal_stress_at_one (a Nn : ℝ) : a * ((1:ℝ) - 1) ^ 2 = 0 ∧ 1 * (2 * a * ((1:ℝ) - 1)) * Nn = 0 := by
  constructor <;> ring

/-- Smooth switch: effective coefficient 1 - sigma lies in [0, 1] for sigma in [0, 1] (no ghost in the layer). -/
theorem layer_coefficient (σ : ℝ) (h0 : 0 ≤ σ) (h1 : σ ≤ 1) : 0 ≤ 1 - σ ∧ 1 - σ ≤ 1 := by
  constructor <;> linarith

end HCK1A2

#print axioms HCK1A2.legendre
#print axioms HCK1A2.chain
#print axioms HCK1A2.first_class_at_one
#print axioms HCK1A2.second_class_off_one
#print axioms HCK1A2.H_surface
#print axioms HCK1A2.H_surface_bounded
#print axioms HCK1A2.reduced
#print axioms HCK1A2.no_ghost_iff
#print axioms HCK1A2.gauge_at_one
#print axioms HCK1A2.layer_zero_iff
#print axioms HCK1A2.normal_stress_at_one
#print axioms HCK1A2.layer_coefficient
