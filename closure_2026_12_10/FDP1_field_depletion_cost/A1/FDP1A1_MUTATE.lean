import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
FDP1 A1 MUTATE twin: the convective term dropped in `bernoulli` (a_c = v_t); must FAIL.
FDP1 A1 certificate (criteria 784deb841e). Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Standard axioms only, no unfinished proof. Derivatives enter as real symbols tied by
the record's equations (1+1 weak field, DJN1 / CTS1): S = theta_t + theta_x^2/2 + Phi, v = theta_x, a_c = v_t + v v_x,
lock rho = -(m/K) S, S_x = W'(P), Phi_xx = K (rho_b + rho + P_x), free-falling matter g = -Phi_x.
-/

namespace FDP1A1
open Finset

/-- exact Bernoulli identity: S_x = theta_tx + theta_x theta_xx + Phi_x, so a_c - g = S_x. No linear response,
    no symmetry constant. -/
theorem bernoulli (thtx v vx Phix Sx ac g : ℝ) (hS : Sx = thtx + v * vx + Phix)
    (ha : ac = thtx) (hg : g = -Phix) : ac - g = Sx := by
  rw [hS, ha, hg]; ring

/-- its x-derivative is DJN1's source equation: d_x a_c = -K (rho_b + rho) + (W'' - K) P_x, for any W. -/
theorem bernoulli_matches_djn1 (K ρb ρ Px W2 dac dg dSx : ℝ)
    (hd : dac - dg = dSx) (hW : dSx = W2 * Px) (hP : dg = -K * (ρb + ρ + Px)) :
    dac = -K * (ρb + ρ) + (W2 - K) * Px := by
  have : dac = dg + dSx := by linarith
  rw [this, hW, hP]; ring

/-- with m uniform in space at the instant, a_c - g = -(K/m) rho_x for ANY W (supersedes FDP1's beyond-linear
    NOT DECIDED). -/
theorem rel_any_W (K m Sx ρx ac g : ℝ) (hK : 0 < K) (hm : 0 < m)
    (hb : ac - g = Sx) (hlock : ρx = -(m / K) * Sx) : ac - g = -(K / m) * ρx := by
  rw [hb, hlock]; field_simp

theorem rel_outward (K m ρx r : ℝ) (hK : 0 < K) (hm : 0 < m) (h : r = -(K / m) * ρx) (hρ : ρx ≤ 0) : 0 ≤ r := by
  have : 0 < K / m := div_pos hK hm
  rw [h]; nlinarith

/-- every shell co-moving with free-falling matter at once: comoving start, outward relative acceleration and N >= 0
    at the shell at every step => the cold inside never exceeds its start. -/
theorem shellwise_bound {n : ℕ} (a N : Fin n → ℕ → ℝ) (dt : ℝ) (Nin0 : Fin n → ℝ) (hdt : 0 ≤ dt)
    (ha : ∀ s i, 0 ≤ a s i) (hN : ∀ s i, 0 ≤ N s i) (T : ℕ) :
    ∀ s, Nin0 s - ∑ i ∈ range T, N s i * (∑ j ∈ range i, a s j * dt) * dt ≤ Nin0 s := by
  intro s
  have : 0 ≤ ∑ i ∈ range T, N s i * (∑ j ∈ range i, a s j * dt) * dt := by
    apply sum_nonneg; intro i _
    have hw : 0 ≤ ∑ j ∈ range i, a s j * dt := sum_nonneg (fun j _ => mul_nonneg (ha s j) hdt)
    exact mul_nonneg (mul_nonneg (hN s i) hw) hdt
  linarith

/-- a layout with more cold inside a shell than at the start is unreachable under the bound. -/
theorem inward_needs_gain (Nstart Nend δ : ℝ) (hδ : 0 < δ) (hU : Nend = Nstart + δ) (hb : Nend ≤ Nstart) : False := by
  linarith

/-- held state (v = 0, a_c = 0): the carrier gradient is tied to gravity, rho_x = -(m/K) Phi_x. -/
theorem static_held (K m Sx ρx Phix ac g : ℝ) (hb : ac - g = Sx) (hg : g = -Phix) (h0 : ac = 0)
    (hlock : ρx = -(m / K) * Sx) : ρx = -(m / K) * Phix := by
  have : Sx = Phix := by linarith
  rw [hlock, this]

theorem static_monotone (K m ρx Phix : ℝ) (hK : 0 < K) (hm : 0 ≤ m) (h : ρx = -(m / K) * Phix) (hP : 0 ≤ Phix) :
    ρx ≤ 0 := by
  have : 0 ≤ m / K := div_nonneg hm hK.le
  rw [h]; nlinarith

/-- at a fixed radius a_c = g + S_x, g <= 0 inward pull, S_x >= 0 outward push: either sign occurs. -/
theorem euler_sign_open :
    (∃ g Sx : ℝ, g ≤ 0 ∧ 0 ≤ Sx ∧ g + Sx < 0) ∧ (∃ g Sx : ℝ, g ≤ 0 ∧ 0 ≤ Sx ∧ 0 < g + Sx) :=
  ⟨⟨-2, 1, by norm_num, by norm_num, by norm_num⟩, ⟨-1, 2, by norm_num, by norm_num, by norm_num⟩⟩

/-- words: 0 FORBIDDEN, 1 NOT DECIDED (forbidden relative to free-falling matter, Eulerian open), 2 ALLOWED. -/
def inwardWord (forbiddenMatterFrame eulerDecided pathExhibited : Bool) : Nat :=
  if pathExhibited then 2 else if forbiddenMatterFrame && eulerDecided then 0 else 1
/-- U-shape's gain inside 1.42 Mpc (per mille of C_rec): canonical 440, alt 460 > 0. -/
theorem gains : 0 < 440 ∧ 0 < 460 := by decide
theorem word_canonical : inwardWord true false false = 1 := by decide
theorem word_alt : inwardWord true false false = 1 := by decide

end FDP1A1
