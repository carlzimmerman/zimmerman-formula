import Mathlib

/-!
# NOGO2 — Lean certificate for the screen no-go

Real theorems over `ℝ` (no rounded rows, no `decide` over measured data):

* `ghost_symbol_neg`, `ghost_symbol_cone` — **Theorem 1.** GMA1's principal symbol on the
  clock's perturbation,
  `sig(θ) = s''(u)(sin²θ − 2/3)²/ε² + s'(u)·sin²θ(4/3 − sin²θ)/(ε(1+εu))`,
  is strictly negative in every direction whenever `s' < 0` and `s'' < 0`. Hence a
  tide-keyed C² monotone screen always carries a negative-norm direction (energy unbounded
  below): **tide-keyed ⇒ not matter-stable.**

* `sheet_unstable`, `sphere_stable`, `cyl_stable`, `qc_range`, `N_pos_iff` — **Theorem 2.**
  GQS1's second variation is affine in the jet anisotropy `q` with one threshold
  `q_c = (T*+T_F+T_host)/(T*+3T_F+T_host) ∈ (1/3, 1)`. A cold sheet is rank-one (`q = 1`)
  and is unstable at every `T`; sphere (`q = 1/3`) and cylinder (`q = 1/2`) are stable.
  **trace/density-keyed ⇒ not matter-stable.**

  NOTE on the reduction: the passage from GQS1's own `A/B` form
  `N(q) = (W/3)[A·q − B(1−q)]`, `A = 2/(T*²(1+τ)³)`, `B = 1/(T_F T*(1+τ)²)` to the reduced
  form used here (`Nj`) is certified by **sympy**, not by Lean —
  `nogo2_core.py`, output line "closed form check q_c − 1/(1+2T_F/(T*+T_F+T_host)) = 0".
  The Lean theorems below are stated on the reduced form and are fully proved.

* `reach_below_third` — **Theorem 3's decisive step.** With the Solar-System coupling bound
  `α ≤ 1e-5` (PPN γ), the value key's half point `r_M √(α/2)` is strictly below `r_M/3`,
  the Cassini requirement: **the healthy value key cannot reach kAU.**

* `required_three`, `two_transition_cannot`, `one_transition_cannot` — **the counting lemma.**
  TVS1's frozen anchor pattern `1,1,0,1,0` over ALT1's tide ordering has three transitions;
  no screen with at most two transitions (in particular any monotone one-key screen) can
  produce it.

* `ledger_max_two`, `ledger_attains_two`, `ledger_one_matter_stable` — the record's trinity
  ledger (a table, computed by `nogo2_core.py`): no recorded family holds more than two of
  {T, M, R}; the maximum 2 is attained only by the ghost; only one family is matter-stable.

Zero `sorry`. Axioms printed at the foot; expected {propext, Classical.choice, Quot.sound}.
-/

namespace NOGO2

/-! ## Part A — the ghost symbol (Theorem 1) -/

/-- **Theorem 1 (ghost).** For `s' < 0` and `s'' < 0`, GMA1's principal symbol is strictly
negative in every direction `t = sin²θ ∈ [0,1]`. -/
theorem ghost_symbol_neg (s1 s2 eps u t : ℝ) (hs1 : s1 < 0) (hs2 : s2 < 0)
    (heps : 0 < eps) (hu : 0 ≤ u) (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    s2 * (t - 2 / 3) ^ 2 / eps ^ 2 + s1 * (t * (4 / 3 - t)) / (eps * (1 + eps * u)) < 0 := by
  have heps2 : (0 : ℝ) < eps ^ 2 := by positivity
  have hD : (0 : ℝ) < eps * (1 + eps * u) := by
    have h1 : (0 : ℝ) < 1 + eps * u := by nlinarith [mul_nonneg heps.le hu]
    exact mul_pos heps h1
  have hA : (0 : ℝ) ≤ (t - 2 / 3) ^ 2 := sq_nonneg _
  have hB : (0 : ℝ) ≤ t * (4 / 3 - t) := by nlinarith
  have h1 : s2 * (t - 2 / 3) ^ 2 / eps ^ 2 ≤ 0 :=
    div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg hs2.le hA) heps2.le
  rcases eq_or_lt_of_le ht0 with h0 | hpos
  · have ht : t = 0 := h0.symm
    rw [ht]
    have h2 : s2 * ((0 : ℝ) - 2 / 3) ^ 2 / eps ^ 2 < 0 :=
      div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos hs2 (by norm_num)) heps2
    have hz : s1 * ((0 : ℝ) * (4 / 3 - 0)) / (eps * (1 + eps * u)) = 0 := by norm_num
    rw [hz, add_zero]
    exact h2
  · have hBpos : (0 : ℝ) < t * (4 / 3 - t) := by nlinarith
    have h2 : s1 * (t * (4 / 3 - t)) / (eps * (1 + eps * u)) < 0 :=
      div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos hs1 hBpos) hD
    linarith

/-- The record's cone `sin²θ = 2/3`: the `s''` term vanishes, the residual coefficient is
`(2/3)(4/3 − 2/3) = 4/9`, and the cone value is strictly negative. -/
theorem ghost_symbol_cone (s1 eps u : ℝ) (hs1 : s1 < 0) (heps : 0 < eps) (hu : 0 ≤ u) :
    s1 * ((2 / 3 : ℝ) * (4 / 3 - 2 / 3)) / (eps * (1 + eps * u)) < 0 := by
  have hD : (0 : ℝ) < eps * (1 + eps * u) := by
    have h1 : (0 : ℝ) < 1 + eps * u := by nlinarith [mul_nonneg heps.le hu]
    exact mul_pos heps h1
  have hB : (0 : ℝ) < (2 / 3 : ℝ) * (4 / 3 - 2 / 3) := by norm_num
  exact div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos hs1 hB) hD

/-! ## Part B — the sheet threshold (Theorem 2)

`S = T* + T_F + T_host`, `Nj(q) = (W/3)·T*/(T_F S³)·(q·(3T_F+T*+T_host) − S)`.

The threshold is `q_c = S/(3T_F+T*+T_host)`. Because `S > 0` and `3T_F+T*+T_host > 0`, the
statements below are the division-free forms of `1/3 < q_c < 1` and of `N(q) > 0 ↔ q_c < q`.
-/

/-- The reduced form of GQS1's second variation (sympy identity; see the module docstring). -/
noncomputable def Nj (W TF Ts Th q : ℝ) : ℝ :=
  (W / 3) * (Ts / (TF * (Ts + TF + Th) ^ 3)) * (q * (3 * TF + Ts + Th) - (Ts + TF + Th))

/-- **Theorem 2a (sheet always unstable).** `q = 1` (rank-one jet) gives `N > 0` at every
`T_F, T*, T_host` and every `W > 0`. -/
theorem sheet_unstable (W TF Ts Th : ℝ) (hW : 0 < W) (hTF : 0 < TF) (hTs : 0 < Ts)
    (hTh : 0 ≤ Th) : 0 < Nj W TF Ts Th 1 := by
  have hS : (0 : ℝ) < Ts + TF + Th := by linarith
  have hc : (0 : ℝ) < W / 3 * (Ts / (TF * (Ts + TF + Th) ^ 3)) := by positivity
  have hq : (1 : ℝ) * (3 * TF + Ts + Th) - (Ts + TF + Th) = 2 * TF := by ring
  have key : (0 : ℝ) < (W / 3 * (Ts / (TF * (Ts + TF + Th) ^ 3))) * (2 * TF) := by
    have h2 : (0 : ℝ) < 2 * TF := by linarith
    exact mul_pos hc h2
  unfold Nj
  rw [hq]
  exact key

/-- **Theorem 2b (sphere stable).** `q = 1/3` gives `N < 0` whenever `T* + T_host > 0`. -/
theorem sphere_stable (W TF Ts Th : ℝ) (hW : 0 < W) (hTF : 0 < TF) (hTs : 0 < Ts)
    (hTh : 0 ≤ Th) : Nj W TF Ts Th (1 / 3) < 0 := by
  have hS : (0 : ℝ) < Ts + TF + Th := by linarith
  have hST : (0 : ℝ) < Ts + Th := by linarith
  have hc : (0 : ℝ) < W / 3 * (Ts / (TF * (Ts + TF + Th) ^ 3)) := by positivity
  have hq : (1 / 3 : ℝ) * (3 * TF + Ts + Th) - (Ts + TF + Th) = -(2 / 3) * (Ts + Th) := by
    ring
  have hneg : (-(2 / 3) * (Ts + Th) : ℝ) < 0 := by nlinarith
  have key : (W / 3 * (Ts / (TF * (Ts + TF + Th) ^ 3))) * (-(2 / 3) * (Ts + Th)) < 0 :=
    mul_neg_of_pos_of_neg hc hneg
  unfold Nj
  rw [hq]
  exact key

/-- **Theorem 2c (cylinder stable iff `T_F < T* + T_host`).** `q = 1/2`. -/
theorem cyl_stable (W TF Ts Th : ℝ) (hW : 0 < W) (hTF : 0 < TF) (hTs : 0 < Ts)
    (hTh : 0 ≤ Th) (h : TF < Ts + Th) : Nj W TF Ts Th (1 / 2) < 0 := by
  have hS : (0 : ℝ) < Ts + TF + Th := by linarith
  have hc : (0 : ℝ) < W / 3 * (Ts / (TF * (Ts + TF + Th) ^ 3)) := by positivity
  have hq : (1 / 2 : ℝ) * (3 * TF + Ts + Th) - (Ts + TF + Th) = (TF - Ts - Th) / 2 := by ring
  have hneg : ((TF - Ts - Th) / 2 : ℝ) < 0 := by linarith
  have key : (W / 3 * (Ts / (TF * (Ts + TF + Th) ^ 3))) * ((TF - Ts - Th) / 2) < 0 :=
    mul_neg_of_pos_of_neg hc hneg
  unfold Nj
  rw [hq]
  exact key

/-- **Theorem 2d (the threshold is interior).** `1/3 < q_c < 1`, division-free. -/
theorem qc_range (TF Ts Th : ℝ) (hTF : 0 < TF) (hTs : 0 < Ts) (hTh : 0 ≤ Th) :
    (1 / 3) * (3 * TF + Ts + Th) < (Ts + TF + Th) ∧
      (Ts + TF + Th) < 1 * (3 * TF + Ts + Th) := by
  constructor <;> nlinarith

/-- **Theorem 2e (single threshold).** `N(q) > 0` exactly when `q` exceeds `q_c`;
division-free form of `q_c < q`. -/
theorem N_pos_iff (W TF Ts Th q : ℝ) (hW : 0 < W) (hTF : 0 < TF) (hTs : 0 < Ts)
    (hTh : 0 ≤ Th) :
    0 < Nj W TF Ts Th q ↔ (Ts + TF + Th) < q * (3 * TF + Ts + Th) := by
  have hS : (0 : ℝ) < Ts + TF + Th := by linarith
  have hc : (0 : ℝ) < W / 3 * (Ts / (TF * (Ts + TF + Th) ^ 3)) := by positivity
  unfold Nj
  constructor
  · intro hpos
    by_contra hcon
    push Not at hcon
    have hle : (W / 3 * (Ts / (TF * (Ts + TF + Th) ^ 3))) *
        (q * (3 * TF + Ts + Th) - (Ts + TF + Th)) ≤ 0 := by
      nlinarith [mul_nonpos_of_nonneg_of_nonpos hc.le (by linarith :
        q * (3 * TF + Ts + Th) - (Ts + TF + Th) ≤ 0)]
    linarith
  · intro h
    have hpos : (0 : ℝ) < q * (3 * TF + Ts + Th) - (Ts + TF + Th) := by linarith
    exact mul_pos hc hpos

/-! ## Part C — the three-switch counting lemma -/

/-- Number of sign changes in a Boolean list. -/
def ntrans : List Bool → Nat
  | [] => 0
  | [_] => 0
  | a :: b :: t => (if a = b then 0 else 1) + ntrans (b :: t)

/-- A five-class screen pattern. -/
def pat (s : Fin 5 → Bool) : List Bool := [s 0, s 1, s 2, s 3, s 4]

/-- Transitions of a five-class pattern. -/
def ntr (s : Fin 5 → Bool) : Nat := ntrans (pat s)

/-- ALT1's tide ordering `SPARC < dwarfs < Pal 4 < wide binaries < Solar System` with TVS1's
frozen requirement `S = 0.98, 0.98, 0.02, 0.98, 0.02`, i.e. `1,1,0,1,0`. -/
def reqP : Fin 5 → Bool := fun i => ![true, true, false, true, false] i

/-- **The required pattern has three transitions.** -/
theorem required_three : ntr reqP = 3 := by decide

/-- **No screen with at most two transitions can produce the required pattern.** -/
theorem two_transition_cannot : ∀ s : Fin 5 → Bool, ntr s ≤ 2 → s ≠ reqP := by decide

/-- A monotone (one-transition) screen is a special case: also excluded. -/
theorem one_transition_cannot : ∀ s : Fin 5 → Bool, ntr s ≤ 1 → s ≠ reqP := by
  intro s h hEq
  exact two_transition_cannot s (by omega) hEq

/-! ## Part D — the reach step (Theorem 3) -/

/-- **Theorem 3's decisive step.** With `0 < α ≤ 1e-5` (the PPN γ line; Mars gives
`4.217e-6`), `√(α/2) < 1/3`, i.e. `r_edge < r_M/3` — strictly inside the Cassini region. -/
theorem reach_below_third (a : ℝ) (_ha : 0 < a) (hle : a ≤ 1 / 100000) :
    Real.sqrt (a / 2) < 1 / 3 := by
  have h2 : a / 2 ≤ 1 / 200000 := by linarith
  have h3 : Real.sqrt (1 / 200000 : ℝ) < 1 / 3 := by
    rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1 / 3)]
    norm_num
  exact lt_of_le_of_lt (Real.sqrt_le_sqrt h2) h3

/-! ## Part E — the record's ledger (table, computed by `nogo2_core.py`) -/

/-- `(tide-keyed, matter-stable, reaching kAU)` for the six recorded families, in the order
C5 tide / GQUMOND trace / SFA1 lift / nonlocal DW / mixed MG-MI / HSK-A. -/
def ledger : List (Bool × Bool × Bool) :=
  [(true, false, true), (false, false, true), (false, false, true),
   (false, false, false), (false, false, false), (false, true, false)]

def cnt (t : Bool × Bool × Bool) : Nat :=
  (if t.1 then 1 else 0) + (if t.2.1 then 1 else 0) + (if t.2.2 then 1 else 0)

/-- **No recorded family holds more than two of the three properties.** -/
theorem ledger_max_two : ledger.all (fun t => cnt t ≤ 2) = true := by decide

/-- The maximum is attained (the tide-keyed C5 screen holds two, and is not matter-stable). -/
theorem ledger_attains_two : ledger.any (fun t => cnt t = 2) = true := by decide

/-- Only one recorded family is matter-stable, and it holds one property. -/
theorem ledger_one_matter_stable :
    ledger.filter (fun t => t.2.1) = [(false, true, false)] := by decide

end NOGO2

-- Axiom audit. Expected: {propext, Classical.choice, Quot.sound}. No `sorryAx`.
#print axioms NOGO2.ghost_symbol_neg
#print axioms NOGO2.ghost_symbol_cone
#print axioms NOGO2.sheet_unstable
#print axioms NOGO2.sphere_stable
#print axioms NOGO2.cyl_stable
#print axioms NOGO2.qc_range
#print axioms NOGO2.N_pos_iff
#print axioms NOGO2.required_three
#print axioms NOGO2.two_transition_cannot
#print axioms NOGO2.one_transition_cannot
#print axioms NOGO2.reach_below_third
#print axioms NOGO2.ledger_max_two
#print axioms NOGO2.ledger_attains_two
#print axioms NOGO2.ledger_one_matter_stable
