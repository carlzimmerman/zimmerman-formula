import FPC1_A1
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.FDeriv.Extend

/-!
# FPC1 addendum A10 (FRW) — the clock's cold sector on flat FRW from its own reduced action

Lane FPC1, addendum A10 (FROZEN_CRITERIA_A10.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.
Footings never pooled. The cold component is cold dark energy.

Setting (c = 1): flat FRW with lapse N(t), scale factor a(t), homogeneous clock tau(t), Q = tau'/N.
The clock's cold term is f(Q); the homogeneous reduced Lagrangian is L = N a^3 f(tau'/N) (MINISUPERSPACE; the
reduction of the covariant action to this L is CITED, not derived here). All Euler-Lagrange expressions, the charge,
the energy density and the pressure are built from JET-SLOT PARTIALS (`pdF`: a `deriv` along one slot alone, A6's
discipline); none is defined as its target.

* F1 `EL_tau_eq`, `nF_eq`, `charge_deriv_zero`, `charge_const_on`, `charge_const`.
* F2 `eps_eq`, `p_eq`, `continuity`, `continuity_deriv`.
* F3 `quad_*`: the record's f = mu^2 (Q - 1)^2/(2K): dust plus an a^-6 stiff part.
* F4 `F_zero`, `F_right_deriv_zero` (ONE-SIDED, within [0, inf)), `F_left_deriv_one`, `F_not_two_sided`,
  `Fq_*`, `lawStress_zero`, `comoving_accel_zero`.
* F5 `share_const`, `total_density`, `dust_conserved`, `clock_conserved_full`, `stiff_conserved`, `toEinsteinFRW`.
* F6 `stiff_ratio_P9`, `stiff_ratio_BBN`, `stiff_ratio_KiDS_not_small`.
-/

open Filter Topology Real Set

namespace FPC1A10

noncomputable section

set_option linter.unusedSectionVars false

/-! ## 0. Jet slots of the homogeneous configuration and the reduced Lagrangian -/

/-- jet slots: lapse N, scale factor a, clock tau, clock velocity tau' -/
inductive SF
  | N | a | tau | taut
  deriving DecidableEq

abbrev PtF := SF → ℝ

/-- THE REDUCED LAGRANGIAN at a jet point: L = N a^3 f(tau'/N) -/
def Lred (f : ℝ → ℝ) (P : PtF) : ℝ := P .N * P .a ^ 3 * f (P .taut / P .N)

/-- the jet partial in slot `k`: a `deriv` along that slot alone -/
def pdF (L : PtF → ℝ) (k : SF) (P : PtF) : ℝ := deriv (fun s => L (Function.update P k s)) (P k)

theorem pd_tau (f : ℝ → ℝ) (P : PtF) : pdF (Lred f) .tau P = 0 := by
  unfold pdF
  have e : (fun s => Lred f (Function.update P .tau s)) = fun _ => Lred f P := by
    funext s; simp [Lred]
  rw [e, deriv_const]

theorem pd_taut {f : ℝ → ℝ} {d : ℝ} (P : PtF) (hN : P .N ≠ 0) (hf : HasDerivAt f d (P .taut / P .N)) :
    pdF (Lred f) .taut P = P .a ^ 3 * d := by
  unfold pdF
  have e : (fun s => Lred f (Function.update P .taut s)) = fun s => P .N * P .a ^ 3 * f (s / P .N) := by
    funext s; simp [Lred]
  rw [e]
  have h1 : HasDerivAt (fun s => s / P .N) (1 / P .N) (P .taut) := (hasDerivAt_id _).div_const _
  have h2 : HasDerivAt (fun s => P .N * P .a ^ 3 * f (s / P .N)) (P .N * P .a ^ 3 * (d * (1 / P .N))) (P .taut) :=
    (hf.comp (P .taut) h1).const_mul (P .N * P .a ^ 3)
  rw [h2.deriv]; field_simp

theorem pd_N {f : ℝ → ℝ} {d : ℝ} (P : PtF) (hN : P .N ≠ 0) (hf : HasDerivAt f d (P .taut / P .N)) :
    pdF (Lred f) .N P = P .a ^ 3 * (f (P .taut / P .N) - P .taut / P .N * d) := by
  unfold pdF
  have e : (fun s => Lred f (Function.update P .N s)) = fun s => s * P .a ^ 3 * f (P .taut / s) := by
    funext s; simp [Lred]
  rw [e]
  have h1 : HasDerivAt (fun s => P .taut / s) (-(P .taut) / P .N ^ 2) (P .N) := by
    have := (hasDerivAt_inv hN).const_mul (P .taut)
    refine (this.congr_deriv (by field_simp)).congr_of_eventuallyEq ?_
    exact Eventually.of_forall fun s => by simp [div_eq_mul_inv]
  have h2 : HasDerivAt (fun s => s * P .a ^ 3 * f (P .taut / s))
      (1 * P .a ^ 3 * f (P .taut / P .N) + P .N * P .a ^ 3 * (d * (-(P .taut) / P .N ^ 2))) (P .N) :=
    ((hasDerivAt_id' (P .N)).mul_const (P .a ^ 3)).mul (hf.comp (P .N) h1)
  rw [h2.deriv]; field_simp; ring

theorem pd_a (f : ℝ → ℝ) (P : PtF) :
    pdF (Lred f) .a P = 3 * P .N * P .a ^ 2 * f (P .taut / P .N) := by
  unfold pdF
  have e : (fun s => Lred f (Function.update P .a s)) = fun s => P .N * s ^ 3 * f (P .taut / P .N) := by
    funext s; simp [Lred]
  rw [e]
  have h := (((hasDerivAt_pow 3 (P .a)).const_mul (P .N)).mul_const (f (P .taut / P .N)))
  rw [h.deriv]; push_cast; ring

/-- the jet of a homogeneous configuration at unit lapse N = 1 -/
def jetF (a tau : ℝ → ℝ) (t : ℝ) : PtF
  | .N => 1
  | .a => a t
  | .tau => tau t
  | .taut => deriv tau t

/-- the Euler-Lagrange expression of a first-order Lagrangian in the slot tau (with velocity slot tau') -/
def ELtau (L : PtF → ℝ) (a tau : ℝ → ℝ) (t : ℝ) : ℝ :=
  pdF L .tau (jetF a tau t) - deriv (fun s => pdF L .taut (jetF a tau s)) t

/-- the clock's charge density: the momentum conjugate to tau per unit comoving volume, n := (1/a^3) dL/dtau' -/
def nF (f : ℝ → ℝ) (a tau : ℝ → ℝ) (t : ℝ) : ℝ := pdF (Lred f) .taut (jetF a tau t) / a t ^ 3

/-- the energy density from the lapse variation: eps := -(1/a^3) dL/dN at N = 1 -/
def epsF (f : ℝ → ℝ) (a tau : ℝ → ℝ) (t : ℝ) : ℝ := -(1 / a t ^ 3) * pdF (Lred f) .N (jetF a tau t)

/-- the pressure from the scale-factor variation: p := (1/(3 a^2)) dL/da at N = 1 -/
def pF (f : ℝ → ℝ) (a tau : ℝ → ℝ) (t : ℝ) : ℝ := 1 / (3 * a t ^ 2) * pdF (Lred f) .a (jetF a tau t)

/-! ## F1: the clock's charge -/

section F1

variable {f f' f'' a a' tau v v' : ℝ → ℝ}
  (hf : ∀ q, HasDerivAt f (f' q) q) (hf' : ∀ q, HasDerivAt f' (f'' q) q)
  (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
  (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
include hf hf' ha hda htau hv

theorem jet_taut (t : ℝ) : jetF a tau t .taut / jetF a tau t .N = v t := by
  simp [jetF, (htau t).deriv]

/-- the momentum slot along the path: dL/dtau' = a^3 f'(Q) with Q = tau' (N = 1) -/
theorem pd_taut_path (t : ℝ) : pdF (Lred f) .taut (jetF a tau t) = a t ^ 3 * f' (v t) := by
  have h := pd_taut (f := f) (jetF a tau t) (by simp [jetF]) (by rw [jet_taut hf hf' ha hda htau hv]; exact hf _)
  simpa [jetF] using h

/-- d/dt [a^3 f'(Q)] -/
theorem charge_hasDeriv (t : ℝ) :
    HasDerivAt (fun s => a s ^ 3 * f' (v s)) (3 * a t ^ 2 * a' t * f' (v t) + a t ^ 3 * (f'' (v t) * v' t)) t := by
  have h := ((hda t).pow 3).mul ((hf' (v t)).comp t (hv t))
  refine h.congr_deriv ?_
  simp only [Function.comp_apply, Pi.pow_apply]; push_cast; ring

/-- **F1**: the tau equation of L = N a^3 f(tau'/N) at N = 1 is -d/dt[a^3 f'(Q)] -/
theorem EL_tau_eq (t : ℝ) : ELtau (Lred f) a tau t = -deriv (fun s => a s ^ 3 * f' (v s)) t := by
  unfold ELtau
  rw [pd_tau]
  have e : (fun s => pdF (Lred f) .taut (jetF a tau s)) = fun s => a s ^ 3 * f' (v s) :=
    funext (pd_taut_path hf hf' ha hda htau hv)
  rw [e]; ring

/-- F1, explicitly: EL_tau = -(3 a^2 a' f'(Q) + a^3 f''(Q) Q') -/
theorem EL_tau_explicit (t : ℝ) :
    ELtau (Lred f) a tau t = -(3 * a t ^ 2 * a' t * f' (v t) + a t ^ 3 * (f'' (v t) * v' t)) := by
  rw [EL_tau_eq hf hf' ha hda htau hv, (charge_hasDeriv hf hf' ha hda htau hv t).deriv]

/-- F1: the charge density from the action is n = f'(Q) -/
theorem nF_eq (t : ℝ) : nF f a tau t = f' (v t) := by
  unfold nF; rw [pd_taut_path hf hf' ha hda htau hv]
  have := (ha t).ne'; field_simp

/-- **F1**: on shell at t (EL_tau = 0 at t), d/dt (a^3 n) = 0 at t -/
theorem charge_deriv_zero (t : ℝ) (hEL : ELtau (Lred f) a tau t = 0) :
    HasDerivAt (fun s => a s ^ 3 * nF f a tau s) 0 t := by
  have e : (fun s => a s ^ 3 * nF f a tau s) = fun s => a s ^ 3 * f' (v s) := by
    funext s; rw [nF_eq hf hf' ha hda htau hv]
  rw [e]
  have h := charge_hasDeriv hf hf' ha hda htau hv t
  have h0 := EL_tau_explicit hf hf' ha hda htau hv t
  rw [hEL] at h0
  exact h.congr_deriv (by linarith)

/-- **F1 (interval)**: if the tau equation holds on [t0, t1], then a^3 n is constant there -/
theorem charge_const_on {t0 t1 : ℝ} (hEL : ∀ t ∈ Icc t0 t1, ELtau (Lred f) a tau t = 0) :
    ∀ t ∈ Icc t0 t1, a t ^ 3 * nF f a tau t = a t0 ^ 3 * nF f a tau t0 := by
  have e : (fun s => a s ^ 3 * nF f a tau s) = fun s => a s ^ 3 * f' (v s) := by
    funext s; rw [nF_eq hf hf' ha hda htau hv]
  have hc : ContinuousOn (fun s => a s ^ 3 * nF f a tau s) (Icc t0 t1) := by
    rw [e]; intro s _
    exact (charge_hasDeriv hf hf' ha hda htau hv s).continuousAt.continuousWithinAt
  exact constant_of_has_deriv_right_zero hc fun t ht =>
    (charge_deriv_zero hf hf' ha hda htau hv t (hEL t (Ico_subset_Icc_self ht))).hasDerivWithinAt

/-- **F1 (global)**: if the tau equation holds at every time, a^3 n is the same at every time -/
theorem charge_const (hEL : ∀ t, ELtau (Lred f) a tau t = 0) (t : ℝ) :
    a t ^ 3 * nF f a tau t = a 0 ^ 3 * nF f a tau 0 := by
  rcases le_total 0 t with h | h
  · exact charge_const_on hf hf' ha hda htau hv (fun s _ => hEL s) t ⟨h, le_rfl⟩
  · exact (charge_const_on hf hf' ha hda htau hv (t0 := t) (t1 := 0) (fun s _ => hEL s) 0
      ⟨h, le_rfl⟩).symm

/-! ## F2: energy density, pressure and continuity from the action -/

/-- **F2**: eps = -(1/a^3) dL/dN at N = 1 equals Q f'(Q) - f(Q) -/
theorem eps_eq (t : ℝ) : epsF f a tau t = v t * f' (v t) - f (v t) := by
  unfold epsF
  have h := pd_N (f := f) (jetF a tau t) (by simp [jetF]) (by rw [jet_taut hf hf' ha hda htau hv]; exact hf _)
  rw [h, jet_taut hf hf' ha hda htau hv]
  have := (ha t).ne'
  simp only [jetF]; field_simp; ring

/-- **F2**: p = (1/(3 a^2)) dL/da at N = 1 equals f(Q) -/
theorem p_eq (t : ℝ) : pF f a tau t = f (v t) := by
  unfold pF
  rw [pd_a, jet_taut hf hf' ha hda htau hv]
  have := (ha t).ne'
  simp only [jetF]; field_simp

/-- **F2 (continuity)**: on shell at t, eps has derivative -3 (a'/a)(eps + p) at t -/
theorem continuity (t : ℝ) (hEL : ELtau (Lred f) a tau t = 0) :
    HasDerivAt (epsF f a tau) (-(3 * (a' t / a t)) * (epsF f a tau t + pF f a tau t)) t := by
  have e : epsF f a tau = fun s => v s * f' (v s) - f (v s) := funext (eps_eq hf hf' ha hda htau hv)
  have h0 := EL_tau_explicit hf hf' ha hda htau hv t
  rw [hEL] at h0
  have hat := (ha t).ne'
  have hkey : f'' (v t) * v' t = -(3 * (a' t / a t)) * f' (v t) := by
    have e3 : a t ^ 3 * (-(3 * (a' t / a t)) * f' (v t)) = -(3 * a t ^ 2 * a' t * f' (v t)) := by
      rw [div_eq_mul_inv]
      have : a t ^ 3 * (a t)⁻¹ = a t ^ 2 := by
        rw [pow_succ, mul_assoc, mul_inv_cancel₀ hat, mul_one]
      linear_combination (-(3 * a' t * f' (v t))) * this
    have h4 : a t ^ 3 * (f'' (v t) * v' t) = a t ^ 3 * (-(3 * (a' t / a t)) * f' (v t)) := by
      rw [e3]; linarith
    exact mul_left_cancel₀ (pow_ne_zero 3 hat) h4
  have hd := ((hv t).mul ((hf' (v t)).comp t (hv t))).sub ((hf (v t)).comp t (hv t))
  have hd' : HasDerivAt (epsF f a tau)
      (v' t * (f' ∘ v) t + v t * (f'' (v t) * v' t) - f' (v t) * v' t) t := by
    rw [e]; exact hd
  refine hd'.congr_deriv ?_
  rw [eps_eq hf hf' ha hda htau hv, p_eq hf hf' ha hda htau hv]
  simp only [Function.comp_apply]
  linear_combination (v t) * hkey

/-- **F2 (continuity, as an equation)**: d eps/dt + 3 (a'/a)(eps + p) = 0 -/
theorem continuity_deriv (t : ℝ) (hEL : ELtau (Lred f) a tau t = 0) :
    deriv (epsF f a tau) t + 3 * (a' t / a t) * (epsF f a tau t + pF f a tau t) = 0 := by
  rw [(continuity hf hf' ha hda htau hv t hEL).deriv]; ring

end F1

/-! ## F3: the record's quadratic f -/

/-- the record's cold term f(Q) = mu^2 (Q - 1)^2/(2K) -/
def fq (μ K : ℝ) (q : ℝ) : ℝ := μ ^ 2 * (q - 1) ^ 2 / (2 * K)
/-- its derivative (proved below, `fq_hasDeriv`) -/
def fq' (μ K : ℝ) (q : ℝ) : ℝ := μ ^ 2 * (q - 1) / K
/-- its second derivative (proved below, `fq'_hasDeriv`) -/
def fq'' (μ K : ℝ) (_ : ℝ) : ℝ := μ ^ 2 / K

theorem fq_hasDeriv (μ K q : ℝ) : HasDerivAt (fq μ K) (fq' μ K q) q := by
  have h := ((((hasDerivAt_id q).sub_const 1).pow 2).const_mul (μ ^ 2)).div_const (2 * K)
  unfold fq fq'
  refine h.congr_deriv ?_
  simp only [id]; push_cast
  field_simp

theorem fq'_hasDeriv (μ K q : ℝ) : HasDerivAt (fq' μ K) (fq'' μ K q) q := by
  have h := (((hasDerivAt_id q).sub_const 1).const_mul (μ ^ 2)).div_const K
  unfold fq' fq''
  refine h.congr_deriv ?_
  simp

/-- algebra of the quadratic f at a point: with n = mu^2 (Q - 1)/K, Q n - f = n + K n^2/(2 mu^2), f = K n^2/(2 mu^2) -/
theorem quad_alg {μ K : ℝ} (hμ : μ ≠ 0) (hK : K ≠ 0) (Q : ℝ) :
    Q * fq' μ K Q - fq μ K Q = fq' μ K Q + K * fq' μ K Q ^ 2 / (2 * μ ^ 2) ∧
    fq μ K Q = K * fq' μ K Q ^ 2 / (2 * μ ^ 2) := by
  unfold fq fq'
  constructor
  · field_simp; ring
  · field_simp

section F3

variable {μ K : ℝ} (hμ : 0 < μ) (hK : 0 < K) {a a' tau v v' : ℝ → ℝ}
  (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
  (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
include hμ hK ha hda htau hv

/-- **F3**: n = mu^2 (Q - 1)/K -/
theorem quad_n (t : ℝ) : nF (fq μ K) a tau t = μ ^ 2 * (v t - 1) / K :=
  nF_eq (fq_hasDeriv μ K) (fq'_hasDeriv μ K) ha hda htau hv t

/-- **F3**: eps = n + K n^2/(2 mu^2) -/
theorem quad_eps (t : ℝ) :
    epsF (fq μ K) a tau t = nF (fq μ K) a tau t + K * nF (fq μ K) a tau t ^ 2 / (2 * μ ^ 2) := by
  rw [eps_eq (fq_hasDeriv μ K) (fq'_hasDeriv μ K) ha hda htau hv,
    nF_eq (fq_hasDeriv μ K) (fq'_hasDeriv μ K) ha hda htau hv]
  exact (quad_alg hμ.ne' hK.ne' (v t)).1

/-- **F3**: p = K n^2/(2 mu^2) -/
theorem quad_p (t : ℝ) : pF (fq μ K) a tau t = K * nF (fq μ K) a tau t ^ 2 / (2 * μ ^ 2) := by
  rw [p_eq (fq_hasDeriv μ K) (fq'_hasDeriv μ K) ha hda htau hv,
    nF_eq (fq_hasDeriv μ K) (fq'_hasDeriv μ K) ha hda htau hv]
  exact (quad_alg hμ.ne' hK.ne' (v t)).2

/-- **F3**: with n a^3 = N0: eps = N0/a^3 + K N0^2/(2 mu^2 a^6) (dust plus a stiff part falling as a^-6) -/
theorem quad_eps_scaling {N0 t : ℝ} (hN : a t ^ 3 * nF (fq μ K) a tau t = N0) :
    epsF (fq μ K) a tau t = N0 / a t ^ 3 + K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 6) := by
  rw [quad_eps hμ hK ha hda htau hv]
  have hat := (ha t).ne'
  have hn : nF (fq μ K) a tau t = N0 / a t ^ 3 := by field_simp; linarith
  rw [hn]; field_simp

/-- **F3**: p with n a^3 = N0: p = K N0^2/(2 mu^2 a^6) -/
theorem quad_p_scaling {N0 t : ℝ} (hN : a t ^ 3 * nF (fq μ K) a tau t = N0) :
    pF (fq μ K) a tau t = K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 6) := by
  rw [quad_p hμ hK ha hda htau hv]
  have hat := (ha t).ne'
  have hn : nF (fq μ K) a tau t = N0 / a t ^ 3 := by field_simp; linarith
  rw [hn]; field_simp

/-- **F3**: the departure from pure dust, |eps a^3 - N0| = K N0^2/(2 mu^2 a^3) -/
theorem quad_departure {N0 t : ℝ} (hN : a t ^ 3 * nF (fq μ K) a tau t = N0) :
    |epsF (fq μ K) a tau t * a t ^ 3 - N0| = K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 3) := by
  rw [quad_eps_scaling hμ hK ha hda htau hv hN]
  have hat := ha t
  have e : (N0 / a t ^ 3 + K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 6)) * a t ^ 3 - N0 =
      K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 3) := by field_simp; ring
  have hpos : 0 ≤ K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 3) :=
    div_nonneg (mul_nonneg hK.le (sq_nonneg _)) (mul_pos (mul_pos two_pos (pow_pos hμ 2)) (pow_pos hat 3)).le
  rw [e, abs_of_nonneg hpos]

/-- **F3**: equation of state w = p/eps = K n/(2 mu^2 + K n) for n > 0 -/
theorem quad_w (t : ℝ) (hn : 0 < nF (fq μ K) a tau t) :
    pF (fq μ K) a tau t / epsF (fq μ K) a tau t =
      K * nF (fq μ K) a tau t / (2 * μ ^ 2 + K * nF (fq μ K) a tau t) := by
  rw [quad_p hμ hK ha hda htau hv, quad_eps hμ hK ha hda htau hv]
  have hm2 : 0 < μ ^ 2 := pow_pos hμ 2
  have hden : 2 * μ ^ 2 + K * nF (fq μ K) a tau t ≠ 0 := by
    have := mul_pos hK hn; linarith
  have hden2 : nF (fq μ K) a tau t + K * nF (fq μ K) a tau t ^ 2 / (2 * μ ^ 2) ≠ 0 := by
    have := mul_pos hK (pow_pos hn 2)
    have : 0 < K * nF (fq μ K) a tau t ^ 2 / (2 * μ ^ 2) := by positivity
    linarith
  rw [div_eq_div_iff hden2 hden]
  field_simp

/-- **F3**: the stiff-to-dust ratio p/n = K n/(2 mu^2) = (Q - 1)/2 -/
theorem quad_stiff_ratio (t : ℝ) (hn : nF (fq μ K) a tau t ≠ 0) :
    pF (fq μ K) a tau t / nF (fq μ K) a tau t = K * nF (fq μ K) a tau t / (2 * μ ^ 2) ∧
    K * nF (fq μ K) a tau t / (2 * μ ^ 2) = (v t - 1) / 2 := by
  constructor
  · rw [quad_p hμ hK ha hda htau hv]; field_simp
  · rw [quad_n hμ hK ha hda htau hv]; field_simp

end F3

/-! ## F4: the law sector at zero acceleration -/

open DRV1 in
/-- **F4**: F(0) = 0 for the law's F (DRV1's `F`; FPC1's F_q = F on s >= 0 by `F_forced`; A5's Fj = F/2) -/
theorem F_zero : DRV1.F 0 = 0 := by simp [DRV1.F]

theorem F_continuous : Continuous DRV1.F := by
  unfold DRV1.F
  refine (continuous_id.sub (continuous_const.mul Real.continuous_sqrt)).add
    (continuous_const.mul ((continuous_const.add Real.continuous_sqrt).log fun x => ?_))
  have := Real.sqrt_nonneg x
  show (1 : ℝ) + Real.sqrt x ≠ 0
  exact ne_of_gt (by linarith)

/-- **F4**: the ONE-SIDED derivative of F at 0, within [0, inf) (where s = A^2 lives), is 0 -/
theorem F_right_deriv_zero : HasDerivWithinAt DRV1.F 0 (Ici 0) 0 := by
  refine hasDerivWithinAt_Ici_of_tendsto_deriv (s := Ioi 0)
    (fun x hx => (DRV1.F_hasDeriv hx).differentiableAt.differentiableWithinAt)
    F_continuous.continuousAt.continuousWithinAt self_mem_nhdsWithin ?_
  have hg : Continuous fun x : ℝ => Real.sqrt x / (1 + Real.sqrt x) :=
    Real.continuous_sqrt.div (continuous_const.add Real.continuous_sqrt) fun x => ne_of_gt (by positivity)
  have ht : Tendsto (fun x : ℝ => Real.sqrt x / (1 + Real.sqrt x)) (𝓝[>] 0) (𝓝 0) := by
    have := (hg.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi (0 : ℝ)))
    simpa using this
  refine ht.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with x hx
  exact (DRV1.F_hasDeriv hx).deriv.symm

/-- F4: Lean's F on s <= 0 (where sqrt s = 0) is s itself, so its LEFT derivative at 0 is 1 -/
theorem F_left_deriv_one : HasDerivWithinAt DRV1.F 1 (Iic 0) 0 := by
  refine (hasDerivAt_id (0 : ℝ)).hasDerivWithinAt.congr (fun s hs => ?_) (by simp [DRV1.F])
  have h0 : Real.sqrt s = 0 := Real.sqrt_eq_zero'.2 hs
  simp [DRV1.F, h0]

/-- **F4**: F has NO two-sided derivative at 0 (as a function on all of R in Lean's convention); the true statement
    is the one-sided one, `F_right_deriv_zero` -/
theorem F_not_two_sided : ¬ ∃ d, HasDerivAt DRV1.F d 0 := by
  rintro ⟨d, hd⟩
  have h1 := (hd.hasDerivWithinAt (s := Ici 0)).derivWithin (uniqueDiffWithinAt_Ici 0)
  have h2 := (hd.hasDerivWithinAt (s := Iic 0)).derivWithin (uniqueDiffWithinAt_Iic 0)
  rw [F_right_deriv_zero.derivWithin (uniqueDiffWithinAt_Ici 0)] at h1
  rw [F_left_deriv_one.derivWithin (uniqueDiffWithinAt_Iic 0)] at h2
  rw [← h1] at h2; exact one_ne_zero h2

/-- F4 for the first principles' F_q: F_q(0) = 0 and its one-sided derivative at 0 is 0 -/
theorem Fq_zero_deriv (FP : FPC1.FirstPrinciples) :
    FP.Fq 0 = 0 ∧ HasDerivWithinAt FP.Fq 0 (Ici 0) 0 :=
  ⟨FP.Fq_zero, F_right_deriv_zero.congr (fun s hs => FP.F_forced s hs) (FP.F_forced 0 le_rfl)⟩

/-- a stress template of the law sector (its FORM is CITED, not derived): with s = g_{mu nu} A^mu A^nu,
    c1 F(s) g_ij + c2 F'(s) g_ij + c3 F'(s) A_i A_j, with F' the one-sided derivative on [0, inf) -/
def lawStress (c1 c2 c3 : ℝ) (g : Fin 4 → Fin 4 → ℝ) (A : Fin 4 → ℝ) (i j : Fin 4) : ℝ :=
  let s := ∑ μ, ∑ ν, g μ ν * A μ * A ν
  c1 * DRV1.F s * g i j + c2 * derivWithin DRV1.F (Ici 0) s * g i j
    + c3 * derivWithin DRV1.F (Ici 0) s * A i * A j

/-- **F4**: every such stress vanishes at zero acceleration A = 0 -/
theorem lawStress_zero (c1 c2 c3 : ℝ) (g : Fin 4 → Fin 4 → ℝ) (i j : Fin 4) :
    lawStress c1 c2 c3 g 0 i j = 0 := by
  have hd : derivWithin DRV1.F (Ici 0) 0 = 0 := F_right_deriv_zero.derivWithin (uniqueDiffWithinAt_Ici 0)
  simp [lawStress, hd, F_zero]

/-- F4: the comoving four-velocity u = (1, 0, 0, 0) of flat FRW (the unit normal of a homogeneous clock's leaves at
    N = 1) has zero acceleration: u^nu d_nu u^mu + Gamma^mu_{nu l} u^nu u^l = Gamma^mu_00 = 0 (ELV1's connection) -/
theorem comoving_accel_zero {a a' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (x : ELV1.FRW.Pt) (μ : Fin 4) :
    ∑ ν, ELV1.FRW.u ν * ELV1.FRW.pd ν (fun _ => ELV1.FRW.u μ) x
      + ∑ ν, ∑ l, ELV1.FRW.Chr a x μ ν l * ELV1.FRW.u ν * ELV1.FRW.u l = 0 := by
  simp only [ELV1.FRW.christoffel ha hda]
  simp [ELV1.FRW.pd, ELV1.FRW.u, ELV1.FRW.ChrT]
  fin_cases μ <;> simp

/-! ## F5: the share as a ratio of conserved charges, and the bridge to A1 -/

/-- **F5**: with baryons as conserved dust (n_b a^3 = B0 > 0, PREMISE) and the clock's charge n a^3 = N0 (F1),
    X(t) = n(t)/n_b(t) = N0/B0 at every time: the share is constant; its VALUE is the initial condition N0/B0 -/
theorem share_const {a n nb : ℝ → ℝ} {N0 B0 : ℝ} (ha : ∀ t, 0 < a t) (hB : 0 < B0)
    (hb : ∀ t, nb t * a t ^ 3 = B0) (hn : ∀ t, a t ^ 3 * n t = N0) (t : ℝ) :
    n t / nb t = N0 / B0 := by
  have hat := (ha t).ne'
  have hnb : nb t = B0 / a t ^ 3 := by field_simp; linarith [hb t]
  have hnn : n t = N0 / a t ^ 3 := by field_simp; linarith [hn t]
  rw [hnb, hnn]; field_simp

/-- F5 (from the clock's own action): along a solution of the tau equation (at every time) for the record's f,
    with baryon premise n_b a^3 = B0 > 0, X(t) = n/n_b is the same at every time -/
theorem share_const_action {μ K : ℝ} {a a' tau v v' nb : ℝ → ℝ} {B0 : ℝ}
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (hEL : ∀ t, ELtau (Lred (fq μ K)) a tau t = 0) (hB : 0 < B0) (hb : ∀ t, nb t * a t ^ 3 = B0) (t : ℝ) :
    nF (fq μ K) a tau t / nb t = nF (fq μ K) a tau 0 / nb 0 := by
  have hc := charge_const (fq_hasDeriv μ K) (fq'_hasDeriv μ K) ha hda htau hv hEL
  rw [share_const ha hB hb hc t, share_const ha hB hb hc 0]

/-- **F5 (total density, remainder NOT hidden)**: n_b + eps_clock = (1 + X) n_b + K N0^2/(2 mu^2 a^6), X = N0/B0 -/
theorem total_density {μ K : ℝ} (hμ : 0 < μ) (hK : 0 < K) {a a' tau v v' nb : ℝ → ℝ} {N0 B0 : ℝ}
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (hB : 0 < B0) (hb : ∀ t, nb t * a t ^ 3 = B0) (hN : ∀ t, a t ^ 3 * nF (fq μ K) a tau t = N0) (t : ℝ) :
    nb t + epsF (fq μ K) a tau t = (1 + N0 / B0) * nb t + K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 6) ∧
    pF (fq μ K) a tau t = K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 6) := by
  refine ⟨?_, quad_p_scaling hμ hK ha hda htau hv (hN t)⟩
  rw [quad_eps_scaling hμ hK ha hda htau hv (hN t)]
  have hat := (ha t).ne'
  have hnb : nb t = B0 / a t ^ 3 := by field_simp; linarith [hb t]
  rw [hnb]; field_simp; ring

/-- derivative of B/a^3 -/
theorem dust_hasDeriv {a a' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t) (B : ℝ) (t : ℝ) :
    HasDerivAt (fun s => B / a s ^ 3) (-3 * (a' t / a t) * (B / a t ^ 3)) t := by
  have hat := (ha t).ne'
  have h := ((hda t).pow 3).inv (pow_ne_zero 3 hat)
  have h2 := h.const_mul B
  refine (h2.congr_deriv ?_).congr_of_eventuallyEq (Eventually.of_forall fun s => by simp [div_eq_mul_inv])
  simp only [Pi.pow_apply]; push_cast; field_simp

/-- **F5**: A1's `matter_conserved` for the dust part, AS A THEOREM: with n = B0/a^3 (baryon premise solved) and the
    share X, the content n + X n with zero pressure has zero covariant divergence (ELV1's `divT`) -/
theorem dust_conserved {a a' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t) (B0 X : ℝ) :
    ∀ x ν, ELV1.FRW.divT a (fun t => B0 / a t ^ 3 + X * (B0 / a t ^ 3)) (fun _ => 0) x ν = 0 := by
  have hd : ∀ t, HasDerivAt (fun t => B0 / a t ^ 3 + X * (B0 / a t ^ 3))
      (-3 * (a' t / a t) * (B0 / a t ^ 3) + X * (-3 * (a' t / a t) * (B0 / a t ^ 3))) t :=
    fun t => (dust_hasDeriv ha hda B0 t).add ((dust_hasDeriv ha hda B0 t).const_mul X)
  refine (ELV1.FRW.conservation_iff ha hda hd).mpr fun t => ?_
  ring

/-- **F5**: the stiff part alone (rho = p = S/a^6) is separately conserved -/
theorem stiff_conserved {a a' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t) (S : ℝ) :
    ∀ x ν, ELV1.FRW.divT a (fun t => S / a t ^ 6) (fun t => S / a t ^ 6) x ν = 0 := by
  have hd : ∀ t, HasDerivAt (fun t => S / a t ^ 6) (-6 * (a' t / a t) * (S / a t ^ 6)) t := by
    intro t
    have hat := (ha t).ne'
    have h := (((hda t).pow 6).inv (pow_ne_zero 6 hat)).const_mul S
    refine (h.congr_deriv ?_).congr_of_eventuallyEq (Eventually.of_forall fun s => by simp [div_eq_mul_inv])
    simp only [Pi.pow_apply]; push_cast; field_simp
  refine (ELV1.FRW.conservation_iff ha hda hd).mpr fun t => ?_
  ring

/-- **F5 (the whole non-Lambda sector, from the action)**: baryons (premise) plus the clock's cold sector with the
    eps and p of F2/F3 along a solution of the tau equation: the covariant divergence vanishes (stiff part kept) -/
theorem clock_conserved_full {μ K : ℝ} {a a' tau v v' nb : ℝ → ℝ} {B0 : ℝ}
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (hEL : ∀ t, ELtau (Lred (fq μ K)) a tau t = 0) (hb : ∀ t, nb t * a t ^ 3 = B0) :
    ∀ x ν, ELV1.FRW.divT a (fun t => nb t + epsF (fq μ K) a tau t) (fun t => pF (fq μ K) a tau t) x ν = 0 := by
  have hf := fq_hasDeriv μ K
  have hf' := fq'_hasDeriv μ K
  have hnb : nb = fun t => B0 / a t ^ 3 := by
    funext t; have hat := (ha t).ne'; field_simp; linarith [hb t]
  have hd : ∀ t, HasDerivAt (fun t => nb t + epsF (fq μ K) a tau t)
      (-3 * (a' t / a t) * (B0 / a t ^ 3) + (-(3 * (a' t / a t)) *
        (epsF (fq μ K) a tau t + pF (fq μ K) a tau t))) t := by
    intro t; rw [hnb]
    exact (dust_hasDeriv ha hda B0 t).add (continuity hf hf' ha hda htau hv t (hEL t))
  refine (ELV1.FRW.conservation_iff ha hda hd).mpr fun t => ?_
  rw [hnb]; ring

/-- **F5 (bridge)**: an `EinsteinFRW` (A1) BUILT with the clock's stiff remainder K N0^2/(2 mu^2 a^6) DROPPED.
    Fields now theorems: `n` (= B0/a^3, from the baryon premise), `dn`, `matter_conserved` (`dust_conserved`).
    Fields still premises: `efe` (Einstein's equation with content rho_L + (1 + X) n, i.e. stiff part dropped),
    the background functions a, a', a'', rho_L, rho_L' and their derivatives, G > 0, X >= 0, a(0) = 1. -/
def toEinsteinFRW {G H0 B0 X : ℝ} (a a' a'' ρL ρL' : ℝ → ℝ) (hG : 0 < G) (hX : 0 ≤ X)
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t)
    (hρL : ∀ t, HasDerivAt ρL (ρL' t) t)
    (hE : ∀ y μ ν, ELV1.FRW.Gup a y μ ν = (8 * π * G) *
      ELV1.FRW.TT a (fun t => ρL t + (B0 / a t ^ 3 + X * (B0 / a t ^ 3))) (fun t => -ρL t + 0) (y 0) μ ν)
    (h0 : a 0 = 1) : FPC1.EinsteinFRW G H0 X where
  a := a
  a' := a'
  a'' := a''
  n := fun t => B0 / a t ^ 3
  n' := fun t => -3 * (a' t / a t) * (B0 / a t ^ 3)
  ρL := ρL
  ρL' := ρL'
  G_pos := hG
  X_nonneg := hX
  a_pos := ha
  da := hda
  da' := hda'
  dn := dust_hasDeriv ha hda B0
  dρL := hρL
  efe := hE
  matter_conserved := dust_conserved ha hda B0 X
  a_zero := h0

/-- F5: the exact content differs from the built `EinsteinFRW`'s right-hand side by exactly the stiff part, in
    density AND pressure: rho_L + n_b + eps_clock = rho_L + (1 + X) n_b + S/a^6 and -rho_L + p_clock = -rho_L + S/a^6,
    S = K N0^2/(2 mu^2), X = N0/B0 -/
theorem exact_content_remainder {μ K : ℝ} (hμ : 0 < μ) (hK : 0 < K) {a a' tau v v' nb ρL : ℝ → ℝ} {N0 B0 : ℝ}
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (hB : 0 < B0) (hb : ∀ t, nb t * a t ^ 3 = B0) (hN : ∀ t, a t ^ 3 * nF (fq μ K) a tau t = N0) (t : ℝ) :
    ρL t + (nb t + epsF (fq μ K) a tau t) =
      ρL t + (B0 / a t ^ 3 + N0 / B0 * (B0 / a t ^ 3)) + K * N0 ^ 2 / (2 * μ ^ 2) / a t ^ 6 ∧
    -ρL t + pF (fq μ K) a tau t = (-ρL t + 0) + K * N0 ^ 2 / (2 * μ ^ 2) / a t ^ 6 := by
  obtain ⟨h1, h2⟩ := total_density hμ hK ha hda htau hv hB hb hN t
  have hat := (ha t).ne'
  have hnb : nb t = B0 / a t ^ 3 := by field_simp; linarith [hb t]
  constructor
  · rw [h1, hnb]; field_simp; ring
  · rw [h2]; field_simp; ring

/-! ## F6: size of the stiff part today (arithmetic; units 1/Mpc^2, c = 1) -/

/-- an upper bracket for K n today in 1/Mpc^2: K n = 4 pi G rho_cold/c^2 = (3/2)(H0/c)^2 Omega_cold <=
    (3/2)(80/299792.458)^2 * 1 < 1.1e-7 (any H0 <= 80 km/s/Mpc, Omega_cold <= 1) -/
theorem Kn_bracket : (3 / 2 : ℝ) * (80 / 299792.458) ^ 2 * 1 < 1.1e-7 := by norm_num

/-- **F6** at FBR1's adopted point P9 (mu = 1e9 per Mpc, A5's `muP9`): for K n <= 1.1e-7 per Mpc^2 (K n >= 0 is not needed),
    K n/(2 mu^2) < 1e-20 -/
theorem stiff_ratio_P9 {Kn : ℝ} (h1 : Kn ≤ 1.1e-7) : Kn / (2 * (1e9 : ℝ) ^ 2) < 1e-20 := by
  rw [div_lt_iff₀ (by norm_num)]; nlinarith

/-- F6 at RPS1's BBN floor (mu = 8.89e6 per Mpc): still below 1e-20 -/
theorem stiff_ratio_BBN {Kn : ℝ} (h1 : Kn ≤ 1.1e-7) : Kn / (2 * (8.89e6 : ℝ) ^ 2) < 1e-20 := by
  rw [div_lt_iff₀ (by norm_num)]; nlinarith

/-- F6 control at RPS1's KiDS-host ceiling (mu = 0.063 per Mpc): with K n = 1e-8 per Mpc^2 (inside the bracket) the
    ratio EXCEEDS 1e-6; the 1e-20 statement holds only for mu at or above the BBN floor -/
theorem stiff_ratio_KiDS_not_small : 1e-6 < (1e-8 : ℝ) / (2 * (0.063 : ℝ) ^ 2) := by norm_num

end

end FPC1A10

#print axioms FPC1A10.SF
#print axioms FPC1A10.PtF
#print axioms FPC1A10.Lred
#print axioms FPC1A10.pdF
#print axioms FPC1A10.jetF
#print axioms FPC1A10.ELtau
#print axioms FPC1A10.nF
#print axioms FPC1A10.epsF
#print axioms FPC1A10.pF
#print axioms FPC1A10.fq
#print axioms FPC1A10.fq'
#print axioms FPC1A10.fq''
#print axioms FPC1A10.pd_tau
#print axioms FPC1A10.pd_taut
#print axioms FPC1A10.pd_N
#print axioms FPC1A10.pd_a
#print axioms FPC1A10.jet_taut
#print axioms FPC1A10.pd_taut_path
#print axioms FPC1A10.charge_hasDeriv
#print axioms FPC1A10.EL_tau_eq
#print axioms FPC1A10.EL_tau_explicit
#print axioms FPC1A10.nF_eq
#print axioms FPC1A10.charge_deriv_zero
#print axioms FPC1A10.charge_const_on
#print axioms FPC1A10.charge_const
#print axioms FPC1A10.eps_eq
#print axioms FPC1A10.p_eq
#print axioms FPC1A10.continuity
#print axioms FPC1A10.continuity_deriv
#print axioms FPC1A10.fq_hasDeriv
#print axioms FPC1A10.fq'_hasDeriv
#print axioms FPC1A10.quad_alg
#print axioms FPC1A10.quad_n
#print axioms FPC1A10.quad_eps
#print axioms FPC1A10.quad_p
#print axioms FPC1A10.quad_eps_scaling
#print axioms FPC1A10.quad_p_scaling
#print axioms FPC1A10.quad_departure
#print axioms FPC1A10.quad_w
#print axioms FPC1A10.quad_stiff_ratio
#print axioms FPC1A10.F_zero
#print axioms FPC1A10.F_continuous
#print axioms FPC1A10.F_right_deriv_zero
#print axioms FPC1A10.F_left_deriv_one
#print axioms FPC1A10.F_not_two_sided
#print axioms FPC1A10.Fq_zero_deriv
#print axioms FPC1A10.lawStress
#print axioms FPC1A10.lawStress_zero
#print axioms FPC1A10.comoving_accel_zero
#print axioms FPC1A10.share_const
#print axioms FPC1A10.share_const_action
#print axioms FPC1A10.total_density
#print axioms FPC1A10.dust_hasDeriv
#print axioms FPC1A10.dust_conserved
#print axioms FPC1A10.stiff_conserved
#print axioms FPC1A10.clock_conserved_full
#print axioms FPC1A10.toEinsteinFRW
#print axioms FPC1A10.exact_content_remainder
#print axioms FPC1A10.Kn_bracket
#print axioms FPC1A10.stiff_ratio_P9
#print axioms FPC1A10.stiff_ratio_BBN
#print axioms FPC1A10.stiff_ratio_KiDS_not_small
