import FPC1_A10
import Mathlib.Analysis.Calculus.MeanValue

/-!
# FPC1 addendum A14 (FRW-I) — A10's clock on flat FRW, localised to an open connected set of times

Lane FPC1, addendum A14 (FROZEN_CRITERIA_A14.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.
Footings never pooled. The cold component is cold dark energy.

A10 (`FPC1_A10.lean`) proves its results with every hypothesis at EVERY time. A universe with matter has a big bang,
so a > 0 only on an interval. Here every hypothesis on the background and the clock is `∀ t ∈ I` with `IsOpen I`
(and `IsPreconnected I` where constancy needs it); outside I the functions a, tau are arbitrary. A10's definitions
(`Lred`, `pdF`, `jetF`, `ELtau`, `nF`, `epsF`, `pF`, `fq`) are reused; nothing new is defined for the physics.
A10's lemmas without time hypotheses (`pd_tau`, `pd_taut`, `pd_N`, `pd_a`, `fq_hasDeriv`, `fq'_hasDeriv`, `quad_alg`)
are reused; the rest are re-proved with A10's scripts, the global `funext` steps replaced by `=ᶠ[𝓝 t]` (openness).

ELV1's `divT` at a point x reads `deriv` along the coordinate lines through x, so it depends on a, rho, p only near
x 0 (`divT_congr`). ELV1's connection lemmas take global hypotheses; they are re-proved at a point
(`christoffel_at`, `div_time_at`, `div_space_at`, `conservation_on`).

* G1 `nF_eq_I`, `eps_eq_I`, `p_eq_I`, `EL_tau_eq_I`, `EL_tau_explicit_I`, `charge_deriv_zero_I`, `continuity_I`,
  `continuity_deriv_I`.
* G2 `charge_const_I`; `charge_not_const_disconnected` (connectedness is needed).
* G3 `quad_n_I`, `quad_eps_I`, `quad_p_I`, `quad_eps_scaling_I`, `quad_p_scaling_I`, `quad_scaling_on_I`.
* G4 `share_const_I`, `share_const_action_I`, `total_density_I`, `exact_content_remainder_I`.
* G5 `divT_congr`, `conservation_on`, `dust_conserved_I`, `stiff_conserved_I`, `clock_conserved_full_I`.
* G6 `charge_const_univ`, `continuity_univ`, `dust_conserved_univ`, `clock_conserved_full_univ`.
-/

open Filter Topology Real Set

namespace FPC1A14

open FPC1A10

noncomputable section

set_option linter.unusedSectionVars false

/-! ## G1: the pointwise identities at t ∈ I -/

section G1

variable {I : Set ℝ} {f f' f'' a a' tau v v' : ℝ → ℝ}
  (hf : ∀ q, HasDerivAt f (f' q) q) (hf' : ∀ q, HasDerivAt f' (f'' q) q) (hI : IsOpen I)
  (ha : ∀ t ∈ I, 0 < a t) (hda : ∀ t ∈ I, HasDerivAt a (a' t) t)
  (htau : ∀ t ∈ I, HasDerivAt tau (v t) t) (hv : ∀ t ∈ I, HasDerivAt v (v' t) t)
include hf hf' hI ha hda htau hv

theorem jet_taut_I {t : ℝ} (ht : t ∈ I) : jetF a tau t .taut / jetF a tau t .N = v t := by
  simp [jetF, (htau t ht).deriv]

/-- dL/dtau' along the path at t ∈ I: a^3 f'(Q) -/
theorem pd_taut_path_I {t : ℝ} (ht : t ∈ I) : pdF (Lred f) .taut (jetF a tau t) = a t ^ 3 * f' (v t) := by
  have h := pd_taut (f := f) (jetF a tau t) (by simp [jetF])
    (by rw [jet_taut_I hf hf' hI ha hda htau hv ht]; exact hf _)
  simpa [jetF] using h

theorem charge_hasDeriv_I {t : ℝ} (ht : t ∈ I) :
    HasDerivAt (fun s => a s ^ 3 * f' (v s)) (3 * a t ^ 2 * a' t * f' (v t) + a t ^ 3 * (f'' (v t) * v' t)) t := by
  have h := ((hda t ht).pow 3).mul ((hf' (v t)).comp t (hv t ht))
  refine h.congr_deriv ?_
  simp only [Function.comp_apply, Pi.pow_apply]; push_cast; ring

/-- **G1**: at t ∈ I the tau equation of L = N a^3 f(tau'/N) at N = 1 is -d/dt[a^3 f'(Q)] -/
theorem EL_tau_eq_I {t : ℝ} (ht : t ∈ I) :
    ELtau (Lred f) a tau t = -deriv (fun s => a s ^ 3 * f' (v s)) t := by
  unfold ELtau
  rw [pd_tau]
  have e : (fun s => pdF (Lred f) .taut (jetF a tau s)) =ᶠ[𝓝 t] fun s => a s ^ 3 * f' (v s) := by
    filter_upwards [hI.mem_nhds ht] with s hs
    exact pd_taut_path_I hf hf' hI ha hda htau hv hs
  rw [e.deriv_eq]; ring

/-- **G1**, explicitly: EL_tau = -(3 a^2 a' f'(Q) + a^3 f''(Q) Q') at t ∈ I -/
theorem EL_tau_explicit_I {t : ℝ} (ht : t ∈ I) :
    ELtau (Lred f) a tau t = -(3 * a t ^ 2 * a' t * f' (v t) + a t ^ 3 * (f'' (v t) * v' t)) := by
  rw [EL_tau_eq_I hf hf' hI ha hda htau hv ht, (charge_hasDeriv_I hf hf' hI ha hda htau hv ht).deriv]

/-- **G1**: n = f'(Q) at t ∈ I -/
theorem nF_eq_I {t : ℝ} (ht : t ∈ I) : nF f a tau t = f' (v t) := by
  unfold nF; rw [pd_taut_path_I hf hf' hI ha hda htau hv ht]
  have := (ha t ht).ne'; field_simp

/-- **G1**: on shell at t ∈ I, d/dt (a^3 n) = 0 at t -/
theorem charge_deriv_zero_I {t : ℝ} (ht : t ∈ I) (hEL : ELtau (Lred f) a tau t = 0) :
    HasDerivAt (fun s => a s ^ 3 * nF f a tau s) 0 t := by
  have e : (fun s => a s ^ 3 * nF f a tau s) =ᶠ[𝓝 t] fun s => a s ^ 3 * f' (v s) := by
    filter_upwards [hI.mem_nhds ht] with s hs
    rw [nF_eq_I hf hf' hI ha hda htau hv hs]
  have h := charge_hasDeriv_I hf hf' hI ha hda htau hv ht
  have h0 := EL_tau_explicit_I hf hf' hI ha hda htau hv ht
  rw [hEL] at h0
  exact (h.congr_deriv (by linarith)).congr_of_eventuallyEq e

/-- **G1**: eps = Q f'(Q) - f(Q) at t ∈ I -/
theorem eps_eq_I {t : ℝ} (ht : t ∈ I) : epsF f a tau t = v t * f' (v t) - f (v t) := by
  unfold epsF
  have h := pd_N (f := f) (jetF a tau t) (by simp [jetF])
    (by rw [jet_taut_I hf hf' hI ha hda htau hv ht]; exact hf _)
  rw [h, jet_taut_I hf hf' hI ha hda htau hv ht]
  have := (ha t ht).ne'
  simp only [jetF]; field_simp; ring

/-- **G1**: p = f(Q) at t ∈ I -/
theorem p_eq_I {t : ℝ} (ht : t ∈ I) : pF f a tau t = f (v t) := by
  unfold pF
  rw [pd_a, jet_taut_I hf hf' hI ha hda htau hv ht]
  have := (ha t ht).ne'
  simp only [jetF]; field_simp

/-- **G1 (continuity)**: on shell at t ∈ I, eps has derivative -3 (a'/a)(eps + p) at t -/
theorem continuity_I {t : ℝ} (ht : t ∈ I) (hEL : ELtau (Lred f) a tau t = 0) :
    HasDerivAt (epsF f a tau) (-(3 * (a' t / a t)) * (epsF f a tau t + pF f a tau t)) t := by
  have e : epsF f a tau =ᶠ[𝓝 t] fun s => v s * (f' ∘ v) s - (f ∘ v) s := by
    filter_upwards [hI.mem_nhds ht] with s hs
    simpa using eps_eq_I hf hf' hI ha hda htau hv hs
  have h0 := EL_tau_explicit_I hf hf' hI ha hda htau hv ht
  rw [hEL] at h0
  have hat := (ha t ht).ne'
  have hkey : f'' (v t) * v' t = -(3 * (a' t / a t)) * f' (v t) := by
    have e3 : a t ^ 3 * (-(3 * (a' t / a t)) * f' (v t)) = -(3 * a t ^ 2 * a' t * f' (v t)) := by
      rw [div_eq_mul_inv]
      have : a t ^ 3 * (a t)⁻¹ = a t ^ 2 := by
        rw [pow_succ, mul_assoc, mul_inv_cancel₀ hat, mul_one]
      linear_combination (-(3 * a' t * f' (v t))) * this
    have h4 : a t ^ 3 * (f'' (v t) * v' t) = a t ^ 3 * (-(3 * (a' t / a t)) * f' (v t)) := by
      rw [e3]; linarith
    exact mul_left_cancel₀ (pow_ne_zero 3 hat) h4
  have hd := ((hv t ht).mul ((hf' (v t)).comp t (hv t ht))).sub ((hf (v t)).comp t (hv t ht))
  have hd' : HasDerivAt (epsF f a tau)
      (v' t * (f' ∘ v) t + v t * (f'' (v t) * v' t) - f' (v t) * v' t) t := hd.congr_of_eventuallyEq e
  refine hd'.congr_deriv ?_
  rw [eps_eq_I hf hf' hI ha hda htau hv ht, p_eq_I hf hf' hI ha hda htau hv ht]
  simp only [Function.comp_apply]
  linear_combination (v t) * hkey

/-- **G1 (continuity, as an equation)**: d eps/dt + 3 (a'/a)(eps + p) = 0 at t ∈ I, on shell at t -/
theorem continuity_deriv_I {t : ℝ} (ht : t ∈ I) (hEL : ELtau (Lred f) a tau t = 0) :
    deriv (epsF f a tau) t + 3 * (a' t / a t) * (epsF f a tau t + pF f a tau t) = 0 := by
  rw [(continuity_I hf hf' hI ha hda htau hv ht hEL).deriv]; ring

/-! ## G2: charge conservation on I -/

/-- **G2**: if the tau equation holds on the open preconnected I, a^3 n takes one value on I -/
theorem charge_const_I (hIc : IsPreconnected I) (hEL : ∀ t ∈ I, ELtau (Lred f) a tau t = 0)
    {t s : ℝ} (ht : t ∈ I) (hs : s ∈ I) :
    a t ^ 3 * nF f a tau t = a s ^ 3 * nF f a tau s :=
  hI.is_const_of_deriv_eq_zero hIc
    (fun r hr => (charge_deriv_zero_I hf hf' hI ha hda htau hv hr (hEL r hr)).differentiableAt.differentiableWithinAt)
    (fun r hr => (charge_deriv_zero_I hf hf' hI ha hda htau hv hr (hEL r hr)).deriv) ht hs

end G1

/-- **G2 (connectedness is needed)**: on the disconnected open set Ioo 0 1 ∪ Ioo 2 3 there is a solution of the tau
    equation (f = q^2/2, a = 1) whose charge a^3 n is 0 at t = 1/2 and 1 at t = 5/2 -/
theorem charge_not_const_disconnected :
    ∃ f f' f'' a a' tau v v' : ℝ → ℝ, (∀ q, HasDerivAt f (f' q) q) ∧ (∀ q, HasDerivAt f' (f'' q) q) ∧
      IsOpen (Ioo (0 : ℝ) 1 ∪ Ioo 2 3) ∧
      (∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, 0 < a t) ∧ (∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, HasDerivAt a (a' t) t) ∧
      (∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, HasDerivAt tau (v t) t) ∧
      (∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, HasDerivAt v (v' t) t) ∧
      (∀ t ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3, ELtau (Lred f) a tau t = 0) ∧
      (1 / 2 : ℝ) ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3 ∧ (5 / 2 : ℝ) ∈ Ioo (0 : ℝ) 1 ∪ Ioo 2 3 ∧
      a (1 / 2) ^ 3 * nF f a tau (1 / 2) ≠ a (5 / 2) ^ 3 * nF f a tau (5 / 2) := by
  set J : Set ℝ := Ioo (0 : ℝ) 1 ∪ Ioo 2 3 with hJ
  let f : ℝ → ℝ := fun q => q * q / 2
  let f' : ℝ → ℝ := fun q => q
  let f'' : ℝ → ℝ := fun _ => 1
  let a : ℝ → ℝ := fun _ => 1
  let a' : ℝ → ℝ := fun _ => 0
  let tau : ℝ → ℝ := fun t => if t < 3 / 2 then 0 else t
  let v : ℝ → ℝ := fun t => if t < 3 / 2 then 0 else 1
  let v' : ℝ → ℝ := fun _ => 0
  have hf : ∀ q, HasDerivAt f (f' q) q := fun q =>
    (((hasDerivAt_id q).mul (hasDerivAt_id q)).div_const 2).congr_deriv (by simp only [id, f']; ring)
  have hf' : ∀ q, HasDerivAt f' (f'' q) q := fun q => hasDerivAt_id q
  have hJo : IsOpen J := isOpen_Ioo.union isOpen_Ioo
  have ha : ∀ t ∈ J, 0 < a t := fun _ _ => one_pos
  have hda : ∀ t ∈ J, HasDerivAt a (a' t) t := fun t _ => hasDerivAt_const t 1
  have hlo : ∀ t, t < 3 / 2 → (tau =ᶠ[𝓝 t] fun _ => 0) ∧ (v =ᶠ[𝓝 t] fun _ => 0) := fun t h => by
    constructor <;> filter_upwards [Iio_mem_nhds h] with s hs <;> simp [tau, v, mem_Iio.1 hs]
  have hhi : ∀ t, 3 / 2 < t → (tau =ᶠ[𝓝 t] fun s => s) ∧ (v =ᶠ[𝓝 t] fun _ => 1) := fun t h => by
    constructor <;> filter_upwards [Ioi_mem_nhds h] with s hs <;>
      simp [tau, v, not_lt.2 (le_of_lt (mem_Ioi.1 hs))]
  have hcase : ∀ t ∈ J, t < 3 / 2 ∨ 3 / 2 < t := by
    intro t ht
    rcases ht with ht | ht
    · left; linarith [ht.2]
    · right; linarith [ht.1]
  have htau : ∀ t ∈ J, HasDerivAt tau (v t) t := by
    intro t ht
    rcases hcase t ht with h | h
    · have hv0 : v t = 0 := by simp [v, h]
      rw [hv0]; exact (hasDerivAt_const t (0 : ℝ)).congr_of_eventuallyEq (hlo t h).1
    · have hv1 : v t = 1 := by simp [v, not_lt.2 h.le]
      rw [hv1]; exact (hasDerivAt_id t).congr_of_eventuallyEq (hhi t h).1
  have hv : ∀ t ∈ J, HasDerivAt v (v' t) t := by
    intro t ht
    rcases hcase t ht with h | h
    · exact (hasDerivAt_const t (0 : ℝ)).congr_of_eventuallyEq (hlo t h).2
    · exact (hasDerivAt_const t (1 : ℝ)).congr_of_eventuallyEq (hhi t h).2
  have h1 : (1 / 2 : ℝ) ∈ J := Or.inl ⟨by norm_num, by norm_num⟩
  have h5 : (5 / 2 : ℝ) ∈ J := Or.inr ⟨by norm_num, by norm_num⟩
  refine ⟨f, f', f'', a, a', tau, v, v', hf, hf', hJo, ha, hda, htau, hv, fun t ht => ?_, h1, h5, ?_⟩
  · rw [EL_tau_explicit_I hf hf' hJo ha hda htau hv ht]; simp [a', v', a]
  · rw [nF_eq_I hf hf' hJo ha hda htau hv h1, nF_eq_I hf hf' hJo ha hda htau hv h5]
    norm_num [a, f', v]

/-! ## G3: the record's quadratic cold term on I -/

section G3

variable {μ K : ℝ} (hμ : 0 < μ) (hK : 0 < K) {I : Set ℝ} {a a' tau v v' : ℝ → ℝ} (hI : IsOpen I)
  (ha : ∀ t ∈ I, 0 < a t) (hda : ∀ t ∈ I, HasDerivAt a (a' t) t)
  (htau : ∀ t ∈ I, HasDerivAt tau (v t) t) (hv : ∀ t ∈ I, HasDerivAt v (v' t) t)
include hμ hK hI ha hda htau hv

/-- **G3**: n = mu^2 (Q - 1)/K at t ∈ I -/
theorem quad_n_I {t : ℝ} (ht : t ∈ I) : nF (fq μ K) a tau t = μ ^ 2 * (v t - 1) / K :=
  nF_eq_I (fq_hasDeriv μ K) (fq'_hasDeriv μ K) hI ha hda htau hv ht

/-- **G3**: eps = n + K n^2/(2 mu^2) at t ∈ I -/
theorem quad_eps_I {t : ℝ} (ht : t ∈ I) :
    epsF (fq μ K) a tau t = nF (fq μ K) a tau t + K * nF (fq μ K) a tau t ^ 2 / (2 * μ ^ 2) := by
  rw [eps_eq_I (fq_hasDeriv μ K) (fq'_hasDeriv μ K) hI ha hda htau hv ht,
    nF_eq_I (fq_hasDeriv μ K) (fq'_hasDeriv μ K) hI ha hda htau hv ht]
  exact (quad_alg hμ.ne' hK.ne' (v t)).1

/-- **G3**: p = K n^2/(2 mu^2) at t ∈ I -/
theorem quad_p_I {t : ℝ} (ht : t ∈ I) : pF (fq μ K) a tau t = K * nF (fq μ K) a tau t ^ 2 / (2 * μ ^ 2) := by
  rw [p_eq_I (fq_hasDeriv μ K) (fq'_hasDeriv μ K) hI ha hda htau hv ht,
    nF_eq_I (fq_hasDeriv μ K) (fq'_hasDeriv μ K) hI ha hda htau hv ht]
  exact (quad_alg hμ.ne' hK.ne' (v t)).2

/-- **G3**: with a^3 n = N0 at t ∈ I: eps = N0/a^3 + K N0^2/(2 mu^2 a^6) -/
theorem quad_eps_scaling_I {N0 t : ℝ} (ht : t ∈ I) (hN : a t ^ 3 * nF (fq μ K) a tau t = N0) :
    epsF (fq μ K) a tau t = N0 / a t ^ 3 + K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 6) := by
  rw [quad_eps_I hμ hK hI ha hda htau hv ht]
  have hat := (ha t ht).ne'
  have hn : nF (fq μ K) a tau t = N0 / a t ^ 3 := by field_simp; linarith
  rw [hn]; field_simp

/-- **G3**: with a^3 n = N0 at t ∈ I: p = K N0^2/(2 mu^2 a^6) -/
theorem quad_p_scaling_I {N0 t : ℝ} (ht : t ∈ I) (hN : a t ^ 3 * nF (fq μ K) a tau t = N0) :
    pF (fq μ K) a tau t = K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 6) := by
  rw [quad_p_I hμ hK hI ha hda htau hv ht]
  have hat := (ha t ht).ne'
  have hn : nF (fq μ K) a tau t = N0 / a t ^ 3 := by field_simp; linarith
  rw [hn]; field_simp

/-- **G3 (along a solution on I)**: with the tau equation on the open preconnected I and N0 := a^3 n at any
    t0 ∈ I (G2), the scalings hold at every t ∈ I -/
theorem quad_scaling_on_I (hIc : IsPreconnected I) (hEL : ∀ t ∈ I, ELtau (Lred (fq μ K)) a tau t = 0)
    {t0 t : ℝ} (ht0 : t0 ∈ I) (ht : t ∈ I) :
    epsF (fq μ K) a tau t = a t0 ^ 3 * nF (fq μ K) a tau t0 / a t ^ 3 +
        K * (a t0 ^ 3 * nF (fq μ K) a tau t0) ^ 2 / (2 * μ ^ 2 * a t ^ 6) ∧
    pF (fq μ K) a tau t = K * (a t0 ^ 3 * nF (fq μ K) a tau t0) ^ 2 / (2 * μ ^ 2 * a t ^ 6) := by
  have hN := charge_const_I (fq_hasDeriv μ K) (fq'_hasDeriv μ K) hI ha hda htau hv hIc hEL ht ht0
  exact ⟨quad_eps_scaling_I hμ hK hI ha hda htau hv ht hN, quad_p_scaling_I hμ hK hI ha hda htau hv ht hN⟩

end G3

/-! ## G4: the share on I -/

/-- **G4**: with baryons n_b a^3 = B0 > 0 on I (PREMISE) and a^3 n = N0 on I, n/n_b = N0/B0 at every t ∈ I -/
theorem share_const_I {I : Set ℝ} {a n nb : ℝ → ℝ} {N0 B0 : ℝ} (ha : ∀ t ∈ I, 0 < a t) (hB : 0 < B0)
    (hb : ∀ t ∈ I, nb t * a t ^ 3 = B0) (hn : ∀ t ∈ I, a t ^ 3 * n t = N0) {t : ℝ} (ht : t ∈ I) :
    n t / nb t = N0 / B0 := by
  have hat := (ha t ht).ne'
  have hB0 := hB.ne'
  have hnb : nb t = B0 / a t ^ 3 := by field_simp; linarith [hb t ht]
  have hnn : n t = N0 / a t ^ 3 := by field_simp; linarith [hn t ht]
  rw [hnb, hnn]; field_simp

/-- **G4 (from the clock's own action)**: along a solution of the tau equation on the open preconnected I for the
    record's f, with baryon premise n_b a^3 = B0 > 0 on I, n/n_b at t equals n/n_b at s (t, s ∈ I) -/
theorem share_const_action_I {μ K : ℝ} {I : Set ℝ} {a a' tau v v' nb : ℝ → ℝ} {B0 : ℝ} (hI : IsOpen I)
    (hIc : IsPreconnected I)
    (ha : ∀ t ∈ I, 0 < a t) (hda : ∀ t ∈ I, HasDerivAt a (a' t) t)
    (htau : ∀ t ∈ I, HasDerivAt tau (v t) t) (hv : ∀ t ∈ I, HasDerivAt v (v' t) t)
    (hEL : ∀ t ∈ I, ELtau (Lred (fq μ K)) a tau t = 0) (hB : 0 < B0) (hb : ∀ t ∈ I, nb t * a t ^ 3 = B0)
    {t s : ℝ} (ht : t ∈ I) (hs : s ∈ I) :
    nF (fq μ K) a tau t / nb t = nF (fq μ K) a tau s / nb s := by
  have hc : ∀ r ∈ I, a r ^ 3 * nF (fq μ K) a tau r = a s ^ 3 * nF (fq μ K) a tau s := fun r hr =>
    charge_const_I (fq_hasDeriv μ K) (fq'_hasDeriv μ K) hI ha hda htau hv hIc hEL hr hs
  rw [share_const_I ha hB hb hc ht, share_const_I ha hB hb hc hs]

/-- **G4 (total density, remainder NOT hidden)** at t ∈ I:
    n_b + eps_clock = (1 + X) n_b + K N0^2/(2 mu^2 a^6), X = N0/B0, and p = K N0^2/(2 mu^2 a^6) -/
theorem total_density_I {μ K : ℝ} (hμ : 0 < μ) (hK : 0 < K) {I : Set ℝ} {a a' tau v v' nb : ℝ → ℝ} {N0 B0 : ℝ}
    (hI : IsOpen I) (ha : ∀ t ∈ I, 0 < a t) (hda : ∀ t ∈ I, HasDerivAt a (a' t) t)
    (htau : ∀ t ∈ I, HasDerivAt tau (v t) t) (hv : ∀ t ∈ I, HasDerivAt v (v' t) t)
    (hB : 0 < B0) (hb : ∀ t ∈ I, nb t * a t ^ 3 = B0) (hN : ∀ t ∈ I, a t ^ 3 * nF (fq μ K) a tau t = N0)
    {t : ℝ} (ht : t ∈ I) :
    nb t + epsF (fq μ K) a tau t = (1 + N0 / B0) * nb t + K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 6) ∧
    pF (fq μ K) a tau t = K * N0 ^ 2 / (2 * μ ^ 2 * a t ^ 6) := by
  refine ⟨?_, quad_p_scaling_I hμ hK hI ha hda htau hv ht (hN t ht)⟩
  rw [quad_eps_scaling_I hμ hK hI ha hda htau hv ht (hN t ht)]
  have hat := (ha t ht).ne'
  have hB0 := hB.ne'
  have hnb : nb t = B0 / a t ^ 3 := by field_simp; linarith [hb t ht]
  rw [hnb]; field_simp; ring

/-- **G4**: at t ∈ I the exact content differs from A10's built `EinsteinFRW` right-hand side by exactly the stiff
    part S/a^6, S = K N0^2/(2 mu^2), in density AND pressure -/
theorem exact_content_remainder_I {μ K : ℝ} (hμ : 0 < μ) (hK : 0 < K) {I : Set ℝ}
    {a a' tau v v' nb ρL : ℝ → ℝ} {N0 B0 : ℝ}
    (hI : IsOpen I) (ha : ∀ t ∈ I, 0 < a t) (hda : ∀ t ∈ I, HasDerivAt a (a' t) t)
    (htau : ∀ t ∈ I, HasDerivAt tau (v t) t) (hv : ∀ t ∈ I, HasDerivAt v (v' t) t)
    (hB : 0 < B0) (hb : ∀ t ∈ I, nb t * a t ^ 3 = B0) (hN : ∀ t ∈ I, a t ^ 3 * nF (fq μ K) a tau t = N0)
    {t : ℝ} (ht : t ∈ I) :
    ρL t + (nb t + epsF (fq μ K) a tau t) =
      ρL t + (B0 / a t ^ 3 + N0 / B0 * (B0 / a t ^ 3)) + K * N0 ^ 2 / (2 * μ ^ 2) / a t ^ 6 ∧
    -ρL t + pF (fq μ K) a tau t = (-ρL t + 0) + K * N0 ^ 2 / (2 * μ ^ 2) / a t ^ 6 := by
  obtain ⟨h1, h2⟩ := total_density_I hμ hK hI ha hda htau hv hB hb hN ht
  have hat := (ha t ht).ne'
  have hB0 := hB.ne'
  have hnb : nb t = B0 / a t ^ 3 := by field_simp; linarith [hb t ht]
  constructor
  · rw [h1, hnb]; field_simp; ring
  · rw [h2]; field_simp; ring

/-! ## G5: conservation on I (ELV1's `divT`, re-proved at a point) -/

section G5

open ELV1.FRW

/-- `pd` of a function of the time alone depends only on the function near x 0 -/
theorem pd_timeOnly_congr {h₁ h₂ : ℝ → ℝ} {x : Pt} (e : h₁ =ᶠ[𝓝 (x 0)] h₂) (σ : Fin 4) :
    pd σ (fun y => h₁ (y 0)) x = pd σ (fun y => h₂ (y 0)) x := by
  rw [pd_timeOnly, pd_timeOnly, e.deriv_eq]

/-- **G5 (honesty of the localisation)**: ELV1's `divT a rho p` at x depends on a, rho, p only on a neighbourhood
    of x 0 (it reads `deriv` along the coordinate lines through x, and the values at x 0) -/
theorem divT_congr {a₁ a₂ ρ₁ ρ₂ p₁ p₂ : ℝ → ℝ} {x : Pt} (ea : a₁ =ᶠ[𝓝 (x 0)] a₂) (eρ : ρ₁ =ᶠ[𝓝 (x 0)] ρ₂)
    (ep : p₁ =ᶠ[𝓝 (x 0)] p₂) (ν : Fin 4) : divT a₁ ρ₁ p₁ x ν = divT a₂ ρ₂ p₂ x ν := by
  have eT : ∀ m n, (fun t => TT a₁ ρ₁ p₁ t m n) =ᶠ[𝓝 (x 0)] fun t => TT a₂ ρ₂ p₂ t m n := fun m n => by
    filter_upwards [ea, eρ, ep] with t h1 h2 h3
    simp only [TT, giT, h1, h2, h3]
  have eg : ∀ m n, (fun t => gT a₁ t m n) =ᶠ[𝓝 (x 0)] fun t => gT a₂ t m n := fun m n => by
    filter_upwards [ea] with t h1
    simp only [gT, h1]
  have v1 : ∀ m n, TT a₁ ρ₁ p₁ (x 0) m n = TT a₂ ρ₂ p₂ (x 0) m n := fun m n => (eT m n).eq_of_nhds
  have hC : ∀ l m n, Chr a₁ x l m n = Chr a₂ x l m n := fun l m n => by
    unfold Chr
    have hgi : ∀ l s, giT a₁ (x 0) l s = giT a₂ (x 0) l s := fun l s => by
      simp only [giT, ea.eq_of_nhds]
    simp only [hgi, pd_timeOnly_congr (eg _ _)]
  unfold divT
  simp only [hC, v1, pd_timeOnly_congr (eT _ _)]

theorem deriv_gT_at {a a' : ℝ → ℝ} {t : ℝ} (hda : HasDerivAt a (a' t) t) (μ ν : Fin 4) :
    deriv (fun s => gT a s μ ν) t = if μ = ν ∧ μ ≠ 0 then 2 * a t * a' t else 0 := by
  have hp : HasDerivAt (fun s => a s ^ 2) (2 * a t * a' t) t :=
    ((hda.mul hda).congr_deriv (by ring)).congr_of_eventuallyEq
      (Filter.Eventually.of_forall fun s => (by ring : a s ^ 2 = a s * a s))
  unfold gT
  by_cases h1 : μ = ν
  · subst h1
    by_cases h2 : μ = 0
    · subst h2; simp
    · simp [h2]; exact hp.deriv
  · simp [h1]

theorem pd_g_at {a a' : ℝ → ℝ} {x : Pt} (hdx : HasDerivAt a (a' (x 0)) (x 0)) (σ μ ν : Fin 4) :
    pd σ (fun y => gT a (y 0) μ ν) x =
      if σ = 0 ∧ μ = ν ∧ μ ≠ 0 then 2 * a (x 0) * a' (x 0) else 0 := by
  rw [pd_timeOnly (fun s => gT a s μ ν) σ x, deriv_gT_at hdx]
  by_cases hσ : σ = 0 <;> simp [hσ]

/-- ELV1's `christoffel` at one point: needs only a(x 0) > 0 and a differentiable at x 0 -/
theorem christoffel_at {a a' : ℝ → ℝ} {x : Pt} (hx0 : 0 < a (x 0)) (hdx : HasDerivAt a (a' (x 0)) (x 0))
    (l m n : Fin 4) : Chr a x l m n = ChrT (a (x 0)) (a' (x 0)) l m n := by
  have hx := hx0.ne'
  unfold Chr
  simp only [pd_g_at hdx]
  unfold giT ChrT
  fin_cases l <;> fin_cases m <;> fin_cases n <;> simp [Fin.sum_univ_four] <;>
    (try field_simp)

theorem pd_T_time_at {a ρ p ρ' : ℝ → ℝ} {x : Pt} (hρ : HasDerivAt ρ (ρ' (x 0)) (x 0)) (m : Fin 4) :
    pd m (fun y => TT a ρ p (y 0) m 0) x = if m = 0 then ρ' (x 0) else 0 := by
  rw [pd_timeOnly (fun t => TT a ρ p t m 0) m x]
  by_cases hm : m = 0
  · subst hm; simp only [ite_true, TT00, hρ.deriv]
  · simp only [hm, ite_false]

/-- ELV1's `div_time` at one point -/
theorem div_time_at {a a' ρ ρ' p : ℝ → ℝ} {x : Pt} (hx0 : 0 < a (x 0)) (hdx : HasDerivAt a (a' (x 0)) (x 0))
    (hρ : HasDerivAt ρ (ρ' (x 0)) (x 0)) :
    divT a ρ p x 0 = ρ' (x 0) + 3 * (a' (x 0) / a (x 0)) * (ρ (x 0) + p (x 0)) := by
  have hx := hx0.ne'
  unfold divT
  simp only [christoffel_at hx0 hdx, pd_T_time_at hρ]
  simp [Fin.sum_univ_four, ChrT, TT, u, giT]
  field_simp
  ring

/-- ELV1's `div_space` at one point -/
theorem div_space_at {a a' ρ p : ℝ → ℝ} {x : Pt} (hx0 : 0 < a (x 0)) (hdx : HasDerivAt a (a' (x 0)) (x 0))
    {ν : Fin 4} (hν : ν ≠ 0) : divT a ρ p x ν = 0 := by
  have hx := hx0.ne'
  unfold divT
  simp only [christoffel_at hx0 hdx, pd_T_space a ρ p hν]
  fin_cases ν
  · exact absurd rfl hν
  all_goals simp [Fin.sum_univ_four, ChrT, TT, u, giT]

/-- **G5**: ELV1's `conservation_iff` on I: divT = 0 at every x with x 0 ∈ I (every ν) iff
    rho' + 3 (a'/a)(rho + p) = 0 at every t ∈ I -/
theorem conservation_on {I : Set ℝ} {a a' ρ ρ' p : ℝ → ℝ} (ha : ∀ t ∈ I, 0 < a t)
    (hda : ∀ t ∈ I, HasDerivAt a (a' t) t) (hρ : ∀ t ∈ I, HasDerivAt ρ (ρ' t) t) :
    (∀ x : Pt, x 0 ∈ I → ∀ ν, divT a ρ p x ν = 0) ↔ ∀ t ∈ I, ρ' t + 3 * (a' t / a t) * (ρ t + p t) = 0 := by
  constructor
  · intro h t ht
    have := h (fun _ => t) ht 0
    rwa [div_time_at (x := fun _ => t) (ha t ht) (hda t ht) (hρ t ht)] at this
  · intro h x hx ν
    by_cases hν : ν = 0
    · subst hν; rw [div_time_at (ha _ hx) (hda _ hx) (hρ _ hx)]; exact h (x 0) hx
    · exact div_space_at (ha _ hx) (hda _ hx) hν

/-- derivative of B/a^3 at a point -/
theorem dust_hasDeriv_at {a a' : ℝ → ℝ} {t : ℝ} (hat0 : 0 < a t) (hda : HasDerivAt a (a' t) t) (B : ℝ) :
    HasDerivAt (fun s => B / a s ^ 3) (-3 * (a' t / a t) * (B / a t ^ 3)) t := by
  have hat := hat0.ne'
  have h := (hda.pow 3).inv (pow_ne_zero 3 hat)
  have h2 := h.const_mul B
  refine (h2.congr_deriv ?_).congr_of_eventuallyEq (Eventually.of_forall fun s => by simp [div_eq_mul_inv])
  simp only [Pi.pow_apply]; push_cast; field_simp

/-- **G5**: A1's `matter_conserved` for the dust part on I: the content B0/a^3 + X B0/a^3 with zero pressure has
    zero covariant divergence at every x with x 0 ∈ I -/
theorem dust_conserved_I {I : Set ℝ} {a a' : ℝ → ℝ} (ha : ∀ t ∈ I, 0 < a t)
    (hda : ∀ t ∈ I, HasDerivAt a (a' t) t) (B0 X : ℝ) :
    ∀ x : Pt, x 0 ∈ I → ∀ ν, divT a (fun t => B0 / a t ^ 3 + X * (B0 / a t ^ 3)) (fun _ => 0) x ν = 0 := by
  have hd : ∀ t ∈ I, HasDerivAt (fun t => B0 / a t ^ 3 + X * (B0 / a t ^ 3))
      (-3 * (a' t / a t) * (B0 / a t ^ 3) + X * (-3 * (a' t / a t) * (B0 / a t ^ 3))) t :=
    fun t ht => (dust_hasDeriv_at (ha t ht) (hda t ht) B0).add
      ((dust_hasDeriv_at (ha t ht) (hda t ht) B0).const_mul X)
  refine (conservation_on ha hda hd).mpr fun t _ => ?_
  ring

/-- **G5**: the stiff part alone (rho = p = S/a^6) is conserved on I -/
theorem stiff_conserved_I {I : Set ℝ} {a a' : ℝ → ℝ} (ha : ∀ t ∈ I, 0 < a t)
    (hda : ∀ t ∈ I, HasDerivAt a (a' t) t) (S : ℝ) :
    ∀ x : Pt, x 0 ∈ I → ∀ ν, divT a (fun t => S / a t ^ 6) (fun t => S / a t ^ 6) x ν = 0 := by
  have hd : ∀ t ∈ I, HasDerivAt (fun t => S / a t ^ 6) (-6 * (a' t / a t) * (S / a t ^ 6)) t := by
    intro t ht
    have hat := (ha t ht).ne'
    have h := (((hda t ht).pow 6).inv (pow_ne_zero 6 hat)).const_mul S
    refine (h.congr_deriv ?_).congr_of_eventuallyEq (Eventually.of_forall fun s => by simp [div_eq_mul_inv])
    simp only [Pi.pow_apply]; push_cast; field_simp
  refine (conservation_on ha hda hd).mpr fun t _ => ?_
  ring

/-- **G5 (the whole non-Lambda sector on I)**: baryons (premise n_b a^3 = B0 on I) plus the clock's cold sector with
    the eps and p of G1/G3 along a solution of the tau equation on the open I: divT = 0 at every x with x 0 ∈ I -/
theorem clock_conserved_full_I {μ K : ℝ} {I : Set ℝ} {a a' tau v v' nb : ℝ → ℝ} {B0 : ℝ} (hI : IsOpen I)
    (ha : ∀ t ∈ I, 0 < a t) (hda : ∀ t ∈ I, HasDerivAt a (a' t) t)
    (htau : ∀ t ∈ I, HasDerivAt tau (v t) t) (hv : ∀ t ∈ I, HasDerivAt v (v' t) t)
    (hEL : ∀ t ∈ I, ELtau (Lred (fq μ K)) a tau t = 0) (hb : ∀ t ∈ I, nb t * a t ^ 3 = B0) :
    ∀ x : Pt, x 0 ∈ I → ∀ ν,
      divT a (fun t => nb t + epsF (fq μ K) a tau t) (fun t => pF (fq μ K) a tau t) x ν = 0 := by
  have hf := fq_hasDeriv μ K
  have hf' := fq'_hasDeriv μ K
  have hnbI : ∀ t ∈ I, nb t = B0 / a t ^ 3 := fun t ht => by
    have hat := (ha t ht).ne'; field_simp; linarith [hb t ht]
  have hd : ∀ t ∈ I, HasDerivAt (fun t => nb t + epsF (fq μ K) a tau t)
      (-3 * (a' t / a t) * (B0 / a t ^ 3) + (-(3 * (a' t / a t)) *
        (epsF (fq μ K) a tau t + pF (fq μ K) a tau t))) t := by
    intro t ht
    have e : nb =ᶠ[𝓝 t] fun s => B0 / a s ^ 3 := by
      filter_upwards [hI.mem_nhds ht] with s hs; exact hnbI s hs
    exact ((dust_hasDeriv_at (ha t ht) (hda t ht) B0).congr_of_eventuallyEq e).add
      (continuity_I hf hf' hI ha hda htau hv ht (hEL t ht))
  refine (conservation_on ha hda hd).mpr fun t ht => ?_
  rw [hnbI t ht]; ring

end G5

/-! ## G6: the global statements are the case I = Set.univ -/

/-- **G6**: A10's `charge_const` (same statement) from `charge_const_I` at I = univ -/
theorem charge_const_univ {f f' f'' a a' tau v v' : ℝ → ℝ}
    (hf : ∀ q, HasDerivAt f (f' q) q) (hf' : ∀ q, HasDerivAt f' (f'' q) q)
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (hEL : ∀ t, ELtau (Lred f) a tau t = 0) (t : ℝ) :
    a t ^ 3 * nF f a tau t = a 0 ^ 3 * nF f a tau 0 :=
  charge_const_I hf hf' isOpen_univ (fun t _ => ha t) (fun t _ => hda t) (fun t _ => htau t) (fun t _ => hv t)
    isPreconnected_univ (fun t _ => hEL t) (mem_univ t) (mem_univ 0)

/-- **G6**: A10's `continuity` (same statement) from `continuity_I` at I = univ -/
theorem continuity_univ {f f' f'' a a' tau v v' : ℝ → ℝ}
    (hf : ∀ q, HasDerivAt f (f' q) q) (hf' : ∀ q, HasDerivAt f' (f'' q) q)
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (t : ℝ) (hEL : ELtau (Lred f) a tau t = 0) :
    HasDerivAt (epsF f a tau) (-(3 * (a' t / a t)) * (epsF f a tau t + pF f a tau t)) t :=
  continuity_I hf hf' isOpen_univ (fun t _ => ha t) (fun t _ => hda t) (fun t _ => htau t) (fun t _ => hv t)
    (mem_univ t) hEL

/-- **G6**: A10's `dust_conserved` (same statement) from `dust_conserved_I` at I = univ -/
theorem dust_conserved_univ {a a' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t) (B0 X : ℝ) :
    ∀ x ν, ELV1.FRW.divT a (fun t => B0 / a t ^ 3 + X * (B0 / a t ^ 3)) (fun _ => 0) x ν = 0 :=
  fun x ν => dust_conserved_I (I := univ) (fun t _ => ha t) (fun t _ => hda t) B0 X x (mem_univ _) ν

/-- **G6**: A10's `clock_conserved_full` (same statement) from `clock_conserved_full_I` at I = univ -/
theorem clock_conserved_full_univ {μ K : ℝ} {a a' tau v v' nb : ℝ → ℝ} {B0 : ℝ}
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (hEL : ∀ t, ELtau (Lred (fq μ K)) a tau t = 0) (hb : ∀ t, nb t * a t ^ 3 = B0) :
    ∀ x ν, ELV1.FRW.divT a (fun t => nb t + epsF (fq μ K) a tau t) (fun t => pF (fq μ K) a tau t) x ν = 0 :=
  fun x ν => clock_conserved_full_I isOpen_univ (fun t _ => ha t) (fun t _ => hda t) (fun t _ => htau t)
    (fun t _ => hv t) (fun t _ => hEL t) (fun t _ => hb t) x (mem_univ _) ν

/-- G6 check: the four corollaries have exactly A10's types -/
example : @charge_const_univ = @FPC1A10.charge_const := rfl
example : @continuity_univ = @FPC1A10.continuity := rfl
example : @dust_conserved_univ = @FPC1A10.dust_conserved := rfl
example : @clock_conserved_full_univ = @FPC1A10.clock_conserved_full := rfl

end

end FPC1A14

#print axioms FPC1A14.jet_taut_I
#print axioms FPC1A14.pd_taut_path_I
#print axioms FPC1A14.charge_hasDeriv_I
#print axioms FPC1A14.EL_tau_eq_I
#print axioms FPC1A14.EL_tau_explicit_I
#print axioms FPC1A14.nF_eq_I
#print axioms FPC1A14.charge_deriv_zero_I
#print axioms FPC1A14.eps_eq_I
#print axioms FPC1A14.p_eq_I
#print axioms FPC1A14.continuity_I
#print axioms FPC1A14.continuity_deriv_I
#print axioms FPC1A14.charge_const_I
#print axioms FPC1A14.charge_not_const_disconnected
#print axioms FPC1A14.quad_n_I
#print axioms FPC1A14.quad_eps_I
#print axioms FPC1A14.quad_p_I
#print axioms FPC1A14.quad_eps_scaling_I
#print axioms FPC1A14.quad_p_scaling_I
#print axioms FPC1A14.quad_scaling_on_I
#print axioms FPC1A14.share_const_I
#print axioms FPC1A14.share_const_action_I
#print axioms FPC1A14.total_density_I
#print axioms FPC1A14.exact_content_remainder_I
#print axioms FPC1A14.pd_timeOnly_congr
#print axioms FPC1A14.divT_congr
#print axioms FPC1A14.deriv_gT_at
#print axioms FPC1A14.pd_g_at
#print axioms FPC1A14.christoffel_at
#print axioms FPC1A14.pd_T_time_at
#print axioms FPC1A14.div_time_at
#print axioms FPC1A14.div_space_at
#print axioms FPC1A14.conservation_on
#print axioms FPC1A14.dust_hasDeriv_at
#print axioms FPC1A14.dust_conserved_I
#print axioms FPC1A14.stiff_conserved_I
#print axioms FPC1A14.clock_conserved_full_I
#print axioms FPC1A14.charge_const_univ
#print axioms FPC1A14.continuity_univ
#print axioms FPC1A14.dust_conserved_univ
#print axioms FPC1A14.clock_conserved_full_univ
