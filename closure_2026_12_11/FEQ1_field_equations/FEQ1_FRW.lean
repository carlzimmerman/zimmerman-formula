import FEQ1_Main
import FEQ1_FRWAux

/-!
# FEQ1_FRW: known answer 2, flat FRW (block F)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The geometry (lowered metric, sqrt(-g), HIL1's curvature of the FRW inverse metric equal to ELV1's on the slab, local
closed forms) and the background jet are in `FEQ1_FRWAux.lean`. F4 uses E `field_equations` of `FEQ1_Main.lean`.
-/

noncomputable section
namespace FEQ1
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

variable {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## F: known answer 2, flat FRW -/

section frw
variable {I : Set ℝ} {a τ : ℝ → ℝ}

/-- F1 flat FRW with a homogeneous clock and lambda = 0 is an admissible P = 0 background on the slab. -/
theorem frw_background (hD : FRWData I a τ) : MBg (frwU I) (frwG a) (frwTau τ) lam0 := by
  refine ⟨⟨isOpen_frwU hD.hI, fun m n => slab_smooth (giT_smooth hD m n), fun m n x _ => giT_symm a (x 0) m n,
    fun x hx => ?_⟩, slab_smooth hD.tau_smooth, contDiffOn_const, fun x hx => ?_⟩
  · rw [det_frw]
    have := hD.a_pos _ hx
    have : 0 < (1 / a (x 0) ^ 2) ^ 3 := by positivity
    linarith
  · have hq := hD.tau_rate _ hx
    simp only [pd_frwTau]
    simp [Fin.sum_univ_four, frwG, ELV1.FRW.giT]
    positivity

/-- F2a the lowered metric is the record's `ELV1.FRW.gT`, and sqrt(-g) = a^3. -/
theorem frw_low_sq (hD : FRWData I a τ) {x : X} (hx : x ∈ frwU I) :
    (∀ m n, low (frwG a) m n x = ELV1.FRW.gT a (x 0) m n) ∧ sq (frwG a) x = a (x 0) ^ 3 := by
  have hx0 : x 0 ∈ I := hx
  exact ⟨fun m n => low_frw (hD.a_pos _ hx0).ne' m n, sq_frw (hD.a_pos _ hx0)⟩

/-- F2b closed form of HIL1's G_mn + Lam g_mn on flat FRW (indices down):
tt 3 H^2 - Lam, ii -(2 a a'' + a'^2) + Lam a^2, off-diagonal 0. -/
theorem frw_EinG (hD : FRWData I a τ) (Lam : ℝ) {x : X} (hx : x ∈ frwU I) (m n : Fin 4) :
    EinG (frwG a) Lam m n x =
      if m = n then
        (if m = 0 then 3 * (deriv a (x 0) / a (x 0)) ^ 2 - Lam
          else -(2 * a (x 0) * deriv (deriv a) (x 0) + deriv a (x 0) ^ 2) + Lam * a (x 0) ^ 2)
      else 0 := EinG_frw_closed (loc_of hD) hx Lam m n

/-- F2c the record's `ELV1.FRW.Gup` (both indices up, no Lambda term) is HIL1's `EinG` at Lam = 0 raised with
`ELV1.FRW.giT`, at every point of the slab (local in t: ELV1's `einstein` assumes a > 0 and derivatives on all of R). -/
theorem frw_Gup (hD : FRWData I a τ) {x : X} (hx : x ∈ frwU I) (μ ν : Fin 4) :
    ELV1.FRW.Gup a x μ ν =
      ∑ α, ∑ β, ELV1.FRW.giT a (x 0) μ α * ELV1.FRW.giT a (x 0) ν β * EinG (frwG a) 0 α β x := by
  have hx0 : x 0 ∈ I := hx
  unfold ELV1.FRW.Gup
  refine Finset.sum_congr rfl fun α _ => Finset.sum_congr rfl fun β _ => ?_
  rw [EinG_frw_eq hD.hI hD.a_pos hx]
  ring

/-- F3a the matter stress coefficient on FRW (Q = tau'). -/
theorem frw_Tm (hD : FRWData I a τ) (mu gam K : ℝ) (W F : ℝ → ℝ) {x : X} (hx : x ∈ frwU I) (m n : Fin 4) :
    TmF mu gam K W F (frwG a) (frwTau τ) lam0 m n x =
      if m = n then
        (if m = 0 then -(mu ^ 2 * (deriv τ (x 0) - 1) * deriv τ (x 0) / (2 * K)) +
            (1 / 2) * (mu ^ 2 * (deriv τ (x 0) - 1) ^ 2 / (2 * K) - W 0 - gam * F 0)
          else -(1 / 2) * a (x 0) ^ 2 * (mu ^ 2 * (deriv τ (x 0) - 1) ^ 2 / (2 * K) - W 0 - gam * F 0))
      else 0 := by
  have hx0 : x 0 ∈ I := hx
  have hq := hD.tau_rate _ hx0
  unfold TmF Tm
  rw [j_Q hq, j_T1, j_gl (hD.a_pos _ hx0).ne']
  by_cases hK : K = 0
  · subst hK
    fin_cases m <;> fin_cases n <;> simp [ELV1.FRW.gT]
  · have hq' := hq.ne'
    fin_cases m <;> fin_cases n <;> simp [ELV1.FRW.gT] <;> field_simp <;> ring

/-- F3b the clock density on FRW: E_tau = -d/dt( (mu^2/K) a^3 (tau' - 1) ). -/
theorem frw_Etau (hD : FRWData I a τ) (mu K : ℝ) {x : X} (hx : x ∈ frwU I) :
    Etau mu K (frwG a) (frwTau τ) x = -deriv (fun s => mu ^ 2 / K * a s ^ 3 * (deriv τ s - 1)) (x 0) := by
  have hO := isOpen_frwU hD.hI
  set k : Fin 4 → ℝ → ℝ := fun m t => if m = 0 then -(mu ^ 2 / K * a t ^ 3 * (deriv τ t - 1)) else 0 with hk
  have hc : ∀ m, ∀ y ∈ frwU I, clockCur mu K (frwG a) (frwTau τ) m y = k m (y 0) := by
    intro m y hy
    have hy0 : y 0 ∈ I := hy
    have hq := hD.tau_rate _ hy0
    unfold clockCur Qc
    rw [Qf_frw hq, sq_frw (hD.a_pos _ hy0)]
    simp only [pd_frwTau, hk]
    have hq' := hq.ne'
    fin_cases m <;> simp [Fin.sum_univ_four, frwG, ELV1.FRW.giT] <;> field_simp
  unfold Etau
  have hp : ∀ m, pd m (clockCur mu K (frwG a) (frwTau τ) m) x = if m = 0 then deriv (k m) (x 0) else 0 := by
    intro m
    rw [pd_congr hO (F := clockCur mu K (frwG a) (frwTau τ) m) (G := fun y => k m (y 0)) (hc m) hx]
    exact pdt (k m) m x
  simp only [hp]
  simp [Fin.sum_univ_four, hk]

/-- F3c the P density vanishes on FRW (comoving clock in free fall, lambda = 0). -/
theorem frw_EP (hD : FRWData I a τ) (gam dF0 : ℝ) {x : X} (hx : x ∈ frwU I) (c : Fin 4) :
    EP gam dF0 (frwG a) (frwTau τ) lam0 c x = 0 := by
  have hx0 : x 0 ∈ I := hx
  unfold EP
  simp [j_A (hD.a_pos _ hx0).ne' (hD.tau_rate _ hx0), lam0]

/-- F3d (link to the reduced action) the clock density is FPC1 A10's reduced Euler-Lagrange expression with the
record's f = mu^2 (Q - 1)^2/(2K) (`FPC1A10.fq`). -/
theorem frw_Etau_reduced (hD : FRWData I a τ) (mu K : ℝ) {x : X} (hx : x ∈ frwU I) :
    Etau mu K (frwG a) (frwTau τ) x = FPC1A10.ELtau (FPC1A10.Lred (FPC1A10.fq mu K)) a τ (x 0) := by
  rw [frw_Etau hD mu K hx]
  unfold FPC1A10.ELtau
  rw [FPC1A10.pd_tau]
  have e : (fun s => FPC1A10.pdF (FPC1A10.Lred (FPC1A10.fq mu K)) .taut (FPC1A10.jetF a τ s)) =
      fun s => mu ^ 2 / K * a s ^ 3 * (deriv τ s - 1) := by
    funext s
    rw [FPC1A10.pd_taut (FPC1A10.jetF a τ s) (by simp [FPC1A10.jetF]) (FPC1A10.fq_hasDeriv mu K _)]
    simp only [FPC1A10.jetF, FPC1A10.fq', div_one]
    ring
  rw [e]
  ring

/-- F3e (link to the reduced action) with W(0) = F(0) = 0: -2 Tm_00 is A10's energy density and -2 Tm_ii / a^2 its
pressure. -/
theorem frw_eps_p (hD : FRWData I a τ) (mu gam K : ℝ) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0)
    {x : X} (hx : x ∈ frwU I) :
    -2 * TmF mu gam K W F (frwG a) (frwTau τ) lam0 0 0 x = FPC1A10.epsF (FPC1A10.fq mu K) a τ (x 0) ∧
      ∀ i : Fin 4, i ≠ 0 →
        -2 * TmF mu gam K W F (frwG a) (frwTau τ) lam0 i i x / a (x 0) ^ 2 =
          FPC1A10.pF (FPC1A10.fq mu K) a τ (x 0) := by
  have hx0 : x 0 ∈ I := hx
  have ha := (hD.a_pos _ hx0).ne'
  refine ⟨?_, fun i hi => ?_⟩
  · rw [frw_Tm hD mu gam K W F hx 0 0]
    unfold FPC1A10.epsF
    rw [FPC1A10.pd_N (FPC1A10.jetF a τ (x 0)) (by simp [FPC1A10.jetF]) (FPC1A10.fq_hasDeriv mu K _)]
    simp only [FPC1A10.jetF, FPC1A10.fq, FPC1A10.fq', div_one, hW0, hF0]
    simp only [ite_true]
    by_cases hK : K = 0
    · subst hK; field_simp; simp
    · field_simp; ring
  · rw [frw_Tm hD mu gam K W F hx i i]
    unfold FPC1A10.pF
    rw [FPC1A10.pd_a]
    simp only [FPC1A10.jetF, FPC1A10.fq, div_one, hW0, hF0, ite_true, hi, ite_false]
    field_simp
    ring

/-- the metric density on flat FRW (helper for F4), with W(0) = F(0) = 0 and K != 0. -/
lemma frw_EG (hD : FRWData I a τ) (Lam mu gam K : ℝ) (hK : K ≠ 0) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0)
    {x : X} (hx : x ∈ frwU I) (m n : Fin 4) :
    EG Lam mu gam K W F (frwG a) (frwTau τ) lam0 m n x =
      if m = n then
        (if m = 0 then a (x 0) ^ 3 / (4 * K) *
            (3 * (deriv a (x 0) / a (x 0)) ^ 2 - Lam - mu ^ 2 * (deriv τ (x 0) ^ 2 - 1))
          else a (x 0) ^ 3 / (4 * K) * (-(2 * a (x 0) * deriv (deriv a) (x 0) + deriv a (x 0) ^ 2) +
            Lam * a (x 0) ^ 2 - mu ^ 2 * a (x 0) ^ 2 * (deriv τ (x 0) - 1) ^ 2))
      else 0 := by
  have hx0 : x 0 ∈ I := hx
  unfold EG
  rw [sq_frw (hD.a_pos _ hx0), frw_EinG hD Lam hx, frw_Tm hD mu gam K W F hx, hW0, hF0]
  by_cases hmn : m = n
  · subst hmn
    by_cases hm : m = 0
    · simp only [hm, ite_true]; field_simp; ring
    · simp only [hm, ite_true, ite_false]; field_simp; ring
  · simp [hmn]

/-- a point of the slab at time t. -/
lemma slab_pt {I : Set ℝ} {t : ℝ} (ht : t ∈ I) : (fun i : Fin 4 => if i = 0 then t else 0) ∈ frwU I := by
  show (if (0 : Fin 4) = 0 then t else 0) ∈ I
  simpa using ht

/-- **F4** flat FRW with a homogeneous clock is a stationary point of the total action for every admissible
variation iff, at every t in I: the first Friedmann equation with the clock's energy, the second (acceleration)
equation with the clock's pressure, and the clock equation. -/
theorem frw_field_equations (hD : FRWData I a τ) (Lam mu gam K : ℝ) (hK : K ≠ 0) {W F : ℝ → ℝ} {dF0 : ℝ}
    (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar (frwU I) δ Kc →
        HasDerivAt (dStot Lam mu gam K W F (frwG a) (frwTau τ) lam0 δ) 0 0) ↔
      ∀ t ∈ I, 3 * (deriv a t / a t) ^ 2 = Lam + mu ^ 2 * (deriv τ t ^ 2 - 1) ∧
        2 * a t * deriv (deriv a) t + deriv a t ^ 2 = Lam * a t ^ 2 - mu ^ 2 * a t ^ 2 * (deriv τ t - 1) ^ 2 ∧
        deriv (fun s => mu ^ 2 / K * a s ^ 3 * (deriv τ s - 1)) t = 0 := by
  have hbg := frw_background hD
  rw [field_equations Lam mu gam K hWc hFc hW hW0 hF hF0 hbg]
  constructor
  · intro h t ht
    have hx := slab_pt ht
    set x : X := fun i : Fin 4 => if i = 0 then t else 0 with hxdef
    have hx0 : x 0 = t := by simp [hxdef]
    obtain ⟨hEG, hEt, -⟩ := h x hx
    have e00 := hEG 0 0
    have e11 := hEG 1 1
    rw [frw_EG hD Lam mu gam K hK hW0 hF0 hx] at e00 e11
    rw [frw_Etau hD mu K hx] at hEt
    simp only [ite_true, show (1 : Fin 4) ≠ 0 by decide, ite_false, hx0] at e00 e11
    rw [hx0] at hEt
    have hc : a t ^ 3 / (4 * K) ≠ 0 := div_ne_zero (pow_ne_zero 3 (hD.a_pos t ht).ne') (by simpa using hK)
    have h0 : a t ^ 3 / (4 * K) * (3 * (deriv a t / a t) ^ 2 - Lam - mu ^ 2 * (deriv τ t ^ 2 - 1)) = 0 := by
      linarith
    have h1 : a t ^ 3 / (4 * K) * (-(2 * a t * deriv (deriv a) t + deriv a t ^ 2) + Lam * a t ^ 2 -
        mu ^ 2 * a t ^ 2 * (deriv τ t - 1) ^ 2) = 0 := by linarith
    rcases mul_eq_zero.1 h0 with h0 | h0
    · exact absurd h0 hc
    rcases mul_eq_zero.1 h1 with h1 | h1
    · exact absurd h1 hc
    exact ⟨by linarith, by linarith, by linarith⟩
  · intro h x hx
    have hx0 : x 0 ∈ I := hx
    obtain ⟨h1, h2, h3⟩ := h (x 0) hx0
    refine ⟨fun m n => ?_, ?_, fun c => frw_EP hD gam dF0 hx c⟩
    · rw [frw_EG hD Lam mu gam K hK hW0 hF0 hx, frw_EG hD Lam mu gam K hK hW0 hF0 hx]
      have b0 : 3 * (deriv a (x 0) / a (x 0)) ^ 2 - Lam - mu ^ 2 * (deriv τ (x 0) ^ 2 - 1) = 0 := by linarith
      have b1 : -(2 * a (x 0) * deriv (deriv a) (x 0) + deriv a (x 0) ^ 2) + Lam * a (x 0) ^ 2 -
          mu ^ 2 * a (x 0) ^ 2 * (deriv τ (x 0) - 1) ^ 2 = 0 := by linarith
      by_cases hmn : m = n
      · subst hmn
        by_cases hm : m = 0
        · simp [hm, b0]
        · simp only [hm, ite_true, ite_false, b1, mul_zero, add_zero]
      · simp [hmn, Ne.symm hmn]
    · rw [frw_Etau hD mu K hx, h3, neg_zero]

end frw


end FEQ1
end
