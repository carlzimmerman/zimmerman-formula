import QW4W_Confine
import HIL1_Vacuity

/-!
# QW4W_Local: the four local stationarity theorems, and their instantiations at the law's own potential

Lane QW4W_WLAW_LOCAL (Claude B4). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The record's four theorems assume `Continuous W` on the whole real line. Each local theorem below keeps every other
hypothesis of its record statement byte-identical, replaces exactly that one hypothesis by

  `(r : ℝ) (hr : 0 < r) (hWcLoc : ContinuousOn W (Set.Icc (-r) r))`

and keeps the record conclusion verbatim. Proof: apply the record theorem to the truncation `Wbar W r` (globally
continuous, same value and derivative at `0`), then transfer the germ at `eps = 0` (`QW4W_Confine`).

Coverage (`FROZEN_CRITERIA.md` section 3):

* L1 `frw_field_equations_local` covers `FEQ1.frw_field_equations` (R1);
* L2 `total_action_stationary_local` covers `HIL1.total_action_stationary` (R2) and, its statement being identical,
  `FEQ1.hole_total_stationary` (R3) — the alias `hole_total_stationary_local` records the second mapping;
* L3 `wide_total_stationary_local` covers `BHW1.wide_total_stationary` (R4).

The instantiations `wlaw_*` put `W = SRA1.Wlaw a0 K` at the witness radius `r = a0/2 < a0`: the published v2 gap
("not covered: the law's own potential W (not continuous on the whole line)") is closed for these four statements on
the `P = 0` sector, in the chart-local, action-difference, germ-at-`eps = 0` scope this lane claims.
-/

noncomputable section
namespace QW4W
open BHS1.A5 BHS1.A6 BHS1.A7 HIL1 FEQ1
open scoped ContDiff

/-! ## 0. The truncated potential satisfies the record's point conditions -/

/-- `Wbar W r` vanishes at `0` whenever `W` does: the condition the record theorems ask of the potential. -/
lemma Wbar_zero_of {W : ℝ → ℝ} {r : ℝ} (hr : 0 ≤ r) (hW0 : W 0 = 0) : Wbar W r 0 = 0 := by
  rw [Wbar_zero (W := W) hr]
  exact hW0

/-! ## 1. The local theorems -/

/-- **L2** local `HIL1.total_action_stationary` / `FEQ1.hole_total_stationary`: (S5 of lane HIL1, H5 of lane FEQ1)
with `Continuous W` replaced by continuity of `W` on `Set.Icc (-r) r` only. -/
theorem total_action_stationary_local {s M Lam : ℝ} (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ}
    {r : ℝ} (hr : 0 < r) (hWcLoc : ContinuousOn W (Set.Icc (-r) r))
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    {δ : BHS1.A7.Var} {Kc : Set X} (hok : HIL1.A7s.VarOKs M Lam δ Kc) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => dS Lam K (giS s M Lam) δ.G ε +
      ∫ x, BHS1.A7.Phi mu gam K W F (vS s M Lam) δ (ε, x)) 0 0 := by
  have hbar := HIL1.total_action_stationary (s := s) (M := M) (Lam := Lam) hs mu gam K
    (Wbar_continuous hr hWcLoc) hFc (Wbar_hasDerivAt hr hW) (Wbar_zero_of hr.le hW0) hF hF0 hok hsym
  have hEq := dS_Phi_eventuallyEq (s := s) (M := M) (Lam := Lam) hs (Kc := Kc) (mu := mu) (gam := gam)
    (K := K) (W := W) (F := F) hok hr
  exact hEq.hasDerivAt_iff.mpr hbar

/-- the frozen alias: L2 is also the local form of `FEQ1.hole_total_stationary` (identical statement). -/
theorem hole_total_stationary_local {s M Lam : ℝ} (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ}
    {r : ℝ} (hr : 0 < r) (hWcLoc : ContinuousOn W (Set.Icc (-r) r))
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    {δ : BHS1.A7.Var} {Kc : Set X} (hok : HIL1.A7s.VarOKs M Lam δ Kc) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => dS Lam K (giS s M Lam) δ.G ε +
      ∫ x, BHS1.A7.Phi mu gam K W F (vS s M Lam) δ (ε, x)) 0 0 :=
  total_action_stationary_local hs mu gam K hr hWcLoc hFc hW hW0 hF hF0 hok hsym

/-- **L3** local `BHW1.wide_total_stationary`: the wide chart (supports may cross the horizon), same localization. -/
theorem wide_total_stationary_local {s M Lam : ℝ} (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ}
    {r : ℝ} (hr : 0 < r) (hWcLoc : ContinuousOn W (Set.Icc (-r) r))
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    {δ : BHS1.A7.Var} {Kc : Set X} (hV : MVar (D6 (BHW1.UW M Lam)) δ Kc) :
    HasDerivAt (dStot Lam mu gam K W F (giS s M Lam) Tc lam0 δ) 0 0 := by
  have hbar := BHW1.wide_total_stationary (s := s) (M := M) (Lam := Lam) hs mu gam K
    (Wbar_continuous hr hWcLoc) hFc (Wbar_hasDerivAt hr hW) (Wbar_zero_of hr.le hW0) hF hF0 hV
  have hbg : MBg (D6 (BHW1.UW M Lam)) (giS s M Lam) Tc lam0 := BHW1.wide_background (s := s)
  exact (dStot_eventuallyEq hbg hV (Lam := Lam) (r := r) hr).hasDerivAt_iff.mpr hbar

/-- **L1** local `FEQ1.frw_field_equations`: flat FRW with a homogeneous clock is stationary for every admissible
variation iff the three Friedmann/clock equations hold — for a potential continuous only on `Set.Icc (-r) r`. -/
theorem frw_field_equations_local {I : Set ℝ} {a τ : ℝ → ℝ} (hD : FRWData I a τ) (Lam mu gam K : ℝ)
    (hK : K ≠ 0) {W F : ℝ → ℝ} {dF0 : ℝ} {r : ℝ} (hr : 0 < r)
    (hWcLoc : ContinuousOn W (Set.Icc (-r) r))
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar (frwU I) δ Kc →
        HasDerivAt (dStot Lam mu gam K W F (frwG a) (frwTau τ) lam0 δ) 0 0) ↔
      ∀ t ∈ I, 3 * (deriv a t / a t) ^ 2 = Lam + mu ^ 2 * (deriv τ t ^ 2 - 1) ∧
        2 * a t * deriv (deriv a) t + deriv a t ^ 2 = Lam * a t ^ 2 - mu ^ 2 * a t ^ 2 * (deriv τ t - 1) ^ 2 ∧
        deriv (fun s => mu ^ 2 / K * a s ^ 3 * (deriv τ s - 1)) t = 0 := by
  have hbg : MBg (frwU I) (frwG a) (frwTau τ) lam0 := frw_background hD
  have hbar := FEQ1.frw_field_equations (I := I) hD Lam mu gam K hK (Wbar_continuous hr hWcLoc) hFc
    (Wbar_hasDerivAt hr hW) (Wbar_zero_of hr.le hW0) hF hF0
  refine ⟨fun h => hbar.mp fun δ Kc hV =>
      (dStot_eventuallyEq hbg hV (Lam := Lam) (r := r) hr).hasDerivAt_iff.mp (h δ Kc hV),
    fun h δ Kc hV => (dStot_eventuallyEq hbg hV (Lam := Lam) (r := r) hr).hasDerivAt_iff.mpr
      (hbar.mpr h δ Kc hV)⟩

/-! ## 2. The kink and the boundary, exhibited at the law's potential -/

/-- the `|P|` kink at `p = 0` is absorbed by `Wlaw'(0) = 0`: the composed corner function is differentiable at
`eps = 0` with derivative `0` (record mechanism `BHS1.A6.W_abs`, lane SRA1's `lg_W0`). No subdifferential
formulation is needed; the stationarity statements keep their ordinary `HasDerivAt` grade. -/
lemma wlaw_kink_absorbed {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (kk : ℝ) :
    HasDerivAt (fun ε => SRA1.Wlaw a0 K (kk * |ε|)) 0 0 :=
  W_abs (SRA1.lg_W0 ha hK) kk

/-- the boundary `|p| < a0` is respected by construction: the witness radius is strictly inside it. -/
lemma wlaw_boundary_respected {a0 : ℝ} (ha : 0 < a0) : a0 / 2 < a0 := by linarith

/-! ## 3. Instantiations at the law's own potential (`r = a0/2`) -/

/-- **I2** `HIL1.total_action_stationary` at `W = Wlaw`: the upgrade of the published record for R2. -/
theorem wlaw_total_action_stationary {s M Lam : ℝ} (hs : s ^ 2 = 1) (mu gam : ℝ) {a0 K : ℝ}
    (ha : 0 < a0) (hK : 0 < K) {F : ℝ → ℝ} {dF0 : ℝ} (hFc : Continuous F) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) {δ : BHS1.A7.Var} {Kc : Set X} (hok : HIL1.A7s.VarOKs M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => dS Lam K (giS s M Lam) δ.G ε +
      ∫ x, BHS1.A7.Phi mu gam K (SRA1.Wlaw a0 K) F (vS s M Lam) δ (ε, x)) 0 0 :=
  total_action_stationary_local hs mu gam K (r := a0 / 2) (by positivity)
    (wlaw_continuousOn ha (by positivity) le_rfl) hFc (SRA1.lg_W0 ha hK)
    (SRA1.Wlaw_zero a0 K) hF hF0 hok hsym

/-- **I3** `FEQ1.hole_total_stationary` at `W = Wlaw` (same statement as I2; 1:1 mapping on paper). -/
theorem wlaw_hole_total_stationary {s M Lam : ℝ} (hs : s ^ 2 = 1) (mu gam : ℝ) {a0 K : ℝ}
    (ha : 0 < a0) (hK : 0 < K) {F : ℝ → ℝ} {dF0 : ℝ} (hFc : Continuous F) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) {δ : BHS1.A7.Var} {Kc : Set X} (hok : HIL1.A7s.VarOKs M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => dS Lam K (giS s M Lam) δ.G ε +
      ∫ x, BHS1.A7.Phi mu gam K (SRA1.Wlaw a0 K) F (vS s M Lam) δ (ε, x)) 0 0 :=
  wlaw_total_action_stationary hs mu gam ha hK hFc hF hF0 hok hsym

/-- **I4** `BHW1.wide_total_stationary` at `W = Wlaw`. -/
theorem wlaw_wide_total_stationary {s M Lam : ℝ} (hs : s ^ 2 = 1) (mu gam : ℝ) {a0 K : ℝ}
    (ha : 0 < a0) (hK : 0 < K) {F : ℝ → ℝ} {dF0 : ℝ} (hFc : Continuous F) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) {δ : BHS1.A7.Var} {Kc : Set X} (hV : MVar (D6 (BHW1.UW M Lam)) δ Kc) :
    HasDerivAt (dStot Lam mu gam K (SRA1.Wlaw a0 K) F (giS s M Lam) Tc lam0 δ) 0 0 :=
  wide_total_stationary_local hs mu gam K (r := a0 / 2) (by positivity)
    (wlaw_continuousOn ha (by positivity) le_rfl) hFc (SRA1.lg_W0 ha hK)
    (SRA1.Wlaw_zero a0 K) hF hF0 hV

/-- **I1** `FEQ1.frw_field_equations` at `W = Wlaw`: stationarity iff the three Friedmann/clock equations. -/
theorem wlaw_frw_field_equations {I : Set ℝ} {a τ : ℝ → ℝ} (hD : FRWData I a τ) (Lam mu gam K : ℝ)
    (hK : 0 < K) {a0 : ℝ} (ha : 0 < a0) {F : ℝ → ℝ} {dF0 : ℝ} (hFc : Continuous F)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar (frwU I) δ Kc →
        HasDerivAt (dStot Lam mu gam K (SRA1.Wlaw a0 K) F (frwG a) (frwTau τ) lam0 δ) 0 0) ↔
      ∀ t ∈ I, 3 * (deriv a t / a t) ^ 2 = Lam + mu ^ 2 * (deriv τ t ^ 2 - 1) ∧
        2 * a t * deriv (deriv a) t + deriv a t ^ 2 = Lam * a t ^ 2 - mu ^ 2 * a t ^ 2 * (deriv τ t - 1) ^ 2 ∧
        deriv (fun s => mu ^ 2 / K * a s ^ 3 * (deriv τ s - 1)) t = 0 :=
  frw_field_equations_local hD Lam mu gam K hK.ne' (r := a0 / 2) (by positivity)
    (wlaw_continuousOn ha (by positivity) le_rfl) hFc (SRA1.lg_W0 ha hK)
    (SRA1.Wlaw_zero a0 K) hF hF0

/-! ## 4. Witnesses: every hypothesis set is inhabited -/

/-- the hole chart of the stealth configuration is non-empty (`M = 1`, `Lam = 0`, `r = 3`, `theta = pi/2`). -/
lemma sds_pt_mem : (fun i : Fin 4 => if i = 1 then (3 : ℝ) else if i = 2 then Real.pi / 2 else 0) ∈
    D6 (US 1 0) := by
  have hf : fS 1 0 3 = 1 / 3 := by unfold fS; norm_num
  refine ⟨?_, ?_⟩
  · show (3 : ℝ) ∈ US 1 0
    exact ⟨by norm_num, by rw [hf]; norm_num, by rw [hf]; norm_num⟩
  · show 0 < Real.sin (Real.pi / 2)
    rw [Real.sin_pi_div_two]; norm_num

/-- a `VarOKs` variation of the hole chart that is symmetric and non-zero somewhere: the class is not vacuous. -/
theorem witness_varOKs : ∃ (δ : BHS1.A7.Var) (Kc : Set X), HIL1.A7s.VarOKs 1 0 δ Kc ∧
    (∀ a b x, δ.G a b x = δ.G b a x) ∧ ∃ x, δ.G 0 0 x ≠ 0 :=
  HIL1.varOKs_nontrivial (M := 1) (Lam := 0) ⟨_, sds_pt_mem⟩

/-- an `MVar` variation of flat FRW non-zero at the slab point of any `t` in the interval: the class of L1 is not
vacuous at any time of the chart. -/
theorem witness_mvar_frw {I : Set ℝ} {a τ : ℝ → ℝ} (hD : FRWData I a τ) {t : ℝ} (ht : t ∈ I) :
    ∃ (δ : BHS1.A7.Var) (Kc : Set X), MVar (frwU I) δ Kc ∧
      δ.G 0 0 (fun i : Fin 4 => if i = 0 then t else 0) ≠ 0 := by
  obtain ⟨δ, Kc, hV, h1, -⟩ := mvar_nontrivial (U := frwU I) (isOpen_frwU hD.hI) (slab_pt ht)
  exact ⟨δ, Kc, hV, h1⟩

/-- an `MVar` variation of the wide chart non-zero in the metric entry at the horizon point `M = 1`, `Lam = 0`,
`r = 2`, `theta = pi/2` (record witness `BHW1.horizon_variation`, cited). -/
theorem witness_mvar_wide : ∃ (δ : BHS1.A7.Var) (Kc : Set X), MVar (D6 (BHW1.UW 1 0)) δ Kc ∧
    δ.G 0 0 (fun i : Fin 4 => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0) ≠ 0 := by
  obtain ⟨-, -, -, δ, Kc, hV, h1, -⟩ := BHW1.horizon_variation
  exact ⟨δ, Kc, hV, h1⟩

end QW4W

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
