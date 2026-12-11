import FEQ1_Defs

/-!
# FEQ1_FRWAux: the geometry of flat FRW on a slab (helper for block F)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

On the slab {x | x 0 ∈ I} (I open, a > 0 on I) the lowered metric of `frwG a` is the record's `ELV1.FRW.gT`,
sqrt(-g) = a^3, HIL1's Christoffel symbols, Ricci tensor and scalar are ELV1's `Chr`, `Ric`, `Rs`, and the closed
forms of ELV1 (`christoffel`, `ricci`) are re-derived locally (ELV1 proves them under global hypotheses on a).
-/

noncomputable section
namespace FEQ1
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

lemma elv_pd_eq : ELV1.FRW.pd = BHS1.A5.pd := rfl

/-- a function of the time alone: d_0 = d/dt, d_i = 0 (ELV1's `pd_timeOnly`, for the record's `pd`). -/
lemma pdt (h : ℝ → ℝ) (σ : Fin 4) (x : X) :
    pd σ (fun y => h (y 0)) x = if σ = 0 then deriv h (x 0) else 0 :=
  ELV1.FRW.pd_timeOnly h σ x

lemma isOpen_frwU {I : Set ℝ} (hI : IsOpen I) : IsOpen (frwU I) := hI.preimage (continuous_apply 0)

lemma frwG_apply (a : ℝ → ℝ) (m n : Fin 4) (x : X) : frwG a m n x = ELV1.FRW.giT a (x 0) m n := rfl

section alg
variable {a : ℝ → ℝ}

lemma det_frw (x : X) : det4 (mat (frwG a) x) = -(1 / a (x 0) ^ 2) ^ 3 := by
  simp [det4, mat, frwG, ELV1.FRW.giT]
  ring

lemma low_frw {x : X} (hx : a (x 0) ≠ 0) (m n : Fin 4) : low (frwG a) m n x = ELV1.FRW.gT a (x 0) m n := by
  unfold low gl
  rw [det_frw]
  fin_cases m <;> fin_cases n <;> simp [cof, mat, frwG, ELV1.FRW.giT, ELV1.FRW.gT] <;> field_simp

lemma sq_frw {x : X} (hx : 0 < a (x 0)) : HIL1.sq (frwG a) x = a (x 0) ^ 3 := by
  unfold HIL1.sq Sg
  rw [det_frw]
  have h3 : 0 < a (x 0) ^ 3 := pow_pos hx 3
  have e : -(-(1 / a (x 0) ^ 2) ^ 3) = ((a (x 0) ^ 3)⁻¹) ^ 2 := by
    field_simp
  rw [e, Real.sqrt_sq (inv_pos.mpr h3).le, inv_inv]

end alg

/-! ## local ELV1 closed forms -/

section loc
variable {I : Set ℝ} {a : ℝ → ℝ}

lemma deriv_gT_at {t a1 : ℝ} (hd : HasDerivAt a a1 t) (μ ν : Fin 4) :
    deriv (fun s => ELV1.FRW.gT a s μ ν) t = if μ = ν ∧ μ ≠ 0 then 2 * a t * a1 else 0 := by
  have hp : HasDerivAt (fun s => a s ^ 2) (2 * a t * a1) t :=
    ((hd.mul hd).congr_deriv (by ring)).congr_of_eventuallyEq
      (Filter.Eventually.of_forall fun s => (by ring : a s ^ 2 = a s * a s))
  unfold ELV1.FRW.gT
  by_cases h1 : μ = ν
  · subst h1
    by_cases h2 : μ = 0
    · subst h2; simp
    · simp [h2]; exact hp.deriv
  · simp [h1]

lemma pd_g_at {x : X} {a1 : ℝ} (hd : HasDerivAt a a1 (x 0)) (σ μ ν : Fin 4) :
    ELV1.FRW.pd σ (fun y => ELV1.FRW.gT a (y 0) μ ν) x =
      if σ = 0 ∧ μ = ν ∧ μ ≠ 0 then 2 * a (x 0) * a1 else 0 := by
  rw [ELV1.FRW.pd_timeOnly (fun s => ELV1.FRW.gT a s μ ν) σ x, deriv_gT_at hd]
  by_cases hσ : σ = 0 <;> simp [hσ]

lemma christoffel_at {x : X} {a1 : ℝ} (hx : 0 < a (x 0)) (hd : HasDerivAt a a1 (x 0)) (l m n : Fin 4) :
    ELV1.FRW.Chr a x l m n = ELV1.FRW.ChrT (a (x 0)) a1 l m n := by
  have hx' := hx.ne'
  unfold ELV1.FRW.Chr
  simp only [pd_g_at hd]
  unfold ELV1.FRW.giT ELV1.FRW.ChrT
  fin_cases l <;> fin_cases m <;> fin_cases n <;> simp [Fin.sum_univ_four] <;> (try field_simp)

/-- local data: a > 0 on I, a' and a'' exist on I. -/
structure Loc (I : Set ℝ) (a : ℝ → ℝ) : Prop where
  hI : IsOpen I
  pos : ∀ t ∈ I, 0 < a t
  d1 : ∀ t ∈ I, HasDerivAt a (deriv a t) t
  d2 : ∀ t ∈ I, HasDerivAt (deriv a) (deriv (deriv a) t) t

lemma pd_Chr_loc (hL : Loc I a) {x : X} (hx : x ∈ frwU I) (σ l m n : Fin 4) :
    ELV1.FRW.pd σ (fun y => ELV1.FRW.Chr a y l m n) x =
      if σ = 0 then ELV1.FRW.dChrT (a (x 0)) (deriv a (x 0)) (deriv (deriv a) (x 0)) l m n else 0 := by
  have hO := isOpen_frwU hL.hI
  set k : ℝ → ℝ := fun t => a t * deriv a t * ELV1.FRW.c0 l m n + deriv a t / a t * ELV1.FRW.c1 l m n with hk
  have hc : ∀ y ∈ frwU I, ELV1.FRW.Chr a y l m n = k (y 0) := by
    intro y hy
    rw [christoffel_at (hL.pos _ hy) (hL.d1 _ hy), ELV1.FRW.ChrT_split]
  rw [elv_pd_eq, pd_congr hO (F := fun y => ELV1.FRW.Chr a y l m n) (G := fun y => k (y 0)) hc hx, pdt]
  by_cases hσ : σ = 0
  · simp only [hσ, ite_true]
    have hx0 : x 0 ∈ I := hx
    have h : HasDerivAt k
        ((deriv a (x 0) * deriv a (x 0) + a (x 0) * deriv (deriv a) (x 0)) * ELV1.FRW.c0 l m n +
          (deriv (deriv a) (x 0) * a (x 0) - deriv a (x 0) * deriv a (x 0)) / a (x 0) ^ 2 *
            ELV1.FRW.c1 l m n) (x 0) :=
      (((hL.d1 _ hx0).mul (hL.d2 _ hx0)).mul_const (ELV1.FRW.c0 l m n)).add
        (((hL.d2 _ hx0).div (hL.d1 _ hx0) (hL.pos _ hx0).ne').mul_const (ELV1.FRW.c1 l m n))
    rw [h.deriv]; unfold ELV1.FRW.dChrT; ring
  · simp only [hσ, ite_false]

lemma ricci_loc (hL : Loc I a) {x : X} (hx : x ∈ frwU I) (m n : Fin 4) :
    ELV1.FRW.Ric a x m n = ELV1.FRW.RicT (a (x 0)) (deriv a (x 0)) (deriv (deriv a) (x 0)) m n := by
  have hx0 : x 0 ∈ I := hx
  have hxa := (hL.pos _ hx0).ne'
  unfold ELV1.FRW.Ric
  simp only [pd_Chr_loc hL hx]
  simp only [christoffel_at (hL.pos _ hx0) (hL.d1 _ hx0), ELV1.FRW.ChrT_split]
  fin_cases m <;> fin_cases n <;>
    simp [Fin.sum_univ_four, ELV1.FRW.RicT, ELV1.FRW.dChrT, ELV1.FRW.c0, ELV1.FRW.c1] <;> field_simp <;> ring

end loc

/-! ## HIL1's curvature of `frwG a` is ELV1's on the slab (positivity of a only) -/

section geom
variable {I : Set ℝ} {a : ℝ → ℝ}

lemma GamG_frw (hI : IsOpen I) (ha : ∀ t ∈ I, 0 < a t) {x : X} (hx : x ∈ frwU I) (l m n : Fin 4) :
    GamG (frwG a) l m n x = ELV1.FRW.Chr a x l m n := by
  have hO := isOpen_frwU hI
  have hl : ∀ d c, ∀ y ∈ frwU I, low (frwG a) d c y = ELV1.FRW.gT a (y 0) d c :=
    fun d c y hy => low_frw (ha _ hy).ne' d c
  unfold GamG ELV1.FRW.Chr
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [pd_congr hO (F := low (frwG a) d n) (G := fun y => ELV1.FRW.gT a (y 0) d n) (hl d n) hx,
    pd_congr hO (F := low (frwG a) d m) (G := fun y => ELV1.FRW.gT a (y 0) d m) (hl d m) hx,
    pd_congr hO (F := low (frwG a) m n) (G := fun y => ELV1.FRW.gT a (y 0) m n) (hl m n) hx]
  rw [frwG_apply, elv_pd_eq]
  ring

lemma RicG_frw (hI : IsOpen I) (ha : ∀ t ∈ I, 0 < a t) {x : X} (hx : x ∈ frwU I) (b c : Fin 4) :
    RicG (frwG a) b c x = ELV1.FRW.Ric a x b c := by
  have hO := isOpen_frwU hI
  have hp : ∀ σ l m n, pd σ (GamG (frwG a) l m n) x = ELV1.FRW.pd σ (fun y => ELV1.FRW.Chr a y l m n) x := by
    intro σ l m n
    rw [elv_pd_eq]
    exact pd_congr hO (F := GamG (frwG a) l m n) (G := fun y => ELV1.FRW.Chr a y l m n)
      (fun y hy => GamG_frw hI ha hy l m n) hx σ
  unfold RicG ELV1.FRW.Ric
  simp only [hp, GamG_frw hI ha hx, Finset.sum_sub_distrib]
  ring

lemma RsG_frw (hI : IsOpen I) (ha : ∀ t ∈ I, 0 < a t) {x : X} (hx : x ∈ frwU I) :
    RsG (frwG a) x = ELV1.FRW.Rs a x := by
  unfold RsG ELV1.FRW.Rs
  simp only [RicG_frw hI ha hx, frwG_apply]

lemma EinG_frw_eq (hI : IsOpen I) (ha : ∀ t ∈ I, 0 < a t) {x : X} (hx : x ∈ frwU I) (Lam : ℝ) (m n : Fin 4) :
    EinG (frwG a) Lam m n x =
      ELV1.FRW.Ric a x m n - ELV1.FRW.Rs a x * ELV1.FRW.gT a (x 0) m n / 2 + Lam * ELV1.FRW.gT a (x 0) m n := by
  unfold EinG
  rw [RicG_frw hI ha hx, RsG_frw hI ha hx, low_frw (ha _ hx).ne']

lemma EinG_frw_closed (hL : Loc I a) {x : X} (hx : x ∈ frwU I) (Lam : ℝ) (m n : Fin 4) :
    EinG (frwG a) Lam m n x =
      if m = n then
        (if m = 0 then 3 * (deriv a (x 0) / a (x 0)) ^ 2 - Lam
          else -(2 * a (x 0) * deriv (deriv a) (x 0) + deriv a (x 0) ^ 2) + Lam * a (x 0) ^ 2)
      else 0 := by
  have hx0 : x 0 ∈ I := hx
  have hxa := (hL.pos _ hx0).ne'
  rw [EinG_frw_eq hL.hI hL.pos hx]
  unfold ELV1.FRW.Rs
  simp only [ricci_loc hL hx]
  fin_cases m <;> fin_cases n <;>
    simp [Fin.sum_univ_four, ELV1.FRW.RicT, ELV1.FRW.giT, ELV1.FRW.gT] <;> field_simp <;> ring

end geom

/-! ## data, smoothness, the slab -/

section data
variable {I : Set ℝ} {a τ : ℝ → ℝ}

lemma inf_add_one_le : ((∞ : WithTop ℕ∞) + 1) ≤ ∞ := by
  exact le_of_eq (by rfl)

lemma hasDerivAt_of_smooth {f : ℝ → ℝ} (hI : IsOpen I) (hf : ContDiffOn ℝ ∞ f I) {t : ℝ} (ht : t ∈ I) :
    HasDerivAt f (deriv f t) t :=
  ((hf.differentiableOn (by simp) t ht).differentiableAt (hI.mem_nhds ht)).hasDerivAt

lemma deriv_smooth {f : ℝ → ℝ} (hI : IsOpen I) (hf : ContDiffOn ℝ ∞ f I) : ContDiffOn ℝ ∞ (deriv f) I :=
  hf.deriv_of_isOpen hI inf_add_one_le

lemma loc_of (hD : FRWData I a τ) : Loc I a where
  hI := hD.hI
  pos := hD.a_pos
  d1 := fun _ ht => hasDerivAt_of_smooth hD.hI hD.a_smooth ht
  d2 := fun _ ht => hasDerivAt_of_smooth hD.hI (deriv_smooth hD.hI hD.a_smooth) ht

lemma slab_smooth {f : ℝ → ℝ} (hf : ContDiffOn ℝ ∞ f I) : ContDiffOn ℝ ∞ (fun x : X => f (x 0)) (frwU I) :=
  hf.comp (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffOn (fun _ hx => hx)

lemma giT_smooth (hD : FRWData I a τ) (m n : Fin 4) : ContDiffOn ℝ ∞ (fun t => ELV1.FRW.giT a t m n) I := by
  unfold ELV1.FRW.giT
  split_ifs
  · exact contDiffOn_const
  · exact contDiffOn_const.div (hD.a_smooth.pow 2) (fun t ht => pow_ne_zero 2 (hD.a_pos t ht).ne')
  · exact contDiffOn_const

lemma giT_symm (a : ℝ → ℝ) (t : ℝ) (m n : Fin 4) : ELV1.FRW.giT a t m n = ELV1.FRW.giT a t n m := by
  unfold ELV1.FRW.giT
  by_cases h : m = n
  · subst h; rfl
  · simp [h, Ne.symm h]

lemma pd_frwTau (τ : ℝ → ℝ) (m : Fin 4) (x : X) :
    pd m (frwTau τ) x = if m = 0 then deriv τ (x 0) else 0 := pdt τ m x

end data

/-! ## the background jet on the slab -/

section jet
variable {I : Set ℝ} {a τ : ℝ → ℝ} {x : X}

lemma j_G : (bj (frwG a) (frwTau τ) lam0 x).G = fun m n => ELV1.FRW.giT a (x 0) m n := rfl

lemma j_T1 : (bj (frwG a) (frwTau τ) lam0 x).T1 = fun m => if m = 0 then deriv τ (x 0) else 0 :=
  funext fun m => pd_frwTau τ m x

lemma j_T2 (m n : Fin 4) :
    (bj (frwG a) (frwTau τ) lam0 x).T2 m n = if m = 0 ∧ n = 0 then deriv (deriv τ) (x 0) else 0 := by
  show pd m (fun y => pd n (frwTau τ) y) x = _
  have e : (fun y => pd n (frwTau τ) y) = fun y => (fun t => if n = 0 then deriv τ t else 0) (y 0) :=
    funext fun y => pd_frwTau τ n y
  rw [e]
  refine (pdt (fun t => if n = 0 then deriv τ t else 0) m x).trans ?_
  by_cases hm : m = 0 <;> by_cases hn : n = 0 <;> simp [hm, hn]

lemma j_dG00 (c : Fin 4) : (bj (frwG a) (frwTau τ) lam0 x).dG c 0 0 = 0 := by
  show pd c (frwG a 0 0) x = 0
  have e : frwG a 0 0 = fun _ => -1 := by funext y; simp [frwG, ELV1.FRW.giT]
  rw [e, pd_const]

lemma Qf_frw (hq : 0 < deriv τ (x 0)) :
    Qf (mat (frwG a) x) (fun m => pd m (frwTau τ) x) = deriv τ (x 0) := by
  unfold Qf
  simp only [pd_frwTau]
  simp [Fin.sum_univ_four, mat, frwG, ELV1.FRW.giT]
  exact Real.sqrt_mul_self hq.le

lemma j_Q (hq : 0 < deriv τ (x 0)) : (bj (frwG a) (frwTau τ) lam0 x).Q = deriv τ (x 0) := Qf_frw hq

lemma j_gl (hx : a (x 0) ≠ 0) (m n : Fin 4) :
    gl (bj (frwG a) (frwTau τ) lam0 x).G m n = ELV1.FRW.gT a (x 0) m n := low_frw hx m n

lemma j_nl (hq : 0 < deriv τ (x 0)) (b : Fin 4) :
    (bj (frwG a) (frwTau τ) lam0 x).nl b = if b = 0 then -1 else 0 := by
  unfold Jet.nl
  rw [j_Q hq, j_T1]
  by_cases hb : b = 0
  · simp [hb, hq.ne']
  · simp [hb]

lemma j_nu (hq : 0 < deriv τ (x 0)) (c : Fin 4) :
    (bj (frwG a) (frwTau τ) lam0 x).nu c = if c = 0 then 1 else 0 := by
  unfold Jet.nu
  simp only [j_nl hq, j_G]
  fin_cases c <;> simp [Fin.sum_univ_four, ELV1.FRW.giT]

lemma j_dQ0 (hq : 0 < deriv τ (x 0)) :
    (bj (frwG a) (frwTau τ) lam0 x).dQ 0 = deriv (deriv τ) (x 0) := by
  unfold Jet.dQ
  rw [j_Q hq, j_T1]
  simp only [j_T2, j_G]
  simp [Fin.sum_univ_four, ELV1.FRW.giT, j_dG00]
  field_simp
  ring

lemma j_dnl0 (hq : 0 < deriv τ (x 0)) (m : Fin 4) : (bj (frwG a) (frwTau τ) lam0 x).dnl 0 m = 0 := by
  unfold Jet.dnl
  rw [j_dQ0 hq, j_Q hq, j_T1, j_T2]
  by_cases hm : m = 0
  · simp [hm]; field_simp; ring
  · simp [hm]

lemma j_dgl00 (hx : a (x 0) ≠ 0) (m : Fin 4) : (bj (frwG a) (frwTau τ) lam0 x).dgl m 0 0 = 0 := by
  unfold Jet.dgl
  simp only [j_gl hx]
  simp [Fin.sum_univ_four, ELV1.FRW.gT, j_dG00]

lemma j_Gm00 (hx : a (x 0) ≠ 0) (m : Fin 4) : (bj (frwG a) (frwTau τ) lam0 x).Gm 0 0 m = 0 := by
  unfold Jet.Gm
  simp only [j_G]
  simp [Fin.sum_univ_four, ELV1.FRW.giT, j_dgl00 hx]

lemma j_A (hx : a (x 0) ≠ 0) (hq : 0 < deriv τ (x 0)) (m : Fin 4) : (bj (frwG a) (frwTau τ) lam0 x).A m = 0 := by
  unfold Jet.A
  simp [Fin.sum_univ_four, j_nu hq, j_nl hq, j_dnl0 hq, j_Gm00 hx]

end jet

end FEQ1
end
