import OPR2_Local

/-!
# OPR2_Orbits: the converse (P6), the photon sphere (P8) and the shadow (P9)
Information only; adopts nothing; moves no gate word.
-/

noncomputable section
namespace OPR2
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

/-! ## a general static flow v(r) on the spherical chart -/

/-- the inverse metric of a radial flow v(r). -/
def gV (v : ℝ → ℝ) : Field := fun a b x => gi v a b x

section general
variable {v : ℝ → ℝ} {I : Set ℝ}

lemma mat_gV (x : X) : mat (gV v) x = (j0 v x).G := rfl

lemma gV_smooth (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r) (hv : ContDiffOn ℝ ∞ v I) (a b : Fin 4) :
    ContDiffOn ℝ ∞ (gV v a b) (D6 I) := by
  intro y hy
  refine ContDiffAt.contDiffWithinAt ?_
  have hr : y 1 ≠ 0 := (hI0 _ hy.1).ne'
  have hv' : ContDiffAt ℝ ∞ (fun y : X => v (y 1)) y :=
    ContDiffAt.comp (g := v) (f := fun y : X => y 1) y ((hv _ hy.1).contDiffAt (hIo.mem_nhds hy.1))
      (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hs : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h2 : ContDiffAt ℝ ∞ (fun y : X => y 2) y := (contDiff_apply ℝ ℝ (2 : Fin 4)).contDiffAt
  have h1 : ContDiffAt ℝ ∞ (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hsin : ContDiffAt ℝ ∞ (fun y : X => Real.sin (y 2)) y := Real.contDiff_sin.contDiffAt.comp y h2
  have hs2 : Real.sin (y 2) ^ 2 ≠ 0 := pow_ne_zero 2 hs
  have hr2' : y 1 ^ 2 ≠ 0 := pow_ne_zero 2 hr
  show ContDiffAt ℝ ∞ (fun y => gicf v v v (y 1) (y 2) a b) y
  fin_cases a <;> fin_cases b <;> simp only [gicf, Matrix.cons_val, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk] <;>
    norm_num <;>
    first
    | exact hv'
    | exact (hv'.neg.add contDiffAt_const).mul (contDiffAt_const.add hv')
    | fun_prop (disch := assumption)

lemma gV_mbg (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r) (hv : ContDiffOn ℝ ∞ v I) : MBg (D6 I) (gV v) Tc lam0 where
  bg :=
    { hU := isOpen_D6 hIo
      smooth := gV_smooth hIo hI0 hv
      symm := by
        intro a b x _
        fin_cases a <;> fin_cases b <;> simp [gV, gi, gicf, Matrix.cons_val]
      det := by
        intro x hx
        rw [mat_gV, det_j0 _ x (hI0 _ hx.1).ne' hx.2.ne']
        have hp : 0 < x 1 ^ 2 * Real.sin (x 2) := mul_pos (pow_pos (hI0 _ hx.1) 2) hx.2
        have : 0 < ((x 1 ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := pow_pos (inv_pos.mpr hp) 2
        linarith }
  tau_smooth := (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffOn
  lam_smooth := contDiffOn_const
  timelike := fun x _ => by
    have := q_j0 v x
    have e : -∑ a, ∑ b, gV v a b x * pd a Tc x * pd b Tc x = 1 := this
    rw [e]; norm_num

lemma gV_norm (x : X) : ∑ a, ∑ b, gV v a b x * pd a Tc x * pd b Tc x = -1 := by
  have e : -∑ a, ∑ b, gV v a b x * pd a Tc x * pd b Tc x = 1 := q_j0 v x
  linarith

lemma low_gV (hI0 : ∀ r ∈ I, 0 < r) {y : X} (hy : y ∈ D6 I) (a b : Fin 4) : low (gV v) a b y = g v a b y := by
  unfold low; rw [mat_gV, gl_j0 _ y (hI0 _ hy.1).ne' hy.2.ne']

lemma GamG_gV (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r) {y : X} (hy : y ∈ D6 I) (a b c : Fin 4) :
    GamG (gV v) a b c y = Gam v a b c y := by
  unfold GamG Gam
  refine Finset.sum_congr rfl fun d _ => ?_
  have hO := isOpen_D6 hIo
  rw [pd_congr hO (fun z hz => low_gV hI0 hz d c) hy, pd_congr hO (fun z hz => low_gV hI0 hz d b) hy,
    pd_congr hO (fun z hz => low_gV hI0 hz b c) hy]
  rfl

lemma RicG_gV (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r) {y : X} (hy : y ∈ D6 I) (b c : Fin 4) :
    RicG (gV v) b c y = Ric v b c y := by
  unfold RicG Ric
  have hO := isOpen_D6 hIo
  congr 1
  · refine Finset.sum_congr rfl fun a _ => ?_
    rw [pd_congr hO (fun z hz => GamG_gV hIo hI0 hz a b c) hy, pd_congr hO (fun z hz => GamG_gV hIo hI0 hz a b a) hy]
  · refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun e _ => ?_
    simp only [GamG_gV hIo hI0 hy]

lemma EinG_gV (hIo : IsOpen I) (hI0 : ∀ r ∈ I, 0 < r) (Lam : ℝ) {x : X} (hx : x ∈ D6 I) (m n : Fin 4) :
    EinG (gV v) Lam m n x = Ein v Lam m n x := by
  have hRs : RsG (gV v) x = Rs v x := by
    unfold RsG Rs
    refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun c _ => ?_
    rw [RicG_gV hIo hI0 hx]; rfl
  unfold EinG Ein
  rw [RicG_gV hIo hI0 hx, hRs, low_gV hI0 hx]

end general

/-- **P6.** -/
theorem flow_forced : FlowForced := by
  intro Lam mu gam K hK W F dF0 hWF I v hIo hIc hIp hv
  have hI0 : ∀ r ∈ I, 0 < r := fun r hr => hIp hr
  have hne : ∀ r ∈ I, r ≠ 0 := fun r hr => (hI0 r hr).ne'
  have hd : ∀ r ∈ I, HasDerivAt v (deriv v r) r := fun r hr =>
    (((hv r hr).contDiffAt (hIo.mem_nhds hr)).differentiableAt (by simp)).hasDerivAt
  have hv1 : ContDiffOn ℝ ∞ (deriv v) I := ((contDiffOn_infty_iff_deriv_of_isOpen hIo).mp hv).2
  have hd1 : ∀ r ∈ I, HasDerivAt (deriv v) (deriv (deriv v) r) r := fun r hr =>
    (((hv1 r hr).contDiffAt (hIo.mem_nhds hr)).differentiableAt (by simp)).hasDerivAt
  have hE : ∀ x ∈ D6 I, ∀ m n, EinG (gV v) Lam m n x =
      Ecf v (deriv v) (deriv (deriv v)) Lam (x 1) (x 2) m n := fun x hx m n => by
    rw [EinG_gV hIo hI0 Lam hx, Ein_cf hIo hne hd hd1 Lam (D6_sub hx)]
  change Stationary Lam mu gam K W F (D6 I) (gV v) Tc ↔ _
  rw [unit_clock_iff hK hWF (gV_mbg hIo hI0 hv) (fun x _ => gV_norm x)]
  constructor
  · intro h
    have hode : ∀ r ∈ I, -(v r ^ 2) + Lam * r ^ 2 - 2 * r * v r * deriv v r = 0 := by
      intro r hr
      have hx : (![0, r, Real.pi / 2, 0] : X) ∈ D6 I := by
        refine ⟨by simpa using hr, ?_⟩
        simp [Matrix.cons_val]
      have h11 := h _ hx 1 1
      rw [hE _ hx] at h11
      simp only [Ecf, Matrix.cons_val] at h11
      rcases mul_eq_zero.mp h11 with h' | h'
      · exact absurd h' (inv_ne_zero (pow_ne_zero 2 (hne r hr)))
      · linarith
    have hder : ∀ r ∈ I, HasDerivAt (fun r => r * v r ^ 2 - Lam * r ^ 3 / 3) 0 r := by
      intro r hr
      have h1 := ((hasDerivAt_id r).mul ((hd r hr).pow 2)).sub
        ((((hasDerivAt_id r).pow 3).const_mul Lam).div_const 3)
      refine h1.congr_deriv ?_
      have ep : (v ^ 2) r = v r ^ 2 := rfl
      rw [ep]
      try simp only [id]
      push_cast
      linear_combination -(hode r hr)
    rcases I.eq_empty_or_nonempty with he | ⟨r0, hr0⟩
    · exact ⟨0, fun r hr => by simp [he] at hr⟩
    · refine ⟨(r0 * v r0 ^ 2 - Lam * r0 ^ 3 / 3) / 2, fun r hr => ?_⟩
      have hconst := hIo.is_const_of_deriv_eq_zero hIc
        (fun r hr => (hder r hr).differentiableAt.differentiableWithinAt) (fun r hr => (hder r hr).deriv) hr hr0
      try simp only at hconst
      rw [← hconst]
      have := hne r hr
      field_simp; ring
  · rintro ⟨M, hM⟩ x hx m n
    rw [hE x hx]
    have hr := hx.1
    have hr0 := hne _ hr
    have h2 : ∀ r ∈ I, 2 * (v r * deriv v r) = w1S M Lam r := fun r hr => by
      have a : HasDerivAt (fun t => v t ^ 2) (2 * (v r * deriv v r)) r := by
        refine ((hd r hr).pow 2).congr_deriv ?_; push_cast; ring
      have b := w_hasDeriv (M := M) (Lam := Lam) (hne r hr)
      refine a.unique (b.congr_of_eventuallyEq ?_)
      filter_upwards [hIo.mem_nhds hr] with t ht using hM t ht
    have h3 : 2 * (deriv v (x 1) ^ 2 + v (x 1) * deriv (deriv v) (x 1)) = w2S M Lam (x 1) := by
      have a : HasDerivAt (fun t => 2 * (v t * deriv v t))
          (2 * (deriv v (x 1) ^ 2 + v (x 1) * deriv (deriv v) (x 1))) (x 1) := by
        refine (((hd _ hr).mul (hd1 _ hr)).const_mul 2).congr_deriv ?_; ring
      have b := w1_hasDeriv (M := M) (Lam := Lam) hr0
      refine a.unique (b.congr_of_eventuallyEq ?_)
      filter_upwards [hIo.mem_nhds hr] with t ht using h2 t ht
    have e1 : v (x 1) ^ 2 = wS M Lam (x 1) := hM _ hr
    have e2 := h2 _ hr
    have k0 := hw0 (M := M) (Lam := Lam) hr0
    have k2 := hw2 (M := M) (Lam := Lam) hr0
    have z1 : ((-1:ℝ) * (v (x 1) ^ 2)) + (Lam * (x 1 ^ 2)) + ((-2:ℝ) * x 1 * v (x 1) * deriv v (x 1)) = 0 := by
      linear_combination k0 - e1 - x 1 * e2
    have z2 : (x 1 * (deriv v (x 1) ^ 2)) + ((-1:ℝ) * Lam * x 1) + ((2:ℝ) * v (x 1) * deriv v (x 1)) +
        (x 1 * v (x 1) * deriv (deriv v) (x 1)) = 0 := by
      linear_combination k2 / 2 + x 1 / 2 * h3 + e2
    unfold Ecf
    rw [z1, z2]
    fin_cases m <;> fin_cases n <;> simp [Matrix.cons_val]

/-! ## light -/

lemma sin_one {x : X} (h : 0 < Real.sin (x 2)) (hc : Real.cos (x 2) = 0) : Real.sin (x 2) = 1 := by
  have := Real.sin_sq_add_cos_sq (x 2)
  rw [hc] at this
  nlinarith

/-- **P8.** -/
theorem photon_sphere : PhotonSphere := by
  intro s M Lam hs x hx hc kT kP hkT
  have hr := hx.1
  have hr0 : x 1 ≠ 0 := BHW1.UW_ne hr
  have hS := sin_one hx.2 hc
  have i1 := BHW1.I1W hs hr
  have i2 := BHW1.I2W hs hr
  have hw := BHW1.UW_w hr
  have hv0 : vS s M Lam (x 1) ≠ 0 := fun h => by rw [h] at i1; simp at i1; linarith
  have GC := Gam_cf (BHW1.vW_hasDeriv (s := s) hr) hr0 hx.2.ne' (v2S s M Lam)
  have hf := fS_eq (M := M) (Lam := Lam) (x 1)
  have hkT2 : kT ^ 2 ≠ 0 := pow_ne_zero 2 hkT
  simp only [GC]
  have n1 : (∑ b, ∑ c, g (vS s M Lam) b c x * ![kT, 0, 0, kP] b * ![kT, 0, 0, kP] c) =
      x 1 ^ 2 * kP ^ 2 - fS M Lam (x 1) * kT ^ 2 := by
    simp [Fin.sum_univ_four, g, gcf, hS, Matrix.cons_val]
    rw [hf]; linear_combination kT ^ 2 * i1
  have key : (vS s M Lam (x 1) * v1S s M Lam (x 1) * kT ^ 2 + x 1 * kP ^ 2) * x 1 ^ 2 =
      (x 1 ^ 2 * kP ^ 2 - fS M Lam (x 1) * kT ^ 2) * x 1 + (x 1 - 3 * M) * kT ^ 2 := by
    rw [i2]; unfold w1S fS; field_simp; ring
  rw [n1]
  constructor
  · rintro ⟨hn, hg⟩
    have h0 := hg 0
    simp [Fin.sum_univ_four, Gcf, hS, Matrix.cons_val] at h0
    have hz : vS s M Lam (x 1) * v1S s M Lam (x 1) * kT ^ 2 + x 1 * kP ^ 2 = 0 := by
      have : vS s M Lam (x 1) * (vS s M Lam (x 1) * v1S s M Lam (x 1) * kT ^ 2 + x 1 * kP ^ 2) = 0 := by
        linear_combination -h0
      exact (mul_eq_zero.mp this).resolve_left hv0
    rw [hz, hn] at key
    have : (x 1 - 3 * M) * kT ^ 2 = 0 := by linarith
    refine ⟨by linarith [(mul_eq_zero.mp this).resolve_right hkT2], by linarith⟩
  · rintro ⟨h3, hn⟩
    have hz : vS s M Lam (x 1) * v1S s M Lam (x 1) * kT ^ 2 + x 1 * kP ^ 2 = 0 := by
      have : (vS s M Lam (x 1) * v1S s M Lam (x 1) * kT ^ 2 + x 1 * kP ^ 2) * x 1 ^ 2 = 0 := by
        rw [key, hn, h3]; ring
      exact (mul_eq_zero.mp this).resolve_right (pow_ne_zero 2 hr0)
    refine ⟨by linarith, fun a => ?_⟩
    fin_cases a <;> simp [Fin.sum_univ_four, Gcf, hS, hc, Matrix.cons_val]
    · linear_combination -(vS s M Lam (x 1)) * hz
    · linear_combination (vS s M Lam (x 1) ^ 2 - 1) * hz

/-- **P9.** -/
theorem shadow : Shadow := by
  constructor
  · intro s M Lam hs x hx hc kT kr kP b hn hE hb
    have hr := hx.1
    have hr0 : x 1 ≠ 0 := BHW1.UW_ne hr
    have hS := sin_one hx.2 hc
    have i1 := BHW1.I1W hs hr
    have hf : fS M Lam (x 1) = 1 - vS s M Lam (x 1) ^ 2 := by rw [i1]; exact fS_eq _
    simp [Fin.sum_univ_four, g, gcf, hS, Matrix.cons_val] at hn hE hb
    have hkP : kP = b / x 1 ^ 2 := by rw [← hb]; field_simp
    rw [hf]
    rw [hkP] at hn
    set V := vS s M Lam (x 1)
    have e : (1 - V ^ 2) * b ^ 2 / x 1 ^ 2 = (1 - V ^ 2) * (x 1 ^ 2 * (b / x 1 ^ 2) * (b / x 1 ^ 2)) := by
      field_simp
    rw [e]
    linear_combination (1 - V ^ 2) * hn + ((V ^ 2 - 1) * kT + V * kr - 1) * hE
  · intro M hM
    refine ⟨fun b => ⟨fun h => ?_, fun h r hr => ?_⟩, ?_⟩
    · have h3 := h (3 * M) (by positivity)
      have e : 1 - fS M 0 (3 * M) * b ^ 2 / (3 * M) ^ 2 = (27 * M ^ 2 - b ^ 2) / (27 * M ^ 2) := by
        unfold fS; field_simp; ring
      rw [e] at h3
      have := (div_pos_iff_of_pos_right (by positivity)).mp h3
      linarith
    · have e : 1 - fS M 0 r * b ^ 2 / r ^ 2 = (r ^ 3 - b ^ 2 * (r - 2 * M)) / r ^ 3 := by
        unfold fS; field_simp; ring
      rw [e]
      refine div_pos ?_ (by positivity)
      rcases le_or_gt r (2 * M) with h2 | h2
      · have : 0 < r ^ 3 := by positivity
        nlinarith [mul_nonneg (sq_nonneg b) (sub_nonneg.mpr h2)]
      · have h4 : b ^ 2 * (r - 2 * M) < 27 * M ^ 2 * (r - 2 * M) := mul_lt_mul_of_pos_right h (by linarith)
        have h5 : 0 ≤ (r - 3 * M) ^ 2 * (r + 6 * M) := by positivity
        nlinarith
    · have h3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
      rw [show 27 * M ^ 2 = (3 * Real.sqrt 3 * M) ^ 2 by rw [mul_pow, mul_pow, h3]; ring]
      exact Real.sqrt_sq (by positivity)

end OPR2
end
