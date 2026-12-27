import drv1_a26_join

/-!
# V7, part (b): J1 in the reader's own words, and the proof that the two readings agree.

In words. Write the line element with the clock's reading T and the area radius r as
  ds^2 = -p(r) dT^2 + 2 q(r) dT dr + k(r) dr^2 + r^2 (dtheta^2 + sin^2 theta dphi^2),
Lorentzian (p k + q^2 > 0), with p, q, k smooth on one interval of radii. Let the clock T tick at the rate of the
observers it defines: Q = sqrt(-g^mn d_m T d_n T) = 1. With no matter, P = 0 and no multiplier, every small change of all
the fields with compact support leaves the action unchanged to first order exactly when there are a mass M (of any sign)
and an energy E > 0 with E^2 k = 1 (the slices T = const have constant radial stretch) and
E^2 p = 1 - 2M/r - Lam r^2/3 (the redshift function). Nothing is said about q: the unit rate gives it, up to sign.
-/

noncomputable section
namespace A26Reader
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
open scoped ContDiff

/-- the LOWERED metric as a matrix at the point x, read off the line element. -/
def line (p q k : ℝ → ℝ) (x : X) : Matrix (Fin 4) (Fin 4) ℝ :=
  Matrix.of fun a b =>
    if a = 0 ∧ b = 0 then -p (x 1)
    else if (a = 0 ∧ b = 1) ∨ (a = 1 ∧ b = 0) then q (x 1)
    else if a = 1 ∧ b = 1 then k (x 1)
    else if a = 2 ∧ b = 2 then x 1 ^ 2
    else if a = 3 ∧ b = 3 then (x 1 * Real.sin (x 2)) ^ 2
    else 0

/-- `Gup` is the inverse of the line element at every point with radius in I, off the axis (its values elsewhere are free). -/
def Inverts (I : Set ℝ) (p q k : ℝ → ℝ) (Gup : Field) : Prop :=
  ∀ x : X, x 1 ∈ I → 0 < Real.sin (x 2) → line p q k x * Matrix.of (fun a b => Gup a b x) = 1

/-- J1 as the reader understands it. -/
def MyJ1 : Prop :=
  ∀ (Lam mu gam K slope : ℝ) (W F : ℝ → ℝ), K ≠ 0 →
    W 0 = 0 → HasDerivAt W 0 0 → (∃ e > 0, ContinuousOn W (Set.Ioo (-e) e)) →
    F 0 = 0 → HasDerivAt F slope 0 → (∃ e > 0, ContinuousOn F (Set.Ioo (-e) e)) →
    ∀ (I : Set ℝ) (p q k : ℝ → ℝ) (Gup : Field), IsOpen I → I.OrdConnected → (∀ r ∈ I, 0 < r) →
      ContDiffOn ℝ ∞ p I → ContDiffOn ℝ ∞ q I → ContDiffOn ℝ ∞ k I → (∀ r ∈ I, 0 < p r * k r + q r ^ 2) →
      Inverts I p q k Gup →
      (∀ x : X, x 1 ∈ I → 0 < Real.sin (x 2) → FEQ1.Qc Gup (fun y => y 0) x = 1) →
      ((∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar {x | x 1 ∈ I ∧ 0 < Real.sin (x 2)} δ Kc →
          HasDerivAt (dStot Lam mu gam K W F Gup (fun y => y 0) (fun _ => 0) δ) 0 0) ↔
        ∃ M E : ℝ, 0 < E ∧ ∀ r ∈ I, E ^ 2 * k r = 1 ∧ E ^ 2 * p r = 1 - 2 * M / r - Lam * r ^ 2 / 3)

/-- the two readings agree. -/
def ReadingsAgree : Prop := DRV1.A26.MetricForced ↔ MyJ1

/-! ## The dictionary: v = q/k, s = p/k, s + v^2 = 1/k -/

/-- G_mn + Lam g_mn at a point depends on the inverse metric near the point only. -/
lemma ein_local {U : Set X} (hU : IsOpen U) {G H : Field} (h : ∀ x ∈ U, ∀ a b, G a b x = H a b x) (Lam : ℝ) :
    ∀ x ∈ U, ∀ m n, EinG G Lam m n x = EinG H Lam m n x := by
  have hlow : ∀ x ∈ U, ∀ a b, low G a b x = low H a b x := by
    intro x hx a b
    have : mat G x = mat H x := by funext a b; exact h x hx a b
    unfold low; rw [this]
  have hGam : ∀ x ∈ U, ∀ a b c, GamG G a b c x = GamG H a b c x := by
    intro x hx a b c
    unfold GamG
    refine Finset.sum_congr rfl fun d _ => ?_
    rw [h x hx a d, pd_congr hU (fun y hy => hlow y hy d c) hx b, pd_congr hU (fun y hy => hlow y hy d b) hx c,
      pd_congr hU (fun y hy => hlow y hy b c) hx d]
  have hRic : ∀ x ∈ U, ∀ b c, RicG G b c x = RicG H b c x := by
    intro x hx b c
    unfold RicG
    congr 1
    · refine Finset.sum_congr rfl fun a _ => ?_
      rw [pd_congr hU (fun y hy => hGam y hy a b c) hx a, pd_congr hU (fun y hy => hGam y hy a b a) hx c]
    · refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun e _ => ?_
      rw [hGam x hx a a e, hGam x hx e b c, hGam x hx a c e, hGam x hx e b a]
  intro x hx m n
  have hR : RsG G x = RsG H x := by
    unfold RsG
    exact Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun c _ => by rw [h x hx b c, hRic x hx b c]
  unfold EinG
  rw [hRic x hx m n, hR, hlow x hx m n]

/-- a clock with G^TT = -1 on U: stationary for one field iff stationary for another that equals it on U. -/
lemma stationary_local {U : Set X} {G H : Field} (hH : MBg U H Tc lam0) (h : ∀ x ∈ U, ∀ a b, G a b x = H a b x)
    (h1 : ∀ x ∈ U, ∑ a, ∑ b, H a b x * pd a Tc x * pd b Tc x = -1) {Lam mu gam K : ℝ} (hK : K ≠ 0) {W F : ℝ → ℝ}
    {dF0 : ℝ} (hWF : WF W F dF0) :
    Stationary Lam mu gam K W F U G Tc ↔ Stationary Lam mu gam K W F U H Tc := by
  have hm : ∀ x ∈ U, mat G x = mat H x := fun x hx => by funext a b; exact h x hx a b
  have hG : MBg U G Tc lam0 :=
    { bg :=
        { hU := hH.bg.hU
          smooth := fun a b => (hH.bg.smooth a b).congr fun x hx => h x hx a b
          symm := fun a b x hx => by rw [h x hx a b, h x hx b a]; exact hH.bg.symm a b x hx
          det := fun x hx => by rw [hm x hx]; exact hH.bg.det x hx }
      tau_smooth := hH.tau_smooth
      lam_smooth := hH.lam_smooth
      timelike := fun x hx => by simpa only [h x hx] using hH.timelike x hx }
  have h1' : ∀ x ∈ U, ∑ a, ∑ b, G a b x * pd a Tc x * pd b Tc x = -1 := fun x hx => by
    simpa only [h x hx] using h1 x hx
  rw [unit_clock_iff hK hWF hG h1', unit_clock_iff hK hWF hH h1]
  refine forall_congr' fun x => forall_congr' fun hx => forall_congr' fun m => forall_congr' fun n => ?_
  rw [ein_local hH.bg.hU h Lam x hx m n]

/-- the inverse of the line element, once the clock runs at unit rate, and what the unit rate says: p k + q^2 = k. -/
lemma dictionary {I : Set ℝ} {p q k : ℝ → ℝ} {Gup : Field} (hI : ∀ r ∈ I, 0 < r)
    (hD : ∀ r ∈ I, 0 < p r * k r + q r ^ 2) (hG : Inverts I p q k Gup) {x : X} (hx : x 1 ∈ I)
    (hs : 0 < Real.sin (x 2)) (hQ : FEQ1.Qc Gup (fun y => y 0) x = 1) :
    p (x 1) * k (x 1) + q (x 1) ^ 2 = k (x 1) ∧
      ∀ a b, Gup a b x = DRV1.A26.gS (fun r => q r / k r) (fun r => p r / k r) a b x := by
  have hr := (hI _ hx).ne'
  have hd := hD _ hx
  have h00 : Gup 0 0 x = -1 := by
    have hT : ∀ i, pd i (fun y : X => y 0) x = if i = 0 then 1 else 0 := fun i => pdT i x
    have e : FEQ1.Qc Gup (fun y => y 0) x = Real.sqrt (-Gup 0 0 x) := by
      simp [FEQ1.Qc, Qf, mat, hT]
    rw [e, Real.sqrt_eq_one] at hQ
    linarith
  have H : ∀ a b, ∑ c, line p q k x a c * Gup c b x = if a = b then 1 else 0 := by
    intro a b
    have := congrFun (congrFun (hG x hx hs) a) b
    simpa [Matrix.mul_apply, Matrix.one_apply] using this
  have r0 : ∀ b, -p (x 1) * Gup 0 b x + q (x 1) * Gup 1 b x = if (0 : Fin 4) = b then 1 else 0 := fun b => by
    rw [← H 0 b]; simp [line, Fin.sum_univ_four]
  have r1 : ∀ b, q (x 1) * Gup 0 b x + k (x 1) * Gup 1 b x = if (1 : Fin 4) = b then 1 else 0 := fun b => by
    rw [← H 1 b]; simp [line, Fin.sum_univ_four]
  have r2 : ∀ b, x 1 ^ 2 * Gup 2 b x = if (2 : Fin 4) = b then 1 else 0 := fun b => by
    rw [← H 2 b]; simp [line]
  have r3 : ∀ b, (x 1 * Real.sin (x 2)) ^ 2 * Gup 3 b x = if (3 : Fin 4) = b then 1 else 0 := fun b => by
    rw [← H 3 b]; simp [line]
  have hk : p (x 1) * k (x 1) + q (x 1) ^ 2 = k (x 1) := by
    have a := r0 0; have b := r1 0
    rw [h00] at a b
    simp at a b
    linear_combination k (x 1) * a - q (x 1) * b
  have hk0 : k (x 1) ≠ 0 := by rw [← hk]; exact hd.ne'
  have c0 : ∀ b, k (x 1) * Gup 0 b x =
      -k (x 1) * (if (0 : Fin 4) = b then 1 else 0) + q (x 1) * (if (1 : Fin 4) = b then 1 else 0) := fun b => by
    linear_combination -k (x 1) * r0 b + q (x 1) * r1 b - Gup 0 b x * hk
  have c1 : ∀ b, k (x 1) * Gup 1 b x =
      q (x 1) * (if (0 : Fin 4) = b then 1 else 0) + p (x 1) * (if (1 : Fin 4) = b then 1 else 0) := fun b => by
    linear_combination q (x 1) * r0 b + p (x 1) * r1 b - Gup 1 b x * hk
  have hr2 : x 1 ^ 2 ≠ 0 := pow_ne_zero 2 hr
  have hr3 : (x 1 * Real.sin (x 2)) ^ 2 ≠ 0 := pow_ne_zero 2 (mul_ne_zero hr hs.ne')
  refine ⟨hk, fun a b => ?_⟩
  fin_cases a
  · refine mul_left_cancel₀ hk0 ((c0 b).trans ?_)
    fin_cases b <;> simp [DRV1.A26.gS] <;> field_simp
  · refine mul_left_cancel₀ hk0 ((c1 b).trans ?_)
    fin_cases b <;> simp [DRV1.A26.gS] <;> field_simp
  · refine mul_left_cancel₀ hr2 ((r2 b).trans ?_)
    fin_cases b <;> simp [DRV1.A26.gS, hr]
  · refine mul_left_cancel₀ hr3 ((r3 b).trans ?_)
    fin_cases b <;> simp [DRV1.A26.gS, mul_pow] <;> field_simp

lemma near_zero {W : ℝ → ℝ} (h : ∃ e > 0, ContinuousOn W (Set.Ioo (-e) e)) : ∀ᶠ y in nhds 0, ContinuousAt W y := by
  obtain ⟨e, he, hc⟩ := h
  filter_upwards [isOpen_Ioo.mem_nhds (show (0:ℝ) ∈ Set.Ioo (-e) e from ⟨by linarith, he⟩)] with y hy
  exact hc.continuousAt (isOpen_Ioo.mem_nhds hy)

lemma near_zero' {W : ℝ → ℝ} (h : ∀ᶠ y in nhds 0, ContinuousAt W y) : ∃ e > 0, ContinuousOn W (Set.Ioo (-e) e) := by
  obtain ⟨e, he, hc⟩ := Metric.eventually_nhds_iff.mp h
  refine ⟨e, he, fun y hy => (hc ?_).continuousWithinAt⟩
  rw [Real.dist_eq, sub_zero, abs_lt]; exact hy

/-- **The reader's J1**, from the lane's. -/
theorem myJ1_of (J1 : DRV1.A26.MetricForced) : MyJ1 := by
  intro Lam mu gam K slope W F hK W0 dW cW F0 dF cF I p q k Gup hIo hIc hI hp hq hk hD hG hQ
  have hWF : WF W F slope := ⟨W0, dW, near_zero cW, F0, dF, near_zero cF⟩
  have dict := fun (x : X) (hx : x ∈ D6 I) => dictionary hI hD hG hx.1 hx.2 (hQ x hx.1 hx.2)
  have hkk : ∀ r ∈ I, p r * k r + q r ^ 2 = k r := fun r hr => by
    have hx : (![0, r, Real.pi / 2, 0] : X) ∈ D6 I := ⟨by simpa using hr, by simp⟩
    simpa using (dict _ hx).1
  have hk0 : ∀ r ∈ I, 0 < k r := fun r hr => by rw [← hkk r hr]; exact hD r hr
  have hv := hq.div hk fun r hr => (hk0 r hr).ne'
  have hs := hp.div hk fun r hr => (hk0 r hr).ne'
  have hsv : ∀ r ∈ I, p r / k r + (q r / k r) ^ 2 = 1 / k r := fun r hr => by
    have := (hk0 r hr).ne'
    field_simp
    linarith [hkk r hr]
  have hpos : ∀ r ∈ I, 0 < p r / k r + (q r / k r) ^ 2 := fun r hr => by
    rw [hsv r hr]; exact one_div_pos.mpr (hk0 r hr)
  have key := J1 Lam mu gam K hK W F slope hWF I (fun r => q r / k r) (fun r => p r / k r) hIo hIc.isPreconnected
    (fun r hr => hI r hr) hv hs hpos
  have loc := stationary_local (DRV1.A26.gS_mbg hIo hI hv hs hpos) (fun x hx => (dict x hx).2)
    (fun x _ => DRV1.A26.gS_norm x) (Lam := Lam) (mu := mu) (gam := gam) hK hWF
  refine (loc.trans key).trans ⟨?_, ?_⟩
  · rintro ⟨E, M, hE, h⟩
    refine ⟨M, E, hE, fun r hr => ?_⟩
    obtain ⟨a, b⟩ := h r hr
    have h0 := (hk0 r hr).ne'
    rw [hsv r hr] at b
    have e : E ^ 2 * k r = 1 := by rw [← b]; field_simp
    refine ⟨e, ?_⟩
    have : E ^ 2 * p r = p r / k r := by rw [← b]; ring
    rw [this, a]; rfl
  · rintro ⟨M, E, hE, h⟩
    refine ⟨E, M, hE, fun r hr => ?_⟩
    obtain ⟨a, b⟩ := h r hr
    have h0 := (hk0 r hr).ne'
    have e : 1 / k r = E ^ 2 := by rw [← a]; field_simp
    refine ⟨?_, by rw [hsv r hr, e]⟩
    have : p r / k r = E ^ 2 * p r := by rw [← e]; ring
    rw [this, b]; rfl

/-- **The other direction**: the lane's J1 from the reader's. -/
theorem metricForced_of (J : MyJ1) : DRV1.A26.MetricForced := by
  intro Lam mu gam K hK W F dF0 hWF I v s hIo hIc hIp hv hs hp
  have hI : ∀ r ∈ I, 0 < r := fun r hr => hIp hr
  have hD := hs.add (hv.pow 2)
  have h0 : ∀ r ∈ I, s r + v r ^ 2 ≠ 0 := fun r hr => (hp r hr).ne'
  have key := J Lam mu gam K dF0 W F hK hWF.W0 hWF.dW (near_zero' hWF.cW) hWF.F0 hWF.dF (near_zero' hWF.cF) I
    (fun r => s r / (s r + v r ^ 2)) (fun r => v r / (s r + v r ^ 2)) (fun r => 1 / (s r + v r ^ 2))
    (DRV1.A26.gS v s) hIo hIc.ordConnected hI (hs.div hD h0) (hv.div hD h0) (contDiffOn_const.div hD h0)
    (fun r hr => by
      have := hp r hr
      have e : s r / (s r + v r ^ 2) * (1 / (s r + v r ^ 2)) + (v r / (s r + v r ^ 2)) ^ 2 = 1 / (s r + v r ^ 2) := by
        field_simp
      rw [e]; positivity)
    (by
      intro x hx hsin
      have hr := (hI _ hx).ne'
      have hd := h0 _ hx
      have hsn := hsin.ne'
      ext a b
      rw [Matrix.mul_apply]
      fin_cases a <;> fin_cases b <;> simp [line, DRV1.A26.gS, Fin.sum_univ_four] <;> field_simp <;> ring)
    (fun x hx hsin => unit_Qc (U := D6 I) (fun x _ => DRV1.A26.gS_norm x) ⟨hx, hsin⟩)
  refine Iff.trans key ⟨?_, ?_⟩
  · rintro ⟨M, E, hE, h⟩
    refine ⟨E, M, hE, fun r hr => ?_⟩
    obtain ⟨a, b⟩ := h r hr
    have hd := h0 r hr
    have e : s r + v r ^ 2 = E ^ 2 := by field_simp at a; linarith
    refine ⟨?_, e⟩
    rw [← e] at b
    have : (s r + v r ^ 2) * (s r / (s r + v r ^ 2)) = s r := by field_simp
    rw [this] at b
    exact b
  · rintro ⟨E, M, hE, h⟩
    refine ⟨M, E, hE, fun r hr => ?_⟩
    obtain ⟨a, b⟩ := h r hr
    have hd := h0 r hr
    rw [← b]
    refine ⟨by field_simp, ?_⟩
    have : (s r + v r ^ 2) * (s r / (s r + v r ^ 2)) = s r := by field_simp
    rw [this]
    exact a

theorem myJ1 : MyJ1 := myJ1_of DRV1.A26.metricForced

theorem readingsAgree : ReadingsAgree := ⟨myJ1_of, metricForced_of⟩

end A26Reader
end
