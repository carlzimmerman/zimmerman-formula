import TPS1_Defs

/-! # TPS1_Slots: blocks 2 and 5 (slot derivatives of L2, the closed forms EPsi / EPhi from Mathlib `deriv`, and the
exact slot derivatives of SRA1's reduced density `lstar`)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace TPS1
open scoped ContDiff


/-! ## Helper lemmas (tag `sl_`) -/

/-- the record's AQUAL flux identity (used before `lawflux_muB` is stated). -/
lemma sl_muB {a0 : ℝ} (ha : 0 < a0) (x : ℝ) : x - a0 * x / (a0 + |x|) = DRV1.muB (|x| / a0) * x := by
  unfold DRV1.muB
  have h1 : 0 < a0 + |x| := by positivity
  have h2 : a0 ≠ 0 := ha.ne'
  field_simp
  ring

/-- A5's gradient part at K = 1 in terms of h: Lgrad A 1 q = -q^2/2 + A^2 h(|q|/A). -/
lemma sl_lgrad1 {A : ℝ} (hA : 0 < A) (q : ℝ) :
    FPC1A5.Lgrad A 1 q = -(q ^ 2 / 2) + A ^ 2 * SRA1.legH (|q| / A) := by
  unfold FPC1A5.Lgrad FPC1A5.Fj SRA1.legH
  rw [SRA1.wk_sqrt hA q]
  have : q ^ 2 / A ^ 2 = (|q| / A) ^ 2 := by rw [div_pow, sq_abs]
  rw [this]
  generalize Real.log (1 + |q| / A) = L
  have hA0 : A ≠ 0 := hA.ne'
  have hq : q ^ 2 = |q| ^ 2 := (sq_abs q).symm
  field_simp
  rw [hq]; ring

/-- the law term A^2 h(|y|/A) is differentiable at every y, derivative A y/(A + |y|) (y = 0 included). -/
lemma sl_g {A : ℝ} (hA : 0 < A) (x : ℝ) :
    HasDerivAt (fun y => A ^ 2 * SRA1.legH (|y| / A)) (A * x / (A + |x|)) x := by
  have e : (fun y => A ^ 2 * SRA1.legH (|y| / A)) = fun y => FPC1A5.Lgrad A 1 y + y ^ 2 / 2 := by
    funext y; rw [sl_lgrad1 hA y]; ring
  rw [e]
  refine ((FPC1A5.Lgrad_hasDeriv hA one_pos x).add ((hasDerivAt_pow 2 x).div_const 2)).congr_deriv ?_
  rw [← sl_muB hA x]
  norm_num

/-- a quadratic in one slot. -/
lemma sl_quad (α β γ x : ℝ) : HasDerivAt (fun y => α * y + β * y ^ 2 + γ) (α + 2 * β * x) x := by
  refine ((((hasDerivAt_id' x).const_mul α).add ((hasDerivAt_pow 2 x).const_mul β)).add_const γ).congr_deriv ?_
  norm_num
  ring

/-- h composed with a function taking non-negative values: (h o w)' = w/(1 + w) w'. -/
lemma sl_legH {w : ℝ → ℝ} {w' x : ℝ} (hw : HasDerivAt w w' x) (h0 : 0 ≤ w x) :
    HasDerivAt (fun y => SRA1.legH (w y)) (w x / (1 + w x) * w') x := by
  have h1 : 1 + w x ≠ 0 := by linarith
  unfold SRA1.legH
  refine (hw.sub ((hw.const_add 1).log h1)).congr_deriv ?_
  field_simp
  ring

/-! ## Block 2: slot derivatives of the leading density -/

/-- S1: d L2 / ds = (s - q)/K. -/
theorem L2_ds (a0 K mu Lam φ ψ q s : ℝ) :
    HasDerivAt (fun x => L2 a0 K mu Lam φ ψ q x) ((s - q) / K) s := by
  have e : (fun x => L2 a0 K mu Lam φ ψ q x) = fun x => (-q / K) * x + (1 / (2 * K)) * x ^ 2
      + (-(Lam * (1 + φ - 3 * ψ)) / (2 * K) + mu ^ 2 * φ ^ 2 / (2 * K) + a0 ^ 2 / K * SRA1.legH (|q| / a0)) := by
    funext x; unfold L2; ring
  rw [e]
  exact (sl_quad _ _ _ s).congr_deriv (by ring)

/-- S2: d L2 / dpsi = 3 Lam/(2K). -/
theorem L2_dpsi (a0 K mu Lam φ ψ q s : ℝ) :
    HasDerivAt (fun x => L2 a0 K mu Lam φ x q s) (3 * Lam / (2 * K)) ψ := by
  have e : (fun x => L2 a0 K mu Lam φ x q s) = fun x => (3 * Lam / (2 * K)) * x + 0 * x ^ 2
      + (-(q * s) / K + s ^ 2 / (2 * K) - Lam * (1 + φ) / (2 * K) + mu ^ 2 * φ ^ 2 / (2 * K)
        + a0 ^ 2 / K * SRA1.legH (|q| / a0)) := by
    funext x; unfold L2; ring
  rw [e]
  exact (sl_quad _ _ _ ψ).congr_deriv (by ring)

/-- S3: d L2 / dphi = -Lam/(2K) + mu^2 phi/K. -/
theorem L2_dphi (a0 K mu Lam φ ψ q s : ℝ) :
    HasDerivAt (fun x => L2 a0 K mu Lam x ψ q s) (-(Lam / (2 * K)) + mu ^ 2 * φ / K) φ := by
  have e : (fun x => L2 a0 K mu Lam x ψ q s) = fun x => (-(Lam / (2 * K))) * x + (mu ^ 2 / (2 * K)) * x ^ 2
      + (-(q * s) / K + s ^ 2 / (2 * K) - Lam * (1 - 3 * ψ) / (2 * K) + a0 ^ 2 / K * SRA1.legH (|q| / a0)) := by
    funext x; unfold L2; ring
  rw [e]
  exact (sl_quad _ _ _ φ).congr_deriv (by ring)

/-- S4: d L2 / dq = (-s + a0 q/(a0 + |q|))/K at EVERY real q (q = 0 included: the law term is C^1). -/
theorem L2_dq {a0 : ℝ} (ha : 0 < a0) (K mu Lam φ ψ q s : ℝ) :
    HasDerivAt (fun x => L2 a0 K mu Lam φ ψ x s) ((-s + a0 * q / (a0 + |q|)) / K) q := by
  have e : (fun x => L2 a0 K mu Lam φ ψ x s) = fun x => (-s / K) * x + 0 * x ^ 2
      + (s ^ 2 / (2 * K) - Lam * (1 + φ - 3 * ψ) / (2 * K) + mu ^ 2 * φ ^ 2 / (2 * K))
      + (1 / K) * (a0 ^ 2 * SRA1.legH (|x| / a0)) := by
    funext x; unfold L2; ring
  rw [e]
  exact ((sl_quad _ _ _ q).add ((sl_g ha q).const_mul (1 / K))).congr_deriv (by ring)

/-- S5: the law's flux x -> a0 x/(a0 + |x|) has derivative a0^2/(a0 + |x|)^2 at every real x. -/
theorem lawflux_hasDeriv {a0 : ℝ} (ha : 0 < a0) (x : ℝ) :
    HasDerivAt (fun y => a0 * y / (a0 + |y|)) (a0 ^ 2 / (a0 + |x|) ^ 2) x := by
  have hd1 : ∀ z : ℝ, 0 ≤ z → HasDerivAt (fun y => a0 * y / (a0 + y)) (a0 ^ 2 / (a0 + |z|) ^ 2) z := by
    intro z hz
    have hne : a0 + z ≠ 0 := by positivity
    refine (((hasDerivAt_id' z).const_mul a0).div ((hasDerivAt_id' z).const_add a0) hne).congr_deriv ?_
    rw [abs_of_nonneg hz]; field_simp; ring
  have hd2 : ∀ z : ℝ, z ≤ 0 → HasDerivAt (fun y => a0 * y / (a0 - y)) (a0 ^ 2 / (a0 + |z|) ^ 2) z := by
    intro z hz
    have hne : a0 - z ≠ 0 := by linarith
    refine (((hasDerivAt_id' z).const_mul a0).div ((hasDerivAt_id' z).const_sub a0) hne).congr_deriv ?_
    rw [abs_of_nonpos hz, show a0 + -z = a0 - z by ring]; field_simp; ring
  rcases lt_trichotomy x 0 with hx | hx | hx
  · refine (hd2 x hx.le).congr_of_eventuallyEq ?_
    filter_upwards [gt_mem_nhds hx] with y hy
    rw [abs_of_neg hy, sub_eq_add_neg]
  · subst hx
    have w1 : HasDerivWithinAt (fun y => a0 * y / (a0 + |y|)) (a0 ^ 2 / (a0 + |0|) ^ 2) (Set.Ici 0) 0 :=
      (hd1 0 le_rfl).hasDerivWithinAt.congr (fun y hy => by rw [abs_of_nonneg (Set.mem_Ici.mp hy)])
        (by simp)
    have w2 : HasDerivWithinAt (fun y => a0 * y / (a0 + |y|)) (a0 ^ 2 / (a0 + |0|) ^ 2) (Set.Iic 0) 0 :=
      (hd2 0 le_rfl).hasDerivWithinAt.congr
        (fun y hy => by rw [abs_of_nonpos (Set.mem_Iic.mp hy), sub_eq_add_neg]) (by simp)
    have w := w2.union w1
    rw [Set.Iic_union_Ici] at w
    exact hasDerivWithinAt_univ.mp w
  · refine (hd1 x hx.le).congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds hx] with y hy
    rw [abs_of_pos hy]

/-- S6: x - a0 x/(a0 + |x|) = muB(|x|/a0) x (the Newtonian part of the phi flux minus the law part is the record's
AQUAL flux). -/
theorem lawflux_muB {a0 : ℝ} (ha : 0 < a0) (x : ℝ) : x - a0 * x / (a0 + |x|) = DRV1.muB (|x| / a0) * x := by
  exact sl_muB ha x

/-- S7: the psi Euler-Lagrange expression built from Mathlib `deriv` of r^2 (L2 - rho phi) is the closed form EPsi,
for every Phi, Psi, rho, r. -/
theorem ELpsi_eq (a0 K mu Lam : ℝ) (ρ Φ Ψ : ℝ → ℝ) (r : ℝ) :
    ELpsi a0 K mu Lam ρ Φ Ψ r = EPsi K Lam Φ Ψ r := by
  unfold ELpsi EPsi
  have e1 : (fun t => deriv (fun x => t ^ 2 * (L2 a0 K mu Lam (Φ t) (Ψ t) (deriv Φ t) x - ρ t * Φ t)) (deriv Ψ t))
      = fun t => t ^ 2 * (deriv Ψ t - deriv Φ t) / K := by
    funext t
    have h : HasDerivAt (fun x => t ^ 2 * (L2 a0 K mu Lam (Φ t) (Ψ t) (deriv Φ t) x - ρ t * Φ t))
        (t ^ 2 * ((deriv Ψ t - deriv Φ t) / K)) (deriv Ψ t) :=
      ((L2_ds a0 K mu Lam (Φ t) (Ψ t) (deriv Φ t) (deriv Ψ t)).sub_const (ρ t * Φ t)).const_mul (t ^ 2)
    rw [h.deriv]; ring
  have h2 : HasDerivAt (fun x => r ^ 2 * (L2 a0 K mu Lam (Φ r) x (deriv Φ r) (deriv Ψ r) - ρ r * Φ r))
      (r ^ 2 * (3 * Lam / (2 * K))) (Ψ r) :=
    ((L2_dpsi a0 K mu Lam (Φ r) (Ψ r) (deriv Φ r) (deriv Ψ r)).sub_const (ρ r * Φ r)).const_mul (r ^ 2)
  rw [e1, h2.deriv]
  ring

/-- S8: the phi Euler-Lagrange expression built from Mathlib `deriv` of r^2 (L2 - rho phi) is the closed form EPhi,
for every Phi, Psi, rho, r. -/
theorem ELphi_eq {a0 : ℝ} (ha : 0 < a0) (K mu Lam : ℝ) (ρ Φ Ψ : ℝ → ℝ) (r : ℝ) :
    ELphi a0 K mu Lam ρ Φ Ψ r = EPhi a0 K mu Lam ρ Φ Ψ r := by
  unfold ELphi EPhi
  have e1 : (fun t => deriv (fun x => t ^ 2 * (L2 a0 K mu Lam (Φ t) (Ψ t) x (deriv Ψ t) - ρ t * Φ t)) (deriv Φ t))
      = fun t => t ^ 2 * (-deriv Ψ t + a0 * deriv Φ t / (a0 + |deriv Φ t|)) / K := by
    funext t
    have h : HasDerivAt (fun x => t ^ 2 * (L2 a0 K mu Lam (Φ t) (Ψ t) x (deriv Ψ t) - ρ t * Φ t))
        (t ^ 2 * ((-deriv Ψ t + a0 * deriv Φ t / (a0 + |deriv Φ t|)) / K)) (deriv Φ t) :=
      ((L2_dq ha K mu Lam (Φ t) (Ψ t) (deriv Φ t) (deriv Ψ t)).sub_const (ρ t * Φ t)).const_mul (t ^ 2)
    rw [h.deriv]; ring
  have h2 : HasDerivAt (fun x => r ^ 2 * (L2 a0 K mu Lam x (Ψ r) (deriv Φ r) (deriv Ψ r) - ρ r * x))
      (r ^ 2 * ((-(Lam / (2 * K)) + mu ^ 2 * Φ r / K) - ρ r * 1)) (Φ r) :=
    ((L2_dphi a0 K mu Lam (Φ r) (Ψ r) (deriv Φ r) (deriv Ψ r)).sub ((hasDerivAt_id' (Φ r)).const_mul (ρ r))).const_mul
      (r ^ 2)
  rw [e1, h2.deriv]
  ring

/-! ## Block 5: exact slot derivatives of the reduced density (n = N > 0, b = B > 0) -/

/-- X1: d lstar / d b1 = r^2 (n1 + n b1/b)/K. -/
theorem lstar_db1 (a0 Lam mu K r n n1 b b1 : ℝ) :
    HasDerivAt (fun x => SRA1.lstar a0 Lam mu K r n n1 b x) (r ^ 2 * (n1 + n * b1 / b) / K) b1 := by
  have e : (fun x => SRA1.lstar a0 Lam mu K r n n1 b x) = fun x => (r ^ 2 * n1 / K) * x + (r ^ 2 * n / (2 * K * b)) * x ^ 2
      + (-(Lam * n * b ^ 3 * r ^ 2) / (2 * K) + SRA1.lmatstar a0 mu K r n n1 b) := by
    funext x; unfold SRA1.lstar SRA1.lgrav; ring
  rw [e]
  exact (sl_quad _ _ _ b1).congr_deriv (by ring)

/-- X2: d lstar / d b = -r^2 n b1^2/(2K b^2) - 3 Lam n b^2 r^2/(2K)
+ n b^2 r^2 [3 mu^2 (1/n - 1)^2/(2K) + (a0^2/K)(3 h(u) - u^2/(1 + u))], u = |n1|/(a0 n b). -/
theorem lstar_db {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (Lam mu r : ℝ) {n b : ℝ} (hn : 0 < n) (hb : 0 < b)
    (n1 b1 : ℝ) :
    HasDerivAt (fun x => SRA1.lstar a0 Lam mu K r n n1 x b1)
      (-(r ^ 2 * n * b1 ^ 2 / (2 * K * b ^ 2)) - 3 * Lam * n * b ^ 2 * r ^ 2 / (2 * K)
        + n * b ^ 2 * r ^ 2 * (3 * mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K)
          + a0 ^ 2 / K * (3 * SRA1.legH (|n1| / (a0 * n * b))
            - (|n1| / (a0 * n * b)) ^ 2 / (1 + |n1| / (a0 * n * b))))) b := by
  have hn0 : n ≠ 0 := hn.ne'
  have hb0 : b ≠ 0 := hb.ne'
  have ha0 : a0 ≠ 0 := ha.ne'
  have hK0 : K ≠ 0 := hK.ne'
  have hw : HasDerivAt (fun y => |n1| / (a0 * n * y)) ((0 * (a0 * n * b) - |n1| * (a0 * n * 1)) / (a0 * n * b) ^ 2) b :=
    (hasDerivAt_const b |n1|).div ((hasDerivAt_id' b).const_mul (a0 * n)) (by positivity)
  have hL := sl_legH hw (by positivity)
  have hG : HasDerivAt (fun y => r ^ 2 * (4 * n1 * b1 + 2 * n * b1 ^ 2 / y) / (4 * K))
      (r ^ 2 * ((0 * b - 2 * n * b1 ^ 2 * 1) / b ^ 2) / (4 * K)) b :=
    ((((hasDerivAt_const b (2 * n * b1 ^ 2)).div (hasDerivAt_id' b) hb0).const_add (4 * n1 * b1)).const_mul
      (r ^ 2)).div_const (4 * K)
  have hLam : HasDerivAt (fun y => Lam * n * y ^ 3 * r ^ 2 / (2 * K))
      (Lam * n * (↑3 * b ^ (3 - 1)) * r ^ 2 / (2 * K)) b :=
    (((hasDerivAt_pow 3 b).const_mul (Lam * n)).mul_const (r ^ 2)).div_const (2 * K)
  have hMat := ((((hasDerivAt_pow 3 b).const_mul n).mul_const (r ^ 2)).mul
    ((hL.const_mul (a0 ^ 2 / K)).const_add (mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K))))
  refine ((hG.sub hLam).add hMat).congr_deriv ?_
  have hu : 0 ≤ |n1| / (a0 * n * b) := by positivity
  have h1 : 1 + |n1| / (a0 * n * b) ≠ 0 := by linarith
  generalize SRA1.legH (|n1| / (a0 * n * b)) = H
  have h2 : a0 * n * b + |n1| ≠ 0 := by positivity
  norm_num
  field_simp
  ring

/-- X3: d lstar / d n1 = r^2 b1/K + r^2 b p*, p* = `SRA1.pstar` (every real n1, n1 = 0 included). -/
theorem lstar_dn1 {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (Lam mu r : ℝ) {n b : ℝ} (hn : 0 < n) (hb : 0 < b)
    (n1 b1 : ℝ) :
    HasDerivAt (fun x => SRA1.lstar a0 Lam mu K r n x b b1)
      (r ^ 2 * b1 / K + r ^ 2 * b * SRA1.pstar a0 K n n1 b) n1 := by
  have hA : 0 < a0 * n * b := by positivity
  set A := a0 * n * b with hA_def
  have key : ∀ H : ℝ, a0 ^ 2 / K * H = a0 ^ 2 / K / A ^ 2 * (A ^ 2 * H) := by
    intro H; have : A ≠ 0 := hA.ne'; field_simp
  have e : (fun x => SRA1.lstar a0 Lam mu K r n x b b1) = fun x => (r ^ 2 * b1 / K) * x + 0 * x ^ 2
      + (r ^ 2 * (2 * n * b1 ^ 2 / b) / (4 * K) - Lam * n * b ^ 3 * r ^ 2 / (2 * K))
      + n * b ^ 3 * r ^ 2 * (mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K) + a0 ^ 2 / K / A ^ 2 * (A ^ 2 * SRA1.legH (|x| / A))) := by
    funext x; unfold SRA1.lstar SRA1.lgrav SRA1.lmatstar; rw [key]; ring
  rw [e]
  refine ((sl_quad _ _ _ n1).add ((((sl_g hA n1).const_mul (a0 ^ 2 / K / A ^ 2)).const_add
    (mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K))).const_mul (n * b ^ 3 * r ^ 2))).congr_deriv ?_
  unfold SRA1.pstar
  have hnb : 0 < n * b := by positivity
  rw [abs_div, abs_of_pos hnb, hA_def]
  have h1 : 0 < a0 * n * b + |n1| := by positivity
  have h2 : 0 < a0 + |n1| / (n * b) := by positivity
  field_simp
  ring

/-- X4: d lstar / d n = r^2 b1^2/(2K b) - Lam b^3 r^2/(2K)
+ b^3 r^2 [mu^2 (1 - 1/n^2)/(2K) + (a0^2/K)(h(u) - u^2/(1 + u))], u = |n1|/(a0 n b). -/
theorem lstar_dn {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (Lam mu r : ℝ) {n b : ℝ} (hn : 0 < n) (hb : 0 < b)
    (n1 b1 : ℝ) :
    HasDerivAt (fun x => SRA1.lstar a0 Lam mu K r x n1 b b1)
      (r ^ 2 * b1 ^ 2 / (2 * K * b) - Lam * b ^ 3 * r ^ 2 / (2 * K)
        + b ^ 3 * r ^ 2 * (mu ^ 2 * (1 - 1 / n ^ 2) / (2 * K)
          + a0 ^ 2 / K * (SRA1.legH (|n1| / (a0 * n * b))
            - (|n1| / (a0 * n * b)) ^ 2 / (1 + |n1| / (a0 * n * b))))) n := by
  have hn0 : n ≠ 0 := hn.ne'
  have hb0 : b ≠ 0 := hb.ne'
  have ha0 : a0 ≠ 0 := ha.ne'
  have hK0 : K ≠ 0 := hK.ne'
  have hw : HasDerivAt (fun y => |n1| / (a0 * y * b)) ((0 * (a0 * n * b) - |n1| * (a0 * 1 * b)) / (a0 * n * b) ^ 2) n :=
    (hasDerivAt_const n |n1|).div (((hasDerivAt_id' n).const_mul a0).mul_const b) (by positivity)
  have hL := sl_legH hw (by positivity)
  have hG : HasDerivAt (fun y => r ^ 2 * (4 * n1 * b1 + 2 * y * b1 ^ 2 / b) / (4 * K))
      (r ^ 2 * (2 * 1 * b1 ^ 2 / b) / (4 * K)) n :=
    (((((hasDerivAt_id' n).const_mul 2).mul_const (b1 ^ 2)).div_const b).const_add (4 * n1 * b1)).const_mul
      (r ^ 2) |>.div_const (4 * K)
  have hLam : HasDerivAt (fun y => Lam * y * b ^ 3 * r ^ 2 / (2 * K)) (Lam * 1 * b ^ 3 * r ^ 2 / (2 * K)) n :=
    ((((hasDerivAt_id' n).const_mul Lam).mul_const (b ^ 3)).mul_const (r ^ 2)).div_const (2 * K)
  have hinv : HasDerivAt (fun y => 1 / y) ((0 * n - 1 * 1) / n ^ 2) n :=
    (hasDerivAt_const n (1 : ℝ)).div (hasDerivAt_id' n) hn0
  have hM := (((hinv.sub_const 1).pow 2).const_mul (mu ^ 2)).div_const (2 * K)
  have hMat := ((((hasDerivAt_id' n).mul_const (b ^ 3)).mul_const (r ^ 2)).mul
    (hM.add (hL.const_mul (a0 ^ 2 / K))))
  refine ((hG.sub hLam).add hMat).congr_deriv ?_
  have hu : 0 ≤ |n1| / (a0 * n * b) := by positivity
  have h1 : 1 + |n1| / (a0 * n * b) ≠ 0 := by linarith
  simp only [Pi.add_apply, Pi.pow_apply]
  generalize SRA1.legH (|n1| / (a0 * n * b)) = H
  have h2 : a0 * n * b + |n1| ≠ 0 := by positivity
  norm_num
  field_simp
  ring

end TPS1
end
