import BHS1.Variations

/-!
# HIL1 algebra: finite-sum identities over Fin 4 used by Hilbert's variation

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). This file holds the pointwise
algebra only, on real arrays indexed by `Fin 4`: symmetry and trace of the Christoffel expression `chr`, the variation
of an inverse matrix, metric compatibility of the inverse metric, the Jacobi trace, the algebraic step of the Palatini
identity, the symmetry of the Ricci expression and the last assembly step of the density. No analysis.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6

abbrev T3 := Fin 4 → Fin 4 → Fin 4 → ℝ

def chr (G : M4) (dg : Fin 4 → M4) : T3 := fun a b c => ∑ d, G a d * (dg b d c + dg c d b - dg d b c) / 2

/-! ## helpers -/

/-- moving the outermost of four sums to the innermost place, with the order n q p m. -/
theorem sum4_reorder (f : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) :
    ∑ m, ∑ n, ∑ p, ∑ q, f m n p q = ∑ n, ∑ q, ∑ p, ∑ m, f m n p q := by
  simp only [Fin.sum_univ_four]; ring

theorem chr_symm (G : M4) (dg : Fin 4 → M4) (hdg : ∀ c a b, dg c a b = dg c b a) (a b c : Fin 4) :
    chr G dg a b c = chr G dg a c b := by
  simp only [chr]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [hdg d b c]; ring

theorem chr_trace (G : M4) (dg : Fin 4 → M4) (hG : ∀ a b, G a b = G b a) (hdg : ∀ c a b, dg c a b = dg c b a)
    (a : Fin 4) : ∑ b, chr G dg b b a = (∑ b, ∑ d, G b d * dg a b d) / 2 := by
  have sG : ∀ i j : Fin 4, j < i → G i j = G j i := fun i j _ => hG i j
  have sdg : ∀ k i j : Fin 4, j < i → dg k i j = dg k j i := fun k i j _ => hdg k i j
  simp only [chr, Fin.sum_univ_four]
  simp (disch := decide) only [sG, sdg]
  ring

theorem dG_of_inv (G g : M4) (dg dG : Fin 4 → M4)
    (hinv : ∀ b d, ∑ c, g b c * G c d = if b = d then 1 else 0)
    (hd : ∀ e a c, ∑ b, (dG e a b * g b c + G a b * dg e b c) = 0) (e a d : Fin 4) :
    dG e a d = -∑ b, ∑ c, G a b * dg e b c * G c d := by
  have hcon : ∑ b, dG e a b * (∑ c, g b c * G c d) = dG e a d := by
    simp only [hinv, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  have h0 : ∑ c, (∑ b, (dG e a b * g b c + G a b * dg e b c)) * G c d = 0 := by simp [hd]
  have h1 : ∑ c, (∑ b, (dG e a b * g b c + G a b * dg e b c)) * G c d =
      ∑ b, dG e a b * (∑ c, g b c * G c d) + ∑ b, ∑ c, G a b * dg e b c * G c d := by
    calc ∑ c, (∑ b, (dG e a b * g b c + G a b * dg e b c)) * G c d
        = ∑ c, ∑ b, (dG e a b * g b c * G c d + G a b * dg e b c * G c d) := by
          refine Finset.sum_congr rfl fun c _ => ?_
          rw [Finset.sum_mul]
          refine Finset.sum_congr rfl fun b _ => ?_
          ring
      _ = ∑ b, ∑ c, (dG e a b * g b c * G c d + G a b * dg e b c * G c d) := Finset.sum_comm
      _ = ∑ b, dG e a b * (∑ c, g b c * G c d) + ∑ b, ∑ c, G a b * dg e b c * G c d := by
          rw [← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl fun b _ => ?_
          rw [Finset.mul_sum, ← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl fun c _ => ?_
          ring
  rw [hcon] at h1
  linarith

theorem compat (G : M4) (dg dG : Fin 4 → M4) (hG : ∀ a b, G a b = G b a) (hdg : ∀ c a b, dg c a b = dg c b a)
    (hdG : ∀ e a b, dG e a b = -∑ m, ∑ n, G a m * dg e m n * G n b) (e b c : Fin 4) :
    dG e b c = -∑ d, (chr G dg b e d * G d c + chr G dg c e d * G b d) := by
  rw [hdG, neg_inj]
  calc ∑ m, ∑ n, G b m * dg e m n * G n c
      = ∑ m, ∑ n, (G b m * (dg e m n + dg n m e - dg m e n) / 2 * G n c +
          G c n * (dg e n m + dg m n e - dg n e m) / 2 * G b m) := by
        refine Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun n _ => ?_
        rw [hG c n, hdg e n m, hdg m n e, hdg n e m]
        ring
    _ = ∑ m, ∑ n, G b m * (dg e m n + dg n m e - dg m e n) / 2 * G n c +
          ∑ m, ∑ n, G c n * (dg e n m + dg m n e - dg n e m) / 2 * G b m := by
        simp only [Finset.sum_add_distrib]
    _ = ∑ n, ∑ m, G b m * (dg e m n + dg n m e - dg m e n) / 2 * G n c +
          ∑ m, ∑ n, G c n * (dg e n m + dg m n e - dg n e m) / 2 * G b m := by
        congr 1
        exact Finset.sum_comm
    _ = ∑ d, (chr G dg b e d * G d c + chr G dg c e d * G b d) := by
        simp only [chr, Finset.sum_mul, Finset.sum_add_distrib]

theorem jacobi_trace (G g : M4) (dg dG : Fin 4 → M4) (hG : ∀ a b, G a b = G b a) (hg : ∀ a b, g a b = g b a)
    (hinv : ∀ a c, ∑ b, G a b * g b c = if a = c then 1 else 0) (hdg : ∀ c a b, dg c a b = dg c b a)
    (hdG : ∀ e a b, dG e a b = -∑ m, ∑ n, G a m * dg e m n * G n b) (e : Fin 4) :
    -(1 / 2) * ∑ m, ∑ n, g n m * dG e m n = ∑ b, chr G dg b b e := by
  rw [chr_trace G dg hG hdg e]
  have h1 : ∀ n p, ∑ m, g n m * G m p = if p = n then 1 else 0 := by
    intro n p
    rw [← hinv p n]
    refine Finset.sum_congr rfl fun m _ => ?_
    rw [hg n m, hG m p, mul_comm]
  have s1 : ∑ m, ∑ n, g n m * dG e m n = -∑ m, ∑ n, ∑ p, ∑ q, g n m * G m p * dg e p q * G q n := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun m _ => ?_
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun n _ => ?_
    rw [hdG, mul_neg, Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun q _ => ?_
    ring
  have s2 : ∑ m, ∑ n, ∑ p, ∑ q, g n m * G m p * dg e p q * G q n = ∑ n, ∑ q, dg e n q * G q n := by
    rw [sum4_reorder (fun m n p q => g n m * G m p * dg e p q * G q n)]
    refine Finset.sum_congr rfl fun n _ => Finset.sum_congr rfl fun q _ => ?_
    have : ∀ p, ∑ m, g n m * G m p * dg e p q * G q n = (∑ m, g n m * G m p) * (dg e p q * G q n) := by
      intro p
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun m _ => ?_
      ring
    simp only [this, h1, ite_mul, one_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  have s3 : ∑ n, ∑ q, dg e n q * G q n = ∑ b, ∑ d, G b d * dg e b d := by
    refine Finset.sum_congr rfl fun n _ => Finset.sum_congr rfl fun q _ => ?_
    rw [hG q n, mul_comm]
  rw [s1, s2, s3]
  ring

/-! ## Palatini: the four pieces, each a finite polynomial identity -/

theorem pal_der (G : M4) (dA : Fin 4 → T3) (hG : ∀ a b, G a b = G b a)
    (hdA : ∀ e a b c, dA e a b c = dA e a c b) :
    ∑ b, ∑ c, G b c * ∑ a, (dA a a b c - dA c a b a) =
      ∑ a, ∑ b, ∑ c, G b c * dA a a b c - ∑ a, ∑ b, ∑ c, G a b * dA a c c b := by
  have sG : ∀ i j : Fin 4, j < i → G i j = G j i := fun i j _ => hG i j
  have sdA : ∀ k l i j : Fin 4, j < i → dA k l i j = dA k l j i := fun k l i j _ => hdA k l i j
  simp only [Fin.sum_univ_four]
  simp (disch := decide) only [sG, sdA]
  ring

theorem pal_i (G : M4) (Γ A : T3) (γ : Fin 4 → ℝ) (hG : ∀ a b, G a b = G b a)
    (hΓ : ∀ a b c, Γ a b c = Γ a c b) (hA : ∀ a b c, A a b c = A a c b) (hγ : ∀ a, γ a = ∑ b, Γ b b a) :
    ∑ b, ∑ c, G b c * ∑ a, ∑ e, Γ a a e * A e b c = ∑ a, γ a * ∑ b, ∑ c, G b c * A a b c := by
  have sG : ∀ i j : Fin 4, j < i → G i j = G j i := fun i j _ => hG i j
  have sΓ : ∀ k i j : Fin 4, j < i → Γ k i j = Γ k j i := fun k i j _ => hΓ k i j
  have sA : ∀ k i j : Fin 4, j < i → A k i j = A k j i := fun k i j _ => hA k i j
  simp only [hγ, Fin.sum_univ_four]
  simp (disch := decide) only [sG, sΓ, sA]
  ring

theorem pal_ii (G : M4) (dG : Fin 4 → M4) (Γ A : T3) (γ : Fin 4 → ℝ) (hG : ∀ a b, G a b = G b a)
    (hΓ : ∀ a b c, Γ a b c = Γ a c b) (hA : ∀ a b c, A a b c = A a c b)
    (hcompat : ∀ e b c, dG e b c = -∑ d, (Γ b e d * G d c + Γ c e d * G b d))
    (hγ : ∀ a, γ a = ∑ b, Γ b b a) :
    ∑ b, ∑ c, G b c * ∑ a, ∑ e, A a a e * Γ e b c + ∑ a, γ a * ∑ b, ∑ c, G a b * A c c b =
      -∑ a, ∑ b, ∑ c, dG a a b * A c c b := by
  have sG : ∀ i j : Fin 4, j < i → G i j = G j i := fun i j _ => hG i j
  have sΓ : ∀ k i j : Fin 4, j < i → Γ k i j = Γ k j i := fun k i j _ => hΓ k i j
  have sA : ∀ k i j : Fin 4, j < i → A k i j = A k j i := fun k i j _ => hA k i j
  simp only [hγ, hcompat, Fin.sum_univ_four]
  simp (disch := decide) only [sG, sΓ, sA]
  ring

theorem pal_iii (G : M4) (dG : Fin 4 → M4) (Γ A : T3) (hG : ∀ a b, G a b = G b a)
    (hΓ : ∀ a b c, Γ a b c = Γ a c b) (hA : ∀ a b c, A a b c = A a c b)
    (hcompat : ∀ e b c, dG e b c = -∑ d, (Γ b e d * G d c + Γ c e d * G b d)) :
    -(∑ b, ∑ c, G b c * ∑ a, ∑ e, A a c e * Γ e b a) - ∑ b, ∑ c, G b c * ∑ a, ∑ e, Γ a c e * A e b a =
      ∑ a, ∑ b, ∑ c, dG a b c * A a b c := by
  have sG : ∀ i j : Fin 4, j < i → G i j = G j i := fun i j _ => hG i j
  have sΓ : ∀ k i j : Fin 4, j < i → Γ k i j = Γ k j i := fun k i j _ => hΓ k i j
  have sA : ∀ k i j : Fin 4, j < i → A k i j = A k j i := fun k i j _ => hA k i j
  simp only [hcompat, Fin.sum_univ_four]
  simp (disch := decide) only [sG, sΓ, sA]
  ring

theorem palatini_alg (G : M4) (dG : Fin 4 → M4) (Γ A : T3) (dA : Fin 4 → T3) (γ : Fin 4 → ℝ)
    (hG : ∀ a b, G a b = G b a) (hΓ : ∀ a b c, Γ a b c = Γ a c b) (hA : ∀ a b c, A a b c = A a c b)
    (hdA : ∀ e a b c, dA e a b c = dA e a c b)
    (hcompat : ∀ e b c, dG e b c = -∑ d, (Γ b e d * G d c + Γ c e d * G b d))
    (hγ : ∀ a, γ a = ∑ b, Γ b b a) :
    ∑ b, ∑ c, G b c * ((∑ a, (dA a a b c - dA c a b a)) +
        ∑ a, ∑ e, (A a a e * Γ e b c + Γ a a e * A e b c - A a c e * Γ e b a - Γ a c e * A e b a)) =
      ∑ a, (γ a * ((∑ b, ∑ c, G b c * A a b c) - ∑ b, ∑ c, G a b * A c c b) +
        (∑ b, ∑ c, (dG a b c * A a b c + G b c * dA a a b c)) -
        ∑ b, ∑ c, (dG a a b * A c c b + G a b * dA a c c b)) := by
  have p0 := pal_der G dA hG hdA
  have p1 := pal_i G Γ A γ hG hΓ hA hγ
  have p2 := pal_ii G dG Γ A γ hG hΓ hA hcompat hγ
  have p3 := pal_iii G dG Γ A hG hΓ hA hcompat
  simp only [mul_add, mul_sub, Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_sub_distrib] at p0 p1 p2 p3 ⊢
  linear_combination p0 + p1 + p2 + p3

/-- Ricci symmetry, pointwise: `dΓ e a b c = d_e Gam^a_bc`; `htr` says d_c Gam^a_ba is symmetric in (b, c). -/
theorem ricci_symm_alg (Γ : T3) (dΓ : Fin 4 → T3) (hΓ : ∀ a b c, Γ a b c = Γ a c b)
    (hdΓ : ∀ e a b c, dΓ e a b c = dΓ e a c b) (htr : ∀ b c, ∑ a, dΓ c a b a = ∑ a, dΓ b a c a) (b c : Fin 4) :
    (∑ a, (dΓ a a b c - dΓ c a b a)) + ∑ a, ∑ e, (Γ a a e * Γ e b c - Γ a c e * Γ e b a) =
      (∑ a, (dΓ a a c b - dΓ b a c a)) + ∑ a, ∑ e, (Γ a a e * Γ e c b - Γ a b e * Γ e c a) := by
  have hd : ∑ a, dΓ a a b c = ∑ a, dΓ a a c b := Finset.sum_congr rfl fun a _ => hdΓ a a b c
  have hq : ∑ a, ∑ e, (Γ a a e * Γ e b c - Γ a c e * Γ e b a) =
      ∑ a, ∑ e, (Γ a a e * Γ e c b - Γ a b e * Γ e c a) := by
    have q1 : ∑ a, ∑ e, Γ a a e * Γ e b c = ∑ a, ∑ e, Γ a a e * Γ e c b :=
      Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun e _ => by rw [hΓ e b c]
    have q2 : ∑ a, ∑ e, Γ a c e * Γ e b a = ∑ a, ∑ e, Γ a b e * Γ e c a := by
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun e _ => by ring
    simp only [Finset.sum_sub_distrib]
    rw [q1, q2]
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, htr b c, hd, hq]

/-- the last assembly step: d(sqrt(-g)(R - 2 Lam))/(4K) = Einstein term + sqrt(-g) G^bc dR_bc/(4K). -/
theorem density_alg (S R Lam K : ℝ) (G g E Rc dRc : M4) (hg : ∀ a b, g a b = g b a)
    (hR : R = ∑ b, ∑ c, G b c * Rc b c) :
    ((-(1 / 2) * S * ∑ m, ∑ n, g n m * E m n) * (R - 2 * Lam) +
        S * ((∑ b, ∑ c, E b c * Rc b c) + ∑ b, ∑ c, G b c * dRc b c)) / (4 * K) =
      (∑ m, ∑ n, S * (Rc m n - R * g m n / 2 + Lam * g m n) / (4 * K) * E m n) +
        S * (∑ b, ∑ c, G b c * dRc b c) / (4 * K) := by
  have sg : ∀ i j : Fin 4, j < i → g i j = g j i := fun i j _ => hg i j
  clear hR
  simp only [Fin.sum_univ_four]
  simp (disch := decide) only [sg]
  ring

end HIL1
end
