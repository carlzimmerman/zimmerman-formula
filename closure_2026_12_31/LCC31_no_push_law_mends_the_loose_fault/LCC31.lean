import Mathlib
/-! LCC31. OWH17 found one fault in the energy of the pulls: where loose charge is above the threshold and two or more halos are there, loose and settled charge can draw apart by themselves.
Here: no other energy W mends it. Three things are asked of W, for every number n of halos:
  (A) where the loose pull is at or below the threshold D0, every halo has a push of its own, which loose charge feels: W = Sum_k U(|D_0 + D_k|);
  (B) halos without charge count for nothing: W(D_0, 0, ..., 0) = V(|D_0|), with ANY law V for loose charge above the threshold, the same for every n;
  (C) no falling direction on this side of the walls (every |D_k| at most D0/2): W is convex there.
They exclude each other. The pulls are in units of a0; a0^2/(4 pi G) is left out. Nothing here is about nature: mathematics only.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
open Set
namespace LCC31
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- this side of the walls: every halo's own pull is at most half the threshold; the loose pull is free -/
def near (E : Type*) [NormedAddCommGroup E] (D0 : ℝ) (n : ℕ) : Set (E × (Fin n → E)) := {z | ∀ k, ‖z.2 k‖ ≤ D0 / 2}

/-- (A) and (B), for an energy W n of the loose pull and the pulls of n halos -/
structure Asked (D0 : ℝ) (U V : ℝ → ℝ) (W : (n : ℕ) → E × (Fin n → E) → ℝ) : Prop where
  thin : ∀ (n : ℕ) (p0 : E) (p : Fin n → E), ‖p0‖ ≤ D0 → (∀ k, ‖p k‖ ≤ D0 / 2) → W n (p0, p) = ∑ k, U ‖p0 + p k‖
  empty : ∀ (n : ℕ) (p0 : E), D0 < ‖p0‖ → W n (p0, 0) = V ‖p0‖

/-- this side of the walls is a convex set -/
theorem near_convex (D0 : ℝ) (n : ℕ) : Convex ℝ (near E D0 n) := by
  intro x hx y hy a b ha hb hab k
  calc ‖(a • x + b • y).2 k‖ = ‖a • x.2 k + b • y.2 k‖ := rfl
    _ ≤ ‖a • x.2 k‖ + ‖b • y.2 k‖ := norm_add_le _ _
    _ = a * ‖x.2 k‖ + b * ‖y.2 k‖ := by rw [norm_smul, norm_smul, Real.norm_of_nonneg ha, Real.norm_of_nonneg hb]
    _ ≤ a * (D0 / 2) + b * (D0 / 2) := add_le_add (mul_le_mul_of_nonneg_left (hx k) ha) (mul_le_mul_of_nonneg_left (hy k) hb)
    _ = D0 / 2 := by rw [← add_mul, hab, one_mul]

/-- THE STEP. With n halos there, no falling direction asks of the loose law at 5/4 of the threshold at least n times what one halo's push has there -/
theorem loose_law_at_least (D0 : ℝ) (hD : 0 < D0) (U V : ℝ → ℝ) (W : (n : ℕ) → E × (Fin n → E) → ℝ) (h : Asked D0 U V W) (e : E) (he : ‖e‖ = 1) (n : ℕ)
    (hc : ConvexOn ℝ (near E D0 n) (W n)) : n * U (5 / 4 * D0) ≤ V (5 / 4 * D0) := by
  have nr : ∀ r : ℝ, 0 ≤ r → ‖r • e‖ = r := fun r hr => by rw [norm_smul, he, mul_one, Real.norm_of_nonneg hr]
  let a : E × (Fin n → E) := ((3 / 4 * D0) • e, fun _ => (1 / 2 * D0) • e)
  let c : E × (Fin n → E) := ((5 / 4 * D0) • e, 0)
  have ha : a ∈ near E D0 n := fun k => by change ‖(1 / 2 * D0) • e‖ ≤ D0 / 2; rw [nr _ (by positivity)]; linarith
  have hcm : c ∈ near E D0 n := fun k => by change ‖(0 : E)‖ ≤ D0 / 2; rw [norm_zero]; positivity
  have mid : (1 / 2 : ℝ) • a + (1 / 2 : ℝ) • c = (D0 • e, fun _ => (1 / 4 * D0) • e) := by
    refine Prod.ext ?_ (funext fun k => ?_)
    · change (1 / 2 : ℝ) • ((3 / 4 * D0) • e) + (1 / 2 : ℝ) • ((5 / 4 * D0) • e) = D0 • e
      rw [smul_smul, smul_smul, ← add_smul]; congr 1; ring
    · change (1 / 2 : ℝ) • ((1 / 2 * D0) • e) + (1 / 2 : ℝ) • (0 : E) = (1 / 4 * D0) • e
      rw [smul_zero, add_zero, smul_smul]; congr 1; ring
  have Wa : W n a = n * U (5 / 4 * D0) := by
    rw [h.thin n _ _ (by rw [nr _ (by positivity)]; linarith) (fun k => ha k)]
    have : ∀ k : Fin n, U ‖(3 / 4 * D0) • e + (1 / 2 * D0) • e‖ = U (5 / 4 * D0) := fun _ => by rw [← add_smul, nr _ (by positivity)]; congr 1; ring
    rw [Finset.sum_congr rfl fun k _ => this k]; simp
  have Wm : W n (D0 • e, fun _ => (1 / 4 * D0) • e) = n * U (5 / 4 * D0) := by
    rw [h.thin n _ _ (by rw [nr _ hD.le]) (fun k => by rw [nr _ (by positivity)]; linarith)]
    have : ∀ k : Fin n, U ‖D0 • e + (1 / 4 * D0) • e‖ = U (5 / 4 * D0) := fun _ => by rw [← add_smul, nr _ (by positivity)]; congr 1; ring
    rw [Finset.sum_congr rfl fun k _ => this k]; simp
  have Wc : W n c = V (5 / 4 * D0) := by rw [h.empty n _ (by rw [nr _ (by positivity)]; linarith), nr _ (by positivity)]
  have key := hc.2 ha hcm (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num)
  rw [mid, Wm, Wa, Wc, smul_eq_mul, smul_eq_mul] at key
  linarith

/-- NO LAW MENDS IT. Whatever energy W and whatever law V for loose charge above the threshold: a push for each halo that loose charge feels, halos without charge that count for nothing, and no falling direction for
any number of halos exclude each other. Only asked of U: one halo's push has some energy at 5/4 of the threshold -/
theorem no_law_mends_it [Nontrivial E] (D0 : ℝ) (hD : 0 < D0) (U V : ℝ → ℝ) (hU : 0 < U (5 / 4 * D0)) (W : (n : ℕ) → E × (Fin n → E) → ℝ) (h : Asked D0 U V W) :
    ¬ ∀ n, ConvexOn ℝ (near E D0 n) (W n) := by
  intro hc
  obtain ⟨e, he⟩ := exists_norm_eq E (zero_le_one' ℝ)
  obtain ⟨n, hn⟩ := exists_nat_gt (V (5 / 4 * D0) / U (5 / 4 * D0))
  have := loose_law_at_least D0 hD U V W h e he n (hc n)
  rw [div_lt_iff₀ hU] at hn; linarith

/-- if loose charge above the threshold has one halo's law, two halos are enough -/
theorem two_halos_are_enough [Nontrivial E] (D0 : ℝ) (hD : 0 < D0) (U : ℝ → ℝ) (hU : 0 < U (5 / 4 * D0)) (W : (n : ℕ) → E × (Fin n → E) → ℝ) (h : Asked D0 U U W) (n : ℕ) (hn : 2 ≤ n) :
    ¬ ConvexOn ℝ (near E D0 n) (W n) := by
  intro hc
  obtain ⟨e, he⟩ := exists_norm_eq E (zero_le_one' ℝ)
  have := loose_law_at_least D0 hD U U W h e he n hc
  have h2 : (2 : ℝ) ≤ n := by exact_mod_cast hn
  nlinarith

/-- the energy of the working programs (GRH2), walls and all; S is the step of the wall, nothing up to half the threshold -/
noncomputable def law (U S : ℝ → ℝ) (b : ℝ) (n : ℕ) (z : E × (Fin n → E)) : ℝ := U ‖z.1‖ + ∑ k, (U ‖z.1 + z.2 k‖ - U ‖z.1‖ - b * S ‖z.2 k‖)

omit [NormedSpace ℝ E] in
/-- it meets (A) and (B), with loose charge above the threshold under one halo's law: (A) and (B) can be had without (C) -/
theorem law_asked (D0 b : ℝ) (hD : 0 < D0) (U S : ℝ → ℝ) (hU : ∀ r, 0 ≤ r → r ≤ D0 → U r = 0) (hS : ∀ r, 0 ≤ r → r ≤ D0 / 2 → S r = 0) : Asked (E := E) D0 U U (law U S b) where
  thin n p0 p h0 hp := by
    simp only [law]; rw [hU _ (norm_nonneg _) h0, zero_add]
    exact Finset.sum_congr rfl fun k _ => by rw [hS _ (norm_nonneg _) (hp k)]; ring
  empty n p0 _ := by
    simp only [law, Pi.zero_apply, add_zero, norm_zero]; rw [hS 0 le_rfl (by positivity)]; simp

/-- so the fault of the programs' energy is there for any two halos or more -/
theorem law_has_the_fault [Nontrivial E] (D0 b : ℝ) (hD : 0 < D0) (U S : ℝ → ℝ) (hU : ∀ r, 0 ≤ r → r ≤ D0 → U r = 0) (hS : ∀ r, 0 ≤ r → r ≤ D0 / 2 → S r = 0) (hp : 0 < U (5 / 4 * D0))
    (n : ℕ) (hn : 2 ≤ n) : ¬ ConvexOn ℝ (near E D0 n) (law (E := E) U S b n) :=
  two_halos_are_enough D0 hD U hp _ (law_asked D0 b hD U S hU hS) n hn

/-- a push that grows with the pull, taken of a sum of pulls, has no falling direction -/
theorem push_convex {F : Type*} [AddCommGroup F] [Module ℝ F] (U : ℝ → ℝ) (hc : ConvexOn ℝ (Ici 0) U) (hm : MonotoneOn U (Ici 0)) (L : F →ₗ[ℝ] E) {s : Set F} (hs : Convex ℝ s) :
    ConvexOn ℝ s fun z => U ‖L z‖ := by
  refine ⟨hs, fun x _ y _ a b ha hb hab => ?_⟩
  have h1 : ‖L (a • x + b • y)‖ ≤ a * ‖L x‖ + b * ‖L y‖ := by
    rw [map_add, map_smul, map_smul]; refine (norm_add_le _ _).trans ?_
    rw [norm_smul, norm_smul, Real.norm_of_nonneg ha, Real.norm_of_nonneg hb]
  have h0 : 0 ≤ a * ‖L x‖ + b * ‖L y‖ := by positivity
  exact (hm (norm_nonneg _) h0 h1).trans (hc.2 (norm_nonneg (L x)) (norm_nonneg (L y)) ha hb hab)

/-- a sum of energies without a falling direction has none -/
theorem sum_convex {F : Type*} [AddCommGroup F] [Module ℝ F] {s : Set F} (hs : Convex ℝ s) (n : ℕ) (f : Fin n → F → ℝ) (h : ∀ k, ConvexOn ℝ s (f k)) : ConvexOn ℝ s fun z => ∑ k, f k z := by
  refine ⟨hs, fun x hx y hy a b ha hb hab => ?_⟩
  calc ∑ k, f k (a • x + b • y) ≤ ∑ k, (a • f k x + b • f k y) := Finset.sum_le_sum fun k _ => (h k).2 hx hy ha hb hab
    _ = a • ∑ k, f k x + b • ∑ k, f k y := by rw [Finset.sum_add_distrib, Finset.smul_sum, Finset.smul_sum]

/-- the loose pull; the pull of halo k; their sum -/
def loose (E : Type*) [NormedAddCommGroup E] [NormedSpace ℝ E] (n : ℕ) : E × (Fin n → E) →ₗ[ℝ] E := LinearMap.fst ℝ E (Fin n → E)
def own (E : Type*) [NormedAddCommGroup E] [NormedSpace ℝ E] (n : ℕ) (k : Fin n) : E × (Fin n → E) →ₗ[ℝ] E := (LinearMap.proj k).comp (LinearMap.snd ℝ E (Fin n → E))

/-- the loose pull at or below the threshold: a convex set -/
theorem thin_convex (D0 : ℝ) (n : ℕ) : Convex ℝ {z : E × (Fin n → E) | ‖z.1‖ ≤ D0} := by
  intro x hx y hy a b ha hb hab
  calc ‖(a • x + b • y).1‖ = ‖a • x.1 + b • y.1‖ := rfl
    _ ≤ ‖a • x.1‖ + ‖b • y.1‖ := norm_add_le _ _
    _ = a * ‖x.1‖ + b * ‖y.1‖ := by rw [norm_smul, norm_smul, Real.norm_of_nonneg ha, Real.norm_of_nonneg hb]
    _ ≤ a * D0 + b * D0 := add_le_add (mul_le_mul_of_nonneg_left hx ha) (mul_le_mul_of_nonneg_left hy hb)
    _ = D0 := by rw [← add_mul, hab, one_mul]

/-- WHERE THE FAULT IS NOT (1): with the loose pull at or below the threshold the programs' energy has no falling direction on this side of the walls, for any number of halos -/
theorem fine_below_the_threshold (D0 b : ℝ) (hD : 0 < D0) (U S : ℝ → ℝ) (hU : ∀ r, 0 ≤ r → r ≤ D0 → U r = 0) (hS : ∀ r, 0 ≤ r → r ≤ D0 / 2 → S r = 0)
    (hc : ConvexOn ℝ (Ici 0) U) (hm : MonotoneOn U (Ici 0)) (n : ℕ) : ConvexOn ℝ (near E D0 n ∩ {z | ‖z.1‖ ≤ D0}) (law U S b n) := by
  have hs := (near_convex (E := E) D0 n).inter (thin_convex D0 n)
  refine (sum_convex hs n _ fun k => push_convex U hc hm (loose E n + own E n k) hs).congr fun z hz => ?_
  exact ((law_asked D0 b hD U S hU hS).thin n z.1 z.2 hz.2 hz.1).symm

/-- WHERE THE FAULT IS NOT (2): with one halo there, whatever the loose pull -/
theorem fine_with_one_halo (D0 b : ℝ) (U S : ℝ → ℝ) (hS : ∀ r, 0 ≤ r → r ≤ D0 / 2 → S r = 0) (hc : ConvexOn ℝ (Ici 0) U) (hm : MonotoneOn U (Ici 0)) :
    ConvexOn ℝ (near E D0 1) (law U S b 1) := by
  refine (push_convex U hc hm (loose E 1 + own E 1 0) (near_convex D0 1)).congr fun z hz => ?_
  simp only [law, Fin.sum_univ_one, hS _ (norm_nonneg _) (hz 0), loose, own, LinearMap.add_apply, LinearMap.fst_apply, LinearMap.comp_apply, LinearMap.snd_apply, LinearMap.proj_apply]
  ring

/-- ANY TWO OF THE THREE CAN BE HAD. (B) and (C) without (A): loose charge that does not feel the halos' pushes -/
theorem without_A (U : ℝ → ℝ) (h0 : U 0 = 0) (hc : ConvexOn ℝ (Ici 0) U) (hm : MonotoneOn U (Ici 0)) :
    (∀ (n : ℕ) (p0 : E), (fun z : E × (Fin n → E) => U ‖z.1‖ + ∑ k, U ‖z.2 k‖) (p0, 0) = U ‖p0‖) ∧ ∀ n : ℕ, ConvexOn ℝ univ fun z : E × (Fin n → E) => U ‖z.1‖ + ∑ k, U ‖z.2 k‖ :=
  ⟨fun n p0 => by simp [h0], fun n => (push_convex U hc hm (loose E n) convex_univ).add (sum_convex convex_univ n _ fun k => push_convex U hc hm (own E n k) convex_univ)⟩

/-- (A) and (C) without (B): every halo counts, with charge or without -/
theorem without_B (D0 : ℝ) (U : ℝ → ℝ) (hc : ConvexOn ℝ (Ici 0) U) (hm : MonotoneOn U (Ici 0)) :
    (∀ (n : ℕ) (p0 : E) (p : Fin n → E), ‖p0‖ ≤ D0 → (∀ k, ‖p k‖ ≤ D0 / 2) → (fun z : E × (Fin n → E) => ∑ k, U ‖z.1 + z.2 k‖) (p0, p) = ∑ k, U ‖p0 + p k‖) ∧
      ∀ n : ℕ, ConvexOn ℝ univ fun z : E × (Fin n → E) => ∑ k, U ‖z.1 + z.2 k‖ :=
  ⟨fun _ _ _ _ _ => rfl, fun n => sum_convex convex_univ n _ fun k => push_convex U hc hm (loose E n + own E n k) convex_univ⟩

/-- the demands are not empty words: U(r) = r - D0 above the threshold, nothing below, meets all that is asked of U here -/
theorem there_is_such_a_U (D0 : ℝ) (hD : 0 < D0) : ∃ U : ℝ → ℝ, (∀ r, 0 ≤ r → r ≤ D0 → U r = 0) ∧ 0 < U (5 / 4 * D0) ∧ MonotoneOn U (Ici 0) ∧ ConvexOn ℝ (Ici 0) U := by
  refine ⟨fun r => max (r - D0) 0, fun r _ h => max_eq_right (by linarith), lt_max_of_lt_left (by linarith), fun x _ y _ h => max_le_max (by linarith) le_rfl, ?_⟩
  refine ConvexOn.sup ⟨convex_Ici 0, fun x _ y _ a b _ _ hab => le_of_eq ?_⟩ (convexOn_const 0 (convex_Ici 0))
  simp only [smul_eq_mul]; linear_combination D0 * hab

end LCC31
