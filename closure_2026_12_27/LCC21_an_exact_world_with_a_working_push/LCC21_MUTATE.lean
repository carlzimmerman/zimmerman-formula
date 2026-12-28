import LCC21_Beside
/-! Must NOT compile: true proofs offered for another target or for an altered statement, conditions left out, more read off from a theorem than it says; and two proofs with a hole. -/
open MeasureTheory Set
namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19
-- one target's proof offered for another
example : W1 := w2
example : W2 := w1
example : W3 := w1
example : W1 := w3
example : F1 := w3
example : F2 := w1
example : F3 := w1
example : ¬F1 := not_f2
example : ¬F2 := not_f3
example : ¬F3 := not_f1
-- W1: deeper worlds; no depth at all; the push everywhere; Lambda above zero; Lambda zero; a push without a price in the threshold; the record's rule
example : ∀ (c : Par) (om : ℝ), 0 < om → om ≤ 1 / 100 → ∃ (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space), Held c om w K S u := fun c om h0 h1 => w1 c om h0 h1
example : ∀ (c : Par) (om : ℝ), 0 ≤ om → om ≤ 1 / 1000 → ∃ (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space), Held c om w K S u := fun c om h0 h1 => w1 c om h0 h1
example : ∀ (c : Par) (om : ℝ), 0 < om → om ≤ 1 / 1000 → ∃ (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space), Held c om w K S u ∧ ∀ e, Acts w S e := fun c om h0 h1 =>
  let ⟨w, K, S, u, H⟩ := w1 c om h0 h1; ⟨w, K, S, u, H, fun e => (H.acts e).2 h1⟩
example (c : Par) (om : ℝ) (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space) (H : Held c om w K S u) : 0 < w.Lam := H.below
example (c : Par) (om : ℝ) (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space) (H : Held c om w K S u) : w.Lam = 0 := H.law.2
example (c : Par) (om : ℝ) (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space) (H : Held c om w K S u) : ∀ e, S.F.mu e * deriv w.thr (S.F.mu e) ≤ w.thr (S.F.mu e) := H.steep
example (c : Par) (om : ℝ) (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space) (H : Held c om w K S u) : ∃ a b : ℝ, ∀ m, 0 < m → w.thr m ^ 2 = a + b * m := ⟨c.D0 ^ 2, 0, H.reads⟩
-- W1: the push with gravity; the third potential as a push; matter outside the layers that runs; the pace as a number below one
example (c : Par) (om : ℝ) (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space) (H : Held c om w K S u) : ∀ e, (K 0).M (place e) * D 1 S.N e - (K 0).m (place e) * D 1 S.Y e = 0 := H.holds
example (c : Par) (om : ℝ) (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space) (H : Held c om w K S u) : ∀ e e', S.F.kap e = S.F.kap e' := H.even
example (c : Par) (om : ℝ) (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space) (H : Held c om w K S u) : ∀ (j : Fin 4) (x : Space), 0 < (K j.succ).M x := fun j x => (H.streams j x).2.2.1
example (c : Par) (om : ℝ) (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space) (H : Held c om w K S u) : ∃ r : ℝ, 0 < r ∧ r < 1 ∧ u 1 = r • EuclideanSpace.single 1 1 := let ⟨r, r0, a, _⟩ := ways_meant H; ⟨r, r0, r0, a⟩
-- W2: eps above one; the other world numbered at any pace; only its shape alike; the same at other moments
example : ∀ (c : Par) (om : ℝ), 0 < om → om ≤ 1 / 1000 → c.eps ≤ 2 → ∃ (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space), Held c om w K S u ∧
  ∀ (J : Set ℝ) (t : ℝ) (S' : Story 5), IsOpen J → t ∈ J → LCC13.Motion w K J (2 * Real.pi) S' → Same t S S' → Pace (2 * Real.pi) t S S' → Told w t S S' ∧ Moves K t S S' := fun c om h0 h1 he => w2 c om h0 h1 he
example : ∀ (c : Par) (om : ℝ), 0 < om → om ≤ 1 / 1000 → c.eps ≤ 1 → ∃ (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space), Held c om w K S u ∧
  ∀ (J : Set ℝ) (t : ℝ) (S' : Story 5), IsOpen J → t ∈ J → LCC13.Motion w K J (2 * Real.pi) S' → Same t S S' → Told w t S S' ∧ Moves K t S S' := fun c om h0 h1 he =>
  let ⟨w, K, S, u, H, g⟩ := w2 c om h0 h1 he; ⟨w, K, S, u, H, fun J t S' oJ ht M s => g J t S' oJ ht M s s⟩
example : ∀ (c : Par) (om : ℝ), 0 < om → om ≤ 1 / 1000 → c.eps ≤ 1 → ∃ (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space), Held c om w K S u ∧
  ∀ (J : Set ℝ) (t : ℝ) (S' : Story 5), IsOpen J → t ∈ J → LCC13.Motion w K J (2 * Real.pi) S' → (∀ e, e 0 = t → S'.h e = S.h e) → Pace (2 * Real.pi) t S S' → Told w t S S' ∧ Moves K t S S' := fun c om h0 h1 he =>
  let ⟨w, K, S, u, H, g⟩ := w2 c om h0 h1 he; ⟨w, K, S, u, H, fun J t S' oJ ht M s p => g J t S' oJ ht M s p⟩
example : ∀ (c : Par) (om : ℝ), 0 < om → om ≤ 1 / 1000 → c.eps ≤ 1 → ∃ (w : Law) (K : Fin 5 → Kind) (S : Story 5) (u : Fin 5 → Space), Held c om w K S u ∧
  ∀ (J : Set ℝ) (t t' : ℝ) (S' : Story 5), IsOpen J → t ∈ J → t' ∈ J → LCC13.Motion w K J (2 * Real.pi) S' → Same t S S' → Pace (2 * Real.pi) t S S' → Told w t' S S' ∧ Moves K t' S S' := fun c om h0 h1 he =>
  let ⟨w, K, S, u, H, g⟩ := w2 c om h0 h1 he; ⟨w, K, S, u, H, fun J t _ S' oJ ht _ M s p => g J t S' oJ ht M s p⟩
-- W3: Lambda of any sign; slices whose spreading changes; no acting push asked; the power 1 read off from the power 2/3; a mean charge of any sign; other moments
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → LCC13.Motion w K J A S → (∀ e, e 0 = t → D 0 S.grow e = 0) →
  (∃ e, e 0 = t ∧ Acts w S e) → ∀ e, e 0 = t → 2 * w.thr (S.F.mu e) < 3 * (S.F.mu e * deriv w.thr (S.F.mu e)) := fun k w K J A t S oJ ht hA hK M st => (w3 k w K J A t S oJ ht hA hK M st le_rfl).1
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → LCC13.Motion w K J A S → w.Lam ≤ 0 →
  (∃ e, e 0 = t ∧ Acts w S e) → ∀ e, e 0 = t → 2 * w.thr (S.F.mu e) < 3 * (S.F.mu e * deriv w.thr (S.F.mu e)) := fun k w K J A t S oJ ht hA hK M L0 => (w3 k w K J A t S oJ ht hA hK M (fun e _ => D_num 0 0 e) L0).1
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → LCC13.Motion w K J A S → (∀ e, e 0 = t → D 0 S.grow e = 0) → w.Lam ≤ 0 →
  ∀ e, e 0 = t → 2 * w.thr (S.F.mu e) < 3 * (S.F.mu e * deriv w.thr (S.F.mu e)) := fun k w K J A t S oJ ht hA hK M st L0 e he => (w3 k w K J A t S oJ ht hA hK M st L0).1 ⟨e, he, he⟩ e he
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → LCC13.Motion w K J A S → (∀ e, e 0 = t → D 0 S.grow e = 0) → w.Lam ≤ 0 →
  (∃ e, e 0 = t ∧ Acts w S e) → ∀ e, e 0 = t → w.thr (S.F.mu e) < S.F.mu e * deriv w.thr (S.F.mu e) := fun k w K J A t S oJ ht hA hK M st L0 => (w3 k w K J A t S oJ ht hA hK M st L0).1
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → LCC13.Motion w K J A S → (∀ e, e 0 = t → D 0 S.grow e = 0) → w.Lam ≤ 0 →
  ∀ a b : ℝ, 0 ≤ a → 0 ≤ b → (∀ m, 0 < m → w.thr m ^ 2 = a + b * m) → ∀ e, e 0 = t → ¬Acts w S e := fun k w K J A t S oJ ht hA hK M st L0 a b a0 b0 rule e he => (w3 k w K J A t S oJ ht hA hK M st L0).2 a b a0 b0 rule (fun _ => rule _) e he
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → LCC13.Motion w K J A S → (∀ e, e 0 = t → D 0 S.grow e = 0) → w.Lam ≤ 0 →
  ∀ a b : ℝ, 0 ≤ a → 0 ≤ b → (∀ m, 0 < m → w.thr m ^ 2 = a + b * m) → (∀ e, e 0 = t → 0 < S.F.mu e) → ∀ e, ¬Acts w S e := fun k w K J A t S oJ ht hA hK M st L0 a b a0 b0 rule pos e => (w3 k w K J A t S oJ ht hA hK M st L0).2 a b a0 b0 rule pos e
-- beside the frozen text: sheets that do not rest; Lambda without matter or push; rest mass or W counted twice; the push acting where the rest mass is
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (A : ℝ) (S : Story k), 0 < A → Stuff K A → LCC13.Motion w K univ A S → Price w K A S := fun k w K A S hA hK M => flat_price k w K A S (fun _ => 0) hA hK M M
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (A : ℝ) (S : Story k), Price w K A S → w.Lam < 0 := fun _ _ _ _ _ P => P.below
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (A : ℝ) (S : Story k), Price w K A S → ∀ t, w.thr (charge K A t S) * (2 * ∑ j, Sum A t (fun e => (K j).M (place e) * S.N e) + Sum A t (fun e => S.root e * S.N e * (S.H w e + S.W w e))) ≤ charge K A t S * deriv w.thr (charge K A t S) * Sum A t (fun e => S.root e * S.N e * S.H w e) := fun _ _ _ _ _ P => P.how
example : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (A : ℝ) (S : Story k), Price w K A S → ∀ j x, 0 < (K j).M x → Acts w S (Fin.cons 0 x) := fun _ _ _ _ _ P j x h => P.push ⟨j, x, h⟩
theorem hole : W1 := sorry
theorem hole2 : ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (A : ℝ) (S : Story k), Price w K A S := sorry
end LCC21
#print axioms LCC21.hole
#print axioms LCC21.hole2
