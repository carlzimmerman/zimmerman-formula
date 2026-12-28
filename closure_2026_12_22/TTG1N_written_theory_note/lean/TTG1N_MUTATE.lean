import Mathlib

/-! Altered twin of `TTG1N.lean`. The supporting part is unchanged and compiles. The four theorems `m1` to `m4` at the end are false
(proved false in `TTG1N.lean`, `m1_false` to `m4_false`); each keeps the proof of the true statement, and each must fail. -/

namespace TTG1N
open Set

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- potential felt by ordinary matter at point `i`: partial derivative of the energy in `b i`, densities taken from `S` -/
noncomputable def phiB (S : Set ℝ) (E : (ι → ℝ) → (ι → ℝ) → ℝ) (i : ι) (b c : ι → ℝ) : ℝ :=
  derivWithin (fun x => E (Function.update b i x) c) S (b i)

/-- potential felt by the cold component at point `i`: partial derivative of the energy in `c i`, densities taken from `S` -/
noncomputable def phiC (S : Set ℝ) (E : (ι → ℝ) → (ι → ℝ) → ℝ) (i : ι) (b c : ι → ℝ) : ℝ :=
  derivWithin (fun x => E b (Function.update c i x)) S (c i)

/-- pairs of densities with every value in `S` -/
def Dom (ι : Type*) (S : Set ℝ) : Set ((ι → ℝ) × (ι → ℝ)) := {q | (∀ i, q.1 i ∈ S) ∧ ∀ i, q.2 i ∈ S}

/-- what the proofs use of the allowed values `S`; true for all numbers and for the numbers `>= 0` -/
structure Good (S : Set ℝ) : Prop where
  conv : Convex ℝ S
  zero : (0 : ℝ) ∈ S
  add : ∀ x ∈ S, ∀ y ∈ S, x + y ∈ S
  uniq : UniqueDiffOn ℝ S

theorem good_nonneg : Good (Ici (0 : ℝ)) :=
  ⟨convex_Ici 0, by simp, fun x hx y hy => by simp only [mem_Ici] at *; linarith, uniqueDiffOn_Ici 0⟩

theorem good_all : Good (univ : Set ℝ) := ⟨convex_univ, mem_univ _, fun _ _ _ _ => mem_univ _, uniqueDiffOn_univ⟩

omit [Fintype ι] in
theorem update_mem {S : Set ℝ} {b : ι → ℝ} (hb : ∀ i, b i ∈ S) (i : ι) {x : ℝ} (hx : x ∈ S) : ∀ j, Function.update b i x j ∈ S := by
  intro j
  by_cases h : j = i
  · subst h; simpa using hx
  · simpa [Function.update_of_ne h] using hb j

theorem hasB {S : Set ℝ} {E : (ι → ℝ) → (ι → ℝ) → ℝ} {b c : ι → ℝ} {L : (ι → ℝ) × (ι → ℝ) →L[ℝ] ℝ}
    (hb : ∀ i, b i ∈ S) (hc : ∀ i, c i ∈ S) (hL : HasFDerivWithinAt (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) L (Dom ι S) (b, c)) (i : ι) :
    HasDerivWithinAt (fun x => E (Function.update b i x) c) (L (Pi.single i 1, 0)) S (b i) := by
  have hg : HasDerivWithinAt (fun x => (Function.update b i x, c)) ((Pi.single i 1 : ι → ℝ), (0 : ι → ℝ)) S (b i) :=
    ((hasDerivAt_update b i (b i)).prodMk (hasDerivAt_const (b i) c)).hasDerivWithinAt
  have hL' : HasFDerivWithinAt (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) L (Dom ι S) (Function.update b i (b i), c) := by
    rwa [Function.update_eq_self]
  have hm : MapsTo (fun x => (Function.update b i x, c)) S (Dom ι S) := fun x hx => ⟨update_mem hb i hx, hc⟩
  exact hL'.comp_hasDerivWithinAt (b i) hg hm

theorem hasC {S : Set ℝ} {E : (ι → ℝ) → (ι → ℝ) → ℝ} {b c : ι → ℝ} {L : (ι → ℝ) × (ι → ℝ) →L[ℝ] ℝ}
    (hb : ∀ i, b i ∈ S) (hc : ∀ i, c i ∈ S) (hL : HasFDerivWithinAt (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) L (Dom ι S) (b, c)) (i : ι) :
    HasDerivWithinAt (fun x => E b (Function.update c i x)) (L (0, Pi.single i 1)) S (c i) := by
  have hg : HasDerivWithinAt (fun x => (b, Function.update c i x)) ((0 : ι → ℝ), (Pi.single i 1 : ι → ℝ)) S (c i) :=
    ((hasDerivAt_const (c i) b).prodMk (hasDerivAt_update c i (c i))).hasDerivWithinAt
  have hL' : HasFDerivWithinAt (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) L (Dom ι S) (b, Function.update c i (c i)) := by
    rwa [Function.update_eq_self]
  have hm : MapsTo (fun x => (b, Function.update c i x)) S (Dom ι S) := fun x hx => ⟨hb, update_mem hc i hx⟩
  exact hL'.comp_hasDerivWithinAt (c i) hg hm

/-- a linear map on pairs, written out point by point -/
theorem split (L : (ι → ℝ) × (ι → ℝ) →L[ℝ] ℝ) (u v : ι → ℝ) :
    L (u, v) = ∑ i, u i * L (Pi.single i 1, 0) + ∑ i, v i * L (0, Pi.single i 1) := by
  have hs : ∀ w : ι → ℝ, w = ∑ i, w i • (Pi.single i 1 : ι → ℝ) := by
    intro w; ext j; simp [Finset.sum_apply, Pi.single_apply]
  have h1 : L (u, 0) = ∑ i, u i * L (Pi.single i 1, 0) := by
    have h := map_sum (L.comp (ContinuousLinearMap.inl ℝ (ι → ℝ) (ι → ℝ))) (fun i => u i • (Pi.single i 1 : ι → ℝ)) Finset.univ
    rw [← hs u] at h
    simpa only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply, map_smul, smul_eq_mul] using h
  have h2 : L (0, v) = ∑ i, v i * L (0, Pi.single i 1) := by
    have h := map_sum (L.comp (ContinuousLinearMap.inr ℝ (ι → ℝ) (ι → ℝ))) (fun i => v i • (Pi.single i 1 : ι → ℝ)) Finset.univ
    rw [← hs v] at h
    simpa only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inr_apply, map_smul, smul_eq_mul] using h
  rw [← h1, ← h2, ← map_add]; simp

/-- how the energy changes along a straight path of densities: each change times its own potential, summed -/
theorem along {S : Set ℝ} (hS : Good S) {E : (ι → ℝ) → (ι → ℝ) → ℝ}
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) (Dom ι S)) (p q u v : ι → ℝ)
    (hp : ∀ t ∈ Icc (0 : ℝ) 1, (∀ i, (p + t • u) i ∈ S) ∧ ∀ i, (q + t • v) i ∈ S) (t : ℝ) (ht : t ∈ Icc (0 : ℝ) 1) :
    HasDerivWithinAt (fun t : ℝ => E (p + t • u) (q + t • v))
      (∑ i, u i * phiB S E i (p + t • u) (q + t • v) + ∑ i, v i * phiC S E i (p + t • u) (q + t • v)) (Icc 0 1) t := by
  obtain ⟨hb, hc⟩ := hp t ht
  have hL := (hE (p + t • u, q + t • v) ⟨hb, hc⟩).hasFDerivWithinAt
  have eB : ∀ i, phiB S E i (p + t • u) (q + t • v) = _ := fun i => (hasB hb hc hL i).derivWithin (hS.uniq _ (hb i))
  have eC : ∀ i, phiC S E i (p + t • u) (q + t • v) = _ := fun i => (hasC hb hc hL i).derivWithin (hS.uniq _ (hc i))
  simp only [eB, eC]
  rw [← split]
  have hline : ∀ a w : ι → ℝ, HasDerivAt (fun t : ℝ => a + t • w) w t := by
    intro a w; simpa using ((hasDerivAt_id t).smul_const w).const_add a
  exact hL.comp_hasDerivWithinAt t ((hline p u).prodMk (hline q v)).hasDerivWithinAt (fun s hs => hp s hs)

/-- A, general `S`: the energy depends on the sum only -/
theorem energy_sum {S : Set ℝ} (hS : Good S) {E : (ι → ℝ) → (ι → ℝ) → ℝ}
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) (Dom ι S))
    (same : ∀ i b c, (∀ j, b j ∈ S) → (∀ j, c j ∈ S) → phiB S E i b c = phiC S E i b c)
    (b c : ι → ℝ) (hb : ∀ j, b j ∈ S) (hc : ∀ j, c j ∈ S) : E b c = E 0 (b + c) := by
  have hp : ∀ t ∈ Icc (0 : ℝ) 1, (∀ i, (b + t • (-b)) i ∈ S) ∧ ∀ i, (c + t • b) i ∈ S := by
    intro t ht
    have hsc : ∀ s ∈ Icc (0 : ℝ) 1, ∀ i, s * b i ∈ S := fun s hs i => by
      simpa using hS.conv.smul_mem_of_zero_mem hS.zero (hb i) hs
    refine ⟨fun i => ?_, fun i => ?_⟩
    · have h := hsc (1 - t) ⟨by linarith [ht.2], by linarith [ht.1]⟩ i
      have e : (b + t • (-b)) i = (1 - t) * b i := by simp; ring
      rwa [e]
    · simpa using hS.add _ (hc i) _ (hsc t ht i)
  have hd : ∀ t ∈ Icc (0 : ℝ) 1, HasDerivWithinAt (fun t : ℝ => E (b + t • (-b)) (c + t • b)) 0 (Icc 0 1) t := by
    intro t ht
    have h := along hS hE b c (-b) b hp t ht
    have e0 : ∑ i, (-b) i * phiB S E i (b + t • (-b)) (c + t • b) + ∑ i, b i * phiC S E i (b + t • (-b)) (c + t • b) = 0 := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_eq_zero fun i _ => ?_
      rw [same i _ _ (hp t ht).1 (hp t ht).2, Pi.neg_apply]; ring
    rwa [e0] at h
  have h := constant_of_derivWithin_zero (fun t ht => (hd t ht).differentiableWithinAt)
    (fun t ht => (hd t (Ico_subset_Icc_self ht)).derivWithin (uniqueDiffOn_Icc zero_lt_one t (Ico_subset_Icc_self ht)))
    1 (right_mem_Icc.mpr zero_le_one)
  simp only [one_smul, zero_smul, add_zero, add_neg_cancel] at h
  rw [← h, add_comm c b]

/-- A, general `S`: the common potential depends on the sum only -/
theorem potential_sum {S : Set ℝ} (hS : Good S) {E : (ι → ℝ) → (ι → ℝ) → ℝ}
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) (Dom ι S))
    (same : ∀ i b c, (∀ j, b j ∈ S) → (∀ j, c j ∈ S) → phiB S E i b c = phiC S E i b c)
    (i : ι) (b c : ι → ℝ) (hb : ∀ j, b j ∈ S) (hc : ∀ j, c j ∈ S) : phiC S E i b c = phiC S E i 0 (b + c) := by
  have h0 : ∀ j, (0 : ι → ℝ) j ∈ S := fun _ => hS.zero
  have hbc : ∀ j, (b + c) j ∈ S := fun j => hS.add _ (hb j) _ (hc j)
  have h1 := hasC h0 hbc (hE (0, b + c) ⟨h0, hbc⟩).hasFDerivWithinAt i
  have e1 : phiC S E i 0 (b + c) = _ := h1.derivWithin (hS.uniq _ (hbc i))
  rw [e1]
  have hsh : HasDerivWithinAt (fun x : ℝ => b i + x) 1 S (c i) := ((hasDerivAt_id (c i)).const_add (b i)).hasDerivWithinAt
  have h2 := HasDerivWithinAt.comp (c i) h1 hsh (fun x hx => hS.add _ (hb i) _ hx)
  rw [mul_one] at h2
  refine HasDerivWithinAt.derivWithin (h2.congr_of_mem ?_ (hc i)) (hS.uniq _ (hc i))
  intro x hx
  have e : Function.update (b + c) i (b i + x) = b + Function.update c i x := by
    ext j
    by_cases h : j = i
    · subst h; simp
    · simp [Function.update_of_ne h]
  have g := energy_sum hS hE same b _ hb (update_mem hc i hx)
  rw [← e] at g
  exact g

/-- C, general `S` -/
theorem cold_feels {S : Set ℝ} (hS : Good S) {E : (ι → ℝ) → (ι → ℝ) → ℝ}
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) (Dom ι S)) (K : ι → ι → ℝ) (P : ι → (ι → ℝ) → ℝ)
    (sym : ∀ i j, K i j = K j i)
    (ord : ∀ i b c, (∀ j, b j ∈ S) → (∀ j, c j ∈ S) → phiB S E i b c = ∑ j, K i j * (b j + c j) + P i b)
    (i : ι) (b c : ι → ℝ) (hb : ∀ j, b j ∈ S) (hc : ∀ j, c j ∈ S) : phiC S E i b c = ∑ j, K i j * b j + phiC S E i 0 c := by
  have h0 : ∀ j, (0 : ι → ℝ) j ∈ S := fun _ => hS.zero
  -- the energy of the pair, minus its value without ordinary matter, is the plain attraction plus something free of `c`
  have key : ∀ y : ι → ℝ, (∀ j, y j ∈ S) → E b y = E 0 y + ∑ k, b k * ∑ j, K k j * y j + (E b 0 - E 0 0) := by
    intro y hy
    have hp : ∀ z : ι → ℝ, (∀ j, z j ∈ S) → ∀ t ∈ Icc (0 : ℝ) 1, (∀ i, ((0 : ι → ℝ) + t • b) i ∈ S) ∧ ∀ i, (z + t • (0 : ι → ℝ)) i ∈ S := by
      intro z hz t ht
      refine ⟨fun i => ?_, fun i => by simpa using hz i⟩
      simpa using hS.conv.smul_mem_of_zero_mem hS.zero (hb i) ht
    have hd : ∀ t ∈ Icc (0 : ℝ) 1, HasDerivWithinAt (fun t : ℝ => E (0 + t • b) (y + t • (0 : ι → ℝ)) - E (0 + t • b) (0 + t • (0 : ι → ℝ))
        - t * ∑ k, b k * ∑ j, K k j * y j) 0 (Icc 0 1) t := by
      intro t ht
      have h := ((along hS hE 0 y b 0 (hp y hy) t ht).sub (along hS hE 0 0 b 0 (hp 0 h0) t ht)).sub
        (((hasDerivAt_id t).mul_const (∑ k, b k * ∑ j, K k j * y j)).hasDerivWithinAt)
      refine h.congr_deriv ?_
      have eq1 : ∀ k, phiB S E k (0 + t • b) (y + t • (0 : ι → ℝ)) = phiB S E k (0 + t • b) (0 + t • (0 : ι → ℝ)) + ∑ j, K k j * y j := by
        intro k
        rw [ord k _ _ (hp y hy t ht).1 (hp y hy t ht).2, ord k _ _ (hp 0 h0 t ht).1 (hp 0 h0 t ht).2]
        have : ∑ j, K k j * ((0 + t • b) j + (y + t • (0 : ι → ℝ)) j)
            = ∑ j, K k j * ((0 + t • b) j + ((0 : ι → ℝ) + t • (0 : ι → ℝ)) j) + ∑ j, K k j * y j := by
          rw [← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun j _ => ?_; simp; ring
        rw [this]; ring
      simp only [eq1, mul_add, Finset.sum_add_distrib, Pi.zero_apply, zero_mul, Finset.sum_const_zero, one_mul]
      ring
    have h := constant_of_derivWithin_zero (fun t ht => (hd t ht).differentiableWithinAt)
      (fun t ht => (hd t (Ico_subset_Icc_self ht)).derivWithin (uniqueDiffOn_Icc zero_lt_one t (Ico_subset_Icc_self ht)))
      1 (right_mem_Icc.mpr zero_le_one)
    simp only [one_smul, zero_smul, add_zero, zero_add, one_mul, zero_mul, sub_zero] at h
    linarith
  have h1 := hasC h0 hc (hE (0, c) ⟨h0, hc⟩).hasFDerivWithinAt i
  have e1 : phiC S E i 0 c = _ := h1.derivWithin (hS.uniq _ (hc i))
  have hlin : HasDerivWithinAt (fun x : ℝ => ∑ k, b k * ∑ j, K k j * Function.update c i x j) (∑ k, b k * K k i) S (c i) := by
    refine HasDerivAt.hasDerivWithinAt ?_
    refine HasDerivAt.fun_sum fun k _ => HasDerivAt.const_mul (b k) ?_
    have h := HasDerivAt.fun_sum (u := Finset.univ) (fun j _ => ((hasDerivAt_pi.mp (hasDerivAt_update c i (c i))) j).const_mul (K k j))
    refine h.congr_deriv ?_
    simp [Pi.single_apply]
  have h2 := (h1.add hlin).add_const (E b 0 - E 0 0)
  have h3 : phiC S E i b c = _ :=
    HasDerivWithinAt.derivWithin (h2.congr_of_mem (fun x hx => key _ (update_mem hc i hx)) (hc i)) (hS.uniq _ (hc i))
  rw [h3, e1, add_comm]
  congr 1
  exact Finset.sum_congr rfl fun k _ => by rw [sym i k, mul_comm]

/-! ## Densities zero or positive -/

/-- **A, densities >= 0.** One potential for both kinds: energy and potential depend on the sum of the densities only. -/
theorem wider_form_nonneg (E : (ι → ℝ) → (ι → ℝ) → ℝ)
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) {q | (∀ i, 0 ≤ q.1 i) ∧ ∀ i, 0 ≤ q.2 i})
    (same : ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiB (Ici 0) E i b c = phiC (Ici 0) E i b c) :
    ∃ (e : (ι → ℝ) → ℝ) (Φ : ι → (ι → ℝ) → ℝ), ∀ b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) →
      E b c = e (b + c) ∧ ∀ i, phiB (Ici 0) E i b c = Φ i (b + c) ∧ phiC (Ici 0) E i b c = Φ i (b + c) :=
  ⟨E 0, fun i => phiC (Ici 0) E i 0, fun b c hb hc => ⟨energy_sum good_nonneg hE same b c hb hc, fun i =>
    ⟨(same i b c hb hc).trans (potential_sum good_nonneg hE same i b c hb hc), potential_sum good_nonneg hE same i b c hb hc⟩⟩⟩

/-- **B, densities >= 0.** If that potential is `N (b + c) + P b`, then `P` is constant: no law read from ordinary matter only. -/
theorem no_law_nonneg (E : (ι → ℝ) → (ι → ℝ) → ℝ) (N P : (ι → ℝ) → ι → ℝ)
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) {q | (∀ i, 0 ≤ q.1 i) ∧ ∀ i, 0 ≤ q.2 i})
    (same : ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiB (Ici 0) E i b c = phiC (Ici 0) E i b c)
    (ord : ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiB (Ici 0) E i b c = N (b + c) i + P b i) :
    ∀ b, (∀ j, 0 ≤ b j) → P b = P 0 := by
  intro b hb
  obtain ⟨_, Φ, h⟩ := wider_form_nonneg E hE same
  have h0 : ∀ j, 0 ≤ (0 : ι → ℝ) j := fun _ => le_rfl
  funext i
  have h1 := ((h b 0 hb h0).2 i).1
  have h2 := ((h 0 b h0 hb).2 i).1
  rw [ord i b 0 hb h0] at h1
  rw [ord i 0 b h0 hb] at h2
  simp only [add_zero, zero_add] at h1 h2
  linarith

/-- **C, densities >= 0.** Proposition 1 on finitely many points: the cold component feels the plain pull of ordinary matter plus
something that does not depend on ordinary matter. -/
theorem prop1_nonneg (E : (ι → ℝ) → (ι → ℝ) → ℝ) (K : ι → ι → ℝ) (P : ι → (ι → ℝ) → ℝ)
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) {q | (∀ i, 0 ≤ q.1 i) ∧ ∀ i, 0 ≤ q.2 i})
    (sym : ∀ i j, K i j = K j i)
    (ord : ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiB (Ici 0) E i b c = ∑ j, K i j * (b j + c j) + P i b) :
    ∃ U : ι → (ι → ℝ) → ℝ, ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiC (Ici 0) E i b c = ∑ j, K i j * b j + U i c :=
  ⟨fun i => phiC (Ici 0) E i 0, fun i b c hb hc => cold_feels good_nonneg hE K P sym ord i b c hb hc⟩

/-! ## Altered statements -/

/-- M1: the assumption of one potential replaced by one that says nothing -/
theorem m1 (E : (ι → ℝ) → (ι → ℝ) → ℝ)
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) {q | (∀ i, 0 ≤ q.1 i) ∧ ∀ i, 0 ≤ q.2 i})
    (same : ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiB (Ici 0) E i b c = phiB (Ici 0) E i b c) :
    ∃ (e : (ι → ℝ) → ℝ) (Φ : ι → (ι → ℝ) → ℝ), ∀ b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) →
      E b c = e (b + c) ∧ ∀ i, phiB (Ici 0) E i b c = Φ i (b + c) ∧ phiC (Ici 0) E i b c = Φ i (b + c) :=
  ⟨E 0, fun i => phiC (Ici 0) E i 0, fun b c hb hc => ⟨energy_sum good_nonneg hE same b c hb hc, fun i =>
    ⟨(same i b c hb hc).trans (potential_sum good_nonneg hE same i b c hb hc), potential_sum good_nonneg hE same i b c hb hc⟩⟩⟩

/-- M2: `P` said to be zero, not only constant -/
theorem m2 (E : (ι → ℝ) → (ι → ℝ) → ℝ) (N P : (ι → ℝ) → ι → ℝ)
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) {q | (∀ i, 0 ≤ q.1 i) ∧ ∀ i, 0 ≤ q.2 i})
    (same : ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiB (Ici 0) E i b c = phiC (Ici 0) E i b c)
    (ord : ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiB (Ici 0) E i b c = N (b + c) i + P b i) :
    ∀ b, (∀ j, 0 ≤ b j) → P b = 0 := by
  intro b hb
  obtain ⟨_, Φ, h⟩ := wider_form_nonneg E hE same
  have h0 : ∀ j, 0 ≤ (0 : ι → ℝ) j := fun _ => le_rfl
  funext i
  have h1 := ((h b 0 hb h0).2 i).1
  have h2 := ((h 0 b h0 hb).2 i).1
  rw [ord i b 0 hb h0] at h1
  rw [ord i 0 b h0 hb] at h2
  simp only [add_zero, zero_add] at h1 h2
  linarith

/-- M3: symmetry of `K` replaced by one that says nothing -/
theorem m3 (E : (ι → ℝ) → (ι → ℝ) → ℝ) (K : ι → ι → ℝ) (P : ι → (ι → ℝ) → ℝ)
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) {q | (∀ i, 0 ≤ q.1 i) ∧ ∀ i, 0 ≤ q.2 i})
    (sym : ∀ i j, K i j = K i j)
    (ord : ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiB (Ici 0) E i b c = ∑ j, K i j * (b j + c j) + P i b) :
    ∃ U : ι → (ι → ℝ) → ℝ, ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiC (Ici 0) E i b c = ∑ j, K i j * b j + U i c :=
  ⟨fun i => phiC (Ici 0) E i 0, fun i b c hb hc => cold_feels good_nonneg hE K P sym ord i b c hb hc⟩

/-- M4: the cold component said to feel the law `P b` too -/
theorem m4 (E : (ι → ℝ) → (ι → ℝ) → ℝ) (K : ι → ι → ℝ) (P : ι → (ι → ℝ) → ℝ)
    (hE : DifferentiableOn ℝ (fun q : (ι → ℝ) × (ι → ℝ) => E q.1 q.2) {q | (∀ i, 0 ≤ q.1 i) ∧ ∀ i, 0 ≤ q.2 i})
    (sym : ∀ i j, K i j = K j i)
    (ord : ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiB (Ici 0) E i b c = ∑ j, K i j * (b j + c j) + P i b) :
    ∃ U : ι → (ι → ℝ) → ℝ, ∀ i b c, (∀ j, 0 ≤ b j) → (∀ j, 0 ≤ c j) → phiC (Ici 0) E i b c = ∑ j, K i j * b j + P i b + U i c :=
  ⟨fun i => phiC (Ici 0) E i 0, fun i b c hb hc => cold_feels good_nonneg hE K P sym ord i b c hb hc⟩

end TTG1N

#print axioms TTG1N.wider_form_nonneg
#print axioms TTG1N.no_law_nonneg
#print axioms TTG1N.prop1_nonneg
#print axioms TTG1N.m1
#print axioms TTG1N.m2
#print axioms TTG1N.m3
#print axioms TTG1N.m4
