import LCC25_ContinuousCurve

/-! LCC25, part 22: a satellite whose cold part is only partly calm. Broken charge is pulled, not pushed, and
is no source of the flux. Then the loss goes with the calm part alone. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology

/-- **The bookkeeping with a broken part.** `q` is the whole cold mass, `c` the calm part of it, `N` the
whole push, which takes the host's pull off the calm part and no more. -/
theorem falls_partly {g0 N : V} {m q c : ℝ} (hm : 0 < m) (hq : 0 < q) (F : V) (push : ∀ i, N i = -(g0 i * c)) :
    ((fun i => (m * g0 i + F i) / m) = (fun i => (q * g0 i + N i - F i) / q) ↔
        ∀ i, F i / m = -(g0 i * (c / (m + q)))) ∧
      (len F / m < len g0 * (c / (m + q)) →
        (fun i => (m * g0 i + F i) / m) ≠ fun i => (q * g0 i + N i - F i) / q) ∧
      ((fun i => (m * g0 i + F i) / m) = (fun i => (q * g0 i + N i - F i) / q) →
        ∀ i, (m * g0 i + F i) / m = g0 i * (1 - c / (m + q))) ∧
      ∀ i, m * ((m * g0 i + F i) / m) + q * ((q * g0 i + N i - F i) / q) = (m + (q - c)) * g0 i := by
  have hmq : 0 < m + q := by positivity
  have h1 (i : Fin 3) : (m * g0 i + F i) / m = (q * g0 i + N i - F i) / q ↔ F i / m = -(g0 i * (c / (m + q))) := by
    rw [push i]
    field_simp
    constructor <;> intro h <;> linarith
  have h2 : (fun i => (m * g0 i + F i) / m) = (fun i => (q * g0 i + N i - F i) / q) ↔
      ∀ i, F i / m = -(g0 i * (c / (m + q))) := by
    rw [funext_iff]; exact forall_congr' h1
  refine ⟨h2, fun hlt heq => ?_, fun heq i => ?_, fun i => ?_⟩
  · have h3 : F = fun i => (-(m * (c / (m + q)))) * g0 i := by
      funext i
      have := h2.1 heq i
      rw [div_eq_iff hm.ne'] at this
      rw [this]; ring
    rw [h3, len_mul, abs_neg, abs_mul, abs_of_pos hm] at hlt
    have h4 : m * |c / (m + q)| * len g0 / m = len g0 * |c / (m + q)| := by field_simp
    rw [h4] at hlt
    exact absurd hlt (not_lt.2 (mul_le_mul_of_nonneg_left (le_abs_self _) (len_nonneg g0)))
  · have := h2.1 heq i
    rw [add_div, this]
    field_simp; ring
  · rw [push i]; field_simp; ring

/-- **T4 with a broken part, for every continuous curve.** `q` is the whole cold mass of the satellite and
`c = ∫ ρ` the calm part of it. Stars and cold part fall alike exactly if `F/m = -g0 c/(m+q)`; they part if
the cold part pulls less; if they fall alike, they lose the share `c/(m+q)` of the host's pull; and the
whole satellite is pulled as if its calm part had no weight. -/
theorem no_shared_push_partly_calm (g0 : V) :
    ∀ E : ℝ → ℝ, Continuous E → E 0 = 0 → ∀ (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ),
      PushFields E P ρ P0 K → (∀ i, g0 i + pushAlong E P0 i = 0) →
      ∀ (m q : ℝ) (F : V), 0 < m → 0 < q →
        let c := ∫ x, ρ x
        let stars : V := fun i => (m * g0 i + F i) / m
        let cold : V := fun i => (q * g0 i + (∫ x, ρ x * pushAlong E (P x) i) - F i) / q
        (stars = cold ↔ ∀ i, F i / m = -(g0 i * (c / (m + q)))) ∧
        (len F / m < len g0 * (c / (m + q)) → stars ≠ cold) ∧
        (stars = cold → ∀ i, stars i = g0 i * (1 - c / (m + q))) ∧
        ∀ i, m * stars i + q * cold i = (m + (q - c)) * g0 i := by
  intro E hE h0 P ρ P0 K h rest m q F hm hq
  have net (i : Fin 3) : ∫ x, ρ x * pushAlong E (P x) i = -(g0 i * ∫ x, ρ x) := by
    have h1 := (net_push_kinks (h.kink hE h0) i).2
    rw [push_curveEnergy hE h0, (contDiff_curveEnergy hE h0).2] at h1
    have h2 : E (len P0) * (P0 i / len P0) = -g0 i := by
      have := rest i; unfold pushAlong at this; linarith
    rw [h1, h2]; ring
  exact falls_partly (N := fun i => ∫ x, ρ x * pushAlong E (P x) i) hm hq F net

/-- the same for every energy of the class of T3 -/
theorem no_shared_push_partly_calm_any_energy {g0 : V} {Ψ : V → ℝ} {U : Set V} {P : V → V} {ρ : V → ℝ} {P0 : V}
    {K : ℝ} (h : Setting Ψ U P ρ P0 K) (rest : ∀ i, g0 i + D i Ψ P0 = 0) {m q : ℝ} (F : V) (hm : 0 < m) (hq : 0 < q) :
    let c := ∫ x, ρ x
    let stars : V := fun i => (m * g0 i + F i) / m
    let cold : V := fun i => (q * g0 i + (∫ x, ρ x * push Ψ P x i) - F i) / q
    (stars = cold ↔ ∀ i, F i / m = -(g0 i * (c / (m + q)))) ∧
    (len F / m < len g0 * (c / (m + q)) → stars ≠ cold) ∧
    (stars = cold → ∀ i, stars i = g0 i * (1 - c / (m + q))) ∧
    ∀ i, m * stars i + q * cold i = (m + (q - c)) * g0 i :=
  falls_partly (N := fun i => ∫ x, ρ x * push Ψ P x i) hm hq F fun i => by
    have h2 : D i Ψ P0 = -g0 i := by linarith [rest i]
    rw [net_push h i, h2]; ring

end LCC25
#print axioms LCC25.falls_partly
#print axioms LCC25.no_shared_push_partly_calm
#print axioms LCC25.no_shared_push_partly_calm_any_energy
