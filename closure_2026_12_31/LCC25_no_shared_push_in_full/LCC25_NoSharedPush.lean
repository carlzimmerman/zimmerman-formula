import LCC25_NetPush

/-! LCC25, part 5: the host at rest. Its pull and its push on the satellite's cold part cancel, for
every energy of the push; its stars feel the whole pull. -/
namespace LCC25
open Finset MeasureTheory Set

/-- Euclid's length of a triple -/
noncomputable def len (v : V) : ℝ := √(∑ i, v i ^ 2)

theorem len_mul (c : ℝ) (v : V) : len (fun i => c * v i) = |c| * len v := by
  unfold len
  simp only [mul_pow, ← mul_sum]
  rw [Real.sqrt_mul (sq_nonneg c), Real.sqrt_sq_eq_abs]

/-! ### Algebra, copied from `von_neumann_push/lean/VN5.lean` -/

/-- (VN5) Stars `m` feel `g`, the cold part `q` feels nothing, `F` is their mutual pull. They move
together exactly if `F / m = g q/(m+q)`. -/
theorem together_iff {m q g F : ℝ} (hm : 0 < m) (hq : 0 < q) :
    g - F / m = F / q ↔ F / m = g * (q / (m + q)) := by
  have : m + q ≠ 0 := by positivity
  field_simp; constructor <;> intro h <;> linarith

/-- (VN5) On the threshold (`G = D0`), inside the host's edge (`g ≥ D0/(1-D0)`, units of a0): the limit
of `together_iff` is not reached as soon as cold over stars exceeds `(1-D0)/D0`. -/
theorem threshold_limit {m q g D0 : ℝ} (h0 : 0 < D0) (h1 : D0 < 1) (hm : 0 < m) (hq : 0 < q)
    (hg : D0 / (1 - D0) ≤ g) (hx : (1 - D0) * m < D0 * q) : D0 < g * (q / (m + q)) := by
  refine lt_of_lt_of_le ?_ (mul_le_mul_of_nonneg_right hg (by positivity))
  have h2 : 0 < 1 - D0 := by linarith
  rw [div_mul_div_comm, lt_div_iff₀ (by positivity)]
  nlinarith [mul_pos h0 (sub_pos.2 hx)]

/-! ### From the net push to the fall of stars and cold part -/

/-- **The bookkeeping.** `N` is the whole force of the host (pull and push) on the cold part `q`. If it
is nil, then whatever the pull `F` of the cold part on the stars `m` (and `-F` back): stars and cold
part fall alike only if that pull is exactly `-g0 q/(m+q)` per unit of star mass; if it is weaker they
part; if they fall alike, they fall with `g0 m/(m+q)`; and the satellite as a whole is pulled as if only
its stars had weight. -/
theorem falls {g0 N : V} {m q : ℝ} (hm : 0 < m) (hq : 0 < q) (F : V) (nil : ∀ i, N i = 0) :
    ((fun i => (m * g0 i + F i) / m) = (fun i => (N i - F i) / q) ↔
        ∀ i, F i / m = -(g0 i * (q / (m + q)))) ∧
      (len F / m < len g0 * (q / (m + q)) →
        (fun i => (m * g0 i + F i) / m) ≠ fun i => (N i - F i) / q) ∧
      ((fun i => (m * g0 i + F i) / m) = (fun i => (N i - F i) / q) →
        ∀ i, (m * g0 i + F i) / m = g0 i * (m / (m + q))) ∧
      ∀ i, m * ((m * g0 i + F i) / m) + q * ((N i - F i) / q) = m * g0 i := by
  have hmq : 0 < m + q := by positivity
  have h1 (i : Fin 3) : (m * g0 i + F i) / m = (N i - F i) / q ↔ F i / m = -(g0 i * (q / (m + q))) := by
    have h := together_iff (g := g0 i) (F := -F i) hm hq
    rw [nil i, zero_sub]
    have e1 : (m * g0 i + F i) / m = g0 i - -F i / m := by field_simp; ring
    rw [e1, h, neg_div, neg_eq_iff_eq_neg]
  have h2 : (fun i => (m * g0 i + F i) / m) = (fun i => (N i - F i) / q) ↔
      ∀ i, F i / m = -(g0 i * (q / (m + q))) := by
    rw [funext_iff]; exact forall_congr' h1
  refine ⟨h2, fun hlt heq => ?_, fun heq i => ?_, fun i => ?_⟩
  · have h3 : F = fun i => (-(m * (q / (m + q)))) * g0 i := by
      funext i
      have := h2.1 heq i
      rw [div_eq_iff hm.ne'] at this
      rw [this]; ring
    rw [h3, len_mul, abs_neg, abs_of_pos (by positivity)] at hlt
    have h4 : m * (q / (m + q)) * len g0 / m = len g0 * (q / (m + q)) := by field_simp
    rw [h4] at hlt
    exact lt_irrefl _ hlt
  · have := h2.1 heq i
    rw [add_div, this]
    field_simp; ring
  · rw [nil i]; field_simp; ring

/-- **T4, no shared push.** For EVERY energy `Ψ` of the class, every host's flux `P0` and every satellite
with calm charge `ρ` in it (`Setting`): if the host is at rest there, so that its pull `g0` and its push
`grad Ψ (P0)` add up to nothing, then

1. the host's pull and the push on the satellite's cold part add up to nothing;

and with stars of mass `m`, pulled by the host with `m g0`, and any pull `F` of the cold part on the
stars (`-F` on the cold part; the cold part's pull on itself adds up to nothing):

2. stars and cold part fall alike exactly if `F/m = -g0 q/(m+q)`;
3. if the cold part pulls the stars with less than `|g0| q/(m+q)` per unit of mass, they part;
4. if they fall alike, they fall with `g0 m/(m+q)` and no more;
5. in any case the force on the whole satellite is `m g0`: only its stars have weight. -/
theorem no_shared_push (g0 : V) :
    ∀ (Ψ : V → ℝ) (U : Set V) (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ),
      Setting Ψ U P ρ P0 K → 0 < ∫ x, ρ x → (∀ i, g0 i + D i Ψ P0 = 0) →
      (∀ i, ∫ x, ρ x * (g0 i + push Ψ P x i) = 0) ∧
      ∀ (m : ℝ) (F : V), 0 < m →
        let q := ∫ x, ρ x
        let stars : V := fun i => (m * g0 i + F i) / m
        let cold : V := fun i => ((∫ x, ρ x * (g0 i + push Ψ P x i)) - F i) / q
        (stars = cold ↔ ∀ i, F i / m = -(g0 i * (q / (m + q)))) ∧
        (len F / m < len g0 * (q / (m + q)) → stars ≠ cold) ∧
        (stars = cold → ∀ i, stars i = g0 i * (m / (m + q))) ∧
        ∀ i, m * stars i + q * cold i = m * g0 i := by
  intro Ψ U P ρ P0 K h hq rest
  have nil (i : Fin 3) : ∫ x, ρ x * (g0 i + push Ψ P x i) = 0 := by
    have h1 : ∫ x, ρ x * (g0 i + push Ψ P x i) = (∫ x, ρ x * g0 i) + ∫ x, ρ x * push Ψ P x i := by
      rw [← integral_add (h.charge.mul_const _) (h.integrable_push i)]
      exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
    rw [h1, net_push h i, integral_mul_const]
    linear_combination (∫ x, ρ x) * rest i
  exact ⟨nil, fun m F hm => falls (N := fun i => ∫ x, ρ x * (g0 i + push Ψ P x i)) hm hq F nil⟩

/-- **On the threshold** (VN5's last step, now for the whole fields; units of a0). If the host's pull is
at least `D0/(1-D0)`, as inside its edge, and the satellite's cold part pulls its stars with at most
`D0`, as a body that rests on the threshold does, then stars and cold part part as soon as cold over
stars exceeds `(1-D0)/D0`. -/
theorem no_shared_push_on_the_threshold {g0 : V} {Ψ : V → ℝ} {U : Set V} {P : V → V} {ρ : V → ℝ} {P0 : V}
    {K : ℝ} (h : Setting Ψ U P ρ P0 K) (hq : 0 < ∫ x, ρ x) (rest : ∀ i, g0 i + D i Ψ P0 = 0)
    {m D0 : ℝ} (hm : 0 < m) (h0 : 0 < D0) (h1 : D0 < 1) (host : D0 / (1 - D0) ≤ len g0) {F : V}
    (own : len F / m ≤ D0) (cold : (1 - D0) * m < D0 * ∫ x, ρ x) :
    (fun i => (m * g0 i + F i) / m) ≠ fun i => ((∫ x, ρ x * (g0 i + push Ψ P x i)) - F i) / ∫ x, ρ x :=
  ((no_shared_push g0 Ψ U P ρ P0 K h hq rest).2 m F hm).2.1
    (own.trans_lt (threshold_limit h0 h1 hm hq host cold))

end LCC25
#print axioms LCC25.len_mul
#print axioms LCC25.together_iff
#print axioms LCC25.threshold_limit
#print axioms LCC25.falls
#print axioms LCC25.no_shared_push
#print axioms LCC25.no_shared_push_on_the_threshold
