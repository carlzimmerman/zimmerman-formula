import LCC5_Dues
import LCC5_TotalW
/-! W1. The equation of gravity waves, from the action; and waves and density ripples pass through each other. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {γ : Event → Fin 3 → Fin 3 → ℝ}

lemma tally_far {A B : Event → ℝ} {C : Fin 3 → Event → ℝ} {A0 B0 : Fin 3 → Event → ℝ} {C0 : Fin 3 → Fin 3 → Event → ℝ} {As Bs : Fin 3 → Fin 3 → Event → ℝ} {Cs : Fin 3 → Fin 3 → Fin 3 → Event → ℝ}
    {H : Event → Tab} (hH : ∀ i j, Bump T fun e => H e i j) {e : Event} (he : e 0 ∉ T) : tally A B C A0 B0 C0 As Bs Cs H e = 0 ∧ ∀ᶠ z in 𝓝 e, H z = 0 := by
  have n : ∀ i j, e ∉ tsupport fun e => H e i j := fun i j z => he ((hH i j).2.2 e z)
  have z : ∀ i j {α β0 : Event → ℝ} {β : Fin 3 → Event → ℝ}, pays α β0 β (fun e => H e i j) e = 0 := fun i j α β0 β => by
    simp [pays, bump_D (hH i j) (n i j), image_eq_zero_of_notMem_tsupport (f := fun e => H e i j) (n i j)]
  refine ⟨by simp only [tally, z, Finset.sum_const_zero, add_zero], ?_⟩
  have : ∀ i j, ∀ᶠ z in 𝓝 e, H z i j = 0 := fun i j => by
    filter_upwards [(isClosed_tsupport _).isOpen_compl.mem_nhds (n i j)] with z hz using image_eq_zero_of_notMem_tsupport (f := fun e => H e i j) hz
  filter_upwards [eventually_all.2 fun i => eventually_all.2 fun j => this i j] with z hz
  funext i j; exact hz i j

lemma mixW_nil (t : Test k) (ht : t.H = fun _ => 0) (e : Event) : mixW w M m st a nu mu G γ t e = mix w M m st a nu mu G t e := by
  have s : slopes t.H e = 0 := by rw [ht]; funext c i j; simp [slopes, D]
  unfold mixW
  rw [s, ht]; simp only [gravW_zero]; simp

lemma mixW_same (t : Test k) (z : ∫ e, mix w M m st a nu mu G t e = 0) (ht : t.H = fun _ => 0) : ∫ e, mixW w M m st a nu mu G γ t e = 0 := (integral_congr_ae (ae_of_all _ fun e => mixW_nil t ht e)).trans z
lemma mixW_same' (t : Test k) (z : ∫ e, mixW w M m st a nu mu G γ t e = 0) (ht : t.H = fun _ => 0) : ∫ e, mix w M m st a nu mu G t e = 0 := (integral_congr_ae (ae_of_all _ fun e => (mixW_nil t ht e).symm)).trans z

variable (h : Set1 w M m st T a nu mu G) (hγ : Bent T γ)
include h

lemma mix_int {H : Event → Tab} (hs : ∀ e, (H e).IsSymm) (hH : ∀ i j, Bump T fun e => H e i j) : Integrable (mix w M m st a nu mu G { nil k with H := H }) := by
  have i := (tally_int (sm_a00 h) (sm_b00 h) (sm_c00 h) (sm_a0 h) (sm_b0 h) (sm_c0 h) (sm_as h) (sm_bs h) (sm_cs h) hH).1
  refine i.congr (ae_of_all _ fun e => ?_)
  by_cases he : e 0 ∈ T
  · exact (ten h hs he).symm
  · obtain ⟨z, o⟩ := tally_far (A := a00 w M m st a nu mu G) (B := b00 w a G) (C := c00 w M a G) (A0 := a0 w M a G) (B0 := b0 w a G) (C0 := c0 w a G) (As := as w a nu mu G) (Bs := bs w a G) (Cs := cs w a G) hH he
    rw [z, mix_far (o.mono fun z hz => by simp [nil, hz])]

include hγ
/-- under a change of the metric the wave's own ten parts are added, and nothing else -/
lemma mixW_int {H : Event → Tab} (hs : ∀ e, (H e).IsSymm) (hH : ∀ i j, Bump T fun e => H e i j) :
    ∫ e, mixW w M m st a nu mu G γ { nil k with H := H } e = (∫ e, mix w M m st a nu mu G { nil k with H := H } e) +
      ∫ e, tally (fun _ => 0) (fun _ => 0) (h00 w a γ) (x0 w a γ) (fun _ _ => 0) (z0 w a γ) (xs w a γ) (ys w a γ) (zs w a γ) H e := by
  obtain ⟨s1, s2, s3, s4, s5, s6⟩ := wsm h hγ
  have c0 : On T fun _ => (0 : ℝ) := fun _ _ => contDiffAt_const
  have i := (tally_int c0 c0 s1 s2 (fun _ => c0) s3 s4 s5 s6 hH).1
  rw [← integral_add (mix_int h hs hH) i]
  refine integral_congr_ae (ae_of_all _ fun e => ?_)
  by_cases he : e 0 ∈ T
  · simp only [mixW]; rw [← ten_w h hγ he]
  · obtain ⟨z, o⟩ := tally_far (A := fun _ => 0) (B := fun _ => 0) (C := h00 w a γ) (A0 := x0 w a γ) (B0 := fun _ _ => 0) (C0 := z0 w a γ) (As := xs w a γ) (Bs := ys w a γ) (Cs := zs w a γ) hH he
    have o' : ∀ᶠ z in 𝓝 e, ({ nil k with H := H } : Test k).H z = 0 ∧ ({ nil k with H := H } : Test k).y z = 0 ∧ ({ nil k with H := H } : Test k).nu z = 0 ∧ ({ nil k with H := H } : Test k).kap z = 0 ∧ ({ nil k with H := H } : Test k).mu z = 0 ∧
        ({ nil k with H := H } : Test k).P z = 0 ∧ ({ nil k with H := H } : Test k).Q z = 0 ∧ ({ nil k with H := H } : Test k).Z z = 0 ∧ ({ nil k with H := H } : Test k).Xi z = 0 ∧ ∀ j, ({ nil k with H := H } : Test k).V j z = 0 := o.mono fun z hz => by simp [nil, hz]
    simp only [mixW_far o', mix_far o', z, add_zero]

/-- the wave's ten equations: all zero -/
lemma ten_zero : (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) →
      ∫ e, tally (fun _ => 0) (fun _ => 0) (h00 w a γ) (x0 w a γ) (fun _ _ => 0) (z0 w a γ) (xs w a γ) (ys w a γ) (zs w a γ) H e = 0) ↔
    (∀ e, e 0 ∈ T → ∑ l : Fin 3, D l.succ (dg γ l) e = 0) ∧ (∀ i, ∀ e, e 0 ∈ T → D 0 (dg γ i) e = 0) ∧
      ∀ i j, ∀ e, e 0 ∈ T → a (e 0) ^ 2 * LCC5.ring a γ i j e + (D i.succ (dg γ j) e + D j.succ (dg γ i) e) = 0 := by
  obtain ⟨s1, s2, s3, s4, s5, s6⟩ := wsm h hγ
  have c0 : On T fun _ => (0 : ℝ) := fun _ _ => contDiffAt_const
  have near : ∀ {e : Event}, e 0 ∈ T → ∀ᶠ z : Event in 𝓝 e, z 0 ∈ T := fun he => (continuous_apply (0 : Fin 4)).continuousAt.eventually (h.op.mem_nhds he)
  have rs : ∀ i j, ∀ e, e 0 ∈ T → LCC5.ring a γ i j e = LCC5.ring a γ j i e := fun i j e he => by
    have q : (fun z => γ z i j) =ᶠ[𝓝 e] fun z => γ z j i := (near he).mono fun z hz => hγ.symm z hz i j
    have q1 : ∀ c, D c (fun z => γ z i j) =ᶠ[𝓝 e] D c fun z => γ z j i := fun c => q.eventuallyEq_nhds.mono fun z hz => D_near hz c
    simp only [LCC5.ring, lap, D_near (q1 _), (q1 0).self_of_nhds]
  have K : kp w ≠ 0 := by unfold kp; have := w.c.hG; positivity
  rw [tally_iff c0 c0 s1 s2 (fun _ => c0) s3 s4 s5 s6 h.op fun i j e he => by
    rw [duesw h hγ he, duesw h hγ he, rs i j e he, add_comm (D i.succ _ e)]
    by_cases q : i = j
    · simp [q]
    · simp [q, Ne.symm q]]
  constructor
  · rintro ⟨z1, z2, z3⟩
    have o1 : ∀ e, e 0 ∈ T → ∑ l : Fin 3, D l.succ (dg γ l) e = 0 := fun e he => by
      have := z1 e he; rw [due00w h hγ he] at this
      have p := h.pa _ he
      exact (mul_eq_zero.1 this).resolve_left (neg_ne_zero.2 (mul_ne_zero (div_ne_zero K two_ne_zero) p.ne'))
    refine ⟨o1, fun i e he => ?_, fun i j e he => ?_⟩
    · have := z2 i e he; rw [due0w h hγ he] at this
      exact (mul_eq_zero.1 this).resolve_left (mul_ne_zero K (h.pa _ he).ne')
    · have := z3 i j e he; rw [duesw h hγ he, o1 e he, ite_self, sub_zero] at this
      have q := (mul_eq_zero.1 this).resolve_left (neg_ne_zero.2 K)
      have p := h.pa _ he
      field_simp at q; linarith
  · rintro ⟨z1, z2, z3⟩
    refine ⟨fun e he => by rw [due00w h hγ he, z1 e he, mul_zero], fun i e he => by rw [due0w h hγ he, z2 i e he, mul_zero], fun i j e he => ?_⟩
    rw [duesw h hγ he, z1 e he, ite_self, sub_zero]
    have p := h.pa _ he
    have q := z3 i j e he
    have : a (e 0) / 2 * LCC5.ring a γ i j e + (a (e 0))⁻¹ / 2 * (D i.succ (dg γ j) e + D j.succ (dg γ i) e) = (a (e 0))⁻¹ / 2 * (a (e 0) ^ 2 * LCC5.ring a γ i j e + (D i.succ (dg γ j) e + D j.succ (dg γ i) e)) := by field_simp
    rw [this, q]; ring

/-- any bending of space with trace 0 beside an allowed ripple -/
lemma bent_iff (R : Rides w (spread M m st) T (base k a nu mu) a G) : Allows w (spread M m st) T (sway (base k a nu mu) a G γ) ↔
    (∀ e, e 0 ∈ T → ∑ l : Fin 3, D l.succ (dg γ l) e = 0) ∧ (∀ i, ∀ e, e 0 ∈ T → D 0 (dg γ i) e = 0) ∧
      ∀ i j, ∀ e, e 0 ∈ T → a (e 0) ^ 2 * LCC5.ring a γ i j e + (D i.succ (dg γ j) e + D j.succ (dg γ i) e) = 0 := by
  obtain ⟨r1, r2, r3, r4, r5, r6, r7, r8, r9, r10⟩ := (rides_iff h).1 R
  rw [allows_iff h hγ, ← ten_zero h hγ]
  constructor
  · rintro ⟨m, -⟩ H hs hH
    have := m H hs hH
    rwa [mixW_int h hγ hs hH, r1 H hs hH, zero_add] at this
  · intro m
    refine ⟨fun H hs hH => by rw [mixW_int h hγ hs hH, r1 H hs hH, m H hs hH, zero_add], ?_⟩
    exact ⟨fun f hf => mixW_same _ (r2 f hf) rfl, fun f hf => mixW_same _ (r3 f hf) rfl, fun f hf => mixW_same _ (r4 f hf) rfl, fun f hf => mixW_same _ (r5 f hf) rfl, fun f hf => mixW_same _ (r6 f hf) rfl,
      fun f hf => mixW_same _ (r7 f hf) rfl, fun f hf => mixW_same _ (r8 f hf) rfl, fun f hf => mixW_same _ (r9 f hf) rfl, fun j f hf => mixW_same _ (r10 j f hf) rfl⟩
end

lemma Home.set1 {k : ℕ} {w : Law} {M m f : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} (h : Home w M m f T a nu mu) (hG : Smooth T G) : Set1 w M m f T a nu mu G :=
  LCC4.set1 h.op h.smooth h.pos h.thr h.mass h.ex hG

/-- without divergence the ten equations are the wave equation -/
lemma cross_iff {T : Set ℝ} {a : ℝ → ℝ} {γ : Event → Fin 3 → Fin 3 → ℝ} (hO : IsOpen T) (pa : ∀ t ∈ T, 0 < a t) (hγ : Cross T γ) :
    ((∀ e, e 0 ∈ T → ∑ l : Fin 3, D l.succ (dg γ l) e = 0) ∧ (∀ i, ∀ e, e 0 ∈ T → D 0 (dg γ i) e = 0) ∧
      ∀ i j, ∀ e, e 0 ∈ T → a (e 0) ^ 2 * LCC5.ring a γ i j e + (D i.succ (dg γ j) e + D j.succ (dg γ i) e) = 0) ↔ Waves T a γ := by
  have z : ∀ c i, ∀ e, e 0 ∈ T → D c (dg γ i) e = 0 := fun c i e he => by
    have n : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ T := (continuous_apply (0 : Fin 4)).continuousAt.eventually (hO.mem_nhds he)
    have : D c (dg γ i) e = D c (fun _ => (0 : ℝ)) e := D_near (n.mono fun z hz => hγ.even z hz i) c
    rw [this]; simp [D]
  constructor
  · rintro ⟨-, -, q⟩ e he i j
    have := q i j e he
    rw [z _ _ e he, z _ _ e he, add_zero, add_zero] at this
    have r := (mul_eq_zero.1 this).resolve_left (pow_ne_zero 2 (pa _ he).ne')
    unfold LCC5.ring at r; linarith
  · intro W
    refine ⟨fun e he => Finset.sum_eq_zero fun l _ => z _ _ e he, fun i e he => z _ _ e he, fun i j e he => ?_⟩
    have : LCC5.ring a γ i j e = 0 := by unfold LCC5.ring; linarith [W e he i j]
    rw [z _ _ e he, z _ _ e he, this]; ring

theorem w1 : W1 := by
  intro k w M m f T a nu mu G γ H hG hγ
  have S := H.set1 hG
  refine ⟨fun R => (bent_iff S hγ.bent R).trans (cross_iff H.op H.pos hγ), fun W => ?_⟩
  have Z := (ten_zero S hγ.bent).2 ((cross_iff H.op H.pos hγ).2 W)
  change Allows w (spread M m f) T (sway (base k a nu mu) a G γ) ↔ Rides w (spread M m f) T (base k a nu mu) a G
  rw [allows_iff S hγ.bent, rides_iff S]
  constructor
  · rintro ⟨r1, r2, r3, r4, r5, r6, r7, r8, r9, r10⟩
    refine ⟨fun H hs hH => ?_, fun f hf => mixW_same' _ (r2 f hf) rfl, fun f hf => mixW_same' _ (r3 f hf) rfl, fun f hf => mixW_same' _ (r4 f hf) rfl, fun f hf => mixW_same' _ (r5 f hf) rfl,
      fun f hf => mixW_same' _ (r6 f hf) rfl, fun f hf => mixW_same' _ (r7 f hf) rfl, fun f hf => mixW_same' _ (r8 f hf) rfl, fun f hf => mixW_same' _ (r9 f hf) rfl, fun j f hf => mixW_same' _ (r10 j f hf) rfl⟩
    have := r1 H hs hH; rwa [mixW_int S hγ.bent hs hH, Z H hs hH, add_zero] at this
  · rintro ⟨r1, r2, r3, r4, r5, r6, r7, r8, r9, r10⟩
    refine ⟨fun H hs hH => ?_, fun f hf => mixW_same _ (r2 f hf) rfl, fun f hf => mixW_same _ (r3 f hf) rfl, fun f hf => mixW_same _ (r4 f hf) rfl, fun f hf => mixW_same _ (r5 f hf) rfl,
      fun f hf => mixW_same _ (r6 f hf) rfl, fun f hf => mixW_same _ (r7 f hf) rfl, fun f hf => mixW_same _ (r8 f hf) rfl, fun f hf => mixW_same _ (r9 f hf) rfl, fun j f hf => mixW_same _ (r10 j f hf) rfl⟩
    rw [mixW_int S hγ.bent hs hH, Z H hs hH, add_zero, r1 H hs hH]
end LCC5
