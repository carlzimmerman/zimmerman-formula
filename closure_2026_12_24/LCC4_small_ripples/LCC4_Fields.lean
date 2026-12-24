import LCC4_Total
/-! What the changes of every field but the metric give: the flux and the charge, y and kap from zeta and xi, no slopes of y, kap, nu, mu, and the path of the bits. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {T : Set ℝ}

lemma sm1 {F : Event → ℝ} {e : Event} (h : ContDiffAt ℝ ∞ F e) : ContDiffAt ℝ 1 F e := h.of_le (by simp)

/-- a change of a vector field -/
lemma vec_iff (hT : IsOpen T) {χ χ0 : Fin 3 → Event → ℝ} (h1 : ∀ i, ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (χ i) e) (h2 : ∀ i, ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (χ0 i) e) :
    (∀ V : Event → Space, Bump T V → ∫ e, ∑ i : Fin 3, (χ i e * V e i + χ0 i e * D 0 (fun z => V z i) e) = 0) ↔ ∀ e, e 0 ∈ T → ∀ i, χ i e - D 0 (χ0 i) e = 0 := by
  have z1 : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ 1 (fun _ : Event => (0 : ℝ)) e := fun e _ => contDiffAt_const
  have k := fun i => pays_iff (h1 i) (h2 i) (β := fun _ _ => 0) (fun _ => z1) hT
  have dd : ∀ i e, due (χ i) (χ0 i) (fun _ _ => 0) e = χ i e - D 0 (χ0 i) e := fun i e => by simp [due, D]
  simp only [dd] at k
  constructor
  · intro h e he i
    refine (k i).1 (fun f hf => ?_) e he
    let V : Event → Space := fun e => f e • EuclideanSpace.single i 1
    have b : Bump T V := ⟨hf.1.smul contDiff_const, hf.2.1.smul_right, fun e he => hf.2.2 e (tsupport_smul_subset_left _ _ he)⟩
    refine Eq.trans ?_ (h V b)
    refine integral_congr_ae (ae_of_all _ fun e => ?_)
    have v : ∀ l, (fun z => V z l) = fun z => if l = i then f z else 0 := fun l => by funext z; simp [V]
    have : ∀ l, V e l = if l = i then f e else 0 := fun l => congrFun (v l) e
    simp only [this, v, pays, zero_mul, Finset.sum_const_zero, add_zero]
    rw [Finset.sum_eq_single i (fun l _ hl => by simp [hl, D]) (by simp)]
    simp
  · intro h V hV
    have b : ∀ i, Bump T fun z => V z i := fun i => ⟨(EuclideanSpace.proj i : Space →L[ℝ] ℝ).contDiff.comp hV.1, hV.2.1.comp_left (g := fun v : Space => v i) rfl,
      fun e he => hV.2.2 e (tsupport_comp_subset (g := fun v : Space => v i) rfl V he)⟩
    have e1 : ∀ e, ∑ i : Fin 3, (χ i e * V e i + χ0 i e * D 0 (fun z => V z i) e) = ∑ i : Fin 3, pays (χ i) (χ0 i) (fun _ _ => 0) (fun z => V z i) e := fun e => Finset.sum_congr rfl fun i _ => by simp [pays]
    simp only [e1]
    rw [integral_finset_sum _ fun i _ => (pays_eq (h1 i) (h2 i) (β := fun _ _ => 0) (fun _ => z1) (b i)).1]
    exact Finset.sum_eq_zero fun i _ => (k i).2 (fun e he => h e he i) _ (b i)
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k}

lemma D0' (c : Fin 4) (e : Event) : D c (fun _ => (0 : ℝ)) e = 0 := by simp [D]
/-- a change that leaves the metric alone -/
lemma mix_flat {t : Test k} (hH : t.H = fun _ => 0) (e : Event) : mix w M m st a nu mu G t e =
    a (e 0) ^ 3 * ((∑ i : Fin 3, (G.P e i * D i.succ t.y e + t.P e i * D i.succ G.y e)) + (G.y e * t.nu e + t.y e * G.nu e) + (G.kap e * t.mu e + t.kap e * G.mu e)
      + (∑ i : Fin 3, (G.Q e i * D i.succ t.kap e + t.Q e i * D i.succ G.kap e)) + (∑ i : Fin 3, (G.Z e i * D i.succ t.nu e + t.Z e i * D i.succ G.nu e)) + (∑ i : Fin 3, (G.Xi e i * D i.succ t.mu e + t.Xi e i * D i.succ G.mu e))
      + (G.A e + 3 * G.C e) * (nu (e 0) * t.y e + mu (e 0) * t.kap e))
    - ∑ j, (M j * ((∑ i : Fin 3, t.V j e i * D i.succ G.A e) - (∑ i : Fin 3, D i.succ G.B e * D 0 (fun x => t.V j x i) e) - a (e 0) ^ 2 * (∑ i : Fin 3, D 0 (fun x => G.v j x i) e * D 0 (fun x => t.V j x i) e))
      + m j * (st j * ((∑ i : Fin 3, t.V j e i * D i.succ G.y e) + ∑ i : Fin 3, G.v j e i * D i.succ t.y e) + ((∑ i : Fin 3, t.V j e i * D i.succ G.kap e) + ∑ i : Fin 3, G.v j e i * D i.succ t.kap e)
        + (st j * t.y e + t.kap e) * G.A e)) := by
  have s : slopes t.H e = 0 := by rw [hH]; funext c i j; simp [slopes, D]
  have z : t.H e = 0 := by rw [hH]
  have z' : ∀ c, D c (fun z => t.H z 0 0) e = 0 := fun c => by rw [hH]; simp [D]
  unfold mix pushRS bitRS
  rw [s, z]
  simp only [z']
  simp [gravRS]

variable (h : Set1 w M m st T a nu mu G)
include h

omit h in
lemma sm0 : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ 1 (fun _ : Event => (0 : ℝ)) e := fun _ _ => contDiffAt_const
lemma a3 {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (fun z : Event => a (z 0) ^ 3) e := (time_cd (h.ca _ he)).pow 3
lemma a3D {e : Event} (he : e 0 ∈ T) : HasDerivAt (fun t => a t ^ 3) (3 * a (e 0) ^ 2 * deriv a (e 0)) (e 0) := (((h.ca _ he).differentiableAt (by simp)).hasDerivAt.fun_pow 3).congr_deriv (by push_cast; ring)

/-- a flux that is tied to a field and to the bits: X stands for P and Q, q for the charges -/
lemma flux_iff {X : Event → Space} {N : Event → ℝ} {n0 : ℝ → ℝ} (q : Fin k → ℝ) (hX : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ X e) (hN : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ N e) (h0 : ∀ s ∈ T, ContDiffAt ℝ ∞ n0 s) (hq : ∀ s ∈ T, n0 s = (∑ j, q j) / a s ^ 3)
    {F : (Event → ℝ) → Event → ℝ} (hF : ∀ f e, F f e = a (e 0) ^ 3 * ((∑ i : Fin 3, X e i * D i.succ f e) + f e * N e + (G.A e + 3 * G.C e) * (n0 (e 0) * f e)) - ∑ j, q j * ((∑ i : Fin 3, G.v j e i * D i.succ f e) + f e * G.A e)) :
    (∀ f, Bump T f → ∫ e, F f e = 0) ↔ ∀ e, e 0 ∈ T → div X e = N e + 3 * n0 (e 0) * G.C e + (∑ j, q j * div (G.v j) e) / a (e 0) ^ 3 := by
  let α : Event → ℝ := fun e => a (e 0) ^ 3 * (N e + (G.A e + 3 * G.C e) * n0 (e 0)) - (∑ j, q j) * G.A e
  let β : Fin 3 → Event → ℝ := fun i e => a (e 0) ^ 3 * X e i - ∑ j, q j * G.v j e i
  have c1 : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 α e := fun e he => sm1 (((a3 h he).mul ((hN e he).add (((h.sG.A e he).add (contDiffAt_const.mul (h.sG.C e he))).mul (time_cd (h0 _ he))))).sub (contDiffAt_const.mul (h.sG.A e he)))
  have c2 : ∀ i, ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (β i) e := fun i e he => sm1 (((a3 h he).mul (at_coord (hX e he) i)).sub (ContDiffAt.sum fun j _ => contDiffAt_const.mul (at_coord (h.sG.v j e he) i)))
  have e1 : ∀ f e, F f e = pays α (fun _ => 0) β f e := fun f e => by
    have s : ∑ j, q j * ((∑ i : Fin 3, G.v j e i * D i.succ f e) + f e * G.A e) = (∑ j, q j * G.v j e 0) * D (0 : Fin 3).succ f e + (∑ j, q j * G.v j e 1) * D (1 : Fin 3).succ f e + (∑ j, q j * G.v j e 2) * D (2 : Fin 3).succ f e
        + (∑ j, q j) * (f e * G.A e) := by
      simp only [Finset.sum_mul, ← Finset.sum_add_distrib, Fin.sum_univ_three]; exact Finset.sum_congr rfl fun j _ => by ring
    rw [hF, s]; simp only [pays, α, β, Fin.sum_univ_three]; ring
  simp only [e1]
  rw [pays_iff c1 sm0 c2 h.op]
  refine forall₂_congr fun e he => ?_
  have p := h.pa _ he
  have d : due α (fun _ => 0) β e = a (e 0) ^ 3 * (N e + 3 * n0 (e 0) * G.C e + (∑ j, q j * div (G.v j) e) / a (e 0) ^ 3 - div X e) := by
    have b : ∀ i : Fin 3, D i.succ (β i) e = _ := fun i => (((HasD.of (c := i.succ) (at_coord (hX e he) i)).tm (a3D h he)).sub (HasD.sum Finset.univ fun j => (HasD.of (c := i.succ) (at_coord (h.sG.v j e he) i)).cmul (q j))).v
    have n : ∑ j, q j = n0 (e 0) * a (e 0) ^ 3 := by rw [hq _ he]; field_simp
    have s : ∑ j, q j * div (G.v j) e = (∑ j, q j * D (0 : Fin 3).succ (fun z => G.v j z 0) e) + (∑ j, q j * D (1 : Fin 3).succ (fun z => G.v j z 1) e) + ∑ j, q j * D (2 : Fin 3).succ (fun z => G.v j z 2) e := by
      simp only [← Finset.sum_add_distrib, div, Fin.sum_univ_three]; exact Finset.sum_congr rfl fun j _ => by ring
    unfold due
    rw [D0' 0 e, s]
    simp only [b, α, n, Fin.succ_ne_zero, ite_false, zero_mul, zero_add, div, Fin.sum_univ_three]
    field_simp; ring
  rw [d]
  constructor
  · intro z; have := (mul_eq_zero.1 z).resolve_left (by positivity); linarith
  · intro z; rw [z]; ring

lemma y_iff : (∀ f, Bump T f → ∫ e, mix w M m st a nu mu G { nil k with y := f } e = 0) ↔
    ∀ e, e 0 ∈ T → div G.P e = G.nu e + 3 * nu (e 0) * G.C e + (∑ j, m j * st j * div (G.v j) e) / a (e 0) ^ 3 :=
  flux_iff h (fun j => m j * st j) h.sG.P h.sG.nu h.cn h.ex.nu fun f e => by
    rw [mix_flat rfl]
    simp only [nil, D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, sub_zero]
    exact congrArg₂ (· - ·) (by ring) (Finset.sum_congr rfl fun j _ => by ring)
lemma kap_iff : (∀ f, Bump T f → ∫ e, mix w M m st a nu mu G { nil k with kap := f } e = 0) ↔
    ∀ e, e 0 ∈ T → div G.Q e = G.mu e + 3 * mu (e 0) * G.C e + (∑ j, m j * div (G.v j) e) / a (e 0) ^ 3 :=
  flux_iff h m h.sG.Q h.sG.mu h.cm h.ex.mu fun f e => by
    rw [mix_flat rfl]
    simp only [nil, D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, sub_zero]
    exact congrArg₂ (· - ·) (by ring) (Finset.sum_congr rfl fun j _ => by ring)

/-- a field that is held by the divergence of a vector -/
lemma held_iff {X : Event → Space} {N : Event → ℝ} (hX : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ X e) (hN : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ N e)
    {F : (Event → ℝ) → Event → ℝ} (hF : ∀ f e, F f e = a (e 0) ^ 3 * (N e * f e + ∑ i : Fin 3, X e i * D i.succ f e)) :
    (∀ f, Bump T f → ∫ e, F f e = 0) ↔ ∀ e, e 0 ∈ T → N e = div X e := by
  let α : Event → ℝ := fun e => a (e 0) ^ 3 * N e
  let β : Fin 3 → Event → ℝ := fun i e => a (e 0) ^ 3 * X e i
  have c1 : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 α e := fun e he => sm1 ((a3 h he).mul (hN e he))
  have c2 : ∀ i, ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (β i) e := fun i e he => sm1 ((a3 h he).mul (at_coord (hX e he) i))
  have e1 : ∀ f e, F f e = pays α (fun _ => 0) β f e := fun f e => by rw [hF]; simp only [pays, α, β, Fin.sum_univ_three]; ring
  simp only [e1]
  rw [pays_iff c1 sm0 c2 h.op]
  refine forall₂_congr fun e he => ?_
  have p := h.pa _ he
  have d : due α (fun _ => 0) β e = a (e 0) ^ 3 * (N e - div X e) := by
    have b : ∀ i : Fin 3, D i.succ (β i) e = _ := fun i => ((HasD.of (c := i.succ) (at_coord (hX e he) i)).tm (a3D h he)).v
    unfold due
    rw [D0' 0 e]
    simp only [b, α, Fin.succ_ne_zero, ite_false, zero_mul, zero_add, div, Fin.sum_univ_three]
    ring
  rw [d]
  constructor
  · intro z; have := (mul_eq_zero.1 z).resolve_left (by positivity); linarith
  · intro z; rw [z]; ring

lemma nu_iff : (∀ f, Bump T f → ∫ e, mix w M m st a nu mu G { nil k with nu := f } e = 0) ↔ ∀ e, e 0 ∈ T → G.y e = div G.Z e :=
  held_iff h h.sG.Z h.sG.y fun f e => by
    rw [mix_flat rfl]
    simp only [nil, D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, sub_zero]
lemma mu_iff : (∀ f, Bump T f → ∫ e, mix w M m st a nu mu G { nil k with mu := f } e = 0) ↔ ∀ e, e 0 ∈ T → G.kap e = div G.Xi e :=
  held_iff h h.sG.Xi h.sG.kap fun f e => by
    rw [mix_flat rfl]
    simp only [nil, D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, sub_zero]

/-- a vector that only stands with the slopes of a field makes the field even -/
lemma level_iff {N : Event → ℝ} (hN : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ N e) {F : (Event → Space) → Event → ℝ} (hF : ∀ V e, F V e = a (e 0) ^ 3 * ∑ i : Fin 3, V e i * D i.succ N e) :
    (∀ V, Bump T V → ∫ e, F V e = 0) ↔ ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ N e = 0 := by
  have e1 : ∀ V e, F V e = ∑ i : Fin 3, (a (e 0) ^ 3 * D i.succ N e * V e i + (fun (_ : Fin 3) (_ : Event) => (0 : ℝ)) i e * D 0 (fun z => V z i) e) := fun V e => by
    rw [hF, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  simp only [e1]
  rw [vec_iff h.op (χ := fun i e => a (e 0) ^ 3 * D i.succ N e) (fun i e he => sm1 ((a3 h he).mul (cd_D (hN e he) _))) (fun _ => sm0)]
  refine forall₂_congr fun e he => forall_congr' fun i => ?_
  have p := h.pa _ he
  rw [D0', sub_zero]
  exact ⟨fun z => (mul_eq_zero.1 z).resolve_left (by positivity), fun z => by rw [z, mul_zero]⟩

lemma P_iff : (∀ V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with P := V } e = 0) ↔ ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ G.y e = 0 := level_iff h h.sG.y fun V e => by
  rw [mix_flat rfl]; simp only [nil, D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, sub_zero]
lemma Q_iff : (∀ V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with Q := V } e = 0) ↔ ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ G.kap e = 0 := level_iff h h.sG.kap fun V e => by
  rw [mix_flat rfl]; simp only [nil, D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, sub_zero]
lemma Z_iff : (∀ V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with Z := V } e = 0) ↔ ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ G.nu e = 0 := level_iff h h.sG.nu fun V e => by
  rw [mix_flat rfl]; simp only [nil, D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, sub_zero]
lemma Xi_iff : (∀ V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with Xi := V } e = 0) ↔ ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ G.mu e = 0 := level_iff h h.sG.mu fun V e => by
  rw [mix_flat rfl]; simp only [nil, D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, sub_zero]

/-- the path of the bits of one kind -/
lemma v_iff (j : Fin k) : (∀ V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with V := one j V } e = 0) ↔
    ∀ e, e 0 ∈ T → ∀ i : Fin 3, M j * (D 0 (fun z => D i.succ G.B z + a (z 0) ^ 2 * D 0 (fun z => G.v j z i) z) e + D i.succ G.A e) + m j * (st j * D i.succ G.y e + D i.succ G.kap e) = 0 := by
  let u : Fin 3 → Event → ℝ := fun i z => D i.succ G.B z + a (z 0) ^ 2 * D 0 (fun z => G.v j z i) z
  let χ : Fin 3 → Event → ℝ := fun i e => -(M j * D i.succ G.A e + m j * (st j * D i.succ G.y e + D i.succ G.kap e))
  have cu : ∀ i, ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ (u i) e := fun i e he => (cd_D (h.sG.B e he) _).add (((time_cd (h.ca _ he)).pow 2).mul (cd_D (at_coord (h.sG.v j e he) i) 0))
  have e1 : ∀ V e, mix w M m st a nu mu G { nil k with V := one j V } e = ∑ i : Fin 3, (χ i e * V e i + (fun i e => M j * u i e) i e * D 0 (fun z => V z i) e) := fun V e => by
    rw [mix_flat rfl]
    simp only [nil, D0', mul_zero, add_zero, zero_mul, zero_add, PiLp.zero_apply, Finset.sum_const_zero, zero_sub]
    rw [Finset.sum_eq_single j (fun l _ hl => by simp [one, hl, D]) (by simp)]
    simp only [one, ite_true, χ, u, Fin.sum_univ_three]; ring
  simp only [e1]
  rw [vec_iff h.op (fun i e he => sm1 ((contDiffAt_const.mul (cd_D (h.sG.A e he) _)).add (contDiffAt_const.mul ((contDiffAt_const.mul (cd_D (h.sG.y e he) _)).add (cd_D (h.sG.kap e he) _)))).neg)
    (fun i e he => sm1 (contDiffAt_const.mul (cu i e he)))]
  refine forall₂_congr fun e he => forall_congr' fun i => ?_
  rw [((HasD.of (c := 0) (cu i e he)).cmul (M j)).v]
  simp only [χ, u]
  constructor <;> intro z <;> linarith
end
end LCC4
