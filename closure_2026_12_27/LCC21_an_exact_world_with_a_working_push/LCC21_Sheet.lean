import LCC21_Den
import LCC21_Parts
import LCC19_Whole2
/-! A RESTING WORLD OF FLAT SHEETS, given by functions of the height alone, with five kinds of matter: one at rest, two along e 2 against each other, two along e 3. That it is as smooth as a motion has to be and fits the box; and what the action reads of it at each event. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC4 (emb spot_emb)
open LCC9 (Glued)
open LCC10 (Shape Real3 mix)
open LCC19.Whole (Big TT Den Mat big there Runs)

/-- clock's rate; lengths squared along the height and along the sheets; potentials; flux; the vectors that keep the even numbers even; the even numbers -/
structure Sheet where
  (n X Z y κ P Q ζ ξ : ℝ → ℝ)
  (ν μ : ℝ)
/-- how the kinds run: dx/dt -/
noncomputable def run (r : ℝ) : Fin 5 → Space := ![0, r • EuclideanSpace.single 1 1, -(r • EuclideanSpace.single 1 1), r • EuclideanSpace.single 2 1, -(r • EuclideanSpace.single 2 1)]
noncomputable def Sheet.story (s : Sheet) (r : ℝ) : Story 5 where
  N e := s.n (e 1)
  h e := fun i j => if i = j then ![s.X (e 1), s.Z (e 1), s.Z (e 1)] i else 0
  l _ := 0
  F := { g := fun e => sg (s.n (e 1)) (s.X (e 1)) (s.Z (e 1)), y := fun e => s.y (e 1), nu := fun _ => s.ν, kap := fun e => s.κ (e 1), mu := fun _ => s.μ,
         P := fun e => up1 (s.P (e 1)), Q := fun e => up1 (s.Q (e 1)), Z := fun e => up1 (s.ζ (e 1)), Xi := fun e => up1 (s.ξ (e 1)), v := fun j e => e 0 • run r j }
/-- the matter: rest mass and calm charge of the resting kind and of each of the four streams -/
noncomputable def heap (M0 m0 Ms ms : ℝ → ℝ) : Fin 5 → Kind := Fin.cons ⟨fun x => M0 (x 0), fun x => m0 (x 0), 1⟩ fun _ => ⟨fun x => Ms (x 0), fun x => ms (x 0), 1⟩

/-- as smooth as asked, clock running, lengths above zero, matter slower than light, and all of it of period A -/
structure Good (s : Sheet) (r A : ℝ) : Prop where
  n2 : ContDiff ℝ 2 s.n
  X2 : ContDiff ℝ 2 s.X
  Z2 : ContDiff ℝ 2 s.Z
  y1 : ContDiff ℝ 1 s.y
  k1 : ContDiff ℝ 1 s.κ
  P0 : Continuous s.P
  Q1 : ContDiff ℝ 1 s.Q
  z1 : ContDiff ℝ 1 s.ζ
  x1 : ContDiff ℝ 1 s.ξ
  pos : ∀ x, 0 < s.n x ∧ 0 < s.X x ∧ 0 < s.Z x
  slow : ∀ x, s.Z x * r ^ 2 < s.n x ^ 2
  per : ∀ x, s.n (x + A) = s.n x ∧ s.X (x + A) = s.X x ∧ s.Z (x + A) = s.Z x ∧ s.y (x + A) = s.y x ∧ s.κ (x + A) = s.κ x ∧ s.P (x + A) = s.P x ∧ s.Q (x + A) = s.Q x ∧ s.ζ (x + A) = s.ζ x ∧ s.ξ (x + A) = s.ξ x

lemma sg_mix (n X Z : ℝ) : sg n X Z = mix n 0 fun i j => if i = j then ![X, Z, Z] i else 0 := by
  ext a b
  refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
  · simp [sg_apply]
  · simp [sg_apply, (Fin.succ_ne_zero j).symm]
  · simp [sg_apply, Fin.succ_ne_zero]
  · rw [sg_apply]; simp only [Fin.succ_inj]; rfl
lemma high_step (A : ℝ) (e : Event) (i : Fin 3) : (e + A • (Pi.single i.succ 1 : Event)) 1 = if i = 0 then e 1 + A else e 1 := by
  by_cases h : i = 0
  · subst h; simp
  · have : (1 : Fin 4) ≠ i.succ := fun q => h (Fin.succ_injective _ (show Fin.succ 0 = i.succ from q)).symm
    simp [h, this]
lemma high_glued {E : Type*} {f : ℝ → E} {A : ℝ} (h : ∀ x, f (x + A) = f x) : Glued A fun e : Event => f (e 1) := fun e i => by
  show f ((e + A • (Pi.single i.succ 1 : Event)) 1) = f (e 1)
  rw [high_step]; split_ifs
  · exact h _
  · rfl
lemma high_cd {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : ℝ → E} {m : WithTop ℕ∞} (h : ContDiff ℝ m f) : ContDiff ℝ m fun e : Event => f (e 1) := h.comp (contDiff_apply ℝ ℝ 1)
lemma up1_cd {f : ℝ → ℝ} {m : WithTop ℕ∞} (h : ContDiff ℝ m f) : ContDiff ℝ m fun x => up1 (f x) := by
  rw [contDiff_euclidean]; intro i
  by_cases hi : i = 0
  · subst hi; simpa using h
  · simpa [hi] using contDiff_const
lemma run_flat (r : ℝ) (j : Fin 5) : run r j 0 = 0 := by fin_cases j <;> simp [run]
/-- the length of dx/dt squared, by the lengths of the sheet -/
lemma run_sq (r X Z : ℝ) (j : Fin 5) : ∑ a, ∑ b, (if a = b then ![X, Z, Z] a else 0) * run r j a * run r j b = if j = 0 then 0 else Z * r ^ 2 := by
  simp only [Fin.sum_univ_three]
  fin_cases j <;> simp [run] <;> ring

section
variable {s : Sheet} {r A : ℝ}
lemma run_D (i : Fin 3) (j : Fin 5) (e : Event) : D 0 (fun z => (s.story r).F.v j z i) e = run r j i := by
  have a : HasFDerivAt (fun z : Event => z 0 * run r j i) (run r j i • (ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ)) e :=
    ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt (x := e)).mul_const (run r j i)
  show fderiv ℝ (fun z : Event => z 0 * run r j i) e (Pi.single 0 1) = _
  rw [a.fderiv]; simp
lemma run_dash (j : Fin 5) (e : Event) : dash ((s.story r).F.v j) e = run r j := by ext i; exact run_D i j e
lemma run_high (j : Fin 5) (e : Event) : spot ((s.story r).F.v j) e 1 = e 1 := by
  show e 1 + e 0 * run r j 0 = e 1; rw [run_flat]; ring

/-- all that a motion asks but the action's word -/
theorem sheet_fits (g : Good s r A) (w : Law) (hw : ContDiff ℝ 1 w.thr) (J : Set ℝ) : LCC19.Fits w J A (s.story r) := by
  have h2 : ContDiff ℝ 2 (s.story r).h := contDiff_pi.2 fun i => contDiff_pi.2 fun j => by
    show ContDiff ℝ 2 fun e : Event => if i = j then ![s.X (e 1), s.Z (e 1), s.Z (e 1)] i else 0
    split_ifs
    · fin_cases i
      · exact high_cd g.X2
      · exact high_cd g.Z2
      · exact high_cd g.Z2
    · exact contDiff_const
  refine ⟨fun e => sg_mix _ _ _, ⟨fun e _ => ((high_cd g.n2).of_le (by norm_num)).contDiffAt, fun e _ => (g.pos _).1⟩, ⟨fun e _ => h2.contDiffAt, fun e _ => ?_⟩, fun e _ => contDiffAt_const,
    fun e _ => (high_cd g.y1).contDiffAt, fun e _ => ?_, ⟨fun e _ => contDiffAt_const, fun e _ => (high_cd g.k1).contDiffAt, fun e _ => contDiffAt_const⟩,
    ⟨fun e _ => (high_cd (up1_cd g.Q1)).contDiffAt, fun e _ => (high_cd (up1_cd g.z1)).contDiffAt, fun e _ => (high_cd (up1_cd g.x1)).contDiffAt⟩, fun j => ⟨fun e _ => ?_, fun i e _ => ?_⟩, fun j e _ => ?_, ?_, fun e _ => hw.contDiffAt⟩
  · have : (Matrix.of ((s.story r).h e)) = Matrix.diagonal ![s.X (e 1), s.Z (e 1), s.Z (e 1)] := by ext i j; rw [Matrix.diagonal_apply]; rfl
    unfold LCC10.Real3; rw [this]
    refine Matrix.PosDef.diagonal fun i => ?_
    have := g.pos (e 1); fin_cases i <;> simp [this.2.1, this.2.2]
  · exact ((contDiff_zero.1 (up1_cd (contDiff_zero.2 g.P0))).comp (continuous_apply 1)).continuousAt
  · exact (ContDiff.smul (contDiff_apply ℝ ℝ 0) contDiff_const).contDiffAt
  · rw [show (D 0 fun z => (s.story r).F.v j z i) = fun _ => run r j i from funext fun e => run_D i j e]; exact contDiffAt_const
  · simp only [run_D]
    have q := run_sq r (s.X (e 1)) (s.Z (e 1)) j
    show ∑ a, ∑ b, (if a = b then ![s.X (spot ((s.story r).F.v j) e 1), s.Z (spot ((s.story r).F.v j) e 1), s.Z (spot ((s.story r).F.v j) e 1)] a else 0) * run r j a * run r j b < s.n (spot ((s.story r).F.v j) e 1) ^ 2
    rw [run_high, q]; split_ifs
    · exact pow_pos (g.pos _).1 2
    · exact g.slow _
  · have p := g.per
    refine ⟨high_glued fun x => (p x).1, high_glued (f := fun x => fun i j => if i = j then ![s.X x, s.Z x, s.Z x] i else 0) fun x => by simp only [(p x).2.1, (p x).2.2.1], fun _ _ => rfl, high_glued fun x => (p x).2.2.2.1,
      high_glued (f := fun x => up1 (s.P x)) fun x => by simp only [(p x).2.2.2.2.2.1], fun _ _ => rfl, high_glued fun x => (p x).2.2.2.2.1, fun _ _ => rfl, high_glued (f := fun x => up1 (s.Q x)) fun x => by simp only [(p x).2.2.2.2.2.2.1],
      high_glued (f := fun x => up1 (s.ζ x)) fun x => by simp only [(p x).2.2.2.2.2.2.2.1], high_glued (f := fun x => up1 (s.ξ x)) fun x => by simp only [(p x).2.2.2.2.2.2.2.2], fun j e i => ?_⟩
    show (e + A • (Pi.single i.succ 1 : Event)) 0 • run r j = e 0 • run r j
    simp [(Fin.succ_ne_zero i).symm]

/-- what the action reads of the world at an event -/
lemma sheet_big (g : Good s r A) (e : Event) : big (s.story r).F (s.story r).l e =
    sB (s.n (e 1)) (s.X (e 1)) (s.Z (e 1)) (deriv s.n (e 1) / s.n (e 1)) (deriv s.X (e 1) / (2 * s.X (e 1))) (deriv s.Z (e 1) / (2 * s.Z (e 1))) (s.y (e 1)) (deriv s.y (e 1)) s.ν (s.κ (e 1)) (deriv s.κ (e 1)) s.μ (s.P (e 1)) (s.Q (e 1)) (s.ζ (e 1)) (s.ξ (e 1)) := by
  obtain ⟨n0, X0, Z0⟩ := g.pos (e 1)
  have dn := ((g.n2.differentiable (by simp)) (e 1)).hasDerivAt
  have dX := ((g.X2.differentiable (by simp)) (e 1)).hasDerivAt
  have dZ := ((g.Z2.differentiable (by simp)) (e 1)).hasDerivAt
  have dy := ((g.y1.differentiable (by simp)) (e 1)).hasDerivAt
  have dk := ((g.k1.differentiable (by simp)) (e 1)).hasDerivAt
  have sl : ∀ {φ : ℝ → ℝ} {φ' : ℝ}, HasDerivAt φ φ' (e 1) → (fun i : Fin 3 => D i.succ (fun z : Event => φ (z 1)) e) = fun i => if i = 0 then φ' else 0 := fun h => funext fun i => by
    rw [high_D h]; exact if_congr ⟨fun q => Fin.succ_injective _ (show i.succ = Fin.succ 0 from q), fun q => by rw [q]; rfl⟩ rfl rfl
  have c0 : ∀ (x : ℝ), (fun i : Fin 3 => D i.succ (fun _ : Event => x) e) = fun _ => 0 := fun x => funext fun i => by unfold D; simp
  refine Prod.ext (Prod.ext rfl ?_) (Prod.ext (Prod.ext (Prod.ext rfl (sl dy)) (Prod.ext (Prod.ext rfl (c0 _)) (Prod.ext (Prod.ext rfl (sl dk)) (Prod.ext rfl (c0 _))))) (Prod.ext rfl ?_))
  · funext c a b
    show D c (fun z : Event => sg (s.n (z 1)) (s.X (z 1)) (s.Z (z 1)) a b) e = sk _ _ _ _ _ _ c a b
    have m : HasDerivAt (fun x => sg (s.n x) (s.X x) (s.Z x) a b) (if a = b then ![-2 * s.n (e 1) * deriv s.n (e 1), deriv s.X (e 1), deriv s.Z (e 1), deriv s.Z (e 1)] a else 0) (e 1) := by
      simp only [sg_apply]
      split_ifs
      · fin_cases a
        · exact (dn.fun_pow 2).fun_neg.congr_deriv (by simp)
        · exact dX
        · exact dZ
        · exact dZ
      · exact hasDerivAt_const _ _
    rw [high_D m]
    unfold sk
    by_cases hc : c = 1
    · by_cases hab : a = b
      · subst hab; simp only [hc, and_self, ite_true]
        fin_cases a <;> simp <;> field_simp
      · simp [hc, hab]
    · simp [hc]
  · show LCC9.spread (fun _ => (0 : Space)) e = 0
    unfold LCC9.spread D; simp
end
end LCC21
