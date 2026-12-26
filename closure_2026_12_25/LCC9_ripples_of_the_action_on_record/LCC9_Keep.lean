import LCC9_Small
/-! Q5 and Q6: the equations of small ripples and the energy they keep. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3

lemma dots (x y : Space) : ⟪x, y⟫ = ∑ i : Fin 3, x i * y i := by simp [PiLp.inner_apply, mul_comm]

/-! ### two fields with the same sum over the box -/
structure Same (L : ℝ) (u v : Event → ℝ) : Prop where
  l : IntegrableOn u (slab L)
  r : IntegrableOn v (slab L)
  eq : ∫ e in slab L, u e = ∫ e in slab L, v e
section
variable {J : Set ℝ} {L : ℝ} {u v u' v' : Event → ℝ}
lemma Same.add (h : Same L u v) (h' : Same L u' v') : Same L (fun e => u e + u' e) (fun e => v e + v' e) :=
  ⟨h.l.add h'.l, h.r.add h'.r, by rw [integral_add h.l h'.l, integral_add h.r h'.r, h.eq, h'.eq]⟩
lemma Same.mul (h : Same L u v) (k : ℝ) : Same L (fun e => k * u e) (fun e => k * v e) := ⟨h.l.const_mul k, h.r.const_mul k, by rw [integral_const_mul, integral_const_mul, h.eq]⟩
lemma Same.sum {u v : Fin 3 → Event → ℝ} (h : ∀ i, Same L (u i) (v i)) : Same L (fun e => ∑ i, u i e) (fun e => ∑ i, v i e) :=
  ⟨integrable_finsetSum _ fun i _ => (h i).l, integrable_finsetSum _ fun i _ => (h i).r, by
    rw [integral_finsetSum _ fun i _ => (h i).l, integral_finsetSum _ fun i _ => (h i).r]; exact Finset.sum_congr rfl fun i _ => (h i).eq⟩
lemma Same.to (h : Same L u v) (e1 : ∀ e, u' e = u e) (e2 : ∀ e, v' e = v e) : Same L u' v' := by rw [show u' = u from funext e1, show v' = v from funext e2]; exact h
lemma Same.trans {w : Event → ℝ} (h : Same L u v) (h' : Same L v w) : Same L u w := ⟨h.l, h'.r, h.eq.trans h'.eq⟩
lemma Try.same (hL : 0 < L) {f g : Event → ℝ} (h : Try J L f) (hf : Fine J g) (hg : Glued L g) (k : Fin 4) : Same L (fun e => LCC2.D k f e * g e) (fun e => f e * -LCC2.D k g e) := by
  obtain ⟨a, b, e⟩ := h.parts hL hf hg k
  refine ⟨a, b.neg.congr (ae_of_all _ fun e => by simp), e.trans ?_⟩
  rw [← integral_neg]; exact integral_congr_ae (ae_of_all _ fun e => by simp only [mul_neg])
end

section
variable {c : Par} {lam L : ℝ} {b : Space} {J : Set ℝ} {G : Rip}

/-! ### the three equations, as fields -/
noncomputable def eqC (c : Par) (lam : ℝ) (b : Space) (G : Rip) (e : Event) : ℝ :=
  ‖b‖ * D 0 (fun z => ⟪G.P z, dir b⟫) e + carry c ‖b‖ * ‖b‖ * (lap G.T e - lapB b G.T e) - lam / (8 * Real.pi * c.G) * lap (lap G.T) e
noncomputable def eqP (c : Par) (b : Space) (G : Rip) (e : Event) : Space :=
  grad G.Y e - ((‖b‖ * D 0 G.T e + stiff c ‖b‖ * ⟪G.P e, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (G.P e - ⟪G.P e, dir b⟫ • dir b))

lemma fD {f : Event → ℝ} (h : Fine J f) (k : Fin 4) : Fine J (D k f) := fun e he => cdD (h e he) k
lemma fLap {f : Event → ℝ} (h : Fine J f) : Fine J (lap f) := fun e he => ContDiffAt.sum fun i _ => cdD (cdD (h e he) _) _
lemma gLap {f : Event → ℝ} (h : Glued L f) : Glued L (lap f) := fun e i => Finset.sum_congr rfl fun k _ => ((h.D k.succ).D k.succ) e i
lemma fN {V : Event → Space} (h : Fine J V) (n : Space) : Fine J fun e => ⟪V e, n⟫ := fun e he => (h e he).inner ℝ contDiffAt_const
lemma fI {V : Event → Space} (h : Fine J V) (i : Fin 3) : Fine J fun e => V e i := fun e he => contDiffAt_euclidean.1 (h e he) i
lemma fSp {V : Event → Space} (h : Fine J V) : Fine J (spread V) := fun e he => ContDiffAt.sum fun i _ => cdD (contDiffAt_euclidean.1 (h e he) i) _
lemma gSp {V : Event → Space} (h : Glued L V) : Glued L (spread V) := fun e i => Finset.sum_congr rfl fun k _ => ((h.map fun v => v k).D k.succ) e i
lemma gGrad {f : Event → ℝ} (h : Glued L f) : Glued L (grad f) := fun e i => by ext k; exact h.D k.succ e i
lemma fC (F : Fits L J G) : Fine J (eqC c lam b G) := fun e he => by
  have l := fLap F.T e he
  have lb : ContDiffAt ℝ ∞ (lapB b G.T) e := ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => contDiffAt_const.mul (cdD (cdD (F.T e he) _) _)
  exact ((contDiffAt_const.mul (cdD (fN F.P (dir b) e he) 0)).add (contDiffAt_const.mul (l.sub lb))).sub (contDiffAt_const.mul (fLap (fLap F.T) e he))
lemma gC (F : Fits L J G) : Glued L (eqC c lam b G) := fun e i => by
  have h1 := ((F.glueP.map fun v => ⟪v, dir b⟫).D 0) e i
  have h3 : lapB b G.T (e + L • Pi.single i.succ 1) = lapB b G.T e := Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun j _ => by rw [((F.glueT.D j.succ).D k.succ) e i]
  unfold eqC; rw [h1, gLap F.glueT e i, h3, gLap (gLap F.glueT) e i]
lemma fP (F : Fits L J G) : Fine J (eqP c b G) := fun e he => by
  have n := fN F.P (dir b) e he
  exact (grad_cd (F.Y e he)).sub ((ContDiffAt.fun_smul ((contDiffAt_const.mul (cdD (F.T e he) 0)).add (contDiffAt_const.mul n)) contDiffAt_const).add (ContDiffAt.fun_smul contDiffAt_const ((F.P e he).sub (ContDiffAt.fun_smul n contDiffAt_const))))
lemma gP (F : Fits L J G) : Glued L (eqP c b G) := fun e i => by unfold eqP; rw [gGrad F.glueY e i, F.glueT.D 0 e i, F.glueP e i]

/-! ### by parts -/
lemma clock_same (hL : 0 < L) (F : Fits L J G) {f : Event → ℝ} (h : Try J L f) : Same L (fun e => Bl c lam b (vj G e) (vj ⟨f, 0, 0⟩ e)) (fun e => f e * eqC c lam b G e) := by
  have s0 := (h.same hL (fN F.P (dir b)) (F.glueP.map fun v => ⟪v, dir b⟫) 0).mul (-‖b‖)
  have s1 := (Same.sum fun i : Fin 3 => h.same hL (fD F.T i.succ) (F.glueT.D i.succ) i.succ).mul (-(carry c ‖b‖ * ‖b‖))
  have s2 := (Same.sum fun i : Fin 3 => Same.sum fun j : Fin 3 => (h.same hL (fD F.T j.succ) (F.glueT.D j.succ) i.succ).mul (dir b i * dir b j)).mul (carry c ‖b‖ * ‖b‖)
  have s3 : ∀ i : Fin 3, Same L (fun e => D i.succ (D i.succ f) e * lap G.T e) (fun e => f e * D i.succ (D i.succ (lap G.T)) e) := fun i =>
    ((h.D i.succ).same hL (fLap F.T) (gLap F.glueT) i.succ).trans (((h.same hL (fD (fLap F.T) i.succ) ((gLap F.glueT).D i.succ) i.succ).mul (-1)).to (fun e => by ring) (fun e => by ring))
  refine (((s0.add s1).add s2).add ((Same.sum s3).mul (-(lam / (8 * Real.pi * c.G))))).to (fun e => ?_) fun e => ?_
  · unfold Bl stB vj jet
    simp only [grad_nil0, Pi.zero_apply, inner_zero_left, inner_zero_right, mul_zero, zero_mul]
    rw [dots (grad G.T e) (grad f e), dots (grad G.T e) (dir b), dots (grad f e) (dir b), show ⟪b, G.P e⟫ = ‖b‖ * ⟪G.P e, dir b⟫ by
      unfold dir; rw [real_inner_smul_right, real_inner_comm]; by_cases hb : ‖b‖ = 0
      · rw [norm_eq_zero.1 hb]; simp
      · field_simp]
    simp only [grad, lap, Fin.sum_univ_three]; ring
  · unfold eqC lap lapB; simp only [Fin.sum_univ_three]; ring
lemma pot_same (hL : 0 < L) (F : Fits L J G) {f : Event → ℝ} (h : Try J L f) : Same L (fun e => Bl c lam b (vj G e) (vj ⟨0, f, 0⟩ e)) (fun e => f e * -spread G.P e) := by
  refine (Same.sum fun i : Fin 3 => h.same hL (fI F.P i) (F.glueP.map fun v => v i) i.succ).to (fun e => ?_) fun e => ?_
  · have j0 : jet ⟨0, f, 0⟩ e = 0 := jet_nil' _ _
    have t0 : D 0 (0 : Event → ℝ) e = 0 := D_nil' _ _
    unfold Bl vj; simp only [j0, t0]
    show ⟪(0 : Space), _⟫ + ⟪G.P e, grad f e⟫ - _ - D 0 G.T e * ⟪b, (0 : Space)⟫ - stB c lam b _ 0 = _
    unfold stB; rw [dots (G.P e) (grad f e)]
    simp only [grad, Prod.fst_zero, Prod.snd_zero, inner_zero_left, inner_zero_right, mul_zero, zero_mul, Pi.zero_apply, Finset.sum_const_zero, sub_zero, add_zero, zero_add]
    exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  · unfold spread; simp only [Fin.sum_univ_three]; ring
lemma flux_at (hb : b ≠ 0) (V : Event → Space) (e : Event) : Bl c lam b (vj G e) (vj ⟨0, 0, V⟩ e) = ⟪V e, eqP c b G e⟫ := by
  have t0 : D 0 (0 : Event → ℝ) e = 0 := D_nil' _ _
  have j0 : jet ⟨0, 0, V⟩ e = (0, 0, V e) := Prod.ext (grad_nil0 e) (Prod.ext (by funext i k; show D i.succ (D k.succ (0 : Event → ℝ)) e = 0; rw [show D k.succ (0 : Event → ℝ) = 0 from funext (D_nil' _)]; exact D_nil' _ _) rfl)
  unfold Bl vj; simp only [j0, t0, grad_nil0]
  unfold stB eqP jet
  simp only [inner_zero_left, inner_zero_right, mul_zero, zero_mul, Pi.zero_apply, Finset.sum_const_zero, sub_zero, add_zero]
  rw [inner_b hb, inner_sub_right, inner_add_right, real_inner_smul_right, real_inner_smul_right, inner_sub_right, real_inner_smul_right, real_inner_comm (V e) (G.P e)]; ring

/-! ### Q5 -/
lemma tests (h1 : c.D0 < 1) (hL : 0 < L) (hb : b ≠ 0) (hne : ‖b‖ ≠ c.edge) (hJ : IsOpen J) (F : Fits L J G) :
    (∀ f : Event → ℝ, Try J L f → (Settles c lam L b G (fun t => { G with T := fun e => G.T e + t * f e }) ↔ ∫ e in slab L, f e * eqC c lam b G e = 0)) ∧
    (∀ f : Event → ℝ, Try J L f → (Settles c lam L b G (fun t => { G with Y := fun e => G.Y e + t * f e }) ↔ ∫ e in slab L, f e * -spread G.P e = 0)) ∧
    ∀ V : Event → Space, Try J L V → IntegrableOn (fun e => ⟪V e, eqP c b G e⟫) (slab L) ∧ (Settles c lam L b G (fun t => { G with P := fun e => G.P e + t • V e }) ↔ ∫ e in slab L, ⟪V e, eqP c b G e⟫ = 0) := by
  have z1 : ContDiff ℝ ∞ (0 : Event → ℝ) := contDiff_const
  have z2 : ContDiff ℝ ∞ (0 : Event → Space) := contDiff_const
  refine ⟨fun f hf => ?_, fun f hf => ?_, fun V hV => ?_⟩
  · have s := clock_same (c := c) (lam := lam) (b := b) hL F hf
    have A : ∫ e in slab L, (⟪calm c b, grad (0 : Event → ℝ) e⟫ - c.W (carry c ‖b‖) * D 0 f e) = 0 := by
      simp only [grad_nil0, inner_zero_right, zero_sub]; rw [integral_neg, integral_const_mul, hf.flow hL 0, mul_zero, neg_zero]
    obtain ⟨g1, _, p, q, hpq, g0⟩ := hf
    have B : Brief p q ⟨f, 0, 0⟩ := ⟨g1, z1, z2, g0, fun _ _ => rfl, fun _ _ => rfl⟩
    have k := (settles_iff c lam (L := L) h1 hb hne hJ F.T F.Y F.P hpq B A).2
    rw [s.eq] at k; rw [← k]
    have : (fun t : ℝ => { G with T := fun e => G.T e + t * f e }) = fun t => plus G ⟨f, 0, 0⟩ t := funext fun t => by simp [plus]
    rw [this]
  · have s := pot_same (c := c) (lam := lam) (b := b) hL F hf
    have A : ∫ e in slab L, (⟪calm c b, grad f e⟫ - c.W (carry c ‖b‖) * D 0 (0 : Event → ℝ) e) = 0 := by
      have : ∀ e, ⟪calm c b, grad f e⟫ - c.W (carry c ‖b‖) * D 0 (0 : Event → ℝ) e = ∑ i : Fin 3, calm c b i * D i.succ f e := fun e => by rw [D_nil', mul_zero, sub_zero, dots]; rfl
      simp only [this]; rw [integral_finsetSum _ fun i _ => (hf.D i.succ).ok.const_mul _]
      exact Finset.sum_eq_zero fun i _ => by rw [integral_const_mul, hf.flow hL, mul_zero]
    obtain ⟨g1, _, p, q, hpq, g0⟩ := hf
    have B : Brief p q ⟨0, f, 0⟩ := ⟨z1, g1, z2, fun _ _ => rfl, g0, fun _ _ => rfl⟩
    have k := (settles_iff c lam (L := L) h1 hb hne hJ F.T F.Y F.P hpq B A).2
    rw [s.eq] at k; rw [← k]
    have : (fun t : ℝ => { G with Y := fun e => G.Y e + t * f e }) = fun t => plus G ⟨0, f, 0⟩ t := funext fun t => by simp [plus]
    rw [this]
  · have A : ∫ e in slab L, (⟪calm c b, grad (0 : Event → ℝ) e⟫ - c.W (carry c ‖b‖) * D 0 (0 : Event → ℝ) e) = 0 := by simp [grad_nil0, D_nil']
    obtain ⟨g1, _, p, q, hpq, g0⟩ := hV
    have B : Brief p q ⟨0, 0, V⟩ := ⟨z1, z1, g1, fun _ _ => rfl, fun _ _ => rfl, g0⟩
    have k := settles_iff c lam (L := L) h1 hb hne hJ F.T F.Y F.P hpq B A
    simp only [flux_at hb] at k
    have : (fun t : ℝ => { G with P := fun e => G.P e + t • V e }) = fun t => plus G ⟨0, 0, V⟩ t := funext fun t => by simp [plus]
    rw [this]; exact k

lemma small_iff (h1 : c.D0 < 1) (hL : 0 < L) (hb : b ≠ 0) (hne : ‖b‖ ≠ c.edge) (hJ : IsOpen J) (F : Fits L J G) : Small c lam L b J G ↔ Obeys c lam b J G := by
  obtain ⟨t1, t2, t3⟩ := tests (lam := lam) h1 hL hb hne hJ F
  have off : ∀ {f : Event → ℝ}, Try J L f → ∀ g : Event → ℝ, (∀ e, e 0 ∈ J → g e = 0) → ∫ e in slab L, f e * g e = 0 := fun {f} hf g hg => by
    obtain ⟨_, _, p, q, hpq, g0⟩ := hf
    have : ∀ e, f e * g e = 0 := fun e => by
      by_cases he : e 0 ∈ J
      · rw [hg e he, mul_zero]
      · rw [g0 e fun k => he (hpq k), zero_mul]
    simp only [this]; simp
  constructor
  · intro S
    refine ⟨?_, fun e he => ?_, ?_⟩
    · refine hears hL hJ (fSp F.P) (gSp F.glueP) fun φ hφ => ?_
      have T := hφ.cut (fSp F.P) (gSp F.glueP)
      have k := (t2 _ T).1 (S.potential _ T)
      have : ∀ e : Event, φ (e 0) * spread G.P e * spread G.P e = -((φ (e 0) • spread G.P e) * -spread G.P e) := fun e => by rw [smul_eq_mul]; ring
      simp only [this, integral_neg, neg_eq_zero]; exact k
    · refine sub_eq_zero.1 ?_
      show eqP c b G e = 0
      ext i
      refine hears hL hJ (fI (fP (c := c) (b := b) F) i) ((gP (c := c) (b := b) F).map fun v => v i) (fun φ hφ => ?_) e he
      have T : Try J L fun e => φ (e 0) • (eqP c b G e i • (EuclideanSpace.single i 1 : Space)) := hφ.cut (fun e he => ContDiffAt.fun_smul (fI (fP F) i e he) contDiffAt_const) ((gP F).map fun v => v i • (EuclideanSpace.single i 1 : Space))
      have k := (t3 _ T).2.1 (S.flux _ T)
      have : ∀ e : Event, φ (e 0) * eqP c b G e i * eqP c b G e i = ⟪φ (e 0) • (eqP c b G e i • (EuclideanSpace.single i 1 : Space)), eqP c b G e⟫ := fun e => by
        rw [real_inner_smul_left, real_inner_smul_left, EuclideanSpace.inner_single_left]; simp; ring
      simp only [this]; exact k
    · refine hears hL hJ (fC F) (gC F) fun φ hφ => ?_
      have T := hφ.cut (fC (c := c) (lam := lam) (b := b) F) (gC F)
      exact (t1 _ T).1 (S.clock _ T)
  · intro O
    refine ⟨fun f hf => (t1 f hf).2 (off hf _ O.clock), fun f hf => (t2 f hf).2 (off hf _ fun e he => by rw [O.charge e he, neg_zero]), fun V hV => (t3 V hV).2.2 ?_⟩
    obtain ⟨_, _, p, q, hpq, g0⟩ := hV
    have : ∀ e, ⟪V e, eqP c b G e⟫ = 0 := fun e => by
      by_cases he : e 0 ∈ J
      · have : eqP c b G e = 0 := sub_eq_zero.2 (O.push e he)
        rw [this, inner_zero_right]
      · rw [g0 e fun k => he (hpq k), inner_zero_left]
    simp only [this]; simp

theorem q5 : Q5 := fun c _ _ _ _ _ h1 hL hb hne hJ F => ⟨slope_deriv c h1 (nb hb) hne, small_iff h1 hL hb hne hJ F⟩

/-! ### Q6 -/
lemma st_cd : ContDiff ℝ ∞ (st c lam b) := by
  have p : ContDiff ℝ ∞ fun j : Jet => j.2.2 := contDiff_snd.comp contDiff_snd
  have g : ContDiff ℝ ∞ fun j : Jet => j.1 := contDiff_fst
  have s : ContDiff ℝ ∞ fun j : Jet => ∑ i, j.2.1 i i := ContDiff.sum fun i _ => (l2 i i).contDiff
  have pn := (p.inner ℝ (contDiff_const (c := dir b))).pow 2
  have gn := (g.inner ℝ (contDiff_const (c := dir b))).pow 2
  exact (((contDiff_const.mul pn).add (contDiff_const.mul ((p.norm_sq ℝ).sub pn))).add (contDiff_const.mul ((g.norm_sq ℝ).sub gn))).add (contDiff_const.mul (s.pow 2))
lemma st_fd (j j' : Jet) : fderiv ℝ (st c lam b) j j' = stB c lam b j j' := by
  have l : HasDerivAt (fun t : ℝ => j + t • j') j' 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const j').const_add j
  have h : HasFDerivAt (st c lam b) (fderiv ℝ (st c lam b) j) (j + (0 : ℝ) • j') := by rw [zero_smul, add_zero]; exact (st_cd.differentiable (by simp) j).hasFDerivAt
  have a := h.comp_hasDerivAt (0 : ℝ) l
  have e : st c lam b ∘ (fun t : ℝ => j + t • j') = fun t => st c lam b j + t * stB c lam b j j' + t ^ 2 * st c lam b j' := funext fun t => st_plus c lam j j' t
  rw [e] at a
  have d := ((((hasDerivAt_id (0 : ℝ)).mul_const (stB c lam b j j')).const_add (st c lam b j)).fun_add (((hasDerivAt_id (0 : ℝ)).fun_pow 2).mul_const (st c lam b j'))).congr_deriv (show _ = stB c lam b j j' by simp)
  exact a.unique d
lemma store_eq (G : Rip) : store c lam b G = fun e => st c lam b (jet G e) := rfl
lemma store_cd (F : Fits L J G) : Fine J (store c lam b G) := fun e he => by
  have k0 : ContDiffAt ℝ ∞ (st c lam b) (jet G e) := st_cd.contDiffAt
  have k : ContDiffAt ℝ ∞ (fun z => st c lam b (jet G z)) e := ContDiffAt.comp e (g := st c lam b) (f := jet G) k0 (jet_cd (F.T e he) (F.P e he))
  rw [store_eq]; exact k
lemma store_rate (F : Fits L J G) {e : Event} (he : e 0 ∈ J) : D 0 (store c lam b G) e = stB c lam b (jet G e) (jet (rate G) e) := by
  have q : HasFDerivAt (fun z => st c lam b (jet G z)) ((fderiv ℝ (st c lam b) (jet G e)).comp (fderiv ℝ (jet G) e)) e := (st_cd.differentiable (by simp) _).hasFDerivAt.comp e ((jet_cd (F.T e he) (F.P e he)).differentiableAt (by simp)).hasFDerivAt
  unfold D; rw [store_eq, q.fderiv, ContinuousLinearMap.comp_apply, jet_rate (F.T e he) (F.P e he), st_fd]
lemma store_glue (F : Fits L J G) : Glued L (store c lam b G) := fun e i => by unfold store; rw [F.glueP e i, gGrad F.glueT e i, gLap F.glueT e i]

/-- the energy of a small ripple gives nothing with the rate of any switch -/
lemma store_kept (h1 : c.D0 < 1) (hL : 0 < L) (hb : b ≠ 0) (hne : ‖b‖ ≠ c.edge) (hJ : IsOpen J) (F : Fits L J G) (S : Small c lam L b J G) {φ : ℝ → ℝ} (hφ : Fit J φ) :
    ∫ e in slab L, deriv φ (e 0) * store c lam b G e = 0 := by
  have O := (small_iff h1 hL hb hne hJ F).1 S
  obtain ⟨t1, _, t3⟩ := tests (lam := lam) h1 hL hb hne hJ F
  have ro : Fine J (rate G).P := fun e he => contDiffAt_euclidean.2 fun i => cdD (contDiffAt_euclidean.1 (F.P e he) i) 0
  have gr : Glued L (rate G).P := fun e i => by ext k; exact ((F.glueP.map fun v => v k).D 0) e i
  have T1 := hφ.cut (fD F.T 0) (F.glueT.D 0)
  have T2 := hφ.cut ro gr
  have s1 := clock_same (c := c) (lam := lam) (b := b) hL F T1
  have k1 := s1.eq.trans ((t1 _ T1).1 (S.clock _ T1))
  obtain ⟨i2, k2⟩ := t3 _ T2
  have k2 := k2.1 (S.flux _ T2)
  have T3 : Try J L fun e : Event => φ (e 0) • (D 0 G.T e * ⟪b, G.P e⟫) := hφ.cut (fun e he => (fD F.T 0 e he).mul (contDiffAt_const.inner ℝ (F.P e he))) ((F.glueT.D 0).pair F.glueP fun x v => x * ⟪b, v⟫)
  have T4 : Try J L fun e : Event => φ (e 0) • store c lam b G e := hφ.cut (store_cd F) (store_glue F)
  have T5 : ∀ i : Fin 3, Try J L fun e : Event => φ (e 0) • (rate G).P e i := fun i => hφ.cut (fI ro i) (gr.map fun v => v i)
  have s5 := Same.sum fun i : Fin 3 => (T5 i).same hL F.Y F.glueY i.succ
  -- no charge moves: nothing on the left of s5
  have z5 : ∀ e : Event, ∑ i : Fin 3, D i.succ (fun e : Event => φ (e 0) • (rate G).P e i) e * G.Y e = 0 := fun e => by
    by_cases he : e 0 ∈ J
    · have a : ∀ i : Fin 3, D i.succ (fun e : Event => φ (e 0) • (rate G).P e i) e = φ (e 0) * D i.succ (fun e => (rate G).P e i) e := fun i => by
        have pd := ((hφ.1.differentiable (by simp)) (e 0)).hasDerivAt
        have := D_mul (time_at pd).differentiableAt ((fI ro i e he).differentiableAt (by simp)) i.succ
        rw [timeline, zero_mul, add_zero] at this; exact this
      have sp : spread G.P =ᶠ[𝓝 e] fun _ => 0 := by filter_upwards [soon' hJ he] with z hz using O.charge z hz
      have q : ∑ i : Fin 3, D i.succ (fun e => (rate G).P e i) e = 0 := by
        have q0 : D 0 (spread G.P) e = 0 := by unfold D; rw [sp.fderiv_eq]; simp
        have dd : ∀ i : Fin 3, DifferentiableAt ℝ (D i.succ fun z => G.P z i) e := fun i => (fD (fI F.P i) i.succ e he).differentiableAt (by simp)
        have q1 : D 0 (spread G.P) e = ∑ i : Fin 3, D 0 (D i.succ fun z => G.P z i) e := by
          have : HasFDerivAt (spread G.P) (∑ i : Fin 3, fderiv ℝ (D i.succ fun z => G.P z i) e) e := HasFDerivAt.fun_sum fun i _ => (dd i).hasFDerivAt
          unfold D at this ⊢; rw [this.fderiv, sum_apply]
        rw [← q0, q1]; exact Finset.sum_congr rfl fun i _ => D_sw (fI F.P i e he) i.succ 0
      simp only [a, mul_assoc]; rw [← Finset.mul_sum, ← Finset.sum_mul, q, zero_mul, mul_zero]
    · obtain ⟨_, _, p, q, hpq, g0⟩ := hφ.cut (E := ℝ) (L := L) (f := fun _ => 1) (fun _ _ => contDiffAt_const) (fun _ _ => rfl)
      refine Finset.sum_eq_zero fun i _ => ?_
      rw [D_out (a := p) (b := q) (fun z hz => by have := g0 z hz; simp only [smul_eq_mul, mul_one] at this; rw [this, zero_smul]) i.succ e fun k => he (hpq k), zero_mul]
  have k5 : ∫ e in slab L, ∑ i : Fin 3, (φ (e 0) • (rate G).P e i) * -D i.succ G.Y e = 0 := by rw [← s5.eq]; simp only [z5]; simp
  have i6 := hφ.d.ok (L := L) fun e he => (store_cd (c := c) (lam := lam) (b := b) F e he).continuousAt
  -- the pointwise identity
  have key : ∀ e : Event, deriv φ (e 0) * store c lam b G e = D 0 (fun e : Event => φ (e 0) • store c lam b G e) e + D 0 (fun e : Event => φ (e 0) • (D 0 G.T e * ⟪b, G.P e⟫)) e
      + ((∑ i : Fin 3, (φ (e 0) • (rate G).P e i) * -D i.succ G.Y e) + (Bl c lam b (vj G e) (vj ⟨fun e => φ (e 0) • D 0 G.T e, 0, 0⟩ e) + ⟪φ (e 0) • (rate G).P e, eqP c b G e⟫)) := fun e => by
    by_cases he : e 0 ∈ J
    · have pd := ((hφ.1.differentiable (by simp)) (e 0)).hasDerivAt
      have cut : ∀ {f : Event → ℝ}, DifferentiableAt ℝ f e → ∀ k, D k (fun e : Event => φ (e 0) • f e) e = φ (e 0) * D k f e + (if k = 0 then deriv φ (e 0) else 0) * f e := fun {f} hf k => by
        refine (D_mul (time_at pd).differentiableAt hf k).trans ?_
        refine Fin.cases ?_ (fun i => ?_) k
        · rw [timeD pd, ite_eq_left rfl]
        · rw [timeline, ite_eq_right (Fin.succ_ne_zero i)]
      have dT := (fD F.T 0 e he).differentiableAt (by simp)
      have dI : DifferentiableAt ℝ (fun e => ⟪b, G.P e⟫) e := (contDiffAt_const.inner ℝ (F.P e he)).differentiableAt (by simp)
      have dIe : D 0 (fun e => ⟪b, G.P e⟫) e = ⟪b, (rate G).P e⟫ := by
        have : (fun e => ⟪b, G.P e⟫) = fun e => ∑ i : Fin 3, b i * G.P e i := funext fun e => dots _ _
        have h : HasFDerivAt (fun e => ∑ i : Fin 3, b i * G.P e i) (∑ i : Fin 3, b i • fderiv ℝ (fun z => G.P z i) e) e := HasFDerivAt.fun_sum fun i _ => ((fI F.P i e he).differentiableAt (by simp)).hasFDerivAt.const_mul _
        unfold D; rw [this, h.fderiv, dots]
        show (∑ i : Fin 3, b i • fderiv ℝ (fun z => G.P z i) e) (Pi.single 0 1) = _
        rw [sum_apply]; rfl
      rw [cut ((store_cd F e he).differentiableAt (by simp)) 0, cut (dT.fun_mul dI) 0, D_mul dT dI, dIe, store_rate F he, ite_eq_left rfl, ← flux_at (lam := lam) hb (G := G) (fun e => φ (e 0) • (rate G).P e) e]
      -- slopes of the two changes, together, are the switch times the ripple's rate
      have near : ∀ᶠ z in 𝓝 e, ContDiffAt ℝ ∞ (D 0 G.T) z := (soon' hJ he).mono fun z hz => fD F.T 0 z hz
      have cut' : ∀ (k : Fin 3), D k.succ (fun e : Event => φ (e 0) • D 0 G.T e) =ᶠ[𝓝 e] fun z => φ (z 0) * D k.succ (D 0 G.T) z := fun k => near.mono fun z hz => by
        have pz := ((hφ.1.differentiable (by simp)) (z 0)).hasDerivAt
        refine (D_mul (time_at pz).differentiableAt (hz.differentiableAt (by simp)) k.succ).trans ?_
        rw [timeline, zero_mul, add_zero]
      have h2 : ∀ i k : Fin 3, D i.succ (D k.succ fun e : Event => φ (e 0) • D 0 G.T e) e = φ (e 0) * D i.succ (D k.succ (D 0 G.T)) e := fun i k => by
        have : D i.succ (D k.succ fun e : Event => φ (e 0) • D 0 G.T e) e = D i.succ (fun z => φ (z 0) * D k.succ (D 0 G.T) z) e := by
          show fderiv ℝ (D k.succ fun e : Event => φ (e 0) • D 0 G.T e) e _ = _; rw [Filter.EventuallyEq.fderiv_eq (cut' k)]; rfl
        rw [this, D_mul (time_at pd).differentiableAt ((fD (fD F.T 0) k.succ e he).differentiableAt (by simp)), timeline, zero_mul, add_zero]
      have w1 : vj ⟨fun e => φ (e 0) • D 0 G.T e, 0, 0⟩ e = (φ (e 0) * D 0 (D 0 G.T) e + deriv φ (e 0) * D 0 G.T e, 0, (φ (e 0) • grad (D 0 G.T) e, φ (e 0) • (fun i k => D i.succ (D k.succ (D 0 G.T)) e), 0)) := by
        refine Prod.ext ?_ (Prod.ext (grad_nil0 e) (Prod.ext ?_ (Prod.ext ?_ rfl)))
        · show D 0 (fun e : Event => φ (e 0) • D 0 G.T e) e = _; rw [cut dT 0, ite_eq_left rfl]
        · ext i; exact (cut' i).self_of_nhds
        · funext i k; exact h2 i k
      have w2 : vj ⟨0, 0, fun e => φ (e 0) • (rate G).P e⟩ e = (0, 0, (0, 0, φ (e 0) • (rate G).P e)) :=
        Prod.ext (D_nil' _ _) (Prod.ext (grad_nil0 e) (Prod.ext (grad_nil0 e) (Prod.ext (by funext i k; show D i.succ (D k.succ (0 : Event → ℝ)) e = 0; rw [show D k.succ (0 : Event → ℝ) = 0 from funext (D_nil' _)]; exact D_nil' _ _) rfl)))
      have y : ∑ i : Fin 3, (φ (e 0) • (rate G).P e i) * -D i.succ G.Y e = -(φ (e 0) * ⟪(rate G).P e, grad G.Y e⟫) := by
        rw [dots]; simp only [grad, smul_eq_mul, Fin.sum_univ_three]; ring
      rw [w1, w2, y]
      unfold Bl stB vj jet rate
      simp only [inner_zero_left, inner_zero_right, real_inner_smul_left, real_inner_smul_right, mul_zero, zero_mul, Pi.zero_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_const_zero, ← Finset.mul_sum, add_zero, zero_add, sub_zero]
      ring
    · obtain ⟨_, _, p, q, hpq, g0⟩ := hφ.cut (E := ℝ) (L := L) (f := fun _ => 1) (fun _ _ => contDiffAt_const) (fun _ _ => rfl)
      have he' : e 0 ∉ Icc p q := fun k => he (hpq k)
      have o : ∀ z : Event, z 0 ∉ Icc p q → φ (z 0) = 0 := fun z hz => by have := g0 z hz; simpa only [smul_eq_mul, mul_one] using this
      have oE : ∀ f : Event → ℝ, D 0 (fun e : Event => φ (e 0) • f e) e = 0 := fun f => D_out (a := p) (b := q) (fun z hz => by rw [o z hz, zero_smul]) 0 e he'
      have o4 : deriv φ (e 0) = 0 := by
        have t : D 0 (fun e : Event => φ (e 0)) e = 0 := D_out (a := p) (b := q) o 0 e he'
        rw [timeD ((hφ.1.differentiable (by simp)) (e 0)).hasDerivAt] at t; exact t
      have B : Brief p q ⟨fun e => φ (e 0) • D 0 G.T e, 0, 0⟩ := ⟨T1.1, contDiff_const, contDiff_const, fun z hz => by simp only [o z hz, zero_smul], fun _ _ => rfl, fun _ _ => rfl⟩
      rw [vj_out B e he', oE, oE, o4, o e he']; simp [Bl, stB]
  simp only [key]
  have j1 := (T4.D 0).ok; have j2 := (T3.D 0).ok
  have sum5 : ∀ {A B C D E : Event → ℝ}, IntegrableOn A (slab L) → IntegrableOn B (slab L) → IntegrableOn C (slab L) → IntegrableOn D (slab L) → IntegrableOn E (slab L) →
      ∫ e in slab L, (A e + B e + (C e + (D e + E e))) = (∫ e in slab L, A e) + (∫ e in slab L, B e) + ((∫ e in slab L, C e) + ((∫ e in slab L, D e) + ∫ e in slab L, E e)) := fun {A B C D E} a b c d e => by
    have ab : IntegrableOn (fun e => A e + B e) (slab L) := a.add b
    have de : IntegrableOn (fun x => D x + E x) (slab L) := d.add e
    have cde : IntegrableOn (fun x => C x + (D x + E x)) (slab L) := c.add de
    rw [integral_add ab cde, integral_add a b, integral_add c de, integral_add d e]
  refine (sum5 j1 j2 s5.r s1.l i2).trans ?_
  rw [k5, k1, k2, T4.flow hL 0, T3.flow hL 0]; simp

theorem q6 : Q6 := by
  intro c lam L b J G h1 hl hL hb hne hJ hc F S
  have a := keep hL hJ hc (fun e he => (store_cd (c := c) (lam := lam) (b := b) F e he).of_le one_le_inf) (store_glue F) fun φ hφ => store_kept h1 hL hb hne hJ F S hφ
  have n1 := dir_norm hb
  have cs : ∀ v : Space, ⟪v, dir b⟫ ^ 2 ≤ ‖v‖ ^ 2 := fun v => by
    have := abs_real_inner_le_norm v (dir b); rw [n1, mul_one] at this
    rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) this 2
  have P := carry_pos c (nb hb); have B := nb hb
  have r := ratio c (nb hb)
  have q0 : 0 < ‖b‖ / carry c ‖b‖ := div_pos B P
  refine ⟨a, fun e => ⟨cs _, cs _⟩, q0, r, fun t ht t' ht' => ?_⟩
  have cP : ∀ e, e 0 ∈ J → ContinuousAt (fun e => ‖G.P e‖ ^ 2) e := fun e he => (F.P e he).continuousAt.norm.pow 2
  have cT : ∀ e, e 0 ∈ J → ContinuousAt (fun e => lap G.T e ^ 2) e := fun e he => (fLap F.T e he).continuousAt.pow 2
  rw [← a t ht t' ht', ← integral_const_mul, ← integral_const_mul]
  have i1 := (cube_ok (L := L) cP ht).const_mul (‖b‖ / carry c ‖b‖ / 2)
  have i2 := (cube_ok (L := L) cT ht).const_mul (lam / (16 * Real.pi * c.G))
  rw [← integral_add i1 i2]
  refine setIntegral_mono_on (i1.add i2) (cube_ok (L := L) (fun e he => (store_cd (c := c) (lam := lam) (b := b) F e he).continuousAt) ht) measurableSet_Icc fun x _ => ?_
  unfold store
  have g := sub_nonneg.2 (cs (grad G.T (Fin.cons t x)))
  have t1 : 0 ≤ carry c ‖b‖ * ‖b‖ / 2 * (‖grad G.T (Fin.cons t x)‖ ^ 2 - ⟪grad G.T (Fin.cons t x), dir b⟫ ^ 2) := mul_nonneg (by positivity) g
  have t2 := mul_nonneg (sub_nonneg.2 r) (sq_nonneg ⟪G.P (Fin.cons t x), dir b⟫)
  nlinarith
end
end LCC9
