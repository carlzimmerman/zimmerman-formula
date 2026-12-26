import LCC10_S2
/-! S3: which small and short ripples the action allows. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube)
variable {k : ℕ} {c : Par} {lam : ℝ} {b : Space} {m : Fin k → ℝ} {G X : Rip k} {J : Set ℝ} {C : Set Event} {e : Event}

/-- the slope of the push's potential that a flux p asks for -/
noncomputable def pull (c : Par) (b p : Space) : Space := (stiff c ‖b‖ * ⟪p, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (p - ⟪p, dir b⟫ • dir b)
lemma toll_plus (c : Par) (b p q : Space) (t : ℝ) : toll c b (p + t • q) = toll c b p + t * ⟪q, pull c b p⟫ + t ^ 2 * toll c b q := by
  have n : ‖p + t • q‖ ^ 2 = ‖p‖ ^ 2 + 2 * t * ⟪q, p⟫ + t ^ 2 * ‖q‖ ^ 2 := by
    rw [norm_add_sq_real, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, real_inner_comm q p]; ring
  unfold toll pull; rw [n]
  simp only [inner_add_left, real_inner_smul_left, inner_add_right, real_inner_smul_right, inner_sub_right]
  ring

/-- the bending rate less its even part -/
noncomputable def bnd (lam : ℝ) (G : Rip k) (e : Event) (i j : Fin 3) : ℝ := rate G e i j - one i j ((1 + lam) * swell G e)
/-- the action's part that is linear in G and in X -/
noncomputable def cross (c : Par) (lam : ℝ) (b : Space) (m : Fin k → ℝ) (G X : Rip k) (e : Event) : ℝ :=
  (2 * ∑ i, ∑ j, rate G e i j * rate X e i j - 2 * (1 + lam) * (swell G e * swell X e) + G.a e * bent X e + X.a e * bent G e) / (16 * Real.pi * c.G)
  + ⟪G.p e, grad X.u e⟫ + ⟪X.p e, grad G.u e⟫ - G.a e * ⟪X.p e, b⟫ - X.a e * ⟪G.p e, b⟫ - ⟪X.p e, pull c b (G.p e)⟫ + ∑ j, m j * ∑ i : Fin 3, D 0 (fun z => G.x j z i) e * D 0 (fun z => X.x j z i) e

section
variable (S : Smooth J G) (B : Bump {e | e 0 ∈ J} X) (he : e 0 ∈ J)
lemma cS (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => G.s z i j) e := contDiffAt_pi.1 (contDiffAt_pi.1 (S.s e he) i) j
lemma cB (S : Smooth J G) (he : e 0 ∈ J) (i : Fin 3) : ContDiffAt ℝ ∞ (fun z => G.b z i) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.b e he) i
lemma cP (S : Smooth J G) (he : e 0 ∈ J) (i : Fin 3) : ContDiffAt ℝ ∞ (fun z => G.p z i) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.p e he) i
lemma cX (S : Smooth J G) (he : e 0 ∈ J) (j : Fin k) (i : Fin 3) : ContDiffAt ℝ ∞ (fun z => G.x j z i) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.x j e he) i
lemma Bump.smooth {A : Set Event} (B : Bump A X) : Smooth J X := by
  obtain ⟨C, hC, _, h0⟩ := B.ends
  refine ⟨fun e _ => B.a.contDiffAt, fun e _ => B.b.contDiffAt, fun e _ => B.s.contDiffAt, fun e _ => B.u.contDiffAt, fun e _ => B.p.contDiffAt, fun j e _ => (B.x j).contDiffAt, B.sym, fun j t t' _ => ?_⟩
  obtain ⟨M, hM⟩ := hC.exists_bound_of_continuousOn (B.x j).continuous.continuousOn
  refine ⟨max M 0, fun e _ => ?_⟩
  by_cases h : e ∈ C
  · exact (hM e h).trans (le_max_left _ _)
  · rw [(h0 e h).2.2.2.2.2 j, norm_zero]; exact le_max_right _ _
lemma cr (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => rate G z i j) e :=
  (((D_cd' (cS S he i j) 0 (by simp)).sub (D_cd' (cB S he j) i.succ (by simp))).sub (D_cd' (cB S he i) j.succ (by simp))).div_const 2
lemma csw (S : Smooth J G) (he : e 0 ∈ J) : ContDiffAt ℝ ∞ (swell G) e := ContDiffAt.sum fun i _ => cr S he i i
lemma one_cd {f : Event → ℝ} (h : ContDiffAt ℝ ∞ f e) (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => one i j (f z)) e := by unfold one; split_ifs; exacts [h, contDiffAt_const]
lemma cbn (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => bnd lam G z i j) e := (cr S he i j).sub (one_cd (contDiffAt_const.mul (csw S he)) i j)
lemma cbt (S : Smooth J G) (he : e 0 ∈ J) : ContDiffAt ℝ ∞ (bent G) e := ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (D_cd' (D_cd' (cS S he i j) j.succ (by simp)) i.succ (by simp)).sub (D_cd' (D_cd' (cS S he j j) i.succ (by simp)) i.succ (by simp))

lemma plus_smooth (S : Smooth J G) (SX : Smooth J X) (t : ℝ) : Smooth J (plus G X t) where
  a e h := (S.a e h).add (contDiffAt_const.mul (SX.a e h))
  b e h := (S.b e h).add (contDiffAt_const.fun_smul (SX.b e h))
  s e h := (S.s e h).add (contDiffAt_const.fun_smul (SX.s e h))
  u e h := (S.u e h).add (contDiffAt_const.mul (SX.u e h))
  p e h := (S.p e h).add (contDiffAt_const.fun_smul (SX.p e h))
  x j e h := (S.x j e h).add (contDiffAt_const.fun_smul (SX.x j e h))
  sym e i j := by simp only [plus, Pi.add_apply, Pi.smul_apply, S.sym e i j, SX.sym e i j]
  near j t1 t2 h := by
    obtain ⟨M, hM⟩ := S.near j t1 t2 h; obtain ⟨M', hM'⟩ := SX.near j t1 t2 h
    refine ⟨M + |t| * M', fun e he => (norm_add_le _ _).trans (add_le_add (hM e he) ?_)⟩
    rw [norm_smul, Real.norm_eq_abs]; exact mul_le_mul_of_nonneg_left (hM' e he) (abs_nonneg _)

lemma rate_plus (S : Smooth J G) (SX : Smooth J X) (he : e 0 ∈ J) (t : ℝ) (i j : Fin 3) : rate (plus G X t) e i j = rate G e i j + t * rate X e i j := by
  have a := ((HasD.of (c := 0) (cS S he i j)).add ((HasD.of (c := 0) (cS SX he i j)).cmul t)).v
  have b := ((HasD.of (c := i.succ) (cB S he j)).add ((HasD.of (c := i.succ) (cB SX he j)).cmul t)).v
  have d := ((HasD.of (c := j.succ) (cB S he i)).add ((HasD.of (c := j.succ) (cB SX he i)).cmul t)).v
  unfold rate
  rw [show D 0 (fun z => (plus G X t).s z i j) e = _ from a, show D i.succ (fun z => (plus G X t).b z j) e = _ from b, show D j.succ (fun z => (plus G X t).b z i) e = _ from d]; ring
lemma DD_plus (oJ : IsOpen J) {f g : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ ∞ f e) (hg : ∀ e, e 0 ∈ J → ContDiffAt ℝ ∞ g e) (he : e 0 ∈ J) (t : ℝ) (i j : Fin 4) : D i (D j fun z => f z + t * g z) e = D i (D j f) e + t * D i (D j g) e := by
  have n : D j (fun z => f z + t * g z) =ᶠ[𝓝 e] fun z => D j f z + t * D j g z := by
    filter_upwards [(slab oJ).mem_nhds he] with z hz
    exact ((HasD.of (hf z hz)).add ((HasD.of (hg z hz)).cmul t)).v
  rw [D_near n]; exact ((HasD.of (D_cd' (hf e he) j (by simp))).add ((HasD.of (D_cd' (hg e he) j (by simp))).cmul t)).v
lemma bent_plus (oJ : IsOpen J) (S : Smooth J G) (SX : Smooth J X) (he : e 0 ∈ J) (t : ℝ) : bent (plus G X t) e = bent G e + t * bent X e := by
  have h := fun i j a b => DD_plus oJ (fun e he => cS S he i j) (fun e he => cS SX he i j) he t a b
  unfold bent
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
  rw [show D i.succ (D j.succ fun z => (plus G X t).s z i j) e = _ from h i j i.succ j.succ, show D i.succ (D i.succ fun z => (plus G X t).s z j j) e = _ from h j j i.succ i.succ]; ring
lemma soft_plus (oJ : IsOpen J) (S : Smooth J G) (SX : Smooth J X) (he : e 0 ∈ J) (t : ℝ) : soft c lam b m (plus G X t) e = soft c lam b m G e + t * cross c lam b m G X e + t ^ 2 * soft c lam b m X e := by
  have gu : grad (plus G X t).u e = grad G.u e + t • grad X.u e := by
    ext i; exact ((HasD.of (c := i.succ) (S.u e he)).add ((HasD.of (c := i.succ) (SX.u e he)).cmul t)).v
  have dx : ∀ j i, D 0 (fun z => (plus G X t).x j z i) e = D 0 (fun z => G.x j z i) e + t * D 0 (fun z => X.x j z i) e := fun j i => ((HasD.of (c := 0) (cX S he j i)).add ((HasD.of (c := 0) (cX SX he j i)).cmul t)).v
  have ms : ∑ j, m j / 2 * ∑ i : Fin 3, D 0 (fun z => (plus G X t).x j z i) e ^ 2 = ∑ j, m j / 2 * ∑ i : Fin 3, D 0 (fun z => G.x j z i) e ^ 2 + t * ∑ j, m j * ∑ i : Fin 3, D 0 (fun z => G.x j z i) e * D 0 (fun z => X.x j z i) e + t ^ 2 * ∑ j, m j / 2 * ∑ i : Fin 3, D 0 (fun z => X.x j z i) e ^ 2 := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    simp only [dx, Fin.sum_univ_three]; ring
  have pp : (plus G X t).p e = G.p e + t • X.p e := rfl
  have aa : (plus G X t).a e = G.a e + t * X.a e := rfl
  unfold soft cross
  rw [ms, gu, pp, aa, toll_plus, bent_plus oJ S SX he]
  simp only [swell, rate_plus S SX he, inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right, Fin.sum_univ_three]
  ring
end

/-! ### what is left over, field by field -/
noncomputable def ra (c : Par) (b : Space) (G : Rip k) (e : Event) : ℝ := bent G e / (16 * Real.pi * c.G) - ⟪G.p e, b⟫
noncomputable def rb (c : Par) (lam : ℝ) (G : Rip k) (j : Fin 3) (e : Event) : ℝ := 2 * (∑ i : Fin 3, D i.succ (fun z => bnd lam G z i j) e) / (16 * Real.pi * c.G)
noncomputable def rs (c : Par) (lam : ℝ) (G : Rip k) (i j : Fin 3) (e : Event) : ℝ := (D i.succ (D j.succ G.a) e - one i j (lap G.a e) - D 0 (fun z => bnd lam G z i j) e) / (16 * Real.pi * c.G)
noncomputable def ru (G : Rip k) (e : Event) : ℝ := -spread G.p e
noncomputable def rp (c : Par) (b : Space) (G : Rip k) (i : Fin 3) (e : Event) : ℝ := (grad G.u e - G.a e • b - pull c b (G.p e)) i
noncomputable def rx (m : Fin k → ℝ) (G : Rip k) (j : Fin k) (i : Fin 3) (e : Event) : ℝ := -(m j * D 0 (D 0 fun z => G.x j z i) e)
noncomputable def pair (c : Par) (lam : ℝ) (b : Space) (m : Fin k → ℝ) (G X : Rip k) (e : Event) : ℝ :=
  ra c b G e * X.a e + ∑ j, rb c lam G j e * X.b e j + ∑ i, ∑ j, rs c lam G i j e * X.s e i j + ru G e * X.u e + ∑ i, rp c b G i e * X.p e i + ∑ j, ∑ i, rx m G j i e * X.x j e i
/-- the slopes between them -/
noncomputable def Wt (c : Par) (lam : ℝ) (m : Fin k → ℝ) (G X : Rip k) : Fin 4 → Event → ℝ := Fin.cons
  (fun z => 1 / (16 * Real.pi * c.G) * (∑ i, ∑ j, bnd lam G z i j * X.s z i j) + ∑ j, m j * ∑ i : Fin 3, D 0 (fun z => G.x j z i) z * X.x j z i)
  fun i z => 1 / (16 * Real.pi * c.G) * (-2 * (∑ j, bnd lam G z i j * X.b z j) + G.a z * (∑ j : Fin 3, (D j.succ (fun z => X.s z i j) z - D i.succ (fun z => X.s z j j) z)) - (∑ j : Fin 3, D j.succ G.a z * X.s z i j) + D i.succ G.a z * (∑ j, X.s z j j)) + G.p z i * X.u z

lemma alg1 (lam : ℝ) (R S B : Fin 3 → Fin 3 → ℝ) (r : ∀ i j, R i j = R j i) (s : ∀ i j, S i j = S j i) :
    2 * ∑ i, ∑ j, R i j * ((S i j - B i j - B j i) / 2) - 2 * (1 + lam) * ((∑ i, R i i) * ∑ i, (S i i - B i i - B i i) / 2) = ∑ i, ∑ j, (R i j - one i j ((1 + lam) * ∑ i, R i i)) * S i j - 2 * ∑ i, ∑ j, (R i j - one i j ((1 + lam) * ∑ i, R i i)) * B i j := by
  have r1 := r 1 0; have r2 := r 2 0; have r3 := r 2 1; have s1 := s 1 0; have s2 := s 2 0; have s3 := s 2 1
  simp [Fin.sum_univ_three, one, r1, r2, r3, s1, s2, s3]; ring
lemma alg2 (A : Fin 3 → ℝ) (S : Fin 3 → Fin 3 → Fin 3 → ℝ) (s : ∀ c i j, S c i j = S c j i) : ∑ i, (A i * ∑ j, (S j i j - S i j j) - ∑ j, A j * S i i j + A i * ∑ j, S i j j) = 0 := by
  have s1 := fun c => s c 1 0; have s2 := fun c => s c 2 0; have s3 := fun c => s c 2 1
  simp [Fin.sum_univ_three, s1, s2, s3]; ring
lemma alg3 (A S : Fin 3 → Fin 3 → ℝ) : ∑ i, (-(∑ j, A i j * S i j) + A i i * ∑ j, S j j) = -∑ i, ∑ j, (A i j - one i j (∑ i, A i i)) * S i j := by
  simp [Fin.sum_univ_three, one]; ring

lemma cross_eq (S : Smooth J G) (SX : Smooth J X) (he : e 0 ∈ J) : cross c lam b m G X e = pair c lam b m G X e + ∑ d, D d (Wt c lam m G X d) e := by
  have sG : ∀ c i j, D c (fun z => G.s z i j) e = D c (fun z => G.s z j i) e := fun c i j => by congr 1; funext z; exact S.sym z i j
  have sX : ∀ c i j, D c (fun z => X.s z i j) e = D c (fun z => X.s z j i) e := fun c i j => by congr 1; funext z; exact SX.sym z i j
  have rG : ∀ i j, rate G e i j = rate G e j i := fun i j => by unfold rate; rw [sG]; ring
  have h0 : D 0 (Wt c lam m G X 0) e = 1 / (16 * Real.pi * c.G) * (∑ i, ∑ j, (bnd lam G e i j * D 0 (fun z => X.s z i j) e + D 0 (fun z => bnd lam G z i j) e * X.s e i j)) + ∑ j, m j * ∑ i : Fin 3, (D 0 (fun z => G.x j z i) e * D 0 (fun z => X.x j z i) e + D 0 (D 0 fun z => G.x j z i) e * X.x j e i) :=
    (((HasD.sum Finset.univ fun i => HasD.sum Finset.univ fun j => hmul (HasD.of (cbn S he i j)) (HasD.of (cS SX he i j))).cmul _).add (HasD.sum Finset.univ fun j => (HasD.sum Finset.univ fun i => hmul (HasD.of (D_cd' (cX S he j i) 0 (by simp))) (HasD.of (cX SX he j i))).cmul _)).v
  have hs : ∀ i : Fin 3, D i.succ (Wt c lam m G X i.succ) e = 1 / (16 * Real.pi * c.G) * (-2 * (∑ j, (bnd lam G e i j * D i.succ (fun z => X.b z j) e + D i.succ (fun z => bnd lam G z i j) e * X.b e j))
      + (G.a e * (∑ j : Fin 3, (D i.succ (D j.succ fun z => X.s z i j) e - D i.succ (D i.succ fun z => X.s z j j) e)) + D i.succ G.a e * (∑ j : Fin 3, (D j.succ (fun z => X.s z i j) e - D i.succ (fun z => X.s z j j) e)))
      - (∑ j : Fin 3, (D j.succ G.a e * D i.succ (fun z => X.s z i j) e + D i.succ (D j.succ G.a) e * X.s e i j)) + (D i.succ G.a e * (∑ j, D i.succ (fun z => X.s z j j) e) + D i.succ (D i.succ G.a) e * (∑ j, X.s e j j)))
      + (G.p e i * D i.succ X.u e + D i.succ (fun z => G.p z i) e * X.u e) := fun i => by
    have t1 := (HasD.sum Finset.univ fun j => hmul (HasD.of (c := i.succ) (cbn (lam := lam) S he i j)) (HasD.of (cB SX he j))).cmul (-2)
    have t2 := hmul (HasD.of (c := i.succ) (S.a e he)) (HasD.sum Finset.univ fun j : Fin 3 => (HasD.of (D_cd' (cS SX he i j) j.succ (by simp))).sub (HasD.of (D_cd' (cS SX he j j) i.succ (by simp))))
    have t3 := HasD.sum Finset.univ fun j : Fin 3 => hmul (HasD.of (c := i.succ) (D_cd' (S.a e he) j.succ (by simp))) (HasD.of (cS SX he i j))
    have t4 := hmul (HasD.of (c := i.succ) (D_cd' (S.a e he) i.succ (by simp))) (HasD.sum Finset.univ fun j => HasD.of (cS SX he j j))
    have t5 := hmul (HasD.of (c := i.succ) (cP S he i)) (HasD.of (SX.u e he))
    exact ((((t1.add t2).sub t3).add t4).cmul (1 / (16 * Real.pi * c.G)) |>.add t5).v
  rw [Fin.sum_univ_succ, h0]; simp only [hs]
  have a1 := alg1 lam (rate G e) (fun i j => D 0 (fun z => X.s z i j) e) (fun i j => D i.succ (fun z => X.b z j) e) rG (sX 0)
  have a2 := alg2 (fun i => D i.succ G.a e) (fun c i j => D c.succ (fun z => X.s z i j) e) fun c => sX c.succ
  have a3 := alg3 (fun i j => D i.succ (D j.succ G.a) e) (X.s e)
  have ga : ∑ i : Fin 3, D i.succ (D i.succ G.a) e = lap G.a e := rfl
  rw [ga] at a3
  have xs : ∑ j, m j * ∑ i : Fin 3, (D 0 (fun z => G.x j z i) e * D 0 (fun z => X.x j z i) e + D 0 (D 0 fun z => G.x j z i) e * X.x j e i) = ∑ j, m j * ∑ i : Fin 3, D 0 (fun z => G.x j z i) e * D 0 (fun z => X.x j z i) e - ∑ j, ∑ i, rx m G j i e * X.x j e i := by
    rw [← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    simp only [rx, Fin.sum_univ_three]; ring
  rw [xs]
  have i1 : ⟪G.p e, grad X.u e⟫ = ∑ i : Fin 3, G.p e i * D i.succ X.u e := dot3 _ _
  have i2 : ⟪X.p e, grad G.u e⟫ - G.a e * ⟪X.p e, b⟫ - ⟪X.p e, pull c b (G.p e)⟫ = ∑ i, rp c b G i e * X.p e i := by
    rw [← real_inner_smul_right, ← inner_sub_right, ← inner_sub_right, dot3]; exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  have i3 : ru G e = -∑ i : Fin 3, D i.succ (fun z => G.p z i) e := rfl
  have bt : bent X e = ∑ i : Fin 3, ∑ j : Fin 3, (D i.succ (D j.succ fun z => X.s z i j) e - D i.succ (D i.succ fun z => X.s z j j) e) := rfl
  have a1' : 2 * ∑ i, ∑ j, rate G e i j * rate X e i j - 2 * (1 + lam) * (swell G e * swell X e) = ∑ i, ∑ j, bnd lam G e i j * D 0 (fun z => X.s z i j) e - 2 * ∑ i, ∑ j : Fin 3, bnd lam G e i j * D i.succ (fun z => X.b z j) e := a1
  unfold cross pair
  rw [a1', i1, i3, ← i2, bt]
  simp only [ra, rb, rs, Fin.sum_univ_three] at a2 a3 ⊢
  generalize ∑ j, m j * _ = z1
  generalize ∑ j, (rx m G j 0 e * _ + _ + _) = z2
  linear_combination (exp := 1) (-(16 * Real.pi * c.G)⁻¹) * a2 - (16 * Real.pi * c.G)⁻¹ * a3

/-! ### the sums -/
lemma Wt_cd (S : Smooth J G) (SX : Smooth J X) (he : e 0 ∈ J) (d : Fin 4) : ContDiffAt ℝ 1 (Wt c lam m G X d) e := by
  refine ContDiffAt.of_le (n := ∞) ?_ (by simp)
  refine Fin.cases ?_ (fun i => ?_) d
  · exact (contDiffAt_const.mul (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (cbn S he i j).mul (cS SX he i j))).add (ContDiffAt.sum fun j _ => contDiffAt_const.mul (ContDiffAt.sum fun i _ => (D_cd' (cX S he j i) 0 (by simp)).mul (cX SX he j i)))
  · exact (contDiffAt_const.mul ((((contDiffAt_const.mul (ContDiffAt.sum fun j _ => (cbn S he i j).mul (cB SX he j))).add ((S.a e he).mul (ContDiffAt.sum fun j _ => (D_cd' (cS SX he i j) j.succ (by simp)).sub (D_cd' (cS SX he j j) i.succ (by simp))))).sub
      (ContDiffAt.sum fun j _ => (D_cd' (S.a e he) j.succ (by simp)).mul (cS SX he i j))).add ((D_cd' (S.a e he) i.succ (by simp)).mul (ContDiffAt.sum fun j _ => cS SX he j j)))).add ((cP S he i).mul (SX.u e he))
lemma Wt_off (hC : IsCompact C) (h0 : ∀ e, e ∉ C → X.a e = 0 ∧ X.b e = 0 ∧ X.s e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0) (he : e ∉ C) (d : Fin 4) : Wt c lam m G X d e = 0 := by
  have o : ∀ᶠ z in 𝓝 e, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds he
  have ds : ∀ c i j, D c (fun z => X.s z i j) e = 0 := fun c i j => (D_near (F := fun _ => 0) (o.mono fun z hz => by simp only [(h0 z hz).2.2.1]; rfl) c).trans (HasD.const 0).v
  obtain ⟨_, b0, s0, u0, _, x0⟩ := h0 e he
  refine Fin.cases ?_ (fun i => ?_) d
  · simp [Wt, s0, x0]
  · simp [Wt, s0, b0, u0, ds]

/-- fields' leftovers are smooth -/
lemma res_cd (S : Smooth J G) (he : e 0 ∈ J) : ContDiffAt ℝ ∞ (ra c b G) e ∧ (∀ j, ContDiffAt ℝ ∞ (rb c lam G j) e) ∧ (∀ i j, ContDiffAt ℝ ∞ (rs c lam G i j) e) ∧ ContDiffAt ℝ ∞ (ru G) e ∧ (∀ i, ContDiffAt ℝ ∞ (rp c b G i) e) ∧ ∀ j i, ContDiffAt ℝ ∞ (rx m G j i) e := by
  have dd := fun {f : Event → ℝ} (h : ContDiffAt ℝ ∞ f e) (c d : Fin 4) => D_cd' (D_cd' h c (by simp)) d (n := ∞) (by simp)
  have inn : ∀ v : Space, ContDiffAt ℝ ∞ (fun e => ⟪G.p e, v⟫) e := fun v => (S.p e he).inner ℝ contDiffAt_const
  have gr : ContDiffAt ℝ ∞ (grad G.u) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).2 fun i => D_cd' (S.u e he) i.succ (by simp)
  have pl : ContDiffAt ℝ ∞ (fun e => pull c b (G.p e)) e := ((contDiffAt_const.mul (inn (dir b))).fun_smul contDiffAt_const).add (contDiffAt_const.fun_smul ((S.p e he).sub ((inn (dir b)).fun_smul contDiffAt_const)))
  refine ⟨((cbt S he).div_const _).sub (inn b), fun j => (contDiffAt_const.mul (ContDiffAt.sum fun i _ => D_cd' (cbn S he i j) _ (by simp))).div_const _,
    fun i j => (((dd (S.a e he) _ _).sub (one_cd (ContDiffAt.sum fun i _ => dd (S.a e he) _ _) i j)).sub (D_cd' (cbn S he i j) 0 (by simp))).div_const _, (ContDiffAt.sum fun i _ => D_cd' (cP S he i) _ (by simp)).neg, fun i => ?_, fun j i => (contDiffAt_const.mul (dd (cX S he j i) _ _)).neg⟩
  exact (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 ((gr.sub ((S.a e he).fun_smul contDiffAt_const)).sub pl) i

/-- the action of small and short ripples does not change to first order exactly when the leftovers give nothing with the change -/
lemma flat_iff (oJ : IsOpen J) (S : Smooth J G) (B : Bump {e | e 0 ∈ J} X) (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (h0 : ∀ e, e ∉ C → X.a e = 0 ∧ X.b e = 0 ∧ X.s e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0) :
    HasDerivAt (fun t : ℝ => ∫ e, (soft c lam b m (plus G X t) e - soft c lam b m G e)) (∫ e in C, pair c lam b m G X e) 0 := by
  have SX : Smooth J X := B.smooth
  have hm := hC.measurableSet
  have same : ∀ t, Same C G (plus G X t) := fun t e he => by
    obtain ⟨a, b, c, d, f, g⟩ := h0 e he
    refine ⟨?_, ?_, ?_, ?_, ?_, fun j => ?_⟩ <;> simp [plus, a, b, c, d, f, g]
  have cp : ContinuousOn (pair c lam b m G X) C := fun e he => by
    obtain ⟨r1, r2, r3, r4, r5, r6⟩ := res_cd (c := c) (lam := lam) (b := b) (m := m) S (hCJ he)
    have k : ContDiffAt ℝ ∞ (pair c lam b m G X) e := ((((r1.mul (SX.a e (hCJ he))).add (ContDiffAt.sum fun j _ => (r2 j).mul (cB SX (hCJ he) j))).add (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (r3 i j).mul (cS SX (hCJ he) i j))).add (r4.mul (SX.u e (hCJ he)))).add (ContDiffAt.sum fun i _ => (r5 i).mul (cP SX (hCJ he) i)) |>.add
      (ContDiffAt.sum fun j _ => ContDiffAt.sum fun i _ => (r6 j i).mul (cX SX (hCJ he) j i))
    exact k.continuousAt.continuousWithinAt
  have nt := net0 (F := fun _ _ => 0) (F' := Wt c lam m G X) hC (fun _ _ _ => contDiffAt_const) (fun d e he => Wt_cd S SX (hCJ he) d) (fun d e he => Wt_off hC h0 he d)
  have z0 : ∀ d (e : Event), D d (fun _ : Event => (0 : ℝ)) e = 0 := fun d e => (HasD.const 0).v
  simp only [z0, Finset.sum_const_zero, sub_zero] at nt
  have zW : ∀ e ∉ C, ∑ d, D d (Wt c lam m G X d) e = 0 := fun e he => Finset.sum_eq_zero fun d _ => by
    have o : ∀ᶠ z in 𝓝 e, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds he
    rw [D_near (F := fun _ => 0) (o.mono fun z hz => Wt_off hC h0 hz d), z0]
  have n1 : ∫ e in C, ∑ d, D d (Wt c lam m G X d) e = 0 := by rw [setIntegral_eq_integral_of_forall_compl_eq_zero zW]; exact nt.2
  have ip := cp.integrableOn_compact (μ := volume) hC
  have iw := nt.1.integrableOn (s := C)
  have ic : IntegrableOn (cross c lam b m G X) C := (ip.add iw).congr_fun (fun e he => (cross_eq S SX (hCJ he)).symm) hm
  have sc : ∫ e in C, cross c lam b m G X e = ∫ e in C, pair c lam b m G X e := by
    rw [setIntegral_congr_fun hm fun e he => cross_eq S SX (hCJ he), integral_add ip iw, n1, add_zero]
  have cX2 : ContinuousOn (soft c lam b m X) C := fun e he => by
    have inn : ∀ v : Space, ContDiffAt ℝ ∞ (fun e => ⟪X.p e, v⟫) e := fun v => (SX.p e (hCJ he)).inner ℝ contDiffAt_const
    have gr : ContDiffAt ℝ ∞ (grad X.u) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).2 fun i => D_cd' (SX.u e (hCJ he)) i.succ (by simp)
    have tl : ContDiffAt ℝ ∞ (fun e => toll c b (X.p e)) e := (contDiffAt_const.mul ((inn (dir b)).pow 2)).add (contDiffAt_const.mul (((SX.p e (hCJ he)).norm_sq ℝ).sub ((inn (dir b)).pow 2)))
    have k : ContDiffAt ℝ ∞ (soft c lam b m X) e := (((((((ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (cr SX (hCJ he) i j).pow 2).sub (contDiffAt_const.mul ((csw SX (hCJ he)).pow 2))).add ((SX.a e (hCJ he)).mul (cbt SX (hCJ he)))).div_const _).add ((SX.p e (hCJ he)).inner ℝ gr)).sub ((SX.a e (hCJ he)).mul (inn b))).sub tl).add
      (ContDiffAt.sum fun j _ => contDiffAt_const.mul (ContDiffAt.sum fun i _ => (D_cd' (cX SX (hCJ he) j i) 0 (by simp)).pow 2))
    exact k.continuousAt.continuousWithinAt
  have i2 := cX2.integrableOn_compact (μ := volume) hC
  have e : (fun t : ℝ => ∫ e, (soft c lam b m (plus G X t) e - soft c lam b m G e)) = fun t => t * (∫ e in C, pair c lam b m G X e) + t ^ 2 * ∫ e in C, soft c lam b m X e := by
    funext t
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := C) fun e he => by rw [soft_off _ _ _ _ hC (same t) he, sub_self]]
    rw [setIntegral_congr_fun (g := fun e => t * cross c lam b m G X e + t ^ 2 * soft c lam b m X e) hm fun e he => by simp only [soft_plus oJ S SX (hCJ he)]; ring]
    rw [integral_add (ic.const_mul t) (i2.const_mul _), integral_const_mul, integral_const_mul, sc]
  rw [e]
  have i : HasDerivAt (fun t : ℝ => t) 1 0 := hasDerivAt_id 0
  exact ((i.mul_const _).add ((i.fun_pow 2).mul_const _)).congr_deriv (by simp)

/-- a smooth function that gives nothing with any change is nothing -/
lemma nothing (oJ : IsOpen J) {r : Event → ℝ} (hr : ∀ e, e 0 ∈ J → ContDiffAt ℝ ∞ r e) (h : ∀ f, LCC3.Bump J f → ∫ e, r e * f e = 0) : ∀ e, e 0 ∈ J → r e = 0 := by
  have z0 : ∀ d (e : Event), D d (fun _ : Event => (0 : ℝ)) e = 0 := fun d e => (HasD.const 0).v
  have k := (LCC4.pays_iff (T := J) (α := r) (β0 := fun _ => 0) (β := fun _ _ => 0) (fun e he => (hr e he).of_le (by simp)) (fun _ _ => contDiffAt_const) (fun _ _ _ => contDiffAt_const) oJ).1 fun f hf => by
    exact (integral_congr_ae (ae_of_all _ fun e => by simp [LCC4.pays])).trans (h f hf)
  intro e he
  have := k e he; simpa [LCC4.due, z0] using this

/-- the equations are the leftovers -/
lemma obeys_iff : Obeys c lam b m J G ↔ ∀ e, e 0 ∈ J → ra c b G e = 0 ∧ (∀ j, rb c lam G j e = 0) ∧ (∀ i j, rs c lam G i j e = 0) ∧ ru G e = 0 ∧ (∀ i, rp c b G i e = 0) ∧ ∀ j i, rx m G j i e = 0 := by
  have pg : 16 * Real.pi * c.G ≠ 0 := by have := c.hG; have := Real.pi_pos; positivity
  have e1 : ∀ e, ra c b G e = 0 ↔ bent G e = 16 * Real.pi * c.G * ⟪G.p e, b⟫ := fun e => by unfold ra; rw [sub_eq_zero, div_eq_iff pg, mul_comm]
  have e2 : ∀ e j, rb c lam G j e = 0 ↔ ∑ i : Fin 3, D i.succ (fun z => bnd lam G z i j) e = 0 := fun e j => by unfold rb; rw [div_eq_zero_iff, or_iff_left pg, mul_eq_zero, or_iff_right two_ne_zero]
  have e3 : ∀ e i j, rs c lam G i j e = 0 ↔ D 0 (fun z => bnd lam G z i j) e = D i.succ (D j.succ G.a) e - one i j (lap G.a e) := fun e i j => by unfold rs; rw [div_eq_zero_iff, or_iff_left pg, sub_eq_zero]; exact eq_comm
  have e4 : ∀ e, ru G e = 0 ↔ spread G.p e = 0 := fun e => by unfold ru; exact neg_eq_zero
  have e5 : ∀ e, (∀ i, rp c b G i e = 0) ↔ grad G.u e = G.a e • b + pull c b (G.p e) := fun e => by
    rw [← sub_eq_zero, ← sub_sub]; exact ⟨fun h => by ext i; exact h i, fun h i => by unfold rp; rw [h]; rfl⟩
  have e6 : ∀ e j i, rx m G j i e = 0 ↔ m j * D 0 (D 0 fun z => G.x j z i) e = 0 := fun e j i => by unfold rx; exact neg_eq_zero
  simp only [e1, e2, e3, e4, e5, e6]
  constructor
  · exact fun o e he => ⟨o.clock e he, o.drift e he, o.shape e he, o.charge e he, by rw [o.push e he, pull, add_assoc], o.matter e he⟩
  · exact fun h => ⟨fun e he => (h e he).1, fun e he => (h e he).2.1, fun e he => (h e he).2.2.1, fun e he => (h e he).2.2.2.1, fun e he => by rw [(h e he).2.2.2.2.1, pull, add_assoc], fun e he => (h e he).2.2.2.2.2⟩

/-- the sum of `soft` does not change to first order if and only if the equations hold -/
theorem soft_obeys (oJ : IsOpen J) (S : Smooth J G) : (∀ X : Rip k, Bump {e | e 0 ∈ J} X → HasDerivAt (fun t : ℝ => ∫ e, (soft c lam b m (plus G X t) e - soft c lam b m G e)) 0 0) ↔ Obeys c lam b m J G := by
  rw [obeys_iff]
  constructor
  · intro h
    have pr : ∀ X : Rip k, Bump {e | e 0 ∈ J} X → ∫ e, pair c lam b m G X e = 0 := fun X B => by
      obtain ⟨C, hC, hCJ, h0⟩ := B.ends
      have := (flat_iff (c := c) (lam := lam) (b := b) (m := m) oJ S B hC hCJ h0).unique (h X B)
      rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => by obtain ⟨a, b, c, d, f, g⟩ := h0 e he; simp [pair, a, b, c, d, f, g]] at this
      exact this
    have RC := fun e he => res_cd (c := c) (lam := lam) (b := b) (m := m) (e := e) S he
    -- one field at a time
    have mk : ∀ {f : Event → ℝ}, LCC3.Bump J f → ∀ (ca : ℝ) (cb : Space) (cs : Shape) (cu : ℝ) (cp : Space) (cx : Fin k → Space), (∀ i j, cs i j = cs j i) →
        ∫ e, pair c lam b m G ⟨fun e => f e * ca, fun e => f e • cb, fun e => f e • cs, fun e => f e * cu, fun e => f e • cp, fun j e => f e • cx j⟩ e = 0 := fun {f} hf ca cb cs cu cp cx sy => by
      refine pr _ ⟨hf.1.mul contDiff_const, hf.1.smul contDiff_const, hf.1.smul contDiff_const, hf.1.mul contDiff_const, hf.1.smul contDiff_const, fun j => hf.1.smul contDiff_const, fun e i j => by simp [sy i j], tsupport f, hf.2.1, hf.2.2, fun e he => ?_⟩
      have z := image_eq_zero_of_notMem_tsupport he
      simp [z]
    have t1 := nothing oJ (fun e he => (RC e he).1) fun f hf => by
      have := mk hf 1 0 0 0 0 0 (by simp); simpa [pair] using this
    have t2 := fun j => nothing oJ (fun e he => (RC e he).2.1 j) fun f hf => by
      have := mk hf 0 (EuclideanSpace.single j 1) 0 0 0 0 (by simp); simpa [pair, Pi.single_apply] using this
    have t4 := nothing oJ (fun e he => (RC e he).2.2.2.1) fun f hf => by
      have := mk hf 0 0 0 1 0 0 (by simp); simpa [pair] using this
    have t5 := fun i => nothing oJ (fun e he => (RC e he).2.2.2.2.1 i) fun f hf => by
      have := mk hf 0 0 0 0 (EuclideanSpace.single i 1) 0 (by simp); simpa [pair] using this
    have t6 := fun j i => nothing oJ (fun e he => (RC e he).2.2.2.2.2 j i) fun f hf => by
      have := mk hf 0 0 0 0 0 (Pi.single j (EuclideanSpace.single i 1)) (by simp)
      have e : ∀ e, pair c lam b m G ⟨fun e => f e * 0, fun e => f e • 0, fun e => f e • 0, fun e => f e * 0, fun e => f e • 0, fun l e => f e • (Pi.single j (EuclideanSpace.single i 1) : Fin k → Space) l⟩ e = rx m G j i e * f e := fun e => by
        simp only [pair, mul_zero, smul_zero, PiLp.zero_apply, Pi.zero_apply, Finset.sum_const_zero, add_zero, zero_add]
        rw [Finset.sum_eq_single j (fun l _ hl => by simp [hl]) (by simp)]; simp [Pi.single_apply]
      simpa only [e] using this
    have t3 := fun i j => nothing oJ (r := fun e => rs c lam G i j e + rs c lam G j i e) (fun e he => ((RC e he).2.2.1 i j).add ((RC e he).2.2.1 j i)) fun f hf => by
      have := mk hf 0 0 (fun a d => (if a = i ∧ d = j then 1 else 0) + if a = j ∧ d = i then 1 else 0) 0 0 0 (fun a d => by rw [add_comm]; congr 1 <;> simp only [and_comm])
      have e : ∀ e, pair c lam b m G ⟨fun e => f e * 0, fun e => f e • 0, fun e => f e • fun a d => (if a = i ∧ d = j then 1 else 0) + if a = j ∧ d = i then 1 else 0, fun e => f e * 0, fun e => f e • 0, fun l e => f e • (0 : Fin k → Space) l⟩ e = (rs c lam G i j e + rs c lam G j i e) * f e := fun e => by
        simp only [pair, mul_zero, smul_zero, PiLp.zero_apply, Pi.zero_apply, Finset.sum_const_zero, add_zero, zero_add, Pi.smul_apply, smul_eq_mul]
        simp only [mul_add, Finset.sum_add_distrib, mul_ite, mul_one, mul_zero, ite_and]
        simp; ring
      simpa only [e] using this
    intro e he
    refine ⟨t1 e he, fun j => t2 j e he, fun i j => ?_, t4 e he, fun i => t5 i e he, fun j i => t6 j i e he⟩
    have sy : rs c lam G i j e = rs c lam G j i e := by
      have r : ∀ z i j, rate G z i j = rate G z j i := fun z i j => by
        have : (fun y => G.s y i j) = fun y => G.s y j i := funext fun y => S.sym y i j
        unfold rate; rw [this]; ring
      have o : ∀ v, one i j v = one j i v := fun v => by unfold one; simp only [eq_comm]
      unfold rs
      rw [D_comm (S.a e he), o]
      have : (fun z => bnd lam G z i j) = fun z => bnd lam G z j i := funext fun z => by unfold bnd; rw [r z i j]; congr 1; unfold one; simp only [eq_comm]
      rw [this]
    have := t3 i j e he; linarith
  · intro h X B
    obtain ⟨C, hC, hCJ, h0⟩ := B.ends
    have := flat_iff (c := c) (lam := lam) (b := b) (m := m) oJ S B hC hCJ h0
    rwa [setIntegral_congr_fun (g := fun _ => (0 : ℝ)) hC.measurableSet fun e he => by obtain ⟨a, b, c, d, f, g⟩ := h e (hCJ he); simp [pair, a, b, c, d, f, g], integral_zero] at this

/-- S3 -/
theorem s3 : S3 := by
  intro k w K H x0 R b J G A oJ S
  set c := w.par H.mu
  set m : Fin k → ℝ := fun j => (K j).M x0
  -- the limit of the action's change is that of `soft`
  have lim : ∀ X : Rip k, Bump {e | e 0 ∈ J} X → ∀ t, Comes w K H x0 G (plus G X t) (∫ e, (soft c w.lam b m (plus G X t) e - soft c w.lam b m G e)) := fun X B t => by
    obtain ⟨C, hC, hCJ, h0⟩ := B.ends
    exact s2_at A oJ S (plus_smooth S B.smooth t) hC hCJ fun e he => by
      obtain ⟨a, b, c, d, f, g⟩ := h0 e he
      refine ⟨?_, ?_, ?_, ?_, ?_, fun j => ?_⟩ <;> simp [plus, a, b, c, d, f, g]
  have al : Allowed w K H x0 J G ↔ ∀ X : Rip k, Bump {e | e 0 ∈ J} X → HasDerivAt (fun t : ℝ => ∫ e, (soft c w.lam b m (plus G X t) e - soft c w.lam b m G e)) 0 0 := by
    refine ⟨fun h X B => ?_, fun h X B => ⟨_, lim X B, h X B⟩⟩
    obtain ⟨L, hL, d⟩ := h X B
    have : L = fun t => ∫ e, (soft c w.lam b m (plus G X t) e - soft c w.lam b m G e) := funext fun t => tendsto_nhds_unique (hL t) (lim X B t)
    rw [← this]; exact d
  rw [al]; exact soft_obeys oJ S
end LCC10
