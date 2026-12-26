import LCC11_Weak
/-! S3: which small and short ripples the action allows. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm phase spread grad lap Fine fSp fLap)
open LCC10
variable {k : ℕ} {c : Par} {o f : ℝ} {b : Space} {k0 : Shape} {m : Fin k → ℝ} {v : Fin k → Space} {G X : Rip k} {J : Set ℝ} {C : Set Event} {e : Event}

/-! ### the slopes between -/
noncomputable def WB (G X : Rip k) (n : Fin 3) (z : Event) : ℝ :=
  -(∑ i : Fin 3, D i.succ G.a z * X.s z i n) + D n.succ G.a z * (∑ i, X.s z i i) - X.a z * ∑ i : Fin 3, (D i.succ (fun z => G.s z n i) z - D n.succ (fun z => G.s z i i) z)
noncomputable def dB (G X : Rip k) (n : Fin 3) (e : Event) : ℝ :=
  -(∑ i : Fin 3, (D i.succ G.a e * D n.succ (fun z => X.s z i n) e + D n.succ (D i.succ G.a) e * X.s e i n)) + (D n.succ G.a e * (∑ i, D n.succ (fun z => X.s z i i) e) + D n.succ (D n.succ G.a) e * ∑ i, X.s e i i)
    - (X.a e * (∑ i : Fin 3, (D n.succ (D i.succ fun z => G.s z n i) e - D n.succ (D n.succ fun z => G.s z i i) e)) + D n.succ X.a e * ∑ i : Fin 3, (D i.succ (fun z => G.s z n i) e - D n.succ (fun z => G.s z i i) e))
noncomputable def WC (G X : Rip k) (n : Fin 3) (z : Event) : ℝ :=
  -(1 / 2) * (∑ i, ∑ j, D n.succ (fun z => G.s z i j) z * X.s z i j) + ∑ i : Fin 3, ∑ j, D i.succ (fun z => G.s z n j) z * X.s z i j + 1 / 2 * ((∑ i, D n.succ (fun z => G.s z i i) z) * ∑ i, X.s z i i)
    - 1 / 2 * (∑ i : Fin 3, (∑ l, D i.succ (fun z => G.s z l l) z) * X.s z i n) - 1 / 2 * ((∑ i : Fin 3, D i.succ (fun z => G.s z i n) z) * ∑ i, X.s z i i)
noncomputable def dC (G X : Rip k) (n : Fin 3) (e : Event) : ℝ :=
  -(1 / 2) * (∑ i, ∑ j, (D n.succ (fun z => G.s z i j) e * D n.succ (fun z => X.s z i j) e + D n.succ (D n.succ fun z => G.s z i j) e * X.s e i j))
    + ∑ i : Fin 3, ∑ j, (D i.succ (fun z => G.s z n j) e * D n.succ (fun z => X.s z i j) e + D n.succ (D i.succ fun z => G.s z n j) e * X.s e i j)
    + 1 / 2 * ((∑ i, D n.succ (fun z => G.s z i i) e) * (∑ i, D n.succ (fun z => X.s z i i) e) + (∑ i, D n.succ (D n.succ fun z => G.s z i i) e) * ∑ i, X.s e i i)
    - 1 / 2 * (∑ i : Fin 3, ((∑ l, D i.succ (fun z => G.s z l l) e) * D n.succ (fun z => X.s z i n) e + (∑ l, D n.succ (D i.succ fun z => G.s z l l) e) * X.s e i n))
    - 1 / 2 * ((∑ i : Fin 3, D i.succ (fun z => G.s z i n) e) * (∑ i, D n.succ (fun z => X.s z i i) e) + (∑ i : Fin 3, D n.succ (D i.succ fun z => G.s z i n) e) * ∑ i, X.s e i i)
noncomputable def Wt (c : Par) (o f : ℝ) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (G X : Rip k) : Fin 4 → Event → ℝ := Fin.cons
  (fun z => 1 / (16 * Real.pi * c.G) * (∑ i, ∑ j, firm f k0 G z i j * X.s z i j) + ∑ j, m j * ∑ i : Fin 3, thrust (v j) (drag f v G j z) i * X.x j z i)
  fun n z => 1 / (16 * Real.pi * c.G) * (-2 * (∑ j, firm f k0 G z n j * X.b z j) + 4 * ((∑ i, tied f k0 G z i i) * X.l z n) + WB G X n z + o ^ 2 * WC G X n z) + G.p z n * X.u z

section
variable (S : Smooth J G) (SX : Smooth J X) (he : e 0 ∈ J)
lemma cth (S : Smooth J G) (he : e 0 ∈ J) (j : Fin k) (i : Fin 3) : ContDiffAt ℝ ∞ (fun z => thrust (v j) (drag f v G j z) i) e := by
  have dg : ∀ n, ContDiffAt ℝ ∞ (fun z => drag f v G j z n) e := fun n => (D_cd' (cX S he j n) 0 (by simp)).sub ((contDiffAt_const.mul (S.a e he)).mul contDiffAt_const)
  simp only [thrust_i]
  exact contDiffAt_const.mul ((contDiffAt_const.mul (dg i)).add ((ContDiffAt.sum fun n _ => contDiffAt_const.mul (dg n)).mul contDiffAt_const))
lemma cric (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => ricci G z i j) e := (ContDiffAt.sum fun n _ => (((D_cd' (D_cd' (cS S he j n) _ (by simp)) _ (by simp)).add (D_cd' (D_cd' (cS S he i n) _ (by simp)) _ (by simp))).sub (D_cd' (D_cd' (cS S he i j) _ (by simp)) _ (by simp))).sub (D_cd' (D_cd' (cS S he n n) _ (by simp)) _ (by simp))).div_const 2
include S SX he
lemma WB_D (n : Fin 3) : HasD n.succ (WB G X n) (dB G X n e) e := by
  have t1 := (HasD.sum Finset.univ fun i : Fin 3 => hmul (HasD.of (c := n.succ) (D_cd' (S.a e he) i.succ (by simp))) (HasD.of (cS SX he i n))).neg
  have t2 := hmul (HasD.of (c := n.succ) (D_cd' (S.a e he) n.succ (by simp))) (HasD.sum Finset.univ fun i => HasD.of (cS SX he i i))
  have t3 := hmul (HasD.of (c := n.succ) (SX.a e he)) (HasD.sum Finset.univ fun i : Fin 3 => (HasD.of (D_cd' (cS S he n i) i.succ (by simp))).sub (HasD.of (D_cd' (cS S he i i) n.succ (by simp))))
  exact (t1.add t2).sub t3
lemma WC_D (n : Fin 3) : HasD n.succ (WC G X n) (dC G X n e) e := by
  have ds := fun (d : Fin 4) (i j : Fin 3) => HasD.of (c := n.succ) (D_cd' (cS S he i j) d (n := ∞) (by simp))
  have xs := fun i j => HasD.of (c := n.succ) (cS SX he i j)
  have t1 := (HasD.sum Finset.univ fun i => HasD.sum Finset.univ fun j => hmul (ds n.succ i j) (xs i j)).cmul (-(1 / 2))
  have t2 := HasD.sum Finset.univ fun i : Fin 3 => HasD.sum Finset.univ fun j => hmul (ds i.succ n j) (xs i j)
  have t3 := (hmul (HasD.sum Finset.univ fun i => ds n.succ i i) (HasD.sum Finset.univ fun i => xs i i)).cmul (1 / 2)
  have t4 := (HasD.sum Finset.univ fun i : Fin 3 => hmul (HasD.sum Finset.univ fun l => ds i.succ l l) (xs i n)).cmul (1 / 2)
  have t5 := (hmul (HasD.sum Finset.univ fun i : Fin 3 => ds i.succ i n) (HasD.sum Finset.univ fun i => xs i i)).cmul (1 / 2)
  exact (((t1.add t2).add t3).sub t4).sub t5
omit S SX he in
lemma sD (S : Smooth J G) (d : Fin 4) (e : Event) (i j : Fin 3) : D d (fun z => G.s z i j) e = D d (fun z => G.s z j i) e := by congr 1; funext z; exact S.sym z i j
omit S SX he in
lemma sDD (S : Smooth J G) (a d : Fin 4) (e : Event) (i j : Fin 3) : D a (D d fun z => G.s z i j) e = D a (D d fun z => G.s z j i) e := by congr 1; funext z; exact sD S d z i j
omit he in
lemma tilt_eq : tilt2 G X e = ∑ n, dB G X n e + ∑ i : Fin 3, ∑ j : Fin 3, (D i.succ (D j.succ G.a) e - one i j (lap G.a e)) * X.s e i j + bent G e * X.a e :=
  alg2 (fun n => D n.succ G.a e) (fun n => D n.succ X.a e) (fun a d => D a.succ (D d.succ G.a) e) (X.s e) (X.a e) (fun n i j => D n.succ (fun z => G.s z i j) e) (fun n i j => D n.succ (fun z => X.s z i j) e)
    (fun a d i j => D a.succ (D d.succ fun z => G.s z i j) e) (SX.sym e) fun a d i j => sDD S _ _ e i j
lemma warp2_eq : warp2 G X e = ∑ n, dC G X n e - ∑ i, ∑ j, (ricci G e i j - one i j (bent G e / 2)) * X.s e i j :=
  alg3 (X.s e) (fun n i j => D n.succ (fun z => G.s z i j) e) (fun n i j => D n.succ (fun z => X.s z i j) e)
    (fun a d i j => D a.succ (D d.succ fun z => G.s z i j) e) (SX.sym e) (fun a i j => sD S _ e i j) (fun a i j => sD SX _ e i j) (fun a d i j => sDD S _ _ e i j) fun a d i j => D_comm (cS S he i j) _ _
omit he SX in
lemma tied_sym (hk : ∀ i j, k0 i j = k0 j i) (i j : Fin 3) : tied f k0 G e i j = tied f k0 G e j i := by
  unfold tied; rw [rate_sym S, hk]; congr 2; unfold one; simp only [eq_comm]
omit he in
lemma bar_eq (hk : ∀ i j, k0 i j = k0 j i) : 2 * bar (tied f k0 G e) (tied f k0 X e) = ∑ i, ∑ j, firm f k0 G e i j * D 0 (fun z => X.s z i j) e - 2 * ∑ i : Fin 3, ∑ j, firm f k0 G e i j * D i.succ (fun z => X.b z j) e
    + 4 * (∑ n, tied f k0 G e n n) * (∑ n : Fin 3, D n.succ (fun z => X.l z n) e) - 2 * (f * X.a e) * bar k0 (tied f k0 G e) :=
  alg1 (tied f k0 G e) (fun i j => D 0 (fun z => X.s z i j) e) (fun i j => D i.succ (fun z => X.b z j) e) k0 (fun n => D n.succ (fun z => X.l z n) e) (f * X.a e) (tied_sym S hk) fun i j => sD SX _ e i j

lemma cross_eq (hk : ∀ i j, k0 i j = k0 j i) : cross c o f b k0 m v G X e = pair c o f b k0 m v G X e + ∑ d, D d (Wt c o f k0 m v G X d) e := by
  have h0 : D 0 (Wt c o f k0 m v G X 0) e = 1 / (16 * Real.pi * c.G) * (∑ i, ∑ j, (firm f k0 G e i j * D 0 (fun z => X.s z i j) e + D 0 (fun z => firm f k0 G z i j) e * X.s e i j))
      + ∑ j, m j * ∑ i : Fin 3, (thrust (v j) (drag f v G j e) i * D 0 (fun z => X.x j z i) e + D 0 (fun z => thrust (v j) (drag f v G j z) i) e * X.x j e i) :=
    (((HasD.sum Finset.univ fun i => HasD.sum Finset.univ fun j => hmul (HasD.of (cf S he i j)) (HasD.of (cS SX he i j))).cmul _).add (HasD.sum Finset.univ fun j => (HasD.sum Finset.univ fun i => hmul (HasD.of (cth S he j i)) (HasD.of (cX SX he j i))).cmul _)).v
  have hs : ∀ n : Fin 3, D n.succ (Wt c o f k0 m v G X n.succ) e = 1 / (16 * Real.pi * c.G) * (-2 * (∑ j, (firm f k0 G e n j * D n.succ (fun z => X.b z j) e + D n.succ (fun z => firm f k0 G z n j) e * X.b e j))
      + 4 * ((∑ i, tied f k0 G e i i) * D n.succ (fun z => X.l z n) e + D n.succ (fun z => ∑ i, tied f k0 G z i i) e * X.l e n) + dB G X n e + o ^ 2 * dC G X n e) + (G.p e n * D n.succ X.u e + D n.succ (fun z => G.p z n) e * X.u e) := fun n => by
    have t1 := (HasD.sum Finset.univ fun j => hmul (HasD.of (c := n.succ) (cf (f := f) (k0 := k0) S he n j)) (HasD.of (cB SX he j))).cmul (-2)
    have t2 := (hmul (HasD.of (c := n.succ) (ctt (f := f) (k0 := k0) S he)) (HasD.of (cL SX he n))).cmul 4
    have t5 := hmul (HasD.of (c := n.succ) (cP S he n)) (HasD.of (SX.u e he))
    exact ((((t1.add t2).add (WB_D S SX he n)).add ((WC_D S SX he n).cmul (o ^ 2))).cmul (1 / (16 * Real.pi * c.G)) |>.add t5).v
  rw [Fin.sum_univ_succ, h0]; simp only [hs]
  have i1 : ⟪G.p e, grad X.u e⟫ = ∑ i : Fin 3, G.p e i * D i.succ X.u e := dot3 _ _
  have i2 : ⟪X.p e, grad G.u e⟫ - f * G.a e * ⟪X.p e, b⟫ - ⟪X.p e, pull c b (G.p e)⟫ = ∑ i, rp c f b G i e * X.p e i := by
    rw [← real_inner_smul_right, ← inner_sub_right, ← inner_sub_right, dot3]; exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  have i3 : ru G e = -∑ i : Fin 3, D i.succ (fun z => G.p z i) e := rfl
  have xs : ∑ j, m j * ∑ i : Fin 3, (thrust (v j) (drag f v G j e) i * D 0 (fun z => X.x j z i) e + D 0 (fun z => thrust (v j) (drag f v G j z) i) e * X.x j e i)
      = ∑ j, m j * ⟪drag f v X j e, thrust (v j) (drag f v G j e)⟫ + f * X.a e * (∑ j, m j * ⟪v j, thrust (v j) (drag f v G j e)⟫) - ∑ j, ∑ i, rx f m v G j i e * X.x j e i := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    simp only [drag, inner_sub_left, real_inner_smul_left]
    rw [dot3 (WithLp.toLp 2 _)]
    simp only [rx, drag, Fin.sum_univ_three]; ring
  have ss : ∑ i, ∑ j, rs c o f k0 G i j e * X.s e i j = (∑ i : Fin 3, ∑ j : Fin 3, (D i.succ (D j.succ G.a) e - one i j (lap G.a e)) * X.s e i j - o ^ 2 * (∑ i, ∑ j, (ricci G e i j - one i j (bent G e / 2)) * X.s e i j) - ∑ i, ∑ j, D 0 (fun z => firm f k0 G z i j) e * X.s e i j) / (16 * Real.pi * c.G) := by
    simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.sum_div]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by unfold rs; ring
  have sb : ∑ j, rb c f k0 G j e * X.b e j = 2 * (∑ i : Fin 3, ∑ j, D i.succ (fun z => firm f k0 G z i j) e * X.b e j) / (16 * Real.pi * c.G) := by
    rw [Finset.sum_comm, Finset.mul_sum, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by unfold rb; rw [← Finset.sum_mul]; ring
  have sl : ∑ i, rl c f k0 G i e * X.l e i = -(4 * ∑ i : Fin 3, D i.succ (fun z => ∑ n, tied f k0 G z n n) e * X.l e i) / (16 * Real.pi * c.G) := by
    rw [Finset.mul_sum, ← Finset.sum_neg_distrib, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by unfold rl; ring
  unfold cross pair
  rw [bar_eq S SX hk, tilt_eq S SX, warp2_eq S SX he, xs, ss, sb, sl, i1, i3, ← i2]
  simp only [ra, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
  ring
end

/-! ### the sums -/
lemma W_cd (S : Smooth J G) (SX : Smooth J X) (he : e 0 ∈ J) (d : Fin 4) : ContDiffAt ℝ 1 (Wt c o f k0 m v G X d) e := by
  refine ContDiffAt.of_le (n := ∞) ?_ (by simp)
  have ds := fun (d : Fin 4) (i j : Fin 3) => D_cd' (cS S he i j) d (n := ∞) (by simp)
  have da := fun (d : Fin 4) => D_cd' (S.a e he) d (n := ∞) (by simp)
  have xs := cS SX he
  have xt : ContDiffAt ℝ ∞ (fun z => ∑ i, X.s z i i) e := ContDiffAt.sum fun i _ => xs i i
  refine Fin.cases ?_ (fun n => ?_) d
  · exact (contDiffAt_const.mul (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (cf S he i j).mul (xs i j))).add (ContDiffAt.sum fun j _ => contDiffAt_const.mul (ContDiffAt.sum fun i _ => (cth S he j i).mul (cX SX he j i)))
  · have B : ContDiffAt ℝ ∞ (WB G X n) e := ((ContDiffAt.sum fun i _ => (da _).mul (xs i n)).neg.add ((da _).mul xt)).sub ((SX.a e he).mul (ContDiffAt.sum fun i _ => (ds _ n i).sub (ds _ i i)))
    have C : ContDiffAt ℝ ∞ (WC G X n) e := (((((contDiffAt_const.mul (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (ds _ i j).mul (xs i j))).add (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (ds _ n j).mul (xs i j))).add
      (contDiffAt_const.mul ((ContDiffAt.sum fun i _ => ds _ i i).mul xt))).sub (contDiffAt_const.mul (ContDiffAt.sum fun i _ => (ContDiffAt.sum fun l _ => ds _ l l).mul (xs i n)))).sub (contDiffAt_const.mul ((ContDiffAt.sum fun i _ => ds _ i n).mul xt)))
    exact (contDiffAt_const.mul ((((contDiffAt_const.mul (ContDiffAt.sum fun j _ => (cf S he n j).mul (cB SX he j))).add (contDiffAt_const.mul ((ctt S he).mul (cL SX he n)))).add B).add (contDiffAt_const.mul C))).add ((cP S he n).mul (SX.u e he))
lemma W_off (h0 : ∀ e, e ∉ C → X.a e = 0 ∧ X.b e = 0 ∧ X.s e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0) (he : e ∉ C) (d : Fin 4) : Wt c o f k0 m v G X d e = 0 := by
  obtain ⟨a0, b0, s0, l0, u0, _, x0⟩ := h0 e he
  refine Fin.cases ?_ (fun i => ?_) d
  · simp [Wt, s0, x0]
  · simp [Wt, WB, WC, a0, s0, b0, l0, u0]

/-- fields' leftovers are smooth -/
lemma cbar (S : Smooth J G) (he : e 0 ∈ J) : ContDiffAt ℝ ∞ (fun z => bar k0 (tied f k0 G z)) e :=
  (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => contDiffAt_const.mul (ct S he i j)).sub (contDiffAt_const.mul (ctt S he))
lemma cvt (S : Smooth J G) (he : e 0 ∈ J) : ContDiffAt ℝ ∞ (fun z => ∑ j, m j * ⟪v j, thrust (v j) (drag f v G j z)⟫) e := by
  simp only [dot3 (v _)]
  exact ContDiffAt.sum fun j _ => contDiffAt_const.mul (ContDiffAt.sum fun i _ => contDiffAt_const.mul (cth S he j i))
lemma left_cd (S : Smooth J G) (he : e 0 ∈ J) : ContDiffAt ℝ ∞ (ra c f b k0 m v G) e ∧ (∀ j, ContDiffAt ℝ ∞ (rb c f k0 G j) e) ∧ (∀ i j, ContDiffAt ℝ ∞ (rs c o f k0 G i j) e) ∧ (∀ i, ContDiffAt ℝ ∞ (rl c f k0 G i) e) ∧ ContDiffAt ℝ ∞ (ru G) e ∧ (∀ i, ContDiffAt ℝ ∞ (rp c f b G i) e) ∧ ∀ j i, ContDiffAt ℝ ∞ (rx f m v G j i) e := by
  have inn : ∀ v : Space, ContDiffAt ℝ ∞ (fun e => ⟪G.p e, v⟫) e := fun v => (S.p e he).inner ℝ contDiffAt_const
  have gr : ContDiffAt ℝ ∞ (grad G.u) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).2 fun i => D_cd' (S.u e he) i.succ (by simp)
  have pl : ContDiffAt ℝ ∞ (fun e => pull c b (G.p e)) e := ((contDiffAt_const.mul (inn (dir b))).fun_smul contDiffAt_const).add (contDiffAt_const.fun_smul ((S.p e he).sub ((inn (dir b)).fun_smul contDiffAt_const)))
  have r3 : ∀ i j, ContDiffAt ℝ ∞ (rs c o f k0 G i j) e := fun i j => by
    have x1 : ContDiffAt ℝ ∞ (D i.succ (D j.succ G.a)) e := D_cd' (D_cd' (S.a e he) j.succ (n := ∞) (by simp)) i.succ (by simp)
    have x2 := one_cd (fLap S.a e he) i j
    have x3 := one_cd ((cbt S he).div_const 2) i j
    have x4 : ContDiffAt ℝ ∞ (D 0 fun z => firm f k0 G z i j) e := D_cd' (cf S he i j) 0 (by simp)
    exact (((x1.sub x2).sub (contDiffAt_const.mul ((cric S he i j).sub x3))).sub x4).div_const _
  refine ⟨((((cbt S he).sub (contDiffAt_const.mul (cbar S he))).div_const _).sub (contDiffAt_const.mul (inn b))).sub (contDiffAt_const.mul (cvt S he)), fun j => (contDiffAt_const.mul (ContDiffAt.sum fun i _ => D_cd' (cf S he i j) _ (by simp))).div_const _, r3,
    fun i => (contDiffAt_const.mul (D_cd' (ctt S he) i.succ (by simp))).neg.div_const _, (ContDiffAt.sum fun i _ => D_cd' (cP S he i) _ (by simp)).neg, fun i => ?_, fun j i => (contDiffAt_const.mul (D_cd' (cth S he j i) 0 (by simp))).neg⟩
  exact (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 ((gr.sub ((contDiffAt_const.mul (S.a e he)).fun_smul contDiffAt_const)).sub pl) i
/-- and so is the action of ripples -/
lemma soft_cd (S : Smooth J G) (he : e 0 ∈ J) : ContDiffAt ℝ ∞ (soft c o f b k0 m v G) e := by
  have ds := fun (d : Fin 4) (i j : Fin 3) => D_cd' (cS S he i j) d (n := ∞) (by simp)
  have da := fun (d : Fin 4) => D_cd' (S.a e he) d (n := ∞) (by simp)
  have st : ContDiffAt ℝ ∞ (fun z => ∑ i, G.s z i i) e := ContDiffAt.sum fun i _ => cS S he i i
  have dt := fun d : Fin 4 => D_cd' st d (n := ∞) (by simp)
  have inn : ∀ v : Space, ContDiffAt ℝ ∞ (fun e => ⟪G.p e, v⟫) e := fun v => (S.p e he).inner ℝ contDiffAt_const
  have gr : ContDiffAt ℝ ∞ (grad G.u) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).2 fun i => D_cd' (S.u e he) i.succ (by simp)
  have tl : ContDiffAt ℝ ∞ (fun e => toll c b (G.p e)) e := (contDiffAt_const.mul ((inn (dir b)).pow 2)).add (contDiffAt_const.mul (((S.p e he).norm_sq ℝ).sub ((inn (dir b)).pow 2)))
  have t1 : ContDiffAt ℝ ∞ (fun z => bar (tied f k0 G z) (tied f k0 G z)) e := (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (ct S he i j).mul (ct S he i j)).sub ((ctt S he).mul (ctt S he))
  have t2 : ContDiffAt ℝ ∞ (tilt G) e := (ContDiffAt.sum fun n _ => (da _).mul (ContDiffAt.sum fun i _ => (ds _ n i).sub (ds _ i i))).neg
  have t3 : ContDiffAt ℝ ∞ (warp G) e := (ContDiffAt.sum fun n _ => ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (((ds _ i j).pow 2).neg.div_const 4).add (((ds _ i j).mul (ds _ n j)).div_const 2)).add
    (ContDiffAt.sum fun n _ => (((dt _).pow 2).div_const 4).sub (((dt _).mul (ContDiffAt.sum fun i _ => ds _ i n)).div_const 2))
  have dg : ∀ j, ContDiffAt ℝ ∞ (fun z => drag f v G j z) e := fun j => ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).2 fun i => D_cd' (cX S he j i) 0 (by simp)).sub ((contDiffAt_const.mul (S.a e he)).fun_smul contDiffAt_const)
  have t4 : ContDiffAt ℝ ∞ (fun z => ∑ j, m j * heft (v j) (drag f v G j z)) e := ContDiffAt.sum fun j _ => contDiffAt_const.mul (((contDiffAt_const.mul ((dg j).norm_sq ℝ)).add ((contDiffAt_const.inner ℝ (dg j)).pow 2)).div_const _)
  exact (((((t1.add t2).add (contDiffAt_const.mul t3)).div_const _).add ((S.p e he).inner ℝ gr)).sub ((contDiffAt_const.mul (S.a e he)).mul (inn b))).sub tl |>.add t4

/-- the action of small and short ripples does not change to first order exactly when the leftovers give nothing with the change -/
lemma flat_iff (hk : ∀ i j, k0 i j = k0 j i) (hv : ∀ j, ‖v j‖ < 1) (S : Smooth J G) (B : Bump J X) (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (h0 : ∀ e, e ∉ C → X.a e = 0 ∧ X.b e = 0 ∧ X.s e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0) :
    HasDerivAt (fun t : ℝ => ∫ e, (soft c o f b k0 m v (plus G X t) e - soft c o f b k0 m v G e)) (∫ e in C, pair c o f b k0 m v G X e) 0 := by
  have SX : Smooth J X := B.smooth
  have hm := hC.measurableSet
  have same : ∀ t, Same C G (plus G X t) := fun t e he => by
    obtain ⟨a, b, c, d, f, g, h⟩ := h0 e he
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, fun j => ?_⟩ <;> simp [plus, a, b, c, d, f, g, h]
  have cp : ContinuousOn (pair c o f b k0 m v G X) C := fun e he => by
    obtain ⟨r1, r2, r3, r4, r5, r6, r7⟩ := left_cd (c := c) (o := o) (f := f) (b := b) (k0 := k0) (m := m) (v := v) S (hCJ he)
    have k : ContDiffAt ℝ ∞ (pair c o f b k0 m v G X) e := (((((r1.mul (SX.a e (hCJ he))).add (ContDiffAt.sum fun j _ => (r2 j).mul (cB SX (hCJ he) j))).add (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (r3 i j).mul (cS SX (hCJ he) i j))).add
      (ContDiffAt.sum fun i _ => (r4 i).mul (cL SX (hCJ he) i))).add (r5.mul (SX.u e (hCJ he)))).add (ContDiffAt.sum fun i _ => (r6 i).mul (cP SX (hCJ he) i)) |>.add (ContDiffAt.sum fun j _ => ContDiffAt.sum fun i _ => (r7 j i).mul (cX SX (hCJ he) j i))
    exact k.continuousAt.continuousWithinAt
  have nt := net0 (F := fun _ _ => 0) (F' := Wt c o f k0 m v G X) hC (fun _ _ _ => contDiffAt_const) (fun d e he => W_cd S SX (hCJ he) d) (fun d e he => W_off h0 he d)
  have z0 : ∀ d (e : Event), D d (fun _ : Event => (0 : ℝ)) e = 0 := fun d e => (HasD.const 0).v
  simp only [z0, Finset.sum_const_zero, sub_zero] at nt
  have zW : ∀ e ∉ C, ∑ d, D d (Wt c o f k0 m v G X d) e = 0 := fun e he => Finset.sum_eq_zero fun d _ => by
    have o1 : ∀ᶠ z in 𝓝 e, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds he
    rw [D_near (F := fun _ => 0) (o1.mono fun z hz => W_off h0 hz d), z0]
  have n1 : ∫ e in C, ∑ d, D d (Wt c o f k0 m v G X d) e = 0 := by rw [setIntegral_eq_integral_of_forall_compl_eq_zero zW]; exact nt.2
  have ip := cp.integrableOn_compact (μ := volume) hC
  have iw := nt.1.integrableOn (s := C)
  have ic : IntegrableOn (cross c o f b k0 m v G X) C := (ip.add iw).congr_fun (fun e he => (cross_eq S SX (hCJ he) hk).symm) hm
  have sc : ∫ e in C, cross c o f b k0 m v G X e = ∫ e in C, pair c o f b k0 m v G X e := by
    rw [setIntegral_congr_fun hm fun e he => cross_eq S SX (hCJ he) hk, integral_add ip iw, n1, add_zero]
  have i2 : IntegrableOn (soft c o f b k0 m v X) C := ContinuousOn.integrableOn_compact hC fun e he => (soft_cd SX (hCJ he)).continuousAt.continuousWithinAt
  have e : (fun t : ℝ => ∫ e, (soft c o f b k0 m v (plus G X t) e - soft c o f b k0 m v G e)) = fun t => t * (∫ e in C, pair c o f b k0 m v G X e) + t ^ 2 * ∫ e in C, soft c o f b k0 m v X e := by
    funext t
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := C) fun e he => by rw [soft_off _ _ _ _ _ _ _ hC (same t) he, sub_self]]
    rw [setIntegral_congr_fun (g := fun e => t * cross c o f b k0 m v G X e + t ^ 2 * soft c o f b k0 m v X e) hm fun e he => by simp only [soft_plus S SX (hCJ he) hv]; ring]
    rw [integral_add (ic.const_mul t) (i2.const_mul _), integral_const_mul, integral_const_mul, sc]
  rw [e]
  have i : HasDerivAt (fun t : ℝ => t) 1 0 := hasDerivAt_id 0
  exact ((i.mul_const _).add ((i.fun_pow 2).mul_const _)).congr_deriv (by simp)

/-- the equations are the leftovers -/
lemma obeys_iff : Obeys c o f b k0 m v J G ↔ ∀ e, e 0 ∈ J → ra c f b k0 m v G e = 0 ∧ (∀ j, rb c f k0 G j e = 0) ∧ (∀ i j, rs c o f k0 G i j e = 0) ∧ (∀ i, rl c f k0 G i e = 0) ∧ ru G e = 0 ∧ (∀ i, rp c f b G i e = 0) ∧ ∀ j i, rx f m v G j i e = 0 := by
  have pg : 16 * Real.pi * c.G ≠ 0 := by have := c.hG; have := Real.pi_pos; positivity
  have e1 : ∀ e, ra c f b k0 m v G e = 0 ↔ bent G e = f * (2 * bar k0 (tied f k0 G e) + 16 * Real.pi * c.G * (⟪G.p e, b⟫ + ∑ j, m j * ⟪v j, thrust (v j) (drag f v G j e)⟫)) := fun e => by
    unfold ra; rw [sub_sub, sub_eq_zero, div_eq_iff pg]; constructor <;> intro h <;> linear_combination (exp := 1) h
  have e2 : ∀ e j, rb c f k0 G j e = 0 ↔ ∑ i : Fin 3, D i.succ (fun z => firm f k0 G z i j) e = 0 := fun e j => by unfold rb; rw [div_eq_zero_iff, or_iff_left pg, mul_eq_zero, or_iff_right two_ne_zero]
  have e3 : ∀ e i j, rs c o f k0 G i j e = 0 ↔ D 0 (fun z => firm f k0 G z i j) e = D i.succ (D j.succ G.a) e - one i j (lap G.a e) - o ^ 2 * (ricci G e i j - one i j (bent G e / 2)) := fun e i j => by unfold rs; rw [div_eq_zero_iff, or_iff_left pg, sub_eq_zero]; exact eq_comm
  have e4 : ∀ e i, rl c f k0 G i e = 0 ↔ D i.succ (fun z => ∑ n, tied f k0 G z n n) e = 0 := fun e i => by unfold rl; rw [div_eq_zero_iff, or_iff_left pg, neg_eq_zero, mul_eq_zero, or_iff_right four_ne_zero]
  have e5 : ∀ e, ru G e = 0 ↔ spread G.p e = 0 := fun e => by unfold ru; exact neg_eq_zero
  have e6 : ∀ e, (∀ i, rp c f b G i e = 0) ↔ grad G.u e = (f * G.a e) • b + pull c b (G.p e) := fun e => by
    rw [← sub_eq_zero, ← sub_sub]; exact ⟨fun h => by ext i; exact h i, fun h i => by unfold rp; rw [h]; rfl⟩
  have e7 : ∀ e j i, rx f m v G j i e = 0 ↔ m j * D 0 (fun z => thrust (v j) (drag f v G j z) i) e = 0 := fun e j i => by unfold rx; exact neg_eq_zero
  simp only [e1, e2, e3, e4, e5, e6, e7]
  constructor
  · exact fun o e he => ⟨o.clock e he, o.drift e he, o.shape e he, o.even e he, o.charge e he, by rw [o.push e he, pull, add_assoc], o.matter e he⟩
  · exact fun h => ⟨fun e he => (h e he).2.2.2.1, fun e he => (h e he).1, fun e he => (h e he).2.1, fun e he => (h e he).2.2.1, fun e he => (h e he).2.2.2.2.1, fun e he => by rw [(h e he).2.2.2.2.2.1, pull, add_assoc], fun e he => (h e he).2.2.2.2.2.2⟩

/-- the sum of `soft` does not change to first order if and only if the equations hold -/
theorem soft_obeys (hk : ∀ i j, k0 i j = k0 j i) (hv : ∀ j, ‖v j‖ < 1) (oJ : IsOpen J) (S : Smooth J G) : (∀ X : Rip k, Bump J X → HasDerivAt (fun t : ℝ => ∫ e, (soft c o f b k0 m v (plus G X t) e - soft c o f b k0 m v G e)) 0 0) ↔ Obeys c o f b k0 m v J G := by
  rw [obeys_iff]
  constructor
  · intro h
    have pr : ∀ X : Rip k, Bump J X → ∫ e, pair c o f b k0 m v G X e = 0 := fun X B => by
      obtain ⟨C, hC, hCJ, h0⟩ := B.ends
      have := (flat_iff (c := c) (o := o) (f := f) (b := b) (m := m) hk hv S B hC hCJ h0).unique (h X B)
      rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => by obtain ⟨a, b, c, d, f, g, h⟩ := h0 e he; simp [pair, a, b, c, d, f, g, h]] at this
      exact this
    have RC := fun e he => left_cd (c := c) (o := o) (f := f) (b := b) (k0 := k0) (m := m) (v := v) (e := e) S he
    -- one field at a time
    have mk : ∀ {g : Event → ℝ}, LCC3.Bump J g → ∀ (ca : ℝ) (cb : Space) (cs : Shape) (cl : Space) (cu : ℝ) (cp : Space) (cx : Fin k → Space), (∀ i j, cs i j = cs j i) →
        ∫ e, pair c o f b k0 m v G ⟨fun e => g e * ca, fun e => g e • cb, fun e => g e • cs, fun e => g e • cl, fun e => g e * cu, fun e => g e • cp, fun j e => g e • cx j⟩ e = 0 := fun {g} hf ca cb cs cl cu cp cx sy => by
      refine pr _ ⟨hf.1.mul contDiff_const, hf.1.smul contDiff_const, hf.1.smul contDiff_const, hf.1.smul contDiff_const, hf.1.mul contDiff_const, hf.1.smul contDiff_const, fun j => hf.1.smul contDiff_const, fun e i j => by simp [sy i j], tsupport g, hf.2.1, hf.2.2, fun e he => ?_⟩
      have z := image_eq_zero_of_notMem_tsupport he
      simp [z]
    have t1 := nothing oJ (fun e he => (RC e he).1) fun g hf => by
      have := mk hf 1 0 0 0 0 0 0 (by simp); simpa [pair] using this
    have t2 := fun j => nothing oJ (fun e he => (RC e he).2.1 j) fun g hf => by
      have := mk hf 0 (EuclideanSpace.single j 1) 0 0 0 0 0 (by simp); simpa [pair, Pi.single_apply] using this
    have t4 := fun i => nothing oJ (fun e he => (RC e he).2.2.2.1 i) fun g hf => by
      have := mk hf 0 0 0 (EuclideanSpace.single i 1) 0 0 0 (by simp); simpa [pair, Pi.single_apply] using this
    have t5 := nothing oJ (fun e he => (RC e he).2.2.2.2.1) fun g hf => by
      have := mk hf 0 0 0 0 1 0 0 (by simp); simpa [pair] using this
    have t6 := fun i => nothing oJ (fun e he => (RC e he).2.2.2.2.2.1 i) fun g hf => by
      have := mk hf 0 0 0 0 0 (EuclideanSpace.single i 1) 0 (by simp); simpa [pair, Pi.single_apply] using this
    have t7 := fun j i => nothing oJ (fun e he => (RC e he).2.2.2.2.2.2 j i) fun g hf => by
      have := mk hf 0 0 0 0 0 0 (Pi.single j (EuclideanSpace.single i 1)) (by simp)
      have e : ∀ e, pair c o f b k0 m v G ⟨fun e => g e * 0, fun e => g e • 0, fun e => g e • 0, fun e => g e • 0, fun e => g e * 0, fun e => g e • 0, fun l e => g e • (Pi.single j (EuclideanSpace.single i 1) : Fin k → Space) l⟩ e = rx f m v G j i e * g e := fun e => by
        simp only [pair, mul_zero, smul_zero, PiLp.zero_apply, Pi.zero_apply, Finset.sum_const_zero, add_zero, zero_add]
        rw [Finset.sum_eq_single j (fun l _ hl => by simp [hl]) (by simp)]; simp [Pi.single_apply]
      simpa only [e] using this
    have t3 := fun i j => nothing oJ (r := fun e => rs c o f k0 G i j e + rs c o f k0 G j i e) (fun e he => ((RC e he).2.2.1 i j).add ((RC e he).2.2.1 j i)) fun g hf => by
      have := mk hf 0 0 (fun a d => (if a = i ∧ d = j then 1 else 0) + if a = j ∧ d = i then 1 else 0) 0 0 0 0 (fun a d => by rw [add_comm]; congr 1 <;> simp only [and_comm])
      have e : ∀ e, pair c o f b k0 m v G ⟨fun e => g e * 0, fun e => g e • 0, fun e => g e • fun a d => (if a = i ∧ d = j then 1 else 0) + if a = j ∧ d = i then 1 else 0, fun e => g e • 0, fun e => g e * 0, fun e => g e • 0, fun l e => g e • (0 : Fin k → Space) l⟩ e = (rs c o f k0 G i j e + rs c o f k0 G j i e) * g e := fun e => by
        simp only [pair, mul_zero, smul_zero, PiLp.zero_apply, Pi.zero_apply, Finset.sum_const_zero, add_zero, zero_add, Pi.smul_apply, smul_eq_mul]
        simp only [mul_add, Finset.sum_add_distrib, mul_ite, mul_one, mul_zero, ite_and]
        simp; ring
      simpa only [e] using this
    intro e he
    refine ⟨t1 e he, fun j => t2 j e he, fun i j => ?_, fun i => t4 i e he, t5 e he, fun i => t6 i e he, fun j i => t7 j i e he⟩
    have sy : rs c o f k0 G i j e = rs c o f k0 G j i e := by
      have o1 : ∀ v, one i j v = one j i v := fun v => by unfold one; simp only [eq_comm]
      have fi : (fun z => firm f k0 G z i j) = fun z => firm f k0 G z j i := funext fun z => by unfold firm; rw [tied_sym S hk, o1]
      have ri : ricci G e i j = ricci G e j i := by
        unfold ricci; congr 1; refine Finset.sum_congr rfl fun n _ => ?_
        rw [sDD S n.succ n.succ e i j, D_comm (cS S he n n) i.succ j.succ]; ring
      unfold rs
      rw [D_comm (S.a e he), fi, ri, o1, o1 (bent G e / 2)]
    have := t3 i j e he; linarith
  · intro h X B
    obtain ⟨C, hC, hCJ, h0⟩ := B.ends
    have := flat_iff (c := c) (o := o) (f := f) (b := b) (m := m) hk hv S B hC hCJ h0
    rwa [setIntegral_congr_fun (g := fun _ => (0 : ℝ)) hC.measurableSet fun e he => by obtain ⟨a, b, c, d, f, g, i⟩ := h e (hCJ he); simp [pair, a, b, c, d, f, g, i], integral_zero] at this

lemma bend_sym {w : Law} {K : Fin k → Kind} {S : Scene k} {z : Event} {R : ℝ} (A : Near w K S z R b v) (i j : Fin 3) : bend S z i j = bend S z j i := by
  have o1 : ∀ v, one i j v = one j i v := fun v => by unfold one; simp only [eq_comm]
  unfold bend
  rw [o1, D_near (F' := fun e => S.h e i j) (F := fun e => S.h e j i)]
  filter_upwards [Metric.ball_mem_nhds z A.R0] with y hy
  have := (A.h y hy).2.1.apply j i
  simpa using this

/-- S3 IS TRUE -/
theorem s3 : S3 := by
  intro k w K S z R b v o f J G A o0 f0 of0 oJ Sm
  -- the limit of the action's change is that of `soft`
  have lim : ∀ X : Rip k, Bump J X → ∀ t, Comes w K S z o f G (plus G X t) (∫ e, (soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v (plus G X t) e - soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G e)) := fun X B t => by
    obtain ⟨C, hC, hCJ, h0⟩ := B.ends
    exact s2_at A o0 f0 of0 oJ Sm (plus_smooth Sm B.smooth t) hC hCJ fun e he => by
      obtain ⟨a, b, c, d, f, g, h⟩ := h0 e he
      refine ⟨?_, ?_, ?_, ?_, ?_, ?_, fun j => ?_⟩ <;> simp [plus, a, b, c, d, f, g, h]
  have ne : (𝓝[Ioi (0 : ℝ) ×ˢ Ioi (0 : ℝ)] (o, f)).NeBot := mem_closure_iff_nhdsWithin_neBot.1 (by rw [closure_prod_eq, closure_Ioi]; exact ⟨o0, f0⟩)
  have al : Allowed w K S z o f J G ↔ ∀ X : Rip k, Bump J X → HasDerivAt (fun t : ℝ => ∫ e, (soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v (plus G X t) e - soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G e)) 0 0 := by
    refine ⟨fun h X B => ?_, fun h X B => ⟨_, lim X B, h X B⟩⟩
    obtain ⟨L, hL, d⟩ := h X B
    have : L = fun t => ∫ e, (soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v (plus G X t) e - soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G e) := funext fun t => tendsto_nhds_unique (hL t) (lim X B t)
    rw [← this]; exact d
  rw [al]; exact soft_obeys (bend_sym A) (fun j => (A.speed j).2) oJ Sm
end LCC11
