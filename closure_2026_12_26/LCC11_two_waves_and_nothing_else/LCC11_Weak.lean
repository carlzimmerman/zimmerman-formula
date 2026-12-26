import LCC11_Box
import LCC11_Sum
import LCC10_S3
/-! S3, first part: the action of small and short ripples, changed by t X; what is left over, field by field, and the slopes between. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm phase spread grad lap Fine fSp)
open LCC10
variable {k : ℕ} {c : Par} {o f : ℝ} {b : Space} {k0 : Shape} {m : Fin k → ℝ} {v : Fin k → Space} {G X : Rip k} {J : Set ℝ} {C : Set Event} {e : Event}

/-! ### two ripples at once -/
noncomputable def tilt2 (G X : Rip k) (e : Event) : ℝ :=
  -(∑ n : Fin 3, D n.succ G.a e * ∑ i : Fin 3, (D i.succ (fun z => X.s z n i) e - D n.succ (fun z => X.s z i i) e)) - ∑ n : Fin 3, D n.succ X.a e * ∑ i : Fin 3, (D i.succ (fun z => G.s z n i) e - D n.succ (fun z => G.s z i i) e)
noncomputable def warp2 (G X : Rip k) (e : Event) : ℝ :=
  (∑ n : Fin 3, ∑ i : Fin 3, ∑ j : Fin 3, (-(D n.succ (fun z => G.s z i j) e * D n.succ (fun z => X.s z i j) e) / 2 + (D n.succ (fun z => G.s z i j) e * D i.succ (fun z => X.s z n j) e + D n.succ (fun z => X.s z i j) e * D i.succ (fun z => G.s z n j) e) / 2))
  + ∑ n : Fin 3, ((∑ i, D n.succ (fun z => G.s z i i) e) * (∑ i, D n.succ (fun z => X.s z i i) e) / 2 - ((∑ i, D n.succ (fun z => G.s z i i) e) * (∑ i : Fin 3, D i.succ (fun z => X.s z i n) e) + (∑ i, D n.succ (fun z => X.s z i i) e) * (∑ i : Fin 3, D i.succ (fun z => G.s z i n) e)) / 2)
/-- the action's part that is linear in G and in X -/
noncomputable def cross (c : Par) (o f : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (G X : Rip k) (e : Event) : ℝ :=
  (2 * bar (tied f k0 G e) (tied f k0 X e) + tilt2 G X e + o ^ 2 * warp2 G X e) / (16 * Real.pi * c.G)
  + ⟪G.p e, grad X.u e⟫ + ⟪X.p e, grad G.u e⟫ - f * G.a e * ⟪X.p e, b⟫ - f * X.a e * ⟪G.p e, b⟫ - ⟪X.p e, pull c b (G.p e)⟫ + ∑ j, m j * ⟪drag f v X j e, thrust (v j) (drag f v G j e)⟫

lemma heft_plus (v u x : Space) (t : ℝ) (hv : ‖v‖ < 1) : heft v (u + t • x) = heft v u + t * ⟪x, thrust v u⟫ + t ^ 2 * heft v x := by
  have q : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]
  have r : √(1 - ‖v‖ ^ 2) ≠ 0 := (Real.sqrt_pos.2 q).ne'
  have n : ‖u + t • x‖ ^ 2 = ‖u‖ ^ 2 + 2 * t * ⟪x, u⟫ + t ^ 2 * ‖x‖ ^ 2 := by
    rw [norm_add_sq_real, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, real_inner_comm x u]; ring
  unfold heft thrust; rw [n]
  simp only [inner_add_right, real_inner_smul_right, real_inner_comm v x]
  field_simp; ring

lemma Bump.smooth (B : Bump J X) : Smooth J X := by
  obtain ⟨C, hC, _, h0⟩ := B.ends
  refine ⟨fun e _ => B.a.contDiffAt, fun e _ => B.b.contDiffAt, fun e _ => B.s.contDiffAt, fun e _ => B.l.contDiffAt, fun e _ => B.u.contDiffAt, fun e _ => B.p.contDiffAt, fun j e _ => (B.x j).contDiffAt, B.sym, fun j t t' _ => ?_⟩
  obtain ⟨M, hM⟩ := hC.exists_bound_of_continuousOn (B.x j).continuous.continuousOn
  refine ⟨max M 0, fun e _ => ?_⟩
  by_cases h : e ∈ C
  · exact (hM e h).trans (le_max_left _ _)
  · rw [(h0 e h).2.2.2.2.2.2 j, norm_zero]; exact le_max_right _ _
lemma plus_smooth (S : Smooth J G) (SX : Smooth J X) (t : ℝ) : Smooth J (plus G X t) where
  a e h := (S.a e h).add (contDiffAt_const.mul (SX.a e h))
  b e h := (S.b e h).add (contDiffAt_const.fun_smul (SX.b e h))
  s e h := (S.s e h).add (contDiffAt_const.fun_smul (SX.s e h))
  l e h := (S.l e h).add (contDiffAt_const.fun_smul (SX.l e h))
  u e h := (S.u e h).add (contDiffAt_const.mul (SX.u e h))
  p e h := (S.p e h).add (contDiffAt_const.fun_smul (SX.p e h))
  x j e h := (S.x j e h).add (contDiffAt_const.fun_smul (SX.x j e h))
  sym e i j := by simp only [plus, Pi.add_apply, Pi.smul_apply, S.sym e i j, SX.sym e i j]
  near j t1 t2 h := by
    obtain ⟨M, hM⟩ := S.near j t1 t2 h; obtain ⟨M', hM'⟩ := SX.near j t1 t2 h
    refine ⟨M + |t| * M', fun e he => (norm_add_le _ _).trans (add_le_add (hM e he) ?_)⟩
    rw [norm_smul, Real.norm_eq_abs]; exact mul_le_mul_of_nonneg_left (hM' e he) (abs_nonneg _)

lemma dtr (S : Smooth J G) (he : e 0 ∈ J) (d : Fin 4) : D d (fun z => ∑ i, G.s z i i) e = ∑ i, D d (fun z => G.s z i i) e := (HasD.sum Finset.univ fun i => HasD.of (cS S he i i)).v
lemma warp_eq (S : Smooth J G) (he : e 0 ∈ J) : warp G e = (∑ n : Fin 3, ∑ i : Fin 3, ∑ j : Fin 3, (-(D n.succ (fun z => G.s z i j) e ^ 2) / 4 + D n.succ (fun z => G.s z i j) e * D i.succ (fun z => G.s z n j) e / 2))
    + ∑ n : Fin 3, ((∑ i, D n.succ (fun z => G.s z i i) e) ^ 2 / 4 - (∑ i, D n.succ (fun z => G.s z i i) e) * (∑ i : Fin 3, D i.succ (fun z => G.s z i n) e) / 2) := by unfold warp; simp only [dtr S he]
section
variable (S : Smooth J G) (SX : Smooth J X) (he : e 0 ∈ J)
include S SX he
lemma dS (t : ℝ) (d : Fin 4) (i j : Fin 3) : D d (fun z => (plus G X t).s z i j) e = D d (fun z => G.s z i j) e + t * D d (fun z => X.s z i j) e := ((HasD.of (cS S he i j)).add ((HasD.of (cS SX he i j)).cmul t)).v
lemma dA (t : ℝ) (d : Fin 4) : D d (plus G X t).a e = D d G.a e + t * D d X.a e := ((HasD.of (S.a e he)).add ((HasD.of (SX.a e he)).cmul t)).v
lemma tied_plus (t : ℝ) (i j : Fin 3) : tied f k0 (plus G X t) e i j = tied f k0 G e i j + t * tied f k0 X e i j := by
  have b1 := fun i j : Fin 3 => ((HasD.of (c := i.succ) (cB S he j)).add ((HasD.of (c := i.succ) (cB SX he j)).cmul t)).v
  have l1 := fun i : Fin 3 => ((HasD.of (c := i.succ) (cL S he i)).add ((HasD.of (c := i.succ) (cL SX he i)).cmul t)).v
  have b2 : ∀ i j : Fin 3, D i.succ (fun z => (plus G X t).b z j) e = D i.succ (fun z => G.b z j) e + t * D i.succ (fun z => X.b z j) e := b1
  have l2 : spread (plus G X t).l e = spread G.l e + t * spread X.l e := by unfold LCC9.spread; rw [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => l1 i
  have aa : (plus G X t).a e = G.a e + t * X.a e := rfl
  simp only [tied, rate, dS S SX he, b2, l2, aa, one]; split_ifs <;> ring
lemma bar_plus (t : ℝ) : bar (tied f k0 (plus G X t) e) (tied f k0 (plus G X t) e) = bar (tied f k0 G e) (tied f k0 G e) + t * (2 * bar (tied f k0 G e) (tied f k0 X e)) + t ^ 2 * bar (tied f k0 X e) (tied f k0 X e) := by
  simp only [bar, tied_plus S SX he, Fin.sum_univ_three]; ring
lemma tilt_plus (t : ℝ) : tilt (plus G X t) e = tilt G e + t * tilt2 G X e + t ^ 2 * tilt X e := by
  simp only [tilt, tilt2, dS S SX he, dA S SX he, Fin.sum_univ_three]; ring
lemma warp_plus (t : ℝ) : warp (plus G X t) e = warp G e + t * warp2 G X e + t ^ 2 * warp X e := by
  rw [warp_eq S he, warp_eq SX he, warp_eq (plus_smooth S SX t) he]
  simp only [warp2, dS S SX he]
  have h1 : ∀ (A B : Fin 3 → Fin 3 → Fin 3 → ℝ), ∑ n, ∑ i, ∑ j, (-((A n i j + t * B n i j) ^ 2) / 4 + (A n i j + t * B n i j) * (A i n j + t * B i n j) / 2) = ∑ n, ∑ i, ∑ j, (-(A n i j ^ 2) / 4 + A n i j * A i n j / 2)
      + t * (∑ n, ∑ i, ∑ j, (-(A n i j * B n i j) / 2 + (A n i j * B i n j + B n i j * A i n j) / 2)) + t ^ 2 * ∑ n, ∑ i, ∑ j, (-(B n i j ^ 2) / 4 + B n i j * B i n j / 2) := fun A B => by
    simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun n _ => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  have h2 : ∀ (A B P Q : Fin 3 → ℝ), ∑ n, ((A n + t * B n) ^ 2 / 4 - (A n + t * B n) * (P n + t * Q n) / 2) = ∑ n, (A n ^ 2 / 4 - A n * P n / 2) + t * (∑ n, (A n * B n / 2 - (A n * Q n + B n * P n) / 2)) + t ^ 2 * ∑ n, (B n ^ 2 / 4 - B n * Q n / 2) := fun A B P Q => by
    simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun n _ => by ring
  simp only [Finset.sum_add_distrib (f := fun _ : Fin 3 => D _ _ _), ← Finset.mul_sum]
  rw [h1 (fun n i j => D n.succ (fun z => G.s z i j) e) fun n i j => D n.succ (fun z => X.s z i j) e]
  have h3 := h2 (fun n => ∑ i, D n.succ (fun z => G.s z i i) e) (fun n => ∑ i, D n.succ (fun z => X.s z i i) e) (fun n => ∑ i : Fin 3, D i.succ (fun z => G.s z i n) e) fun n => ∑ i : Fin 3, D i.succ (fun z => X.s z i n) e
  beta_reduce at h3
  rw [h3]; ring
lemma drag_plus (t : ℝ) (j : Fin k) : drag f v (plus G X t) j e = drag f v G j e + t • drag f v X j e := by
  have dx : ∀ i, D 0 (fun z => (plus G X t).x j z i) e = D 0 (fun z => G.x j z i) e + t * D 0 (fun z => X.x j z i) e := fun i => ((HasD.of (c := 0) (cX S he j i)).add ((HasD.of (c := 0) (cX SX he j i)).cmul t)).v
  ext i; simp only [drag, dx, PiLp.sub_apply, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]
  rw [show (plus G X t).a e = G.a e + t * X.a e from rfl]; ring
lemma soft_plus (hv : ∀ j, ‖v j‖ < 1) (t : ℝ) : soft c o f b k0 m v (plus G X t) e = soft c o f b k0 m v G e + t * cross c o f b k0 m v G X e + t ^ 2 * soft c o f b k0 m v X e := by
  have gu : grad (plus G X t).u e = grad G.u e + t • grad X.u e := by
    ext i; exact ((HasD.of (c := i.succ) (S.u e he)).add ((HasD.of (c := i.succ) (SX.u e he)).cmul t)).v
  have ms : ∑ j, m j * heft (v j) (drag f v (plus G X t) j e) = ∑ j, m j * heft (v j) (drag f v G j e) + t * ∑ j, m j * ⟪drag f v X j e, thrust (v j) (drag f v G j e)⟫ + t ^ 2 * ∑ j, m j * heft (v j) (drag f v X j e) := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    rw [drag_plus S SX he, heft_plus _ _ _ _ (hv j)]; ring
  have pp : (plus G X t).p e = G.p e + t • X.p e := rfl
  have aa : (plus G X t).a e = G.a e + t * X.a e := rfl
  unfold soft cross
  rw [ms, gu, pp, aa, toll_plus, bar_plus S SX he, tilt_plus S SX he, warp_plus S SX he]
  simp only [inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right]
  ring
end

/-! ### what is left over, field by field -/
noncomputable def ra (c : Par) (f : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (G : Rip k) (e : Event) : ℝ :=
  (bent G e - 2 * f * bar k0 (tied f k0 G e)) / (16 * Real.pi * c.G) - f * ⟪G.p e, b⟫ - f * ∑ j, m j * ⟪v j, thrust (v j) (drag f v G j e)⟫
noncomputable def rb (c : Par) (f : ℝ) (k0 : Shape) (G : Rip k) (j : Fin 3) (e : Event) : ℝ := 2 * (∑ i : Fin 3, D i.succ (fun z => firm f k0 G z i j) e) / (16 * Real.pi * c.G)
noncomputable def rs (c : Par) (o f : ℝ) (k0 : Shape) (G : Rip k) (i j : Fin 3) (e : Event) : ℝ :=
  (D i.succ (D j.succ G.a) e - one i j (lap G.a e) - o ^ 2 * (ricci G e i j - one i j (bent G e / 2)) - D 0 (fun z => firm f k0 G z i j) e) / (16 * Real.pi * c.G)
noncomputable def rl (c : Par) (f : ℝ) (k0 : Shape) (G : Rip k) (i : Fin 3) (e : Event) : ℝ := -(4 * D i.succ (fun z => ∑ n, tied f k0 G z n n) e) / (16 * Real.pi * c.G)
noncomputable def ru (G : Rip k) (e : Event) : ℝ := -spread G.p e
noncomputable def rp (c : Par) (f : ℝ) (b : Space) (G : Rip k) (i : Fin 3) (e : Event) : ℝ := (grad G.u e - (f * G.a e) • b - pull c b (G.p e)) i
noncomputable def rx (f : ℝ) (m : Fin k → ℝ) (v : Fin k → Space) (G : Rip k) (j : Fin k) (i : Fin 3) (e : Event) : ℝ := -(m j * D 0 (fun z => thrust (v j) (drag f v G j z) i) e)
noncomputable def pair (c : Par) (o f : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (G X : Rip k) (e : Event) : ℝ :=
  ra c f b k0 m v G e * X.a e + ∑ j, rb c f k0 G j e * X.b e j + ∑ i, ∑ j, rs c o f k0 G i j e * X.s e i j + ∑ i, rl c f k0 G i e * X.l e i + ru G e * X.u e + ∑ i, rp c f b G i e * X.p e i + ∑ j, ∑ i, rx f m v G j i e * X.x j e i

/-! ### the algebra -/
lemma alg1 (T S B k0 : Fin 3 → Fin 3 → ℝ) (L : Fin 3 → ℝ) (q : ℝ) (r : ∀ i j, T i j = T j i) (s : ∀ i j, S i j = S j i) :
    2 * bar T (fun i j => (S i j - B i j - B j i) / 2 - one i j (∑ n, L n) - q * k0 i j) = ∑ i, ∑ j, (T i j - one i j (∑ n, T n n)) * S i j - 2 * ∑ i, ∑ j, (T i j - one i j (∑ n, T n n)) * B i j + 4 * (∑ n, T n n) * (∑ n, L n) - 2 * q * bar k0 T := by
  have r1 := r 1 0; have r2 := r 2 0; have r3 := r 2 1; have s1 := s 1 0; have s2 := s 2 0; have s3 := s 2 1
  simp [bar, Fin.sum_univ_three, one, r1, r2, r3, s1, s2, s3]; ring
lemma alg2 (A xA : Fin 3 → ℝ) (AA x : Fin 3 → Fin 3 → ℝ) (xa : ℝ) (S Sx : Fin 3 → Fin 3 → Fin 3 → ℝ) (SS : Fin 3 → Fin 3 → Fin 3 → Fin 3 → ℝ) (s : ∀ i j, x i j = x j i) (g : ∀ a d i j, SS a d i j = SS a d j i) :
    -(∑ n, A n * ∑ i, (Sx i n i - Sx n i i)) - ∑ n, xA n * ∑ i, (S i n i - S n i i)
      = ∑ n, (-(∑ i, (A i * Sx n i n + AA n i * x i n)) + (A n * ∑ i, Sx n i i + AA n n * ∑ i, x i i) - (xa * ∑ i, (SS n i n i - SS n n i i) + xA n * ∑ i, (S i n i - S n i i)))
        + ∑ i, ∑ j, (AA i j - one i j (∑ n, AA n n)) * x i j + (∑ i, ∑ j, (SS i j i j - SS i i j j)) * xa := by
  have s1 := s 1 0; have s2 := s 2 0; have s3 := s 2 1
  simp [Fin.sum_univ_three, one, s1, s2, s3]; ring
lemma alg3 (x : Fin 3 → Fin 3 → ℝ) (S Sx : Fin 3 → Fin 3 → Fin 3 → ℝ) (SS : Fin 3 → Fin 3 → Fin 3 → Fin 3 → ℝ) (s : ∀ i j, x i j = x j i) (g : ∀ a i j, S a i j = S a j i) (gx : ∀ a i j, Sx a i j = Sx a j i) (g1 : ∀ a d i j, SS a d i j = SS a d j i) (g2 : ∀ a d i j, SS a d i j = SS d a i j) :
    (∑ n, ∑ i, ∑ j, (-(S n i j * Sx n i j) / 2 + (S n i j * Sx i n j + Sx n i j * S i n j) / 2)) + ∑ n, ((∑ i, S n i i) * (∑ i, Sx n i i) / 2 - ((∑ i, S n i i) * (∑ i, Sx i i n) + (∑ i, Sx n i i) * (∑ i, S i i n)) / 2)
      = ∑ n, (-(1 / 2) * (∑ i, ∑ j, (S n i j * Sx n i j + SS n n i j * x i j)) + ∑ i, ∑ j, (S i n j * Sx n i j + SS n i n j * x i j) + 1 / 2 * ((∑ i, S n i i) * (∑ i, Sx n i i) + (∑ i, SS n n i i) * (∑ i, x i i))
          - 1 / 2 * (∑ i, ((∑ l, S i l l) * Sx n i n + (∑ l, SS n i l l) * x i n)) - 1 / 2 * ((∑ i, S i i n) * (∑ i, Sx n i i) + (∑ i, SS n i i n) * (∑ i, x i i)))
        - ∑ i, ∑ j, ((∑ n, (SS n i j n + SS n j i n - SS n n i j - SS i j n n)) / 2 - one i j ((∑ i, ∑ j, (SS i j i j - SS i i j j)) / 2)) * x i j := by
  have s1 := s 1 0; have s2 := s 2 0; have s3 := s 2 1
  have p1 := fun a => g a 1 0; have p2 := fun a => g a 2 0; have p3 := fun a => g a 2 1
  have q1 := fun a => gx a 1 0; have q2 := fun a => gx a 2 0; have q3 := fun a => gx a 2 1
  have t1 := fun a d => g1 a d 1 0; have t2 := fun a d => g1 a d 2 0; have t3 := fun a d => g1 a d 2 1
  have u1 := fun i j => g2 1 0 i j; have u2 := fun i j => g2 2 0 i j; have u3 := fun i j => g2 2 1 i j
  simp only [Fin.sum_univ_three, one, s1, s2, s3, p1, p2, p3, q1, q2, q3, t1, t2, t3, u1, u2, u3]
  simp
  ring
end LCC11
