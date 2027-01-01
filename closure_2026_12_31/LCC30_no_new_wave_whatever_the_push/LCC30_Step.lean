import LCC30_StatementStep
import LCC11_Sum
/-! T4s: the second order of the whole action with a push for every kind is `softK`. Gravity, clock, helper and the rest mass of matter: LCC11's S2. Here: the push's part, its potentials, its law W and the coupling of the charge.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1
open LCC2 (Event D place)
open LCC3 (Law Kind spot)
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread grad Fine)
open LCC10 (Real3 id3 id3_det id3_qi id3_of qi cd_root cd_qi sec sec_eq tay hof hmul det_near lim_cont sums_come place_cont)
open LCC11 (Rip Smooth Same Scene world glass short bend Near back zoom zooms glass_back HasD_glass back_at back_none back_d D_ca ups pb pb0 pb_lim pb_ca U_ok sec_ups ups_zero Fp Fp_pos Fq cx sr sgn to_nhds bk3 evn Ok standsE standsG bN t_cd tN z_ball time0 fat fat_compact fat_sub fat_time fat_spot same_near spot_glass glass_cd glass_move)

variable {k : ℕ} {ι : Type} [Fintype ι] {w : Law} {K : Fin k → Kind} {W : LCC10.Shape → (ι → Space) → ℝ} {S : State k ι} {z : Event} {R : ℝ} {v : Fin k → Space} {G G' : Rip k} {x u x' u' : ι → Event → ℝ}
  {J : Set ℝ} {C : Set Event} {o f r ρ : ℝ} {ξ e : Event}

/-! ### the state and the ripple, for LCC11's theorems -/
/-- the bare state with φ for the old push's potential; the ripple with φ for that of its potential -/
def sc (S : State k ι) (φ : Event → ℝ) : Scene k := { S.bare with Y := φ }
def wi (G : Rip k) (φ : Event → ℝ) : Rip k := { quiet G with u := φ }
omit [Fintype ι] in
lemma near_sc (A : NearK w K S z R v) {φ : Event → ℝ} (h : ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ φ e) : Near w (plain K) (sc S φ) z R 0 v where
  R0 := A.R0
  N := A.N
  h := A.h
  L := A.L
  Y := h
  P _ _ := contDiffAt_const
  even _ _ := ⟨contDiffAt_const, contDiffAt_const, contDiffAt_const, rfl⟩
  M j := ⟨(A.M j).1, continuousOn_const⟩
  moves := A.moves
  from_z := A.from_z
  speed := A.speed
  here := A.here
  low := A.low
  push := Or.inr ⟨rfl, by
    show ‖(0 : Space)‖ < LCC9.door (w.par 0)
    have := (w.par 0).ha; have := (w.par 0).h0; have := (w.par 0).hG; have := Real.pi_pos
    rw [norm_zero]; unfold LCC9.door; positivity⟩
omit [Fintype ι] in
lemma near_bare (A : NearK w K S z R v) : Near w (plain K) S.bare z R 0 v := near_sc A (φ := fun _ => 0) fun _ _ => contDiffAt_const
lemma smooth_wi (Sm : Smooth J G) {φ : Event → ℝ} (h : Fine J φ) : Smooth J (wi G φ) := ⟨Sm.a, Sm.b, Sm.s, Sm.l, h, fun _ _ => contDiffAt_const, Sm.x, Sm.sym, Sm.near⟩
lemma smooth_quiet (Sm : Smooth J G) : Smooth J (quiet G) := smooth_wi Sm (φ := fun _ => 0) fun _ _ => contDiffAt_const
lemma quiet_short (z : Event) (o f : ℝ) (G : Rip k) : quiet (short z o f G) = short z o f (quiet G) := by simp [quiet, short]
lemma same_quiet (s : Same C G G') : Same C (quiet G) (quiet G') := fun e he => by
  obtain ⟨a, b, c, d, _, _, g⟩ := s e he; exact ⟨a, b, c, d, rfl, rfl, g⟩

/-! ### slopes -/
lemma clock_slope {N Y : Event → ℝ} (hN : DifferentiableAt ℝ N e) (hY : DifferentiableAt ℝ Y e) (h0 : 0 < N e) (c : Fin 4) :
    N e * (D c (fun z => Y z / N z) e + Y e / N e * D c (fun z => Real.log (N z)) e) = D c Y e := by
  have l : D c (fun z => Real.log (N z)) e = (N e)⁻¹ * D c N e := by unfold D; rw [(hN.hasFDerivAt.log h0.ne').fderiv]; simp
  have q : DifferentiableAt ℝ (fun z => Y z / N z) e := by simpa only [div_eq_mul_inv] using hY.fun_mul (hN.fun_inv h0.ne')
  have near : Y =ᶠ[𝓝 e] fun z => N z * (Y z / N z) := (hN.continuousAt.eventually_ne h0.ne').mono fun z hz => by field_simp
  have m := (hmul (hof (c := c) hN) (hof (c := c) q)).v
  rw [D_near near c, m, l]; field_simp
lemma dpot (ho : 0 < o) (hf : 0 < f) {F φ : Event → ℝ} (hF : DifferentiableAt ℝ F (back z o f ξ)) (hφ : DifferentiableAt ℝ φ ξ) (r : ℝ) (i : Fin 3) :
    HasD i.succ (fun y => F y + r * (o * f * φ (glass z o f y))) (D i.succ F (back z o f ξ) + r * D i.succ φ ξ) (back z o f ξ) := by
  have gb := glass_back ho hf z ξ
  have o0 := ho.ne'; have f0 := hf.ne'
  have a := HasD_glass z o f (F := φ) (e := back z o f ξ) (by rw [gb]; exact hφ) i.succ
  rw [gb] at a
  have q := (hof (c := i.succ) hF).add ((a.cmul (o * f)).cmul r)
  exact ⟨q.d, q.v.trans (by rw [zooms]; field_simp)⟩
lemma dpot_grad (ho : 0 < o) (hf : 0 < f) {F φ : Event → ℝ} (hF : DifferentiableAt ℝ F (back z o f ξ)) (hφ : DifferentiableAt ℝ φ ξ) (r : ℝ) :
    grad (fun y => F y + r * (o * f * φ (glass z o f y))) (back z o f ξ) = grad F (back z o f ξ) + r • grad φ ξ := by
  ext i; exact (dpot ho hf hF hφ r i).v

/-! ### the push's part in the glass -/
/-- what it reads: pace and length; clock's rate, shape, pulls, slopes of Y, nu Y of the state; the same of the ripple -/
abbrev PK (ι : Type) := (ℝ × ℝ) × (ℝ × LCC10.Shape × (ι → Space) × (ι → Space) × ℝ) × (ℝ × LCC10.Shape × (ι → Space) × (ι → Space) × ℝ)
noncomputable def hK (q : PK ι × ℝ) : LCC10.Shape := fun i j => q.1.2.1.2.1 i j + q.2 * (q.1.1.1 ^ 2 * q.1.1.2) * q.1.2.2.2.1 i j
noncomputable def nK (q : PK ι × ℝ) : ℝ := q.1.2.1.1 + q.2 * (q.1.1.2 * q.1.2.2.1)
noncomputable def pK (q : PK ι × ℝ) : ι → Space := fun i => q.1.2.1.2.2.1 i + q.2 • q.1.2.2.2.2.1 i
noncomputable def yK (q : PK ι × ℝ) : ι → Space := fun i => q.1.2.1.2.2.2.1 i + q.2 • q.1.2.2.2.2.2.1 i
noncomputable def eK (q : PK ι × ℝ) : ℝ := q.1.2.1.2.2.2.2 + q.2 * (q.1.1.1 * q.1.1.2) * q.1.2.2.2.2.2.2
noncomputable def PhiK (W : LCC10.Shape → (ι → Space) → ℝ) (q : PK ι × ℝ) : ℝ :=
  √(Matrix.of (hK q)).det * ((∑ i, ∑ a : Fin 3, ∑ b : Fin 3, qi (hK q) a b * pK q i a * yK q i b) + eK q - nK q * W (hK q) (pK q))
noncomputable def pk (S : State k ι) (z : Event) (G : Rip k) (x u : ι → Event → ℝ) (c : ℝ × ℝ) (ξ : Event) : PK ι :=
  (c, (S.N (back z c.1 c.2 ξ), S.h (back z c.1 c.2 ξ), (fun i => grad (S.chi i) (back z c.1 c.2 ξ)), (fun i => grad (S.Y i) (back z c.1 c.2 ξ)), ∑ i, S.nu i (back z c.1 c.2 ξ 0) * S.Y i (back z c.1 c.2 ξ)),
    (G.a ξ, G.s ξ, (fun i => grad (x i) ξ), (fun i => grad (u i) ξ), ∑ i, S.nu i (back z c.1 c.2 ξ 0) * u i ξ))
/-- the coupling of matter j, in the glass -/
noncomputable def cn (S : State k ι) (z : Event) (G : Rip k) (u : ι → Event → ℝ) (j : Fin k) (c : ℝ × ℝ) (r : ℝ) (ξ : Event) : ℝ :=
  ups (sc S (S.Y (S.kind j))) (wi G (u (S.kind j))) (pb (sc S (S.Y (S.kind j))) z (wi G (u (S.kind j))) j c ξ, r)
noncomputable def pn (K : Fin k → Kind) (W : LCC10.Shape → (ι → Space) → ℝ) (S : State k ι) (z : Event) (G : Rip k) (x u : ι → Event → ℝ) (c : ℝ × ℝ) (r : ℝ) (ξ : Event) : ℝ :=
  PhiK W (pk S z G x u c ξ, r) - ∑ j, (K j).m (place (back z c.1 c.2 ξ)) * cn S z G u j c r ξ

/-- the push's part of the action, of the state with r times a short ripple -/
noncomputable def pD (K : Fin k → Kind) (W : LCC10.Shape → (ι → Space) → ℝ) (S : State k ι) (G : Rip k) (x u : ι → Event → ℝ) (r : ℝ) (e : Event) : ℝ :=
  pushD W K (fun z => S.N z + r * G.a z) (fun z => S.h z + r • G.s z) (fun i z => S.chi i z + r * x i z) (fun i z => (S.Y i z + r * u i z) / (S.N z + r * G.a z)) S.nu S.kind (fun j z => S.v j z + r • G.x j z) e

lemma push_form (A : NearK w K S z R v) (Sm : Smooth J G) (Fx : ∀ i, Fine J (x i)) (Fu : ∀ i, Fine J (u i)) (ho : 0 < o) (hf : 0 < f) (hJ : ξ 0 ∈ J) (O : Ok S.bare z R (quiet G) o f r ξ) :
    pD K W S (short z o f G) (shortP z o f x) (shortP z o f u) r (back z o f ξ) = pn K W S z G x u (o, f) r ξ := by
  have gb := glass_back ho hf z ξ
  have o0 := ho.ne'; have f0 := hf.ne'
  have cN := (t_cd (r := r) (near_bare A) (smooth_quiet Sm) ho hf O.ball hJ).1.differentiableAt (by simp)
  have vN : S.N (back z o f ξ) + r * (short z o f G).a (back z o f ξ) = nK (pk S z G x u (o, f) ξ, r) := by simp only [short, gb, nK, pk]
  have vh : (S.h (back z o f ξ) + r • (short z o f G).s (back z o f ξ)) = hK (pk S z G x u (o, f) ξ, r) := by
    funext i j; simp only [short, gb, hK, pk, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  have n0 : 0 < S.N (back z o f ξ) + r * (short z o f G).a (back z o f ξ) := by simp only [short, gb]; exact O.n
  have gx : ∀ i, grad (fun y => S.chi i y + r * shortP z o f x i y) (back z o f ξ) = pK (pk S z G x u (o, f) ξ, r) i := fun i =>
    dpot_grad ho hf ((A.pots i _ O.ball).1.differentiableAt (by simp)) ((Fx i ξ hJ).differentiableAt (by simp)) r
  have gy : ∀ i, grad (fun y => S.Y i y + r * shortP z o f u i y) (back z o f ξ) = yK (pk S z G x u (o, f) ξ, r) i := fun i =>
    dpot_grad ho hf ((A.pots i _ O.ball).2.differentiableAt (by simp)) ((Fu i ξ hJ).differentiableAt (by simp)) r
  have dY : ∀ i, DifferentiableAt ℝ (fun y => S.Y i y + r * shortP z o f u i y) (back z o f ξ) := fun i =>
    (dpot ho hf ((A.pots i _ O.ball).2.differentiableAt (by simp)) ((Fu i ξ hJ).differentiableAt (by simp)) r 0).d
  have cs := fun i (b : Fin 3) => clock_slope cN (dY i) n0 b.succ
  -- where the bits stand
  have sb : ∀ j, spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ) = standsE (pb S.bare z (quiet G) j (o, f) ξ, r) := fun j => by
    rw [spot_emb]; simp only [standsE, pb, State.bare, quiet, short, gb, map_add, map_smul, smul_smul, add_assoc]
  have sg : ∀ j, glass z o f (standsE (pb S.bare z (quiet G) j (o, f) ξ, r)) = standsG (pb S.bare z (quiet G) j (o, f) ξ, r) := fun j => by
    have q : standsE (pb S.bare z (quiet G) j (o, f) ξ, r) = back z o f ξ + emb (S.v j (back z o f ξ) + (r * (o ^ 2 * f)) • G.x j ξ) := by simp only [standsE, pb, State.bare, quiet, map_add, map_smul, add_assoc]
    rw [q, glass_move ho hf]
    simp only [standsG, pb, State.bare, quiet, map_smul, map_add, smul_add, smul_smul, add_assoc]
    congr 3; field_simp
  have n1 : ∀ j, 0 < S.N (standsE (pb S.bare z (quiet G) j (o, f) ξ, r)) + r * (short z o f G).a (standsE (pb S.bare z (quiet G) j (o, f) ξ, r)) := fun j => by
    have := O.bn j
    simp only [bN] at this; simp only [short, sg]; exact this
  have co : ∀ j, (S.N (spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ)) + r * (short z o f G).a (spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ)))
      * ((S.Y (S.kind j) (spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ)) + r * shortP z o f u (S.kind j) (spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ)))
        / (S.N (spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ)) + r * (short z o f G).a (spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ)))) = cn S z G u j (o, f) r ξ := fun j => by
    rw [sb, mul_div_cancel₀ _ (n1 j).ne']
    simp only [shortP, sg, cn, ups]; simp only [pb, sc, wi, State.bare, quiet]; ring
  unfold pD pushD pn
  simp only [co]
  congr 1
  have gW : (fun i => grad (fun y => S.chi i y + r * shortP z o f x i y) (back z o f ξ)) = pK (pk S z G x u (o, f) ξ, r) := funext gx
  have dx : ∀ i (a : Fin 3), D a.succ (fun y => S.chi i y + r * shortP z o f x i y) (back z o f ξ) = pK (pk S z G x u (o, f) ξ, r) i a := fun i a => by rw [← gx]; rfl
  have dy : ∀ i (a : Fin 3), D a.succ (fun y => S.Y i y + r * shortP z o f u i y) (back z o f ξ) = yK (pk S z G x u (o, f) ξ, r) i a := fun i a => by rw [← gy]; rfl
  simp only [dy] at cs
  simp only [gW, dx, vh]
  unfold PhiK
  have t1 : ∀ i, (S.N (back z o f ξ) + r * (short z o f G).a (back z o f ξ)) * ((∑ a : Fin 3, ∑ b : Fin 3, (Matrix.of (hK (pk S z G x u (o, f) ξ, r)))⁻¹ a b * pK (pk S z G x u (o, f) ξ, r) i a
        * (D b.succ (fun z_1 => (S.Y i z_1 + r * shortP z o f u i z_1) / (S.N z_1 + r * (short z o f G).a z_1)) (back z o f ξ) + (S.Y i (back z o f ξ) + r * shortP z o f u i (back z o f ξ)) / (S.N (back z o f ξ) + r * (short z o f G).a (back z o f ξ)) * D b.succ (fun z_1 => Real.log (S.N z_1 + r * (short z o f G).a z_1)) (back z o f ξ)))
        + S.nu i (back z o f ξ 0) * ((S.Y i (back z o f ξ) + r * shortP z o f u i (back z o f ξ)) / (S.N (back z o f ξ) + r * (short z o f G).a (back z o f ξ))))
      = (∑ a : Fin 3, ∑ b : Fin 3, qi (hK (pk S z G x u (o, f) ξ, r)) a b * pK (pk S z G x u (o, f) ξ, r) i a * yK (pk S z G x u (o, f) ξ, r) i b) + (S.nu i (back z o f ξ 0) * S.Y i (back z o f ξ) + r * (o * f) * (S.nu i (back z o f ξ 0) * u i ξ)) := fun i => by
    rw [mul_add, Finset.mul_sum]
    congr 1
    · refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun b _ => ?_
      rw [← cs i b]; unfold LCC10.qi tN; simp only [State.bare]; simp only [short, quiet]; ring
    · rw [mul_left_comm, mul_div_cancel₀ _ n0.ne']; simp only [shortP, gb]; ring
  have t2 : (∑ i, (S.nu i (back z o f ξ 0) * S.Y i (back z o f ξ) + r * (o * f) * (S.nu i (back z o f ξ 0) * u i ξ))) = eK (pk S z G x u (o, f) ξ, r) := by
    rw [Finset.sum_add_distrib, ← Finset.mul_sum]; rfl
  rw [mul_comm (S.N (back z o f ξ) + r * (short z o f G).a (back z o f ξ)), mul_assoc, mul_sub, Finset.mul_sum, Finset.sum_congr rfl fun i _ => t1 i, Finset.sum_add_distrib, t2, vN]

/-! ### smooth in all that is read, and the second order in r -/
lemma co_cd {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {n : WithTop ℕ∞} {F : E → ι → Space} {y : E} (h : ContDiffAt ℝ n F y) (i : ι) (a : Fin 3) : ContDiffAt ℝ n (fun q => F q i a) y := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (contDiffAt_pi.1 h i) a
lemma PhiK_cd {p : PK ι} (hd : 0 < (Matrix.of p.2.1.2.1).det) (hW : ContDiffAt ℝ 2 (fun q : LCC10.Shape × (ι → Space) => W q.1 q.2) (p.2.1.2.1, p.2.1.2.2.1)) : ContDiffAt ℝ 2 (PhiK W) (p, 0) := by
  have h0 : hK (p, 0) = p.2.1.2.1 := by funext i j; simp [hK]
  have p0 : pK (p, 0) = p.2.1.2.2.1 := by funext i; simp [pK]
  have ch : ∀ i j, ContDiffAt ℝ 2 (fun q : PK ι × ℝ => hK q i j) (p, 0) := fun i j => by unfold hK; fun_prop
  have cp : ContDiffAt ℝ 2 (pK : PK ι × ℝ → ι → Space) (p, 0) := by unfold pK; fun_prop
  have cy : ContDiffAt ℝ 2 (yK : PK ι × ℝ → ι → Space) (p, 0) := by unfold yK; fun_prop
  have cn : ContDiffAt ℝ 2 (nK : PK ι × ℝ → ℝ) (p, 0) := by unfold nK; fun_prop
  have ce : ContDiffAt ℝ 2 (eK : PK ι × ℝ → ℝ) (p, 0) := by unfold eK; fun_prop
  have cr := cd_root (n := 2) ch (by rw [h0]; exact hd)
  have cq := cd_qi (n := 2) ch (by rw [h0]; exact hd)
  have cW : ContDiffAt ℝ 2 (fun q : PK ι × ℝ => W (hK q) (pK q)) (p, 0) := ContDiffAt.comp (g := fun q : LCC10.Shape × (ι → Space) => W q.1 q.2) (f := fun q : PK ι × ℝ => (hK q, pK q)) _ (by simp only [h0, p0]; exact hW)
    ((contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => ch i j).prodMk cp)
  exact cr.mul (((ContDiffAt.sum fun i _ => ContDiffAt.sum fun a _ => ContDiffAt.sum fun b _ => ((cq a b).mul (co_cd cp i a)).mul (co_cd cy i b)).add ce).sub (cn.mul cW))
lemma id3_dot (A B : Space) : ∑ a : Fin 3, ∑ b : Fin 3, id3 a b * A a * B b = ⟪A, B⟫ := by
  rw [LCC10.dot3]; refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.sum_eq_single a (fun b _ hb => by simp [id3, hb.symm]) (by simp)]; simp [id3]
lemma W_twoA {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {g : E → ℝ} {P : E} (h : ContDiffAt ℝ 2 g P) (X : E) :
    Tendsto (fun r : ℝ => (g (P + r • X) - g P - r * fderiv ℝ g P X) / r ^ 2) (𝓝[≠] 0) (𝓝 (fderiv ℝ (fderiv ℝ g) P X X / 2)) := by
  have c : Tendsto (fun r : ℝ => (P, r)) (𝓝[≠] 0) (𝓝 P ×ˢ 𝓝[≠] 0) := tendsto_const_nhds.prodMk tendsto_id
  have k := (tay h X).comp c
  simp only [Function.comp_def] at k
  exact k
lemma W_twoB {a : ℝ → ℝ} {B H : ℝ} (t : Tendsto (fun r : ℝ => (a r - r * B) / r ^ 2) (𝓝[≠] 0) (𝓝 H)) : Tendsto (fun r : ℝ => a r / r) (𝓝[≠] 0) (𝓝 B) := by
  have r0 : Tendsto (fun r : ℝ => r) (𝓝[≠] 0) (𝓝 0) := nhdsWithin_le_nhds
  have k := (r0.mul t).add_const B
  rw [zero_mul, zero_add] at k
  refine k.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with r hr
  have h0 : r ≠ 0 := hr
  field_simp; ring
lemma PhiK_line (of0 : o * f = 0) (P Q : ι → Space) (nY a : ℝ) (s : LCC10.Shape) (X U : ι → Space) (nu r : ℝ) :
    PhiK W (((o, f), (1, id3, P, Q, nY), (a, s, X, U, nu)), r) = (∑ i, ⟪P i, Q i⟫) + r * (∑ i, (⟪P i, U i⟫ + ⟪X i, Q i⟫)) + r ^ 2 * (∑ i, ⟪X i, U i⟫) + nY - (1 + r * (f * a)) * W id3 (P + r • X) := by
  have of2 : o ^ 2 * f = 0 := by rw [sq, mul_assoc, of0, mul_zero]
  have e1 : hK (((o, f), (1, id3, P, Q, nY), (a, s, X, U, nu)), r) = id3 := by funext i j; simp only [hK, of2]; ring
  have e2 : pK (((o, f), (1, id3, P, Q, nY), (a, s, X, U, nu)), r) = P + r • X := by funext i; simp only [pK, Pi.add_apply, Pi.smul_apply]
  have e5 : ∀ i, yK (((o, f), (1, id3, P, Q, nY), (a, s, X, U, nu)), r) i = Q i + r • U i := fun i => by simp only [yK]
  have e6 : eK (((o, f), (1, id3, P, Q, nY), (a, s, X, U, nu)), r) = nY := by simp only [eK, of0]; ring
  have e7 : nK (((o, f), (1, id3, P, Q, nY), (a, s, X, U, nu)), r) = 1 + r * (f * a) := by simp only [nK]
  have su : ∑ i, ⟪P i + r • X i, Q i + r • U i⟫ = (∑ i, ⟪P i, Q i⟫) + r * (∑ i, (⟪P i, U i⟫ + ⟪X i, Q i⟫)) + r ^ 2 * ∑ i, ⟪X i, U i⟫ := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right]; ring
  unfold PhiK
  rw [e1, e2, e6, e7, id3_det, id3_qi, Real.sqrt_one, one_mul, ← su]
  simp only [id3_dot, e5, Pi.add_apply, Pi.smul_apply]
lemma PhiK_sec (of0 : o * f = 0) (P Q : ι → Space) (nY a : ℝ) (s : LCC10.Shape) (X U : ι → Space) (nu : ℝ) (hW : ContDiffAt ℝ 2 (fun q : LCC10.Shape × (ι → Space) => W q.1 q.2) (id3, P)) :
    sec (PhiK W) ((o, f), (1, id3, P, Q, nY), (a, s, X, U, nu)) = (∑ i, ⟪X i, U i⟫) - f * a * fderiv ℝ (W id3) P X - fderiv ℝ (fderiv ℝ (W id3)) P X X / 2 := by
  have c1 : ContDiffAt ℝ 2 (W id3) P := ContDiffAt.comp (g := fun q : LCC10.Shape × (ι → Space) => W q.1 q.2) (f := fun p : ι → Space => (id3, p)) P hW (contDiffAt_const.prodMk contDiffAt_id)
  have t2 := W_twoA c1 X
  have t1 := W_twoB (a := fun r => W id3 (P + r • X) - W id3 P) t2
  have cd := PhiK_cd (p := ((o, f), (1, id3, P, Q, nY), (a, s, X, U, nu))) (by rw [id3_det]; exact one_pos) hW
  have l0 := PhiK_line (W := W) of0 P Q nY a s X U nu 0
  have lr := PhiK_line (W := W) of0 P Q nY a s X U nu
  generalize (((o, f), (1, id3, P, Q, nY), (a, s, X, U, nu)) : PK ι) = p at cd l0 lr ⊢
  rw [zero_smul, add_zero] at l0
  generalize fderiv ℝ (W id3) P X = B at t1 t2 ⊢
  generalize fderiv ℝ (fderiv ℝ (W id3)) P X X = H at t2 ⊢
  have t := (tendsto_const_nhds (x := ∑ i, ⟪X i, U i⟫)).sub (t1.const_mul (f * a)) |>.sub t2
  refine (sec_eq cd (d := (∑ i, (⟪P i, U i⟫ + ⟪X i, Q i⟫)) - f * a * W id3 P - B) (continuousAt_update_same.2 t) (Function.update_self _ _ _) ?_).1
  filter_upwards [self_mem_nhdsWithin] with r (hr : r ≠ 0)
  rw [Function.update_of_ne hr, lr, l0]
  field_simp; ring

/-! ### what is read is continuous -/
lemma gr_ca {F : Event → ℝ} (h : ContDiffAt ℝ ∞ F e) : ContinuousAt (grad F) e := (PiLp.continuous_toLp 2 _).continuousAt.comp (continuousAt_pi.2 fun i : Fin 3 => D_ca h i.succ)
lemma cb {E : Type*} [TopologicalSpace E] {F : Event → E} {c : ℝ × ℝ} (h : ContinuousAt F (back z c.1 c.2 ξ)) : ContinuousAt (fun q : (ℝ × ℝ) × Event => F (back z q.1.1 q.1.2 q.2)) (c, ξ) :=
  ContinuousAt.comp (g := F) (f := fun q : (ℝ × ℝ) × Event => back z q.1.1 q.1.2 q.2) h (back_at z c ξ)
lemma csd {E : Type*} [TopologicalSpace E] {F : Event → E} {c : ℝ × ℝ} (h : ContinuousAt F ξ) : ContinuousAt (fun q : (ℝ × ℝ) × Event => F q.2) (c, ξ) :=
  ContinuousAt.comp (g := F) (f := fun q : (ℝ × ℝ) × Event => q.2) h continuousAt_snd
omit [Fintype ι] in
lemma nu_ca (A : NearK w K S z R v) (i : ι) (h : e ∈ Metric.ball z R) : ContinuousAt (fun e : Event => S.nu i (e 0)) e :=
  ContinuousAt.comp (g := S.nu i) (f := fun e : Event => e 0) (A.nu i _ (LCC11.ball_time h)) (continuous_apply 0).continuousAt
lemma pk_ca (A : NearK w K S z R v) (Sm : Smooth J G) (Fx : ∀ i, Fine J (x i)) (Fu : ∀ i, Fine J (u i)) {c : ℝ × ℝ} (h : back z c.1 c.2 ξ ∈ Metric.ball z R) (hJ : ξ 0 ∈ J) :
    ContinuousAt (fun q : (ℝ × ℝ) × Event => pk S z G x u q.1 q.2) (c, ξ) := by
  have s1 : ContinuousAt (fun e : Event => ∑ i, S.nu i (e 0) * S.Y i e) (back z c.1 c.2 ξ) := tendsto_finsetSum _ fun i _ => (nu_ca A i h).mul (A.pots i _ h).2.continuousAt
  have s2 : ContinuousAt (fun q : (ℝ × ℝ) × Event => ∑ i, S.nu i (back z q.1.1 q.1.2 q.2 0) * u i q.2) (c, ξ) := tendsto_finsetSum _ fun i _ => (cb (F := fun e : Event => S.nu i (e 0)) (nu_ca A i h)).mul (csd (Fu i ξ hJ).continuousAt)
  unfold pk
  exact continuousAt_fst.prodMk (((cb (A.N _ h).1.continuousAt).prodMk ((cb (A.h _ h).1.continuousAt).prodMk ((continuousAt_pi.2 fun i => cb (F := grad (S.chi i)) (gr_ca (A.pots i _ h).1)).prodMk ((continuousAt_pi.2 fun i => cb (F := grad (S.Y i)) (gr_ca (A.pots i _ h).2)).prodMk (cb s1))))).prodMk
    ((csd (Sm.a ξ hJ).continuousAt).prodMk ((csd (Sm.s ξ hJ).continuousAt).prodMk ((continuousAt_pi.2 fun i => csd (F := grad (x i)) (gr_ca (Fx i ξ hJ))).prodMk ((continuousAt_pi.2 fun i => csd (F := grad (u i)) (gr_ca (Fu i ξ hJ))).prodMk s2)))))

/-! ### the limit at one place of the glass -/
/-- the push's part of `softK` -/
noncomputable def softP (f : ℝ) (B : (ι → Space) →L[ℝ] ℝ) (H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ) (G : Rip k) (x u : ι → Event → ℝ) (e : Event) : ℝ :=
  (∑ i, ⟪grad (x i) e, grad (u i) e⟫) - f * G.a e * B (fun i => grad (x i) e) - H (fun i => grad (x i) e) (fun i => grad (x i) e) / 2
/-- the part even in r, less the state's own, over r^2 -/
noncomputable def evK (K : Fin k → Kind) (W : LCC10.Shape → (ι → Space) → ℝ) (S : State k ι) (z : Event) (G : Rip k) (x u : ι → Event → ℝ) (q : (ℝ × ℝ) × ℝ) (ξ : Event) : ℝ :=
  (pn K W S z G x u q.1 q.2 ξ + pn K W S z G x u q.1 (-q.2) ξ - 2 * pn K W S z G x u q.1 0 ξ) / (2 * q.2 ^ 2)
lemma sum_ev {n : ℕ} (M a b c : Fin n → ℝ) (d : ℝ) : ∑ j, M j * ((a j + b j - 2 * c j) / d) = ((∑ j, M j * a j) + (∑ j, M j * b j) - 2 * ∑ j, M j * c j) / d := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by ring
omit [Fintype ι] in
lemma h_id (A : NearK w K S z R v) : S.h z = id3 := A.here.2
omit [Fintype ι] in
lemma mc (A : NearK w K S z R v) (j : Fin k) (h : place e ∈ Metric.ball (place z) R) : ContinuousAt (fun e : Event => (K j).m (place e)) e :=
  ContinuousAt.comp (g := (K j).m) (f := place) ((A.M j).2.continuousAt (Metric.isOpen_ball.mem_nhds h)) place_cont.continuousAt
lemma pk_lim (A : NearK w K S z R v) (of0 : o * f = 0) : pk S z G x u (o, f) ξ = ((o, f), (1, id3, pulls S z, (fun i => grad (S.Y i) z), ∑ i, S.nu i (z 0) * S.Y i z), (G.a ξ, G.s ξ, (fun i => grad (x i) ξ), (fun i => grad (u i) ξ), ∑ i, S.nu i (z 0) * u i ξ)) := by
  unfold pk pulls; simp only [back_none of0]; rw [A.here.1, h_id A]

section lim
variable (A : NearK w K S z R v) (Sm : Smooth J G) (Fx : ∀ i, Fine J (x i)) (Fu : ∀ i, Fine J (u i)) (hW : ContDiffAt ℝ 2 (fun q : LCC10.Shape × (ι → Space) => W q.1 q.2) (S.h z, pulls S z)) (of0 : o * f = 0)
include A hW of0 in
lemma Phi_ok : ContDiffAt ℝ 2 (PhiK W) (pk S z G x u (o, f) ξ, 0) := by
  rw [pk_lim A of0]; exact PhiK_cd (by rw [id3_det]; exact one_pos) (by rw [h_id A] at hW; exact hW)
include A Sm Fx Fu of0 in
lemma pk_come (hJ : ξ 0 ∈ J) : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => pk S z G x u q.1.1 q.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 (pk S z G x u (o, f) ξ)) :=
  ((pk_ca A Sm Fx Fu (by simp only [back_none of0]; exact Metric.mem_ball_self A.R0) hJ).tendsto.mono_left (to_nhds o f ξ)).comp (cx o f ξ)
omit [Fintype ι] in
include A in
lemma nY (j : Fin k) : Near w (plain K) (sc S (S.Y (S.kind j))) z R 0 v := near_sc A fun e he => (A.pots (S.kind j) e he).2
include A Sm Fx Fu hW of0 in
lemma secondK (hJ : ξ 0 ∈ J) : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => evK K W S z G x u q.1 q.2) (Fq o f ×ˢ 𝓝 ξ)
    (𝓝 (softP f (fderiv ℝ (W (S.h z)) (pulls S z)) (fderiv ℝ (fderiv ℝ (W (S.h z))) (pulls S z)) G x u ξ)) := by
  have t1 := (evn (Phi_ok (G := G) (x := x) (u := u) (ξ := ξ) A hW of0)).comp ((pk_come A Sm Fx Fu of0 hJ).prodMk (sr o f ξ))
  have t4 := fun j : Fin k => (evn (U_ok (nY A j) (smooth_wi Sm (Fu (S.kind j))) hJ j o f)).comp (((pb_lim (nY A j) (smooth_wi Sm (Fu (S.kind j))) of0 hJ j).comp (cx o f ξ)).prodMk (sr o f ξ))
  have s0 : ∀ j : Fin k, sec (ups (sc S (S.Y (S.kind j))) (wi G (u (S.kind j)))) (pb0 z v (wi G (u (S.kind j))) j o f ξ) = 0 := fun j =>
    sec_ups (smooth_wi Sm (Fu (S.kind j))) of0 (by rw [time0]; exact hJ) ((nY A j).Y z (Metric.mem_ball_self A.R0)) _ _ _
  have m2 := fun j : Fin k => (mc A j (Metric.mem_ball_self A.R0)).tendsto.comp (bk3 of0 z ξ)
  have q := t1.sub (tendsto_finsetSum Finset.univ fun j _ => (m2 j).mul (t4 j))
  simp only [s0, mul_zero, Finset.sum_const_zero, sub_zero] at q
  rw [pk_lim A of0, PhiK_sec of0 _ _ _ _ _ _ _ _ (by rw [h_id A] at hW; exact hW), ← h_id A] at q
  refine q.congr fun q => ?_
  simp only [Function.comp_apply, evK, pn, cn]
  rw [sum_ev]; ring
include A Sm Fx Fu hW of0 in
/-- close to the limit the push's part has no jump on a bounded piece -/
lemma startK (oJ : IsOpen J) {Ks : Set Event} (hKs : IsCompact Ks) (hKJ : Ks ⊆ {e | e 0 ∈ J}) : ∀ᶠ q in Fq o f, ∀ ξ ∈ Ks, ContinuousAt (pn K W S z G x u q.1 q.2) ξ := by
  have main := hKs.mem_prod_nhdsSet_of_forall (l := Fq o f) (s := {q : ((ℝ × ℝ) × ℝ) × Event | ContinuousAt (pn K W S z G x u q.1.1 q.1.2) q.2}) fun ξ hξ => ?_
  · have c : ∀ᶠ q in Fq o f, ∀ᶠ ξ in 𝓝ˢ Ks, ContinuousAt (pn K W S z G x u q.1 q.2) ξ := (Filter.eventually_iff.2 main).curry
    exact c.mono fun q h => h.self_of_nhdsSet
  have hJ : ξ 0 ∈ J := hKJ hξ
  have bk := bk3 of0 z ξ
  have r0 : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => q.1.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 0) := (sr o f ξ).mono_right nhdsWithin_le_nhds
  have sn : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => q.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 ξ) := tendsto_snd
  have e0 : ∀ᶠ q : ((ℝ × ℝ) × ℝ) × Event in Fq o f ×ˢ 𝓝 ξ, q.2 0 ∈ J := (((continuous_apply 0).tendsto ξ).comp sn).eventually (oJ.mem_nhds hJ)
  have e1 := bk.eventually (Metric.ball_mem_nhds z A.R0)
  have e1' := ((place_cont.tendsto z).comp bk).eventually (Metric.ball_mem_nhds (place z) A.R0)
  have s1 := (pk_come A Sm Fx Fu of0 hJ).prodMk_nhds r0
  have s2 := fun j : Fin k => ((pb_lim (nY A j) (smooth_wi Sm (Fu (S.kind j))) of0 hJ j).comp (cx o f ξ)).prodMk_nhds r0
  have e6 := s1.eventually (((Phi_ok A hW of0).eventually (by simp)).mono fun q h => h.continuousAt)
  have e9 := fun j : Fin k => (s2 j).eventually (((U_ok (nY A j) (smooth_wi Sm (Fu (S.kind j))) hJ j o f).eventually (by simp)).mono fun q h => h.continuousAt)
  filter_upwards [e0, e1, e1', e6, eventually_all.2 e9] with q h0 h1 h1' h6 h9
  obtain ⟨⟨c, r⟩, ζ⟩ := q
  simp only [Function.comp_apply] at h0 h1 h1' h6 h9
  show ContinuousAt (pn K W S z G x u c r) ζ
  have li : ContinuousAt (fun ζ : Event => ((c, ζ) : (ℝ × ℝ) × Event)) ζ := by fun_prop
  have bc : ContinuousAt (back z c.1 c.2) ζ := (back_d z c.1 c.2 ζ).continuousAt
  have P1 : ContinuousAt (fun ζ => pk S z G x u c ζ) ζ := ContinuousAt.comp (g := fun q : (ℝ × ℝ) × Event => pk S z G x u q.1 q.2) (f := fun ζ : Event => ((c, ζ) : (ℝ × ℝ) × Event)) (pk_ca A Sm Fx Fu h1 h0) li
  have c1 : ContinuousAt (fun ζ => PhiK W (pk S z G x u c ζ, r)) ζ := ContinuousAt.comp (g := PhiK W) (f := fun ζ => (pk S z G x u c ζ, r)) h6 (P1.prodMk continuousAt_const)
  have c4 : ∀ j : Fin k, ContinuousAt (fun ζ => cn S z G u j c r ζ) ζ := fun j => ContinuousAt.comp (g := ups (sc S (S.Y (S.kind j))) (wi G (u (S.kind j)))) (f := fun ζ => (pb (sc S (S.Y (S.kind j))) z (wi G (u (S.kind j))) j c ζ, r)) (h9 j)
    ((pb_ca (nY A j) (smooth_wi Sm (Fu (S.kind j))) j h1 h0).prodMk continuousAt_const)
  have m : ∀ j : Fin k, ContinuousAt (fun ζ => (K j).m (place (back z c.1 c.2 ζ))) ζ := fun j => ContinuousAt.comp (g := fun e : Event => (K j).m (place e)) (f := back z c.1 c.2) (mc A j h1') bc
  exact c1.sub (tendsto_finsetSum _ fun j _ => (m j).mul (c4 j))
end lim
lemma pn_zero (c : ℝ × ℝ) (ξ : Event) : pn K W S z G' x' u' c 0 ξ = pn K W S z G x u c 0 ξ := by
  have a : PhiK W (pk S z G' x' u' c ξ, 0) = PhiK W (pk S z G x u c ξ, 0) := by
    unfold PhiK hK nK pK yK eK pk; simp only [zero_mul, zero_smul, add_zero]
  have b : ∀ j : Fin k, cn S z G' u' j c 0 ξ = cn S z G u j c 0 ξ := fun j => by unfold cn ups; simp only [LCC11.standsE0, zero_mul, add_zero]; rfl
  unfold pn; rw [a]; simp only [b]

/-! ### off the piece in which the two ripples differ -/
lemma off_push (hC : IsCompact C) (s : Same C G G') (s' : ∀ e, e ∉ C → ∀ i, x' i e = x i e ∧ u' i e = u i e) (ho : 0 < o) (hf : 0 < f) (rp : 0 ≤ ρ)
    (hd : ∀ j ξ, ξ 0 ∈ (fun e : Event => e 0) '' C → ‖(o * f)⁻¹ • S.v j (back z o f ξ) + (r * o) • G.x j ξ‖ ≤ ρ) (hξ : ξ ∉ fat ρ C) :
    pD K W S (short z o f G') (shortP z o f x') (shortP z o f u') r (back z o f ξ) = pD K W S (short z o f G) (shortP z o f x) (shortP z o f u) r (back z o f ξ) := by
  have g : glass z o f (back z o f ξ) ∉ C := by rw [glass_back ho hf]; exact fun h => hξ (fat_sub rp h)
  have st : ∀ y, glass z o f y ∉ C → (short z o f G').a y = (short z o f G).a y ∧ (short z o f G').s y = (short z o f G).s y ∧ (∀ j, (short z o f G').x j y = (short z o f G).x j y) ∧ ∀ i, shortP z o f x' i y = shortP z o f x i y ∧ shortP z o f u' i y = shortP z o f u i y := fun y hy => by
    obtain ⟨a, _, c, _, _, _, g⟩ := s _ hy
    have t := s' _ hy
    simp only [short, shortP, a, c, g, fun i => (t i).1, fun i => (t i).2, and_self, implies_true]
  have N := (same_near hC g).mono fun y hy => st y hy
  have N0 := st _ g
  have sx : ∀ j, spot (fun y => S.v j y + r • (short z o f G').x j y) (back z o f ξ) = spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ) := fun j => by
    rw [spot_emb, spot_emb]; simp only [N0.2.2.1 j]
  have sp : ∀ j, glass z o f (spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ)) ∉ C := fun j => by
    by_cases t : ξ 0 ∈ (fun e : Event => e 0) '' C
    · rw [show spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ) = spot (fun y => S.bare.v j y + r • (short z o f G).x j y) (back z o f ξ) from rfl, spot_glass ho hf S.bare]
      exact fat_spot hξ (hd j ξ t)
    · refine fun h => t ⟨_, h, ?_⟩
      rw [show spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ) = spot (fun y => S.bare.v j y + r • (short z o f G).x j y) (back z o f ξ) from rfl, spot_glass ho hf S.bare]; simp [LCC4.emb_zero]
  have Q := fun j => st _ (sp j)
  have d1 : ∀ i c, D c (fun y => S.chi i y + r * shortP z o f x' i y) (back z o f ξ) = D c (fun y => S.chi i y + r * shortP z o f x i y) (back z o f ξ) := fun i c => D_near (N.mono fun y hy => by simp only [(hy.2.2.2 i).1]) c
  have d2 : ∀ i c, D c (fun y => (S.Y i y + r * shortP z o f u' i y) / (S.N y + r * (short z o f G').a y)) (back z o f ξ) = D c (fun y => (S.Y i y + r * shortP z o f u i y) / (S.N y + r * (short z o f G).a y)) (back z o f ξ) := fun i c =>
    D_near (N.mono fun y hy => by simp only [(hy.2.2.2 i).2, hy.1]) c
  have d3 : ∀ c, D c (fun y => Real.log (S.N y + r * (short z o f G').a y)) (back z o f ξ) = D c (fun y => Real.log (S.N y + r * (short z o f G).a y)) (back z o f ξ) := fun c => D_near (N.mono fun y hy => by simp only [hy.1]) c
  have d4 : ∀ i, grad (fun y => S.chi i y + r * shortP z o f x' i y) (back z o f ξ) = grad (fun y => S.chi i y + r * shortP z o f x i y) (back z o f ξ) := fun i => by unfold LCC9.grad; congr 1; funext a; exact d1 i a.succ
  unfold pD pushD
  simp only [sx, d1, d2, d3, d4, N0.1, N0.2.1, fun i => (N0.2.2.2 i).2, fun j => (Q j).1, fun j => ((Q j).2.2.2 (S.kind j)).2]

/-! ### the sum over space and time -/
lemma turn_eq (A : NearK w K S z R v) (Sm : Smooth J G) (Sm' : Smooth J G') (Fx : ∀ i, Fine J (x i)) (Fu : ∀ i, Fine J (u i)) (Fx' : ∀ i, Fine J (x' i)) (Fu' : ∀ i, Fine J (u' i))
    (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (s : Same C G G') (s' : ∀ e, e ∉ C → ∀ i, x' i e = x i e ∧ u' i e = u i e) (ho : 0 < o) (hf : 0 < f) (rp : 0 ≤ ρ)
    (hd : ∀ j ξ, ξ 0 ∈ (fun e : Event => e 0) '' C → ‖(o * f)⁻¹ • S.v j (back z o f ξ) + (r * o) • G.x j ξ‖ ≤ ρ)
    (O : ∀ ξ ∈ fat ρ C, Ok S.bare z R (quiet G) o f r ξ ∧ Ok S.bare z R (quiet G') o f r ξ)
    (ci : IntegrableOn (fun ξ => LCC11.dn w (plain K) S.bare z (quiet G') (o, f) r ξ - LCC11.dn w (plain K) S.bare z (quiet G) (o, f) r ξ) (fat ρ C))
    (cp : IntegrableOn (fun ξ => pn K W S z G' x' u' (o, f) r ξ - pn K W S z G x u (o, f) r ξ) (fat ρ C)) :
    turn w K W S z G G' x u x' u' (o, f) r = LCC11.shift w (plain K) S.bare (short z o f (quiet G)) (short z o f (quiet G')) r + o ^ 5 * f ^ 4 * ∫ ξ in fat ρ C, (pn K W S z G' x' u' (o, f) r ξ - pn K W S z G x u (o, f) r ξ) := by
  have fC : IsCompact (fat ρ C) := fat_compact hC
  have fJ : fat ρ C ⊆ {e | e 0 ∈ J} := fat_time hCJ
  have nb := near_bare A
  obtain ⟨i1, z1⟩ := LCC11.curl_net (w := w) (K := plain K) (r := r) hC hCJ nb (smooth_quiet Sm) (smooth_quiet Sm') (same_quiet s) ho hf fun ξ h => O ξ (fat_sub rp h)
  set κ : Event → ℝ := fun e => LCC10.curl (tN S.bare z (quiet G') o f r) (LCC11.tV z (quiet G') o f r) (LCC11.th S.bare z (quiet G') o f r) e - LCC10.curl (tN S.bare z (quiet G) o f r) (LCC11.tV z (quiet G) o f r) (LCC11.th S.bare z (quiet G) o f r) e with hκ
  have i2 := LCC11.int_back ho hf z i1
  set d : Event → ℝ := fun e => LCC11.dens w (plain K) (world S.bare (short z o f (quiet G')) r) (fun y => S.bare.L y + r • (short z o f (quiet G')).l y) e - LCC11.dens w (plain K) (world S.bare (short z o f (quiet G)) r) (fun y => S.bare.L y + r • (short z o f (quiet G)).l y) e with hdd
  have pt : ∀ ξ, d (back z o f ξ) = (fat ρ C).indicator (fun ξ => LCC11.dn w (plain K) S.bare z (quiet G') (o, f) r ξ - LCC11.dn w (plain K) S.bare z (quiet G) (o, f) r ξ) ξ + κ (back z o f ξ) / (16 * Real.pi * w.c.G) := fun ξ => by
    by_cases h : ξ ∈ fat ρ C
    · rw [indicator_of_mem h]; simp only [hdd]
      rw [LCC11.dens_form nb (smooth_quiet Sm) ho hf (fJ h) (O ξ h).1, LCC11.dens_form nb (smooth_quiet Sm') ho hf (fJ h) (O ξ h).2]; simp only [hκ]; ring
    · rw [indicator_of_notMem h]; simp only [hdd]
      rw [LCC11.off_fat (w := w) (K := plain K) (S := S.bare) hC (same_quiet s) ho hf rp hd h]
      have g : glass z o f (back z o f ξ) ∉ C := by rw [glass_back ho hf]; exact fun k => h (fat_sub rp k)
      have cz : κ (back z o f ξ) = 0 := by
        simp only [hκ, LCC10.curlF_eq]
        rw [sub_eq_zero]
        exact Finset.sum_congr rfl fun c _ => D_near ((same_near hC g).mono fun y hy => LCC11.curl_near hC (same_quiet s) hy r c) c
      rw [cz]; simp
  have di : Integrable fun ξ => d (back z o f ξ) := by
    simp only [pt]; exact ((integrable_indicator_iff fC.measurableSet).2 ci).add (i2.div_const _)
  have pp : ∀ ξ, pD K W S (short z o f G') (shortP z o f x') (shortP z o f u') r (back z o f ξ) - pD K W S (short z o f G) (shortP z o f x) (shortP z o f u) r (back z o f ξ)
      = (fat ρ C).indicator (fun ξ => pn K W S z G' x' u' (o, f) r ξ - pn K W S z G x u (o, f) r ξ) ξ := fun ξ => by
    by_cases h : ξ ∈ fat ρ C
    · rw [indicator_of_mem h, push_form A Sm Fx Fu ho hf (fJ h) (O ξ h).1, push_form A Sm' Fx' Fu' ho hf (fJ h) (O ξ h).2]
    · rw [indicator_of_notMem h, off_push hC s s' ho hf rp hd h, sub_self]
  have e1 : turn w K W S z G G' x u x' u' (o, f) r = ∫ e, (d e + (pD K W S (short z o f G') (shortP z o f x') (shortP z o f u') r e - pD K W S (short z o f G) (shortP z o f x) (shortP z o f u) r e)) := by
    unfold turn; refine integral_congr_ae (ae_of_all _ fun e => ?_)
    simp only [whole, hdd, quiet_short]
    exact add_sub_add_comm _ _ _ _
  rw [e1, LCC11.sum_back ho hf z]
  simp only [pp]
  rw [integral_add di ((integrable_indicator_iff fC.measurableSet).2 cp), mul_add, integral_indicator fC.measurableSet, ← LCC11.sum_back ho hf z d]
  rfl

/-- T4s IS TRUE -/
theorem t4s : T4s := fun k ι _ w K W S z R v o f J G G' x u x' u' C A hW o1 f1 of0 oJ Sm Sm' Fy hC hCJ s s' => by
  intro B H m
  have Fx := fun i => (Fy i).1
  have Fu := fun i => (Fy i).2.1
  have Fx' := fun i => (Fy i).2.2.1
  have Fu' := fun i => (Fy i).2.2.2
  have nb := near_bare A
  obtain ⟨ρ, rp, hr⟩ := LCC11.room nb (smooth_quiet Sm) of0 hC hCJ oJ
  have fC : IsCompact (fat ρ C) := fat_compact hC
  have fJ : fat ρ C ⊆ {e | e 0 ∈ J} := fat_time hCJ
  have st := LCC11.start nb (smooth_quiet Sm) of0 oJ fC fJ
  have st' := LCC11.start nb (smooth_quiet Sm') of0 oJ fC fJ
  have kt := startK A Sm Fx Fu hW of0 oJ fC fJ
  have kt' := startK A Sm' Fx' Fu' hW of0 oJ fC fJ
  have old := LCC11.s2_at nb o1 f1 of0 oJ (smooth_quiet Sm) (smooth_quiet Sm') hC hCJ (same_quiet s)
  have flip : Tendsto (fun q : (ℝ × ℝ) × ℝ => (q.1, -q.2)) (Fq o f) (Fq o f) := by
    refine tendsto_fst.prodMk ((tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩ : Tendsto (fun r : ℝ => -r) (𝓝[≠] 0) (𝓝[≠] 0)).comp tendsto_snd)
    · have : Tendsto (fun r : ℝ => -r) (𝓝 0) (𝓝 (-0)) := continuous_neg.tendsto 0
      rw [neg_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with r (hr : r ≠ 0); exact neg_ne_zero.2 hr
  have : (Fp o f).NeBot := mem_closure_iff_nhdsWithin_neBot.1 (by rw [closure_prod_eq, closure_Ioi]; exact ⟨o1, f1⟩)
  have pos : ∀ᶠ q in Fq o f, 0 < q.1.1 ∧ 0 < q.1.2 ∧ q.2 ≠ 0 := by
    have p1 : ∀ᶠ q : (ℝ × ℝ) × ℝ in Fq o f, 0 < q.1.1 ∧ 0 < q.1.2 := tendsto_fst.eventually (Fp_pos o f)
    have p2 : ∀ᶠ q : (ℝ × ℝ) × ℝ in Fq o f, q.2 ≠ 0 := tendsto_snd.eventually self_mem_nhdsWithin
    filter_upwards [p1, p2] with q a b; exact ⟨a.1, a.2, b⟩
  -- the push's part, place by place
  have F : ∀ ξ ∈ fat ρ C, Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => evK K W S z G x u q.1 q.2) (Fq o f ×ˢ 𝓝[fat ρ C] ξ) (𝓝 (softP f B H G x u ξ)) := fun ξ hξ =>
    (secondK A Sm Fx Fu hW of0 (fJ hξ)).mono_left (prod_mono_right (Fq o f) (nhdsWithin_le_nhds (s := fat ρ C)))
  have F' : ∀ ξ ∈ fat ρ C, Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => evK K W S z G' x' u' q.1 q.2) (Fq o f ×ˢ 𝓝[fat ρ C] ξ) (𝓝 (softP f B H G' x' u' ξ)) := fun ξ hξ =>
    (secondK A Sm' Fx' Fu' hW of0 (fJ hξ)).mono_left (prod_mono_right (Fq o f) (nhdsWithin_le_nhds (s := fat ρ C)))
  have cP : ContinuousOn (fun ξ => softP f B H G' x' u' ξ - softP f B H G x u ξ) (fat ρ C) := (lim_cont F').sub (lim_cont F)
  have zP : ∀ ξ ∉ fat ρ C, softP f B H G' x' u' ξ - softP f B H G x u ξ = 0 := fun ξ h => by
    have hc : ξ ∉ C := fun k => h (fat_sub rp k)
    have n : ∀ᶠ y in 𝓝 ξ, y ∉ C := hC.isClosed.isOpen_compl.mem_nhds hc
    have a : ∀ i, grad (x' i) ξ = grad (x i) ξ := fun i => by unfold LCC9.grad; congr 1; funext a; exact D_near (n.mono fun y hy => (s' y hy i).1) _
    have b : ∀ i, grad (u' i) ξ = grad (u i) ξ := fun i => by unfold LCC9.grad; congr 1; funext a; exact D_near (n.mono fun y hy => (s' y hy i).2) _
    unfold softP; rw [(s ξ hc).1]; simp only [a, b, sub_self]
  -- gravity, clock, helper and matter: their action is summable too
  have cS : ∀ {G : Rip k}, Smooth J G → ContinuousOn (LCC11.soft (w.par 0) o f 0 (bend S.bare z) m v (quiet G)) (fat ρ C) := fun {G} Sm => lim_cont (F := Fq o f) (R := fun q ξ => LCC11.evd w (plain K) S.bare z (quiet G) q ξ) fun ξ hξ =>
    (LCC11.second nb (smooth_quiet Sm) of0 (fJ hξ)).mono_left (prod_mono_right (Fq o f) (nhdsWithin_le_nhds (s := fat ρ C)))
  have zS : ∀ ξ ∉ fat ρ C, LCC11.soft (w.par 0) o f 0 (bend S.bare z) m v (quiet G') ξ - LCC11.soft (w.par 0) o f 0 (bend S.bare z) m v (quiet G) ξ = 0 := fun ξ h => by
    rw [LCC11.soft_off _ _ _ _ _ _ _ hC (same_quiet s) fun k => h (fat_sub rp k), sub_self]
  have iP := (cP.integrableOn_compact (μ := volume) fC).integrable_of_forall_notMem_eq_zero zP
  have iS : Integrable fun ξ => LCC11.soft (w.par 0) o f 0 (bend S.bare z) m v (quiet G') ξ - LCC11.soft (w.par 0) o f 0 (bend S.bare z) m v (quiet G) ξ := (((cS Sm').sub (cS Sm)).integrableOn_compact (μ := volume) fC).integrable_of_forall_notMem_eq_zero zS
  have val : (∫ e, (softK (w.par 0) o f B H (bend S.bare z) m v G' x' u' e - softK (w.par 0) o f B H (bend S.bare z) m v G x u e))
      = (∫ e, (LCC11.soft (w.par 0) o f 0 (bend S.bare z) m v (quiet G') e - LCC11.soft (w.par 0) o f 0 (bend S.bare z) m v (quiet G) e)) + ∫ ξ in fat ρ C, (softP f B H G' x' u' ξ - softP f B H G x u ξ) := by
    rw [setIntegral_eq_integral_of_forall_compl_eq_zero zP, ← integral_add iS iP]
    exact integral_congr_ae (ae_of_all _ fun e => by simp only [softK, softP]; ring)
  rw [val]
  -- the push's part, summed
  have ev : ∀ᶠ q in Fq o f, (0 < q.1.1 ∧ 0 < q.1.2 ∧ q.2 ≠ 0) ∧ ∀ r, r = q.2 ∨ r = -q.2 →
      turn w K W S z G G' x u x' u' q.1 r = LCC11.shift w (plain K) S.bare (short z q.1.1 q.1.2 (quiet G)) (short z q.1.1 q.1.2 (quiet G')) r + q.1.1 ^ 5 * q.1.2 ^ 4 * ∫ ξ in fat ρ C, (pn K W S z G' x' u' q.1 r ξ - pn K W S z G x u q.1 r ξ) ∧
      IntegrableOn (fun ξ => pn K W S z G' x' u' q.1 r ξ - pn K W S z G x u q.1 r ξ) (fat ρ C) := by
    filter_upwards [pos, hr, st, st', kt, kt', flip.eventually hr, flip.eventually st, flip.eventually st', flip.eventually kt, flip.eventually kt'] with q p a b c d d' a' b' c' e e'
    refine ⟨p, ?_⟩
    have go : ∀ r, (∀ j ξ, ξ 0 ∈ (fun e : Event => e 0) '' C → ‖(q.1.1 * q.1.2)⁻¹ • S.v j (back z q.1.1 q.1.2 ξ) + (r * q.1.1) • G.x j ξ‖ ≤ ρ) →
        (∀ ξ ∈ fat ρ C, Ok S.bare z R (quiet G) q.1.1 q.1.2 r ξ ∧ ContinuousAt (LCC11.dn w (plain K) S.bare z (quiet G) q.1 r) ξ) → (∀ ξ ∈ fat ρ C, Ok S.bare z R (quiet G') q.1.1 q.1.2 r ξ ∧ ContinuousAt (LCC11.dn w (plain K) S.bare z (quiet G') q.1 r) ξ) →
        (∀ ξ ∈ fat ρ C, ContinuousAt (pn K W S z G x u q.1 r) ξ) → (∀ ξ ∈ fat ρ C, ContinuousAt (pn K W S z G' x' u' q.1 r) ξ) →
        turn w K W S z G G' x u x' u' q.1 r = LCC11.shift w (plain K) S.bare (short z q.1.1 q.1.2 (quiet G)) (short z q.1.1 q.1.2 (quiet G')) r + q.1.1 ^ 5 * q.1.2 ^ 4 * ∫ ξ in fat ρ C, (pn K W S z G' x' u' q.1 r ξ - pn K W S z G x u q.1 r ξ) ∧
        IntegrableOn (fun ξ => pn K W S z G' x' u' q.1 r ξ - pn K W S z G x u q.1 r ξ) (fat ρ C) := fun r h1 h2 h3 h4 h5 => by
      have cp : IntegrableOn (fun ξ => pn K W S z G' x' u' q.1 r ξ - pn K W S z G x u q.1 r ξ) (fat ρ C) := ContinuousOn.integrableOn_compact fC fun ξ hξ => ((h5 ξ hξ).sub (h4 ξ hξ)).continuousWithinAt
      have ci : IntegrableOn (fun ξ => LCC11.dn w (plain K) S.bare z (quiet G') q.1 r ξ - LCC11.dn w (plain K) S.bare z (quiet G) q.1 r ξ) (fat ρ C) := ContinuousOn.integrableOn_compact fC fun ξ hξ => ((h3 ξ hξ).2.sub (h2 ξ hξ).2).continuousWithinAt
      exact ⟨turn_eq A Sm Sm' Fx Fu Fx' Fu' hC hCJ s s' p.1 p.2.1 rp h1 (fun ξ h => ⟨(h2 ξ h).1, (h3 ξ h).1⟩) ci cp, cp⟩
    rintro r (rfl | rfl)
    · exact go _ a b c d d'
    · exact go _ a' b' c' e e'
  have re : ∀ (q : (ℝ × ℝ) × ℝ) ξ, evK K W S z G' x' u' q ξ - evK K W S z G x u q ξ = ((pn K W S z G' x' u' q.1 q.2 ξ - pn K W S z G x u q.1 q.2 ξ) + (pn K W S z G' x' u' q.1 (-q.2) ξ - pn K W S z G x u q.1 (-q.2) ξ)) / (2 * q.2 ^ 2) := fun q ξ => by
    unfold evK; rw [pn_zero (G' := G') (G := G) (x' := x') (u' := u') (x := x) (u := u)]; ring
  have lim := sums_come (μ := volume) (F := Fq o f) (R := fun q ξ => evK K W S z G' x' u' q ξ - evK K W S z G x u q ξ) fC cP (fun ξ hξ => (F' ξ hξ).sub (F ξ hξ)) (by
    filter_upwards [ev] with q ⟨_, h⟩
    simp only [re]
    exact (((h q.2 (Or.inl rfl)).2).add ((h (-q.2) (Or.inr rfl)).2)).div_const _)
  refine (old.add lim).congr' ?_
  filter_upwards [ev] with q ⟨⟨p1, p2, p3⟩, h⟩
  obtain ⟨t1, i1⟩ := h q.2 (Or.inl rfl)
  obtain ⟨t2, i2⟩ := h (-q.2) (Or.inr rfl)
  simp only [re]
  rw [integral_div, integral_add i1 i2, t1, t2]
  field_simp; ring
end LCC30
