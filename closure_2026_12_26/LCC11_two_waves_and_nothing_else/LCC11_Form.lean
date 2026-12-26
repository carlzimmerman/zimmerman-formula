import LCC11_Point
import LCC11_Bits
/-! The whole action on record, of a state with a small and short ripple, at the event that the glass shows at ξ. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread dir stiff carry calm door grad lap Fine)
open LCC10
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {S : Scene k} {z : Event} {R : ℝ} {b : Space} {v : Fin k → Space} {G : Rip k} {J : Set ℝ} {o f r : ℝ} {ξ : Event}

/-- the state at e -/
noncomputable def hvS (S : Scene k) (e : Event) : HV := (S.N e, fun i => D i.succ S.N e, S.h e, fun m i j => D m.succ (fun y => S.h y i j) e, S.Y e, fun i => D i.succ S.Y e, fun i => S.P e i)
noncomputable def hwS (S : Scene k) (e : Event) : HW := (hvS S e, fun i j => D 0 (fun y => S.h y i j) e, spread S.L e, S.nu (e 0), S.kap (e 0) * S.mu (e 0))
/-- the ripple at ξ -/
noncomputable def jvG (G : Rip k) (ξ : Event) : JV := (G.a ξ, fun i => D i.succ G.a ξ, fun i => G.b ξ i, fun i j => D i.succ (fun y => G.b y j) ξ, G.s ξ, fun i j => D 0 (fun y => G.s y i j) ξ,
  fun m i j => D m.succ (fun y => G.s y i j) ξ, G.u ξ, fun i => D i.succ G.u ξ, fun i => G.p ξ i)
/-- what `Psi`, `Phi2` and the bits read -/
noncomputable def pw (S : Scene k) (z : Event) (G : Rip k) (c : ℝ × ℝ) (ξ : Event) : PW := (c, hwS S (back z c.1 c.2 ξ), jvG G ξ, spread G.l ξ)
noncomputable def pv (S : Scene k) (z : Event) (G : Rip k) (c : ℝ × ℝ) (ξ : Event) : PV := (c.1 * c.2, hvS S (back z c.1 c.2 ξ), jvG G ξ)
noncomputable def pb (S : Scene k) (z : Event) (G : Rip k) (j : Fin k) (c : ℝ × ℝ) (ξ : Event) : BW :=
  (c, back z c.1 c.2 ξ + emb (S.v j (back z c.1 c.2 ξ)), ξ + emb ((c.1 * c.2)⁻¹ • S.v j (back z c.1 c.2 ξ)), fun i => D 0 (fun y => S.v j y i) (back z c.1 c.2 ξ), G.x j ξ, fun i => D 0 (fun y => G.x j y i) ξ)
/-- the action in the glass, but for a sum of slopes -/
noncomputable def dn (w : Law) (K : Fin k → Kind) (S : Scene k) (z : Event) (G : Rip k) (c : ℝ × ℝ) (r : ℝ) (ξ : Event) : ℝ :=
  Psi w (S.mu (z 0)) (pw S z G c ξ, r) - r / c.1 * Phi2 (pv S z G c ξ, r * c.1) / (16 * Real.pi * w.c.G)
  - ∑ j, ((K j).M (place (back z c.1 c.2 ξ)) * lamb S G (pb S z G j c ξ, r) + (K j).m (place (back z c.1 c.2 ξ)) * ((K j).f * ups S G (pb S z G j c ξ, r) + S.kap (back z c.1 c.2 ξ 0)))

/-- the metric's parts, state and ripple together -/
noncomputable def tN (S : Scene k) (z : Event) (G : Rip k) (o f r : ℝ) (e : Event) : ℝ := S.N e + r * (short z o f G).a e
noncomputable def tV (z : Event) (G : Rip k) (o f r : ℝ) (e : Event) : Space := r • (short z o f G).b e
noncomputable def th (S : Scene k) (z : Event) (G : Rip k) (o f r : ℝ) (e : Event) : Shape := S.h e + r • (short z o f G).s e

lemma par_same {m m' : ℝ} (h : w.thr m = w.thr m') : w.par m = w.par m' := by simp only [Law.par, h]
lemma body_most {m m' : ℝ} (h : w.thr m = w.thr m') (nu kp : ℝ) (x : XX) :
    body { w with lam := 0 } nu kp m x = body { w with lam := 0 } 0 0 m' x + √(Matrix.of x.2.2.1).det * (x.2.2.2.2.2.1 * nu + kp * m) := by
  obtain ⟨N, n, h', E, s, Y, y, P⟩ := x
  simp only [body]
  rw [show ({ w with lam := 0 } : Law).par m = ({ w with lam := 0 } : Law).par m' from par_same (w := { w with lam := 0 }) h]; ring
lemma body_slope (w : Law) (nu kp mu : ℝ) (N : ℝ) (n t : Fin 3 → ℝ) (h E : Shape) (s : Fin 3 → Shape) (Y : ℝ) (y P : Fin 3 → ℝ) (c : ℝ) :
    body w nu kp mu (N, fun i => n i + c * t i, h, E, s, Y, y, P) = body w nu kp mu (N, n, h, E, s, Y, y, P) - c * (∑ i, t i * FF h s i) / (16 * Real.pi * w.c.G) := by
  simp only [body, FF, Fin.sum_univ_three]; ring
lemma glass_move (ho : 0 < o) (hf : 0 < f) (z ξ : Event) (u : Space) : glass z o f (back z o f ξ + emb u) = ξ + emb ((o * f)⁻¹ • u) := by
  have n := (mul_pos ho hf).ne'
  rw [glass_eq]; funext c
  refine Fin.cases ?_ (fun i => ?_) c
  · have := (zoom_pos ho hf 0).ne'
    simp only [Pi.add_apply, back, LCC4.emb_zero, add_zero, add_sub_cancel_left]; field_simp
  · simp only [Pi.add_apply, back, LCC4.emb_succ, zooms, PiLp.smul_apply, smul_eq_mul]; field_simp; ring

/-- what is asked of the length, the pace, r and ξ -/
structure Ok (S : Scene k) (z : Event) (R : ℝ) (G : Rip k) (o f r : ℝ) (ξ : Event) : Prop where
  ball : back z o f ξ ∈ Metric.ball z R
  n : 0 < S.N (back z o f ξ) + r * (f * G.a ξ)
  d : 0 < (Matrix.of fun i j => S.h (back z o f ξ) i j + r * (o ^ 2 * f) * G.s ξ i j).det
  bn : ∀ j, 0 < bN S G (pb S z G j (o, f) ξ, r)
  bd : ∀ j, 0 < (Matrix.of (bh S G (pb S z G j (o, f) ξ, r))).det

section
variable (A : Near w K S z R b v) (Sm : Smooth J G) (ho : 0 < o) (hf : 0 < f)
include ho hf in
lemma gg {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : Event → E} (h : ContDiffAt ℝ ∞ F ξ) : ContDiffAt ℝ ∞ (fun y => F (glass z o f y)) (back z o f ξ) :=
  ContDiffAt.comp (g := F) (f := glass z o f) _ (by rw [glass_back ho hf]; exact h) (glass_cd z o f).contDiffAt
include A Sm ho hf in
lemma t_cd (hb : back z o f ξ ∈ Metric.ball z R) (hJ : ξ 0 ∈ J) :
    ContDiffAt ℝ ∞ (tN S z G o f r) (back z o f ξ) ∧ (∀ i, ContDiffAt ℝ ∞ (fun y => tV z G o f r y i) (back z o f ξ)) ∧ (∀ i j, ContDiffAt ℝ ∞ (fun y => th S z G o f r y i j) (back z o f ξ)) := by
  refine ⟨(A.N _ hb).1.add (contDiffAt_const.mul (contDiffAt_const.mul (gg ho hf (Sm.a ξ hJ)))), fun i => ?_, fun i j => ?_⟩
  · have k' : ContDiffAt ℝ ∞ (fun y => tV z G o f r y) (back z o f ξ) := contDiffAt_const.fun_smul (contDiffAt_const.fun_smul (gg ho hf (Sm.b ξ hJ)))
    exact (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 k' i
  · have k' : ContDiffAt ℝ ∞ (fun y => th S z G o f r y) (back z o f ξ) := (A.h _ hb).1.add (contDiffAt_const.fun_smul (contDiffAt_const.fun_smul (gg ho hf (Sm.s ξ hJ))))
    exact contDiffAt_pi.1 (contDiffAt_pi.1 k' i) j

include A Sm ho hf in
/-- THE WHOLE ACTION IN THE GLASS -/
lemma dens_form (hJ : ξ 0 ∈ J) (O : Ok S z R G o f r ξ) :
    dens w K (world S (short z o f G) r) (fun y => S.L y + r • (short z o f G).l y) (back z o f ξ)
      = dn w K S z G (o, f) r ξ + curl (tN S z G o f r) (tV z G o f r) (th S z G o f r) (back z o f ξ) / (16 * Real.pi * w.c.G) := by
  have gb := glass_back ho hf z ξ
  have o0 := ho.ne'; have f0 := hf.ne'
  obtain ⟨cN, cV, ch⟩ := t_cd (r := r) A Sm ho hf O.ball hJ
  have Ob := O.ball
  obtain ⟨e, he⟩ : ∃ e, e = back z o f ξ := ⟨_, rfl⟩
  have On := O.n
  have Od := O.d
  rw [← he] at gb cN cV ch Ob On Od ⊢
  have tb : e 0 ∈ Metric.ball (z 0) R := by
    have := Ob; rw [mem_ball_iff_norm] at this ⊢; exact (norm_le_pi_norm (e - z) 0).trans_lt this
  have ev := A.even _ tb
  have dg : ∀ {F : Event → ℝ}, ContDiffAt ℝ ∞ F ξ → ∀ c, HasD c (fun y => F (glass z o f y)) ((zoom o f c)⁻¹ * D c F ξ) e := fun {F} h c => by
    have k := HasD_glass z o f (F := F) (e := e) (by rw [gb]; exact h.differentiableAt (by simp)) c
    rw [gb] at k; exact k
  have hh := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (A.h _ Ob).1 i) j
  have ss := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (Sm.s ξ hJ) i) j
  have bb := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (Sm.b ξ hJ) i
  have ll := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (Sm.l ξ hJ) i
  have LL := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (A.L _ Ob) i
  -- values and slopes
  have vN : tN S z G o f r e = S.N e + r * (f * G.a ξ) := by simp only [tN, short, gb]
  have vh : th S z G o f r e = fun i j => S.h e i j + r * (o ^ 2 * f) * G.s ξ i j := by funext i j; simp only [th, short, gb, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  have dN : ∀ i : Fin 3, D i.succ (tN S z G o f r) e = D i.succ S.N e + r / o * D i.succ G.a ξ := fun i => by
    have k := (hof (c := i.succ) ((A.N _ Ob).1.differentiableAt (by simp))).add (((dg (Sm.a ξ hJ) i.succ).cmul f).cmul r)
    exact k.v.trans (by rw [zooms]; field_simp)
  have dV : ∀ (c : Fin 4) i, vD (tV z G o f r) e c i = r * (o * f) * ((zoom o f c)⁻¹ * D c (fun y => G.b y i) ξ) := fun c i => by
    have k := (dg (bb i) c).cmul (r * (o * f))
    refine Eq.trans ?_ k.v
    unfold vD; congr 1; funext y; simp only [tV, short, PiLp.smul_apply, smul_eq_mul]; ring
  have dh : ∀ (c : Fin 4) i j, sD (th S z G o f r) e c i j = D c (fun y => S.h y i j) e + r * (o ^ 2 * f) * ((zoom o f c)⁻¹ * D c (fun y => G.s y i j) ξ) := fun c i j => by
    have k := (hof (c := c) ((hh i j).differentiableAt (by simp))).add ((dg (ss i j) c).cmul (r * (o ^ 2 * f)))
    refine Eq.trans ?_ k.v
    unfold sD; congr 1; funext y; simp only [th, short, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  have dL : spread (fun y => S.L y + r • (short z o f G).l y) e = spread S.L e + r * spread G.l ξ := by
    unfold LCC9.spread; rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    have k := (hof (c := i.succ) ((LL i).differentiableAt (by simp))).add ((dg (ll i) i.succ).cmul (r * (o * f)))
    have q : (fun y => (S.L y + r • (short z o f G).l y) i) = fun y => S.L y i + r * (o * f) * G.l (glass z o f y) i := by funext y; simp only [short, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]; ring
    rw [q]; exact k.v.trans (by rw [zooms]; field_simp)
  have eY : (fun y => S.Y y + r * (short z o f G).u y) = fun y => S.Y y + r * (o * f) * G.u (glass z o f y) := by funext y; simp only [short]; ring
  have kY := fun c => (hof (c := c) ((A.Y _ Ob).differentiableAt (by simp))).add ((dg (Sm.u ξ hJ) c).cmul (r * (o * f)))
  have dY : ∀ i : Fin 3, D i.succ (fun y => S.Y y + r * (short z o f G).u y) e = D i.succ S.Y e + r * D i.succ G.u ξ := fun i => by
    rw [eY]; exact (kY i.succ).v.trans (by rw [zooms]; field_simp)
  -- where the bits stand
  have sb : ∀ j, spot (fun y => S.v j y + r • (short z o f G).x j y) e = standsE (pb S z G j (o, f) ξ, r) := fun j => by
    rw [spot_emb]; simp only [standsE, pb, ← he, short, gb, map_add, map_smul, smul_smul, add_assoc]
  have sg : ∀ j, glass z o f (standsE (pb S z G j (o, f) ξ, r)) = standsG (pb S z G j (o, f) ξ, r) := fun j => by
    have q : standsE (pb S z G j (o, f) ξ, r) = e + emb (S.v j e + (r * (o ^ 2 * f)) • G.x j ξ) := by simp only [standsE, pb, ← he, map_add, map_smul, add_assoc]
    rw [q, he, glass_move ho hf]
    simp only [standsG, pb, ← he, map_smul, map_add, smul_add, smul_smul, add_assoc]
    congr 3; field_simp
  have vNs : ∀ j, tN S z G o f r (standsE (pb S z G j (o, f) ξ, r)) = bN S G (pb S z G j (o, f) ξ, r) := fun j => by simp only [tN, short, sg, bN]; rfl
  have vhs : ∀ j, th S z G o f r (standsE (pb S z G j (o, f) ξ, r)) = bh S G (pb S z G j (o, f) ξ, r) := fun j => by
    funext i m; simp only [th, short, sg, bh, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; simp only [pb]; ring
  have vYs : ∀ j, S.Y (standsE (pb S z G j (o, f) ξ, r)) + r * (short z o f G).u (standsE (pb S z G j (o, f) ξ, r)) = ups S G (pb S z G j (o, f) ξ, r) := fun j => by simp only [short, sg, ups]; simp only [pb]; ring
  have dx : ∀ j i, D 0 (fun y => (S.v j y + r • (short z o f G).x j y) i) e = D 0 (fun y => S.v j y i) e + r * D 0 (fun y => G.x j y i) ξ := fun j i => by
    have k := (hof (c := 0) (((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (A.moves j e Ob) i).differentiableAt (by simp))).add ((dg ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (Sm.x j ξ hJ) i) 0).cmul (r * (o ^ 2 * f)))
    have q : (fun y => (S.v j y + r • (short z o f G).x j y) i) = fun y => S.v j y i + r * (o ^ 2 * f) * G.x j (glass z o f y) i := by funext y; simp only [short, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]; ring
    rw [q]; exact k.v.trans (by rw [zoom0]; field_simp)
  have hz : ∀ᶠ y in 𝓝 e, ∀ i j, th S z G o f r y i j = th S z G o f r y j i := by
    filter_upwards [Metric.isOpen_ball.mem_nhds Ob] with y hy i j
    have := congrFun (congrFun (A.h _ hy).2.1 i) j
    simp only [Matrix.conjTranspose_apply, Matrix.of_apply, star_trivial] at this
    simp only [th, short, Pi.add_apply, Pi.smul_apply, this, Sm.sym _ i j]
  have key := dens_at w K (nu := S.nu) (kp := S.kap) (mu := S.mu) (N := tN S z G o f r) (V := tV z G o f r) (h := th S z G o f r) (Y := fun y => S.Y y + r * (short z o f G).u y) (P := fun y => S.P y + r • (short z o f G).p y)
    (Q := S.Q) (Z := S.Z) (Xi := S.Xi) (L := fun y => S.L y + r • (short z o f G).l y) (v := fun j y => S.v j y + r • (short z o f G).x j y) (e := e)
    (by rw [vN]; exact On) (by rw [vh]; exact Od) hz cN cV ch (by rw [eY]; exact (kY 0).d) (ev.1.differentiableAt (by simp)) (ev.2.1.differentiableAt (by simp)) (ev.2.2.1.differentiableAt (by simp))
    (fun j => by rw [sb, vNs, vhs]; exact ⟨O.bn j, O.bd j⟩)
  refine (show dens w K (world S (short z o f G) r) (fun y => S.L y + r • (short z o f G).l y) e = _ from key).trans ?_
  -- the bits of matter
  have lm : ∀ j, lump ((K j).M (place e)) ((K j).m (place e)) (K j).f (S.kap (e 0)) (tN S z G o f r (spot (fun y => S.v j y + r • (short z o f G).x j y) e)) (th S z G o f r (spot (fun y => S.v j y + r • (short z o f G).x j y) e))
      (S.Y (spot (fun y => S.v j y + r • (short z o f G).x j y) e) + r * (short z o f G).u (spot (fun y => S.v j y + r • (short z o f G).x j y) e))
      (fun i => D 0 (fun y => (S.v j y + r • (short z o f G).x j y) i) e + tV z G o f r (spot (fun y => S.v j y + r • (short z o f G).x j y) e) i)
      = (K j).M (place e) * lamb S G (pb S z G j (o, f) ξ, r) + (K j).m (place e) * ((K j).f * ups S G (pb S z G j (o, f) ξ, r) + S.kap (e 0)) := fun j => by
    rw [sb, vNs, vhs, vYs]
    have e1 : ∀ i, D 0 (fun y => (S.v j y + r • (short z o f G).x j y) i) e + tV z G o f r (standsE (pb S z G j (o, f) ξ, r)) i = bW G (pb S z G j (o, f) ξ, r) i := fun i => by
      rw [dx]; simp only [tV, short, sg, bW, PiLp.smul_apply, smul_eq_mul]; simp only [pb, ← he]; ring
    simp only [e1, lump, lamb]
  rw [Finset.sum_congr rfl fun j _ => lm j]
  -- the rest
  have X : xx (tN S z G o f r) (tV z G o f r) (th S z G o f r) (fun y => S.Y y + r * (short z o f G).u y) (fun y => S.P y + r • (short z o f G).p y) e
      = ((xj (pw S z G (o, f) ξ, r)).1.1, fun i => D i.succ S.N e + r / o * D i.succ G.a ξ, (xj (pw S z G (o, f) ξ, r)).1.2.2) := by
    simp only [xx, xj, pw, hwS, hvS, jvG, ← he, Prod.mk.injEq]
    refine ⟨vN, funext dN, vh, ?_, ?_, ?_, funext dY, ?_⟩
    · funext i j
      simp only [Ee, Eb, dV, dh, vh, zooms, zoom0]
      simp only [tV, short, gb, PiLp.smul_apply, smul_eq_mul, Fin.sum_univ_three]
      field_simp
    · funext m i j; rw [dh]; simp only [zooms]; field_simp
    · simp only [short, gb]; ring
    · funext i; simp only [short, gb, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]
  have hE : th S z G o f r e = (xj (pw S z G (o, f) ξ, r)).1.2.2.1 := congrArg (fun x : XX => x.2.2.1) X
  have hB : Ee (tV z G o f r) (th S z G o f r) e = (xj (pw S z G (o, f) ξ, r)).1.2.2.2.1 := congrArg (fun x : XX => x.2.2.2.1) X
  have hN' : tN S z G o f r e = (xj (pw S z G (o, f) ξ, r)).1.1 := congrArg (fun x : XX => x.1) X
  have bd : body { w with lam := 0 } (S.nu (e 0)) (S.kap (e 0)) (S.mu (e 0)) (xx (tN S z G o f r) (tV z G o f r) (th S z G o f r) (fun y => S.Y y + r * (short z o f G).u y) (fun y => S.P y + r • (short z o f G).p y) e)
        + help (tN S z G o f r e) (th S z G o f r e) (Ee (tV z G o f r) (th S z G o f r) e) (spread (fun y => S.L y + r • (short z o f G).l y) e) / (16 * Real.pi * w.c.G)
      = Psi w (S.mu (z 0)) (pw S z G (o, f) ξ, r) - r / o * Phi2 (pv S z G (o, f) ξ, r * o) / (16 * Real.pi * w.c.G) := by
    rw [X, dL, hE, hB, hN', body_most ev.2.2.2]
    have q := body_slope { w with lam := 0 } 0 0 (S.mu (z 0)) (xj (pw S z G (o, f) ξ, r)).1.1 (fun i => D i.succ S.N e) (fun i => D i.succ G.a ξ) (xj (pw S z G (o, f) ξ, r)).1.2.2.1
      (xj (pw S z G (o, f) ξ, r)).1.2.2.2.1 (xj (pw S z G (o, f) ξ, r)).1.2.2.2.2.1 (xj (pw S z G (o, f) ξ, r)).1.2.2.2.2.2.1 (xj (pw S z G (o, f) ξ, r)).1.2.2.2.2.2.2.1 (xj (pw S z G (o, f) ξ, r)).1.2.2.2.2.2.2.2 (r / o)
    have p2 : (∑ i, D i.succ G.a ξ * FF (xj (pw S z G (o, f) ξ, r)).1.2.2.1 (xj (pw S z G (o, f) ξ, r)).1.2.2.2.2.1 i) = Phi2 (pv S z G (o, f) ξ, r * o) := by
      simp only [Phi2, xj, pw, pv, hwS, hvS, jvG]
      refine Finset.sum_congr rfl fun i _ => ?_
      congr 2
      funext i m; ring
    rw [p2] at q
    rw [q]
    unfold Psi most
    simp only [xj, pw, hwS, hvS, jvG, ← he]
    ring
  rw [show ∀ a h c s : ℝ, a + h / (16 * Real.pi * w.c.G) + c - s = (a + h / (16 * Real.pi * w.c.G)) + c - s from fun a h c s => rfl, bd]
  simp only [dn, ← he]; ring
end
end LCC11
