import LCC10_Glass
/-! The whole action of the galaxy with a small and short ripple, at the event that the glass shows at ξ. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube)

/-- what AtRest says of its fields, but for `rests` -/
structure Pre {k : ℕ} (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (R : ℝ) (b : Space) : Prop where
  R0 : 0 < R
  N : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.N x ∧ 0 < H.N x
  h : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.h x ∧ Real3 (H.h x)
  Y : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.Y x
  P : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.P x
  M : ∀ j, ContinuousOn (K j).M (Metric.ball x0 R) ∧ ContinuousOn (K j).m (Metric.ball x0 R)
  here : H.N x0 = 1 ∧ H.h x0 = fun i j => if i = j then 1 else 0
  low : (w.par H.mu).D0 < 1
  push : b ≠ 0 ∧ ‖b‖ ≠ (w.par H.mu).edge ∧ H.P x0 = calm (w.par H.mu) b
lemma AtRest.pre {k : ℕ} {w : Law} {K : Fin k → Kind} {H : Home} {x0 : Space} {R : ℝ} {b : Space} (A : AtRest w K H x0 R b) : Pre w K H x0 R b := ⟨A.R0, A.N, A.h, A.Y, A.P, A.M, A.here, A.low, A.push⟩

/-- the fields at rest at x -/
noncomputable def hv (H : Home) (x : Space) : HV := (H.N x, fun i => ds i H.N x, H.h x, fun m i j => ds m (fun z => H.h z i j) x, H.Y x, fun i => ds i H.Y x, fun i => H.P x i)
variable {k : ℕ}
/-- the ripple at ξ -/
noncomputable def jv (G : Rip k) (ξ : Event) : JV := (G.a ξ, fun i => D i.succ G.a ξ, fun i => G.b ξ i, fun i j => D i.succ (fun z => G.b z j) ξ, G.s ξ, fun i j => D 0 (fun z => G.s z i j) ξ,
  fun m i j => D m.succ (fun z => G.s z i j) ξ, G.u ξ, fun i => D i.succ G.u ξ, fun i => G.p ξ i)
/-- where the bit of ξ stands, in the glass -/
noncomputable def sig (G : Rip k) (j : Fin k) (q : (ℝ × Event) × ℝ) : Event := spot (fun z => (q.2 * q.1.1) • G.x j z) q.1.2
noncomputable def rN (H : Home) (x0 : Space) (G : Rip k) (j : Fin k) (q : (ℝ × Event) × ℝ) : ℝ := H.N (x0 + q.1.1 • place (sig G j q)) + q.2 * G.a (sig G j q)
noncomputable def rh (H : Home) (x0 : Space) (G : Rip k) (j : Fin k) (q : (ℝ × Event) × ℝ) : Shape := fun i m => H.h (x0 + q.1.1 • place (sig G j q)) i m + q.2 * q.1.1 ^ 2 * G.s (sig G j q) i m
noncomputable def rW (G : Rip k) (j : Fin k) (q : (ℝ × Event) × ℝ) (i : Fin 3) : ℝ := D 0 (fun z => G.x j z i) q.1.2 + q.1.1 * G.b (sig G j q) i
/-- the clock's rate of a bit of matter, and its cold charge's part -/
noncomputable def lA (H : Home) (x0 : Space) (G : Rip k) (j : Fin k) (q : (ℝ × Event) × ℝ) : ℝ := √(rN H x0 G j q ^ 2 - q.2 ^ 2 * ∑ i, ∑ m, rh H x0 G j q i m * rW G j q i * rW G j q m)
noncomputable def lB (f : ℝ) (H : Home) (x0 : Space) (G : Rip k) (j : Fin k) (q : (ℝ × Event) × ℝ) : ℝ := f * (H.Y (x0 + q.1.1 • place (sig G j q)) + q.2 * q.1.1 * G.u (sig G j q)) + H.kap
/-- the action in the glass, but for a sum of slopes -/
noncomputable def dn (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (G : Rip k) (l r : ℝ) (ξ : Event) : ℝ :=
  Phi1 w H.nu H.kap H.mu ((l, hv H (x0 + l • place ξ), jv G ξ), r) - r / l * Phi2 ((l, hv H (x0 + l • place ξ), jv G ξ), r * l) / (16 * Real.pi * w.c.G)
  - ∑ j, ((K j).M (x0 + l • place ξ) * lA H x0 G j ((l, ξ), r) + (K j).m (x0 + l • place ξ) * lB (K j).f H x0 G j ((l, ξ), r))

/-- the metric's parts, galaxy and ripple together -/
noncomputable def tN (H : Home) (x0 : Space) (G : Rip k) (l r : ℝ) (e : Event) : ℝ := H.N (place e) + r * (short x0 l G).a e
noncomputable def tV (x0 : Space) (G : Rip k) (l r : ℝ) (e : Event) : Space := r • (short x0 l G).b e
noncomputable def th (H : Home) (x0 : Space) (G : Rip k) (l r : ℝ) (e : Event) : Shape := H.h (place e) + r • (short x0 l G).s e

lemma body_n (w : Law) (nu kp mu : ℝ) (N : ℝ) (n t : Fin 3 → ℝ) (h E : Shape) (s : Fin 3 → Shape) (Y : ℝ) (y P : Fin 3 → ℝ) (c : ℝ) :
    body w nu kp mu (N, fun i => n i + c * t i, h, E, s, Y, y, P) = body w nu kp mu (N, n, h, E, s, Y, y, P) - c * (∑ i, t i * FF h s i) / (16 * Real.pi * w.c.G) := by
  simp only [body, FF, Fin.sum_univ_three]; ring

section
variable {w : Law} {K : Fin k → Kind} {H : Home} {x0 : Space} {G : Rip k} {l r : ℝ} {ξ : Event} {J : Set ℝ}
lemma spot_back (hl : l ≠ 0) (j : Fin k) : spot (fun e => r • (short x0 l G).x j e) (back x0 l ξ) = back x0 l (sig G j ((l, ξ), r)) := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c
  · simp [spot, back, sig]
  · simp only [spot, sig, Fin.cons_succ, short, glass_back x0 hl]
    simp only [back, Fin.cons_succ, Fin.cons_zero, PiLp.smul_apply, smul_eq_mul]; ring

/-- what is asked of l, r, ξ -/
structure Ok (H : Home) (x0 : Space) (R : ℝ) (G : Rip k) (l r : ℝ) (ξ : Event) : Prop where
  ball : x0 + l • place ξ ∈ Metric.ball x0 R
  n : 0 < H.N (x0 + l • place ξ) + r * G.a ξ
  d : 0 < (Matrix.of fun i m => H.h (x0 + l • place ξ) i m + r * l ^ 2 * G.s ξ i m).det
  bn : ∀ j, 0 < rN H x0 G j ((l, ξ), r)
  bd : ∀ j, 0 < (Matrix.of (rh H x0 G j ((l, ξ), r))).det

lemma t_cd {R : ℝ} {b : Space} (A : Pre w K H x0 R b) (S : Smooth J G) (hl : l ≠ 0) (o : x0 + l • place ξ ∈ Metric.ball x0 R) (hJ : ξ 0 ∈ J) :
    ContDiffAt ℝ ∞ (tN H x0 G l r) (back x0 l ξ) ∧ (∀ i, ContDiffAt ℝ ∞ (fun z => tV x0 G l r z i) (back x0 l ξ)) ∧ (∀ i j, ContDiffAt ℝ ∞ (fun z => th H x0 G l r z i j) (back x0 l ξ)) := by
  have pl : ContDiffAt ℝ ∞ place (back x0 l ξ) := placeL.contDiff.contDiffAt
  have gl : ContDiffAt ℝ ∞ (glass x0 l) (back x0 l ξ) := (glass_cd x0 l).contDiffAt
  have go : ∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Space → E}, ContDiffAt ℝ ∞ f (x0 + l • place ξ) → ContDiffAt ℝ ∞ (fun z => f (place z)) (back x0 l ξ) := fun {E} _ _ {f} h => ContDiffAt.comp (g := f) (f := place) _ (by rw [place_back]; exact h) pl
  have gg : ∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Event → E}, ContDiffAt ℝ ∞ f ξ → ContDiffAt ℝ ∞ (fun z => f (glass x0 l z)) (back x0 l ξ) := fun {E} _ _ {f} h => ContDiffAt.comp (g := f) (f := glass x0 l) _ (by rw [glass_back x0 hl]; exact h) gl
  refine ⟨(go (A.N _ o).1).add (contDiffAt_const.mul (gg (S.a ξ hJ))), fun i => ?_, fun i j => ?_⟩
  · have k := gg (S.b ξ hJ)
    have k' : ContDiffAt ℝ ∞ (fun z => (tV x0 G l r z)) (back x0 l ξ) := contDiffAt_const.fun_smul (contDiffAt_const.fun_smul k)
    exact (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 k' i
  · have k := gg (S.s ξ hJ)
    have k' : ContDiffAt ℝ ∞ (fun z => (th H x0 G l r z)) (back x0 l ξ) := (go (A.h _ o).1).add (contDiffAt_const.fun_smul (contDiffAt_const.fun_smul k))
    exact contDiffAt_pi.1 (contDiffAt_pi.1 k' i) j

/-- THE WHOLE ACTION IN THE GLASS -/
lemma dens_form {R : ℝ} {b : Space} (A : Pre w K H x0 R b) (S : Smooth J G) (hl : 0 < l) (hJ : ξ 0 ∈ J) (o : Ok H x0 R G l r ξ) :
    LCC9.dens w K (stand H (short x0 l G) r) (back x0 l ξ) = dn w K H x0 G l r ξ + curl (tN H x0 G l r) (tV x0 G l r) (th H x0 G l r) (back x0 l ξ) / (16 * Real.pi * w.c.G) := by
  have l0 := hl.ne'
  have pb := place_back x0 l ξ
  have gb := glass_back x0 l0 ξ
  obtain ⟨cN, cV, ch⟩ := t_cd (r := r) A S l0 o.ball hJ
  have db : ∀ {f : Space → ℝ}, ContDiffAt ℝ ∞ f (x0 + l • place ξ) → ∀ c, HasD c (fun z => f (place z)) (cz (fun i => ds i f (x0 + l • place ξ)) c) (back x0 l ξ) := fun {f} h c => by
    have k := HasD_place (f := f) (e := back x0 l ξ) (by rw [pb]; exact h.differentiableAt (by simp)) c
    rw [pb] at k; exact k
  have dg : ∀ {f : Event → ℝ}, ContDiffAt ℝ ∞ f ξ → ∀ c, HasD c (fun z => f (glass x0 l z)) ((zoom l c)⁻¹ * D c f ξ) (back x0 l ξ) := fun {f} h c => by
    have k := HasD_glass x0 l0 (F := f) (e := back x0 l ξ) (by rw [gb]; exact h.differentiableAt (by simp)) c
    rw [gb] at k; exact k
  have hh := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (A.h _ o.ball).1 i) j
  have ss := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (S.s ξ hJ) i) j
  have bb := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.b ξ hJ) i
  -- values and slopes
  have vN : tN H x0 G l r (back x0 l ξ) = H.N (x0 + l • place ξ) + r * G.a ξ := by simp only [tN, short, pb, gb]
  have vh : th H x0 G l r (back x0 l ξ) = fun i m => H.h (x0 + l • place ξ) i m + r * l ^ 2 * G.s ξ i m := by funext i m; simp only [th, short, pb, gb, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  have dN : ∀ i : Fin 3, D i.succ (tN H x0 G l r) (back x0 l ξ) = ds i H.N (x0 + l • place ξ) + r / l * D i.succ G.a ξ := fun i => by
    have k := (db (A.N _ o.ball).1 i.succ).add ((dg (S.a ξ hJ) i.succ).cmul r)
    exact k.v.trans (by simp [cz]; ring)
  have dV : ∀ (c : Fin 4) i, vD (tV x0 G l r) (back x0 l ξ) c i = r * l * ((zoom l c)⁻¹ * D c (fun z => G.b z i) ξ) := fun c i => by
    have k := (dg (bb i) c).cmul (r * l)
    refine Eq.trans ?_ k.v
    unfold vD; congr 1; funext z; simp only [tV, short, PiLp.smul_apply, smul_eq_mul]; ring
  have dh : ∀ (c : Fin 4) i j, sD (th H x0 G l r) (back x0 l ξ) c i j = cz (fun m => ds m (fun z => H.h z i j) (x0 + l • place ξ)) c + r * l ^ 2 * ((zoom l c)⁻¹ * D c (fun z => G.s z i j) ξ) := fun c i j => by
    have k := (db (hh i j) c).add ((dg (ss i j) c).cmul (r * l ^ 2))
    refine Eq.trans ?_ k.v
    unfold sD; congr 1; funext z; simp only [th, short, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  have dY : ∀ i : Fin 3, D i.succ (fun e => H.Y (place e) + r * (short x0 l G).u e) (back x0 l ξ) = ds i H.Y (x0 + l • place ξ) + r * D i.succ G.u ξ := fun i => by
    have k := (db (A.Y _ o.ball) i.succ).add ((dg (S.u ξ hJ) i.succ).cmul (r * l))
    have e : (fun e => H.Y (place e) + r * (short x0 l G).u e) = fun z => H.Y (place z) + r * l * G.u (glass x0 l z) := by funext z; simp only [short]; ring
    rw [e]; exact k.v.trans (by simp [cz]; field_simp)
  have cY : DifferentiableAt ℝ (fun e => H.Y (place e) + r * (short x0 l G).u e) (back x0 l ξ) := by
    have k := (db (A.Y _ o.ball) 0).add ((dg (S.u ξ hJ) 0).cmul (r * l))
    have e : (fun e => H.Y (place e) + r * (short x0 l G).u e) = fun z => H.Y (place z) + r * l * G.u (glass x0 l z) := by funext z; simp only [short]; ring
    rw [e]; exact k.d
  -- where the bits stand
  have sb := fun j => spot_back (x0 := x0) (G := G) (ξ := ξ) (r := r) l0 j
  have vNs : ∀ j, tN H x0 G l r (back x0 l (sig G j ((l, ξ), r))) = rN H x0 G j ((l, ξ), r) := fun j => by simp only [tN, short, place_back, glass_back x0 l0, rN]
  have vhs : ∀ j, th H x0 G l r (back x0 l (sig G j ((l, ξ), r))) = rh H x0 G j ((l, ξ), r) := fun j => by funext i m; simp only [th, short, place_back, glass_back x0 l0, rh, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  have dx : ∀ j i, D 0 (fun z => (r • (short x0 l G).x j z) i) (back x0 l ξ) = r * D 0 (fun z => G.x j z i) ξ := fun j i => by
    have k := (dg ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.x j ξ hJ) i) 0).cmul (r * l ^ 2)
    have e : (fun z => (r • (short x0 l G).x j z) i) = fun z => r * l ^ 2 * (G.x j (glass x0 l z)) i := by funext z; simp only [short, PiLp.smul_apply, smul_eq_mul]; ring
    rw [e]; exact k.v.trans (by rw [zoom0]; field_simp)
  have hz : ∀ᶠ z in 𝓝 (back x0 l ξ), ∀ i j, th H x0 G l r z i j = th H x0 G l r z j i := by
    have : ∀ᶠ z in 𝓝 (back x0 l ξ), place z ∈ Metric.ball x0 R := place_cont.continuousAt.eventually (by rw [pb]; exact Metric.isOpen_ball.mem_nhds o.ball)
    filter_upwards [this] with z hz i j
    have := congrFun (congrFun (A.h _ hz).2.1 i) j
    simp only [Matrix.conjTranspose_apply, Matrix.of_apply, star_trivial] at this
    simp only [th, short, Pi.add_apply, Pi.smul_apply, this, S.sym _ i j]
  have key := dens_eq w K H.nu H.kap H.mu (N := tN H x0 G l r) (V := tV x0 G l r) (h := th H x0 G l r) (Y := fun e => H.Y (place e) + r * (short x0 l G).u e) (P := fun e => H.P (place e) + r • (short x0 l G).p e)
    (Q := fun e => H.Q (place e)) (Z := fun e => H.Z (place e)) (Xi := fun e => H.Xi (place e)) (v := fun j e => r • (short x0 l G).x j e) (e := back x0 l ξ)
    (by rw [vN]; exact o.n) (by rw [vh]; exact o.d) hz cN cV ch cY (fun j => by rw [sb, vNs, vhs]; exact ⟨o.bn j, o.bd j⟩)
  refine (show LCC9.dens w K (stand H (short x0 l G) r) (back x0 l ξ) = _ from key).trans ?_
  -- the bits of matter
  have lm : ∀ j, lump ((K j).M (place (back x0 l ξ))) ((K j).m (place (back x0 l ξ))) (K j).f H.kap (tN H x0 G l r (spot (fun e => r • (short x0 l G).x j e) (back x0 l ξ))) (th H x0 G l r (spot (fun e => r • (short x0 l G).x j e) (back x0 l ξ)))
      (H.Y (place (spot (fun e => r • (short x0 l G).x j e) (back x0 l ξ))) + r * (short x0 l G).u (spot (fun e => r • (short x0 l G).x j e) (back x0 l ξ)))
      (fun i => D 0 (fun z => (r • (short x0 l G).x j z) i) (back x0 l ξ) + tV x0 G l r (spot (fun e => r • (short x0 l G).x j e) (back x0 l ξ)) i)
      = (K j).M (x0 + l • place ξ) * lA H x0 G j ((l, ξ), r) + (K j).m (x0 + l • place ξ) * lB (K j).f H x0 G j ((l, ξ), r) := fun j => by
    rw [sb, vNs, vhs, pb]
    have e1 : ∀ i, D 0 (fun z => (r • (short x0 l G).x j z) i) (back x0 l ξ) + tV x0 G l r (back x0 l (sig G j ((l, ξ), r))) i = r * rW G j ((l, ξ), r) i := fun i => by
      rw [dx]; simp only [tV, short, glass_back x0 l0, rW, PiLp.smul_apply, smul_eq_mul]; ring
    simp only [e1, lump]
    simp only [lA, lB, short, place_back, glass_back x0 l0]
    congr 2
    · congr 1; congr 1; simp only [Fin.sum_univ_three]; ring
    · ring
  rw [Finset.sum_congr rfl fun j _ => lm j]
  -- the rest
  have bd : body w H.nu H.kap H.mu (xx (tN H x0 G l r) (tV x0 G l r) (th H x0 G l r) (fun e => H.Y (place e) + r * (short x0 l G).u e) (fun e => H.P (place e) + r • (short x0 l G).p e) (back x0 l ξ))
      = Phi1 w H.nu H.kap H.mu ((l, hv H (x0 + l • place ξ), jv G ξ), r) - r / l * Phi2 ((l, hv H (x0 + l • place ξ), jv G ξ), r * l) / (16 * Real.pi * w.c.G) := by
    have X : xx (tN H x0 G l r) (tV x0 G l r) (th H x0 G l r) (fun e => H.Y (place e) + r * (short x0 l G).u e) (fun e => H.P (place e) + r • (short x0 l G).p e) (back x0 l ξ)
        = ((xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).1, fun i => ds i H.N (x0 + l • place ξ) + r / l * D i.succ G.a ξ, (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).2.2) := by
      simp only [xx, xi, hv, jv, Prod.mk.injEq]
      refine ⟨vN, funext dN, vh, ?_, ?_, ?_, funext dY, ?_⟩
      · funext i j
        simp only [Ee, Eb, dV, dh, vh, zooms, zoom0]
        simp only [tV, short, gb, PiLp.smul_apply, smul_eq_mul, cz, Fin.cons_zero, Fin.cons_succ, Fin.sum_univ_three]
        field_simp; ring
      · funext m i j; rw [dh]; simp only [cz, Fin.cons_succ, zooms]; field_simp
      · simp only [short, pb, gb]; ring
      · funext i; simp only [short, pb, gb, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]
    rw [X]
    have q := body_n w H.nu H.kap H.mu (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).1 (fun i => ds i H.N (x0 + l • place ξ)) (fun i => D i.succ G.a ξ) (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).2.2.1
      (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).2.2.2.1 (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).2.2.2.2.1 (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).2.2.2.2.2.1
      (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).2.2.2.2.2.2.1 (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).2.2.2.2.2.2.2 (r / l)
    refine q.trans ?_
    have e : (∑ i, D i.succ G.a ξ * FF (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).2.2.1 (xi ((l, hv H (x0 + l • place ξ), jv G ξ), r)).2.2.2.2.1 i) = Phi2 ((l, hv H (x0 + l • place ξ), jv G ξ), r * l) := by
      simp only [Phi2, xi, hv, jv]
      refine Finset.sum_congr rfl fun i _ => ?_
      congr 2
      funext i m; ring
    rw [e]; rfl
  rw [bd]; unfold dn; ring
end
end LCC10
