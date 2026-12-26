import LCC11_Statement
import LCC10_S4
/-! S4 and S5: in a box nothing is left but how fast the slices bend, and that passes as light does. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm phase spread grad lap Glued Fine cube slab nb stiff_pos carry_pos cube_compact cube_cont cube_ok cube_zero fD fLap gLap fSp gSp gGrad)
open LCC10

/-! ### fields in a box, at one time -/
section box
variable {L : ℝ} {J : Set ℝ} {f : Event → ℝ} {t : ℝ}
lemma tails (e : Event) : (Fin.cons (e 0) fun i : Fin 3 => e i.succ : Event) = e := Fin.cons_self_tail e

/-- what flows out of the box flows in again -/
lemma cube_div (hL : 0 < L) (hJ : IsOpen J) (hc : J.OrdConnected) {F : Fin 3 → Event → ℝ} (hF : ∀ i, Fine J (F i)) (gF : ∀ i, Glued L (F i)) (ht : t ∈ J) :
    ∫ x in cube L, ∑ i : Fin 3, D i.succ (F i) (Fin.cons t x) = 0 := by
  have dv : Fine J fun e => ∑ i : Fin 3, D i.succ (F i) e := fun e he => ContDiffAt.sum fun i _ => D_cd' (hF i e he) _ (by simp)
  have gv : Glued L fun e => ∑ i : Fin 3, D i.succ (F i) e := fun e l => Finset.sum_congr rfl fun i _ => (gF i).D i.succ e l
  have T : ∀ e : Event, HasD 0 (fun z : Event => z 0) 1 e := fun e => ⟨by fun_prop, LCC3.timeD (φ := fun s => s) (hasDerivAt_id _)⟩
  have t0 : ∀ e, e 0 ∈ J → D 0 (fun e => ∑ i : Fin 3, D i.succ (F i) e) e = ∑ i : Fin 3, D i.succ (D 0 (F i)) e := fun e he => by
    rw [(HasD.sum Finset.univ fun i : Fin 3 => HasD.of (c := 0) (D_cd' (hF i e he) i.succ (by simp))).v]
    exact Finset.sum_congr rfl fun i _ => D_comm (hF i e he) _ _
  have a := conserve hL hJ hc dv gv (fun i => fD (hF i) 0) (fun i => (gF i).D 0) t0
  have b := conserve (f := fun e => e 0 * ∑ i : Fin 3, D i.succ (F i) e) (F := fun i e => F i e + e 0 * D 0 (F i) e) hL hJ hc (fun e he => (contDiffAt_apply _ _ _ _).mul (dv e he)) (fun e l => by
      have q := gv e l; simp only at q ⊢; rw [q]; simp [(Fin.succ_ne_zero l).symm])
    (fun i e he => (hF i e he).add ((contDiffAt_apply _ _ _ _).mul (fD (hF i) 0 e he))) (fun i e l => by simp only [gF i e l, (gF i).D 0 e l]; simp [(Fin.succ_ne_zero l).symm]) fun e he => by
      rw [(hmul (T e) (HasD.of (dv e he))).v, t0 e he, one_mul, Finset.mul_sum]
      have x : ∀ i : Fin 3, HasD i.succ (fun z : Event => z 0) 0 e := fun i => ⟨by fun_prop, by
        have : HasFDerivAt (fun z : Event => z 0) (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0) e := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt
        unfold D; rw [this.fderiv]; simp [(Fin.succ_ne_zero i).symm]⟩
      rw [add_comm, ← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun i _ => ?_
      rw [((HasD.of (hF i e he)).add (hmul (x i) (HasD.of (fD (hF i) 0 e he)))).v]; ring
  obtain ⟨δ, d0, hδ⟩ := Metric.isOpen_iff.1 hJ t ht
  have t' : t + δ / 2 ∈ J := hδ (by rw [Metric.mem_ball, Real.dist_eq, add_sub_cancel_left, abs_of_pos (half_pos d0)]; exact half_lt_self d0)
  have b' := b t ht _ t'
  simp only [Fin.cons_zero, integral_const_mul] at b'
  have a' := a t ht _ t'
  rw [← a'] at b'
  have : δ / 2 * ∫ x in cube L, ∑ i : Fin 3, D i.succ (F i) (Fin.cons t x) = 0 := by linarith
  exact (mul_eq_zero.1 this).resolve_left (by linarith)

/-- a sum of what is never below zero, if it is zero -/
lemma all_zero (hL : 0 < L) (hf : Fine J f) (gf : Glued L f) (h0 : ∀ e, 0 ≤ f e) (ht : t ∈ J) (z : ∫ x in cube L, f (Fin.cons t x) = 0) : ∀ e, e 0 = t → f e = 0 := by
  have k := cube_zero hL (cube_cont (fun e he => (hf e he).continuousAt) ht) (fun x _ => h0 _) z
  refine gf.all hL fun e he e0 => ?_
  have := k (fun i => e i.succ) ⟨fun i => (he i).1, fun i => (he i).2⟩
  rw [← e0, tails] at this; exact this

/-- no slopes along the slice: one number on it -/
lemma slice_const (hf : Fine J f) (ht : t ∈ J) (z : ∀ e, e 0 = t → ∀ i : Fin 3, D i.succ f e = 0) {e e' : Event} (he : e 0 = t) (he' : e' 0 = t) : f e = f e' := by
  have c : ∀ x : Fin 3 → ℝ, HasFDerivAt (fun x : Fin 3 → ℝ => f (Fin.cons t x)) (0 : (Fin 3 → ℝ) →L[ℝ] ℝ) x := fun x => by
    have l : HasFDerivAt (fun x : Fin 3 → ℝ => (Fin.cons t x : Event)) (ContinuousLinearMap.pi (Fin.cons (0 : (Fin 3 → ℝ) →L[ℝ] ℝ) fun i : Fin 3 => ContinuousLinearMap.proj i)) x := hasFDerivAt_pi'' fun c => by
      refine Fin.cases ?_ (fun j => ?_) c
      · exact (hasFDerivAt_const t x).congr_fderiv (by ext v; simp)
      · exact ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j).hasFDerivAt (x := x)).congr_fderiv (by ext v; simp)
    have k := ((hf (Fin.cons t x) ht).differentiableAt (by simp)).hasFDerivAt.comp x l
    refine k.congr_fderiv (ContinuousLinearMap.coe_injective ((Pi.basisFun ℝ (Fin 3)).ext fun i => ?_))
    have := z (Fin.cons t x) rfl i
    unfold D at this
    simp only [Pi.basisFun_apply, ContinuousLinearMap.coe_coe, ContinuousLinearMap.comp_apply, ContinuousLinearMap.zero_apply]
    rw [← this]; congr 1; funext c; refine Fin.cases ?_ (fun j => ?_) c
    · simp [(Fin.succ_ne_zero i).symm]
    · simp [Pi.single_apply]
  have k := is_const_of_fderiv_eq_zero (𝕜 := ℝ) (fun x => (c x).differentiableAt) (fun x => (c x).fderiv) (fun i => e i.succ) fun i => e' i.succ
  have k1 : f (Fin.cons t fun i => e i.succ) = f (Fin.cons t fun i => e' i.succ) := k
  have a := tails e; have a' := tails e'; rw [he] at a; rw [he'] at a'
  rwa [a, a'] at k1

/-- no change in time: the same for ever -/
lemma time_const (hJ : IsOpen J) (hc : J.OrdConnected) (hf : Fine J f) (z : ∀ e, e 0 ∈ J → D 0 f e = 0) {t t' : ℝ} (ht : t ∈ J) (ht' : t' ∈ J) (x : Fin 3 → ℝ) : f (Fin.cons t x) = f (Fin.cons t' x) := by
  have d : ∀ s ∈ J, HasDerivWithinAt (fun s => f (Fin.cons s x)) 0 J s := fun s hs => by
    have l : HasDerivAt (fun s : ℝ => (Fin.cons s x : Event)) (Pi.single 0 1) s := hasDerivAt_pi.2 fun c => by
      refine Fin.cases ?_ (fun i => ?_) c
      · simp only [Fin.cons_zero, Pi.single_eq_same]; exact hasDerivAt_id s
      · simpa [Fin.succ_ne_zero] using hasDerivAt_const s (x i)
    have k := ((hf (Fin.cons s x) hs).differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt s l
    exact (k.congr_deriv (z _ hs)).hasDerivWithinAt
  exact (hc.convex.is_const_of_fderivWithin_eq_zero (𝕜 := ℝ) (f := fun s => f (Fin.cons s x)) (fun s hs => (d s hs).differentiableWithinAt)
    (fun s hs => by have := (d s hs).hasFDerivWithinAt.fderivWithin (hJ.uniqueDiffWithinAt hs); rw [this]; ext; simp) ht' ht).symm ▸ rfl

/-- what is even but for flowing is even -/
lemma flat_lap (hL : 0 < L) (hJ : IsOpen J) (hc : J.OrdConnected) (hf : Fine J f) (gf : Glued L f) (ht : t ∈ J) {γ : ℝ} (z : ∀ e, e 0 = t → lap f e = γ) : ∀ e, e 0 = t → ∀ i : Fin 3, D i.succ f e = 0 := by
  have m : (0 : ℝ) < volume.real (cube L) := by
    have : volume (cube L) = ENNReal.ofReal L ^ 3 := by rw [cube, Real.volume_Icc_pi]; simp
    rw [Measure.real, this, ENNReal.toReal_pow, ENNReal.toReal_ofReal hL.le]; positivity
  have a := cube_div hL hJ hc (F := fun i => D i.succ f) (fun i => fD hf _) (fun i => gf.D _) ht
  have a' : ∫ x in cube L, γ = 0 := by rw [← a]; exact setIntegral_congr_fun (cube_compact L).measurableSet fun x _ => (z (Fin.cons t x) rfl).symm
  have g0 : γ = 0 := by rw [setIntegral_const, smul_eq_mul] at a'; exact (mul_eq_zero.1 a').resolve_left m.ne'
  subst g0
  have b := cube_div hL hJ hc (F := fun i e => f e * D i.succ f e) (fun i e he => (hf e he).mul (fD hf _ e he)) (fun i e l => by simp only [gf e l, gf.D i.succ e l]) ht
  have b' : ∫ x in cube L, ∑ i : Fin 3, D i.succ f (Fin.cons t x) ^ 2 = 0 := by
    rw [← b]; refine setIntegral_congr_fun (cube_compact L).measurableSet fun x _ => ?_
    have he : (Fin.cons t x : Event) 0 ∈ J := ht
    have k := z (Fin.cons t x) rfl
    simp only [fun i : Fin 3 => (hmul (HasD.of (c := i.succ) (hf _ he)) (HasD.of (fD hf i.succ _ he))).v]
    rw [Finset.sum_add_distrib, ← Finset.mul_sum, show ∑ i : Fin 3, D i.succ (D i.succ f) (Fin.cons t x) = 0 from k, mul_zero, zero_add]
    exact Finset.sum_congr rfl fun i _ => sq _
  have k := all_zero (f := fun e => ∑ i : Fin 3, D i.succ f e ^ 2) hL (fun e he => ContDiffAt.sum fun i _ => (fD hf _ e he).pow 2) (fun e l => Finset.sum_congr rfl fun i _ => by rw [gf.D i.succ e l]) (fun e => Finset.sum_nonneg fun i _ => sq_nonneg _) ht b'
  exact fun e he i => pow_eq_zero_iff (two_ne_zero) |>.1 ((Finset.sum_eq_zero_iff_of_nonneg fun i _ => sq_nonneg _).1 (k e he) i (Finset.mem_univ _))
/-- and with nothing in the mean it is nothing -/
lemma flat_zero (hL : 0 < L) (hJ : IsOpen J) (hc : J.OrdConnected) (hf : Fine J f) (gf : Glued L f) (ht : t ∈ J) {γ : ℝ} (z : ∀ e, e 0 = t → lap f e = γ) (n : ∫ x in cube L, f (Fin.cons t x) = 0) : ∀ e, e 0 = t → f e = 0 := fun e he => by
  have m : (0 : ℝ) < volume.real (cube L) := by
    have : volume (cube L) = ENNReal.ofReal L ^ 3 := by rw [cube, Real.volume_Icc_pi]; simp
    rw [Measure.real, this, ENNReal.toReal_pow, ENNReal.toReal_ofReal hL.le]; positivity
  have k : ∫ x in cube L, f e = 0 := by rw [← n]; exact setIntegral_congr_fun (cube_compact L).measurableSet fun x _ => slice_const hf ht (flat_lap hL hJ hc hf gf ht z) he rfl
  rw [setIntegral_const, smul_eq_mul] at k; exact (mul_eq_zero.1 k).resolve_left m.ne'
end box

/-! ### the parts of a ripple -/
variable {k : ℕ} {c : Par} {o f L : ℝ} {b : Space} {k0 : Shape} {m : Fin k → ℝ} {v : Fin k → Space} {G X : Rip k} {J : Set ℝ} {C : Set Event} {e : Event}
lemma cS (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => G.s z i j) e := contDiffAt_pi.1 (contDiffAt_pi.1 (S.s e he) i) j
lemma cB (S : Smooth J G) (he : e 0 ∈ J) (i : Fin 3) : ContDiffAt ℝ ∞ (fun z => G.b z i) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.b e he) i
lemma cL (S : Smooth J G) (he : e 0 ∈ J) (i : Fin 3) : ContDiffAt ℝ ∞ (fun z => G.l z i) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.l e he) i
lemma cP (S : Smooth J G) (he : e 0 ∈ J) (i : Fin 3) : ContDiffAt ℝ ∞ (fun z => G.p z i) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.p e he) i
lemma cX (S : Smooth J G) (he : e 0 ∈ J) (j : Fin k) (i : Fin 3) : ContDiffAt ℝ ∞ (fun z => G.x j z i) e := (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.x j e he) i
lemma cr (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => rate G z i j) e :=
  (((D_cd' (cS S he i j) 0 (by simp)).sub (D_cd' (cB S he j) i.succ (by simp))).sub (D_cd' (cB S he i) j.succ (by simp))).div_const 2
lemma ct (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => tied f k0 G z i j) e :=
  ((cr S he i j).sub (one_cd (fSp S.l e he) i j)).sub ((contDiffAt_const.mul (S.a e he)).mul contDiffAt_const)
lemma ctt (S : Smooth J G) (he : e 0 ∈ J) : ContDiffAt ℝ ∞ (fun z => ∑ n, tied f k0 G z n n) e := ContDiffAt.sum fun n _ => ct S he n n
lemma cf (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ ∞ (fun z => firm f k0 G z i j) e := (ct S he i j).sub (one_cd (ctt S he) i j)
lemma cbt (S : Smooth J G) (he : e 0 ∈ J) : ContDiffAt ℝ ∞ (bent G) e := ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (D_cd' (D_cd' (cS S he i j) j.succ (by simp)) i.succ (by simp)).sub (D_cd' (D_cd' (cS S he j j) i.succ (by simp)) i.succ (by simp))
lemma firm_D (S : Smooth J G) (he : e 0 ∈ J) (d : Fin 4) (i j : Fin 3) : D d (fun z => firm f k0 G z i j) e = D d (fun z => tied f k0 G z i j) e - one i j (D d (fun z => ∑ n, tied f k0 G z n n) e) :=
  ((HasD.of (ct S he i j)).sub (one_D (ctt S he) d i j)).v
lemma rate_sym (S : Smooth J G) (e : Event) (i j : Fin 3) : rate G e i j = rate G e j i := by
  unfold rate; rw [show (fun z => G.s z i j) = fun z => G.s z j i from funext fun z => S.sym z i j]; ring

lemma gl_rate (F : Fits L J G) (i j : Fin 3) : Glued L fun e => rate G e i j := fun e l => by
  have h1 := ((F.s.map fun v => v i j).D 0) e l
  have h2 := ((F.b.map fun v => v j).D i.succ) e l
  have h3 := ((F.b.map fun v => v i).D j.succ) e l
  show (_ - _ - _) / 2 = _; rw [h1, h2, h3]; rfl

/-! ### curvature -/
lemma tr_ricci (S : Smooth J G) (he : e 0 ∈ J) : ∑ i, ricci G e i i = bent G e := by
  have c := fun i n : Fin 3 => D_comm (cS S he i n) n.succ i.succ
  unfold ricci bent
  simp only [Fin.sum_univ_three]
  linear_combination (exp := 1) c 0 1 + c 0 2 + c 1 0 + c 1 2 + c 2 0 + c 2 1

lemma turn (oJ : IsOpen J) (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) (a d : Fin 4) :
    D 0 (D a (D d fun z => G.s z i j)) e = 2 * D a (D d fun z => rate G z i j) e + (D a (D d (D i.succ fun z => G.b z j)) e + D a (D d (D j.succ fun z => G.b z i)) e) := by
  have s := fun (z : Event) (hz : z 0 ∈ J) => cS S hz i j
  have bb := fun i => fun (z : Event) (hz : z 0 ∈ J) => cB S hz i
  have rr := fun (z : Event) (hz : z 0 ∈ J) => cr S hz i j
  have T : ∀ z : Event, z 0 ∈ J → D 0 (fun z => G.s z i j) z = 2 * rate G z i j + (D i.succ (fun z => G.b z j) z + D j.succ (fun z => G.b z i) z) := fun z _ => by unfold rate; ring
  rw [(D3 oJ s he 0 a d).2, (D3 oJ s he a 0 d).1]
  rw [near' oJ (F' := fun z => 2 * D d (fun z => rate G z i j) z + (D d (D i.succ fun z => G.b z j) z + D d (D j.succ fun z => G.b z i) z)) (fun z hz => ?_) he a]
  · exact (((HasD.of (D_cd' (rr e he) d (by simp))).cmul 2).add ((HasD.of (D_cd' (D_cd' (bb j e he) i.succ (n := ∞) (by simp)) d (by simp))).add (HasD.of (D_cd' (D_cd' (bb i e he) j.succ (n := ∞) (by simp)) d (by simp))))).v
  · rw [near' oJ T hz d]
    exact (((HasD.of (rr z hz)).cmul 2).add ((HasD.of (D_cd' (bb j z hz) i.succ (by simp))).add (HasD.of (D_cd' (bb i z hz) j.succ (by simp))))).v
/-- the drift is a name: curvature changes by how fast the slices bend alone -/
lemma ricci_t (oJ : IsOpen J) (S : Smooth J G) (he : e 0 ∈ J) (i j : Fin 3) :
    D 0 (fun z => ricci G z i j) e = ∑ n : Fin 3, (D n.succ (D i.succ fun z => rate G z j n) e + D n.succ (D j.succ fun z => rate G z i n) e - D n.succ (D n.succ fun z => rate G z i j) e - D i.succ (D j.succ fun z => rate G z n n) e) := by
  have dd := fun (i j : Fin 3) (a d : Fin 4) => HasD.of (c := 0) (D_cd' (D_cd' (cS S he i j) d (n := ∞) (by simp)) a (n := ∞) (by simp))
  have h : D 0 (fun z => ricci G z i j) e = (∑ n : Fin 3, (D 0 (D n.succ (D i.succ fun z => G.s z j n)) e + D 0 (D n.succ (D j.succ fun z => G.s z i n)) e - D 0 (D n.succ (D n.succ fun z => G.s z i j)) e - D 0 (D i.succ (D j.succ fun z => G.s z n n)) e)) / 2 := by
    have k := (HasD.sum Finset.univ fun n : Fin 3 => (((dd j n n.succ i.succ).add (dd i n n.succ j.succ)).sub (dd i j n.succ n.succ)).sub (dd n n i.succ j.succ)).cmul (1 / 2)
    rw [show (fun z => ricci G z i j) = fun z => 1 / 2 * ∑ n : Fin 3, (D n.succ (D i.succ fun z => G.s z j n) z + D n.succ (D j.succ fun z => G.s z i n) z - D n.succ (D n.succ fun z => G.s z i j) z - D i.succ (D j.succ fun z => G.s z n n) z) from funext fun z => by unfold ricci; ring, k.v]; ring
  rw [h, Finset.sum_div]; refine Finset.sum_congr rfl fun n _ => ?_
  rw [turn oJ S he, turn oJ S he, turn oJ S he, turn oJ S he]
  have bb := fun i => fun (z : Event) (hz : z 0 ∈ J) => cB S hz i
  have a1 := D3 oJ (bb n) he n.succ i.succ j.succ
  have a2 := (D3 oJ (bb n) he i.succ n.succ j.succ).1
  have a3 := (D3 oJ (bb j) he n.succ i.succ n.succ).1
  have a4 := (D3 oJ (bb i) he n.succ j.succ n.succ).1
  linear_combination (exp := 1) (-1 / 2) * a1.1 + a1.2 + a2 + 1 / 2 * a3 + 1 / 2 * a4

/-! ### what the equations say, for every ripple -/
section told
variable (hof : o * f = 0) (oJ : IsOpen J) (S : Smooth J G) (O : Obeys c o f b k0 m v J G) (he : e 0 ∈ J)
include hof O he in
lemma o2_bent : o ^ 2 * bent G e = 0 := by rw [O.clock e he]; linear_combination (exp := 1) o * (2 * bar k0 (tied f k0 G e) + 16 * Real.pi * c.G * (⟪G.p e, b⟫ + ∑ j, m j * ⟪v j, thrust (v j) (drag f v G j e)⟫)) * hof
include hof S O he in
/-- the expansion's change is the spreading of the clock's slope -/
lemma swell_t : D 0 (fun z => ∑ n, tied f k0 G z n n) e = lap G.a e := by
  have t := Finset.sum_congr (s₁ := Finset.univ) rfl fun (i : Fin 3) _ => O.shape e he i i
  simp only [firm_D S he, one, ite_true] at t
  have s : D 0 (fun z => ∑ n, tied f k0 G z n n) e = ∑ n, D 0 (fun z => tied f k0 G z n n) e := (HasD.sum Finset.univ fun n => HasD.of (ct S he n n)).v
  have l : ∑ i : Fin 3, D i.succ (D i.succ G.a) e = lap G.a e := rfl
  have r := tr_ricci S he; have z := o2_bent hof O he
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← s, l, ← Finset.mul_sum, Finset.sum_sub_distrib, r] at t
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at t
  norm_num at t
  linear_combination (exp := 1) (-1 / 2) * t - 1 / 4 * z
include hof oJ S O he in
lemma lap_even (i : Fin 3) : D i.succ (lap G.a) e = 0 := by
  rw [near' oJ (F' := D 0 fun z => ∑ n, tied f k0 G z n n) (fun z hz => (swell_t hof S O hz).symm) he, ← D_comm (ctt S he) 0 i.succ,
    near' oJ (F' := fun _ => 0) (fun z hz => O.even z hz i) he, (HasD.const 0).v]
end told

lemma toll_pull (c : Par) (b p : Space) : ⟪p, pull c b p⟫ = 2 * toll c b p := by
  unfold pull toll; simp only [inner_add_right, real_inner_smul_right, inner_sub_right, real_inner_self_eq_norm_sq]; ring

/-- the law of the thrust can be read back -/
lemma thrust_zero {v u : Space} (hv : ‖v‖ < 1) (h : thrust v u = 0) : u = 0 := by
  have q : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]
  have r : 0 < √(1 - ‖v‖ ^ 2) ^ 3 := by have := Real.sqrt_pos.2 q; positivity
  have h1 := (smul_eq_zero.1 h).resolve_left (inv_ne_zero r.ne')
  have h2 : ⟪v, u⟫ = 0 := by
    have := congrArg (fun z => ⟪v, z⟫) h1
    simp only [inner_add_right, real_inner_smul_right, real_inner_self_eq_norm_sq, inner_zero_right] at this; linarith
  rw [h2, zero_smul, add_zero] at h1
  exact (smul_eq_zero.1 h1).resolve_left q.ne'
lemma thrust_i (v u : Space) (i : Fin 3) : thrust v u i = (√(1 - ‖v‖ ^ 2) ^ 3)⁻¹ * ((1 - ‖v‖ ^ 2) * u i + (∑ n, v n * u n) * v i) := by
  unfold thrust; rw [dot3]; simp only [PiLp.smul_apply, PiLp.add_apply, smul_eq_mul]

/-! ### in a box -/
section inbox
variable (hof : o * f = 0) (hL : 0 < L) (hv : ∀ j, ‖v j‖ < 1) (oJ : IsOpen J) (hc : J.OrdConnected) (S : Smooth J G) (F : Fits L J G) (O : Obeys c o f b k0 m v J G)
include hof hL oJ hc S F O
/-- the clock's rate has no ripple -/
lemma a_zero : ∀ e, e 0 ∈ J → G.a e = 0 := fun e he =>
  flat_zero hL oJ hc S.a F.a he (γ := lap G.a e) (fun z hz => slice_const (fLap S.a) he (fun z hz i => lap_even hof oJ S O (by rw [hz]; exact he) i) hz rfl) (F.pace _ he) e rfl
lemma D_a (he : e 0 ∈ J) (d : Fin 4) : D d G.a e = 0 := (near' oJ (F' := fun _ => 0) (a_zero hof hL oJ hc S F O) he d).trans (HasD.const 0).v
lemma DD_a (he : e 0 ∈ J) (i j : Fin 4) : D i (D j G.a) e = 0 := (near' oJ (F' := fun _ => 0) (fun z hz => D_a hof hL oJ hc S F O hz j) he i).trans (HasD.const 0).v
lemma lap_a (he : e 0 ∈ J) : lap G.a e = 0 := Finset.sum_eq_zero fun i _ => DD_a hof hL oJ hc S F O he _ _
/-- the flux has none, where there is a push -/
lemma p_zero (hD : c.D0 < 1) (hb : b ≠ 0) : ∀ e, e 0 ∈ J → G.p e = 0 := fun e he => by
  have r0 : 0 < ‖b‖ / carry c ‖b‖ := div_pos (nb hb) (carry_pos c (nb hb))
  have cd := cube_div hL oJ hc (F := fun i z => G.p z i * G.u z) (fun i z hz => (cP S hz i).mul (S.u z hz)) (fun i z l => by simp only [F.p z l, F.u z l]) he
  have tl : Fine J fun e => toll c b (G.p e) := fun e he => (contDiffAt_const.mul (((S.p e he).inner ℝ contDiffAt_const).pow 2)).add (contDiffAt_const.mul (((S.p e he).norm_sq ℝ).sub (((S.p e he).inner ℝ contDiffAt_const).pow 2)))
  have z : ∫ x in cube L, 2 * toll c b (G.p (Fin.cons (e 0) x)) = 0 := by
    rw [← cd]; refine setIntegral_congr_fun (cube_compact L).measurableSet fun x _ => ?_
    have hx : (Fin.cons (e 0) x : Event) 0 ∈ J := he
    simp only [fun i : Fin 3 => (hmul (HasD.of (c := i.succ) (cP S hx i)) (HasD.of (S.u _ hx))).v, ← toll_pull]
    have g : pull c b (G.p (Fin.cons (e 0) x)) = grad G.u (Fin.cons (e 0) x) := by rw [O.push _ hx, a_zero hof hL oJ hc S F O _ hx]; unfold pull; module
    have ch : ∑ i : Fin 3, D i.succ (fun z => G.p z i) (Fin.cons (e 0) x) = 0 := O.charge _ hx
    rw [g, Finset.sum_add_distrib, ← Finset.sum_mul, ch, zero_mul, add_zero, dot3]; rfl
  have k := all_zero (f := fun e => 2 * toll c b (G.p e)) hL (fun e he => contDiffAt_const.mul (tl e he)) (fun e l => by simp only [F.p e l]) (fun z => mul_nonneg zero_le_two ((by positivity : 0 ≤ ‖b‖ / carry c ‖b‖ / 2 * ‖G.p z‖ ^ 2).trans (toll_low (c := c) hb (G.p z)))) he z e rfl
  have lo := toll_low (c := c) hb (G.p e)
  have : ‖G.p e‖ ^ 2 = 0 := le_antisymm (by by_contra h; push Not at h; have h3 := mul_pos (half_pos r0) h; have k' : 2 * toll c b (G.p e) = 0 := k; linarith) (sq_nonneg _)
  exact norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 this)
lemma pb_zero (hD : c.D0 < 1) (he : e 0 ∈ J) : ⟪G.p e, b⟫ = 0 := by
  by_cases hb : b = 0
  · rw [hb, inner_zero_right]
  · rw [p_zero hof hL oJ hc S F O hD hb e he, inner_zero_left]
/-- the push's slope has none -/
lemma u_zero (hD : c.D0 < 1) (he : e 0 ∈ J) : grad G.u e = 0 := by
  rw [O.push e he, a_zero hof hL oJ hc S F O e he]
  by_cases hb : b = 0
  · subst hb; simp [LCC9.dir]
  · rw [p_zero hof hL oJ hc S F O hD hb e he]; simp
lemma tied_t (he : e 0 ∈ J) (i j : Fin 3) : D 0 (fun z => tied f k0 G z i j) e = -(o ^ 2 * ricci G e i j) := by
  have s := O.shape e he i j
  rw [firm_D S he, swell_t hof S O he, lap_a hof hL oJ hc S F O he, DD_a hof hL oJ hc S F O he] at s
  have z := o2_bent hof O he
  unfold one at s; split_ifs at s
  · linear_combination (exp := 1) s + 1 / 2 * z
  · linear_combination (exp := 1) s
lemma drag_t (he : e 0 ∈ J) (j : Fin k) (i : Fin 3) : D 0 (fun z => drag f v G j z i) e = D 0 (D 0 fun z => G.x j z i) e :=
  near' oJ (F := fun z => drag f v G j z i) (F' := D 0 fun z => G.x j z i) (fun z hz => by simp [drag, a_zero hof hL oJ hc S F O z hz]) he 0
/-- the helper's spreading has none -/
lemma l_zero (hD : c.D0 < 1) : ∀ e, e 0 ∈ J → spread G.l e = 0 := fun e he => by
  have rt : ∀ z : Event, z 0 ∈ J → ∀ i j, tied f k0 G z i j = rate G z i j - one i j (spread G.l z) := fun z hz i j => by simp only [tied, a_zero hof hL oJ hc S F O z hz]; ring
  have sp := fun (z : Event) (hz : z 0 ∈ J) => fSp S.l z hz
  have ev : ∀ z : Event, z 0 ∈ J → ∀ i : Fin 3, ∑ n, D i.succ (fun z => rate G z n n) z = 3 * D i.succ (spread G.l) z := fun z hz i => by
    have k := O.even z hz i
    rw [near' oJ (F' := fun z => ∑ n, (rate G z n n - one n n (spread G.l z))) (fun z hz => Finset.sum_congr rfl fun n _ => rt z hz n n) hz, (HasD.sum Finset.univ fun n => (HasD.of (cr S hz n n)).sub (one_D (sp z hz) i.succ n n)).v] at k
    simp only [Fin.sum_univ_three, one, ite_true] at k ⊢; linarith
  have dr : ∀ z : Event, z 0 ∈ J → ∀ j : Fin 3, ∑ i : Fin 3, D i.succ (fun z => rate G z i j) z = D j.succ (spread G.l) z := fun z hz j => by
    have k := O.drift z hz j
    simp only [firm_D S hz, O.even z hz, show ∀ i, one i j (0 : ℝ) = 0 from fun i => by unfold one; split_ifs <;> rfl, sub_zero] at k
    have q : ∀ i : Fin 3, D i.succ (fun z => tied f k0 G z i j) z = D i.succ (fun z => rate G z i j) z - one i j (D i.succ (spread G.l) z) := fun i => by
      rw [near' oJ (F' := fun z => rate G z i j - one i j (spread G.l z)) (fun z hz => rt z hz i j) hz]; exact ((HasD.of (cr S hz i j)).sub (one_D (sp z hz) i.succ i j)).v
    simp only [q, Finset.sum_sub_distrib] at k; rw [sub_eq_zero.1 k]; simp [one]
  -- the curvature's change
  have b0 : ∀ z : Event, z 0 ∈ J → D 0 (bent G) z = 0 := fun z hz => by
    have cl := near' oJ (F := bent G) (F' := fun z => f * (2 * bar k0 (tied f k0 G z) + 16 * Real.pi * c.G * ∑ j, m j * ⟪v j, thrust (v j) (drag f v G j z)⟫)) (fun z hz => by rw [O.clock z hz, pb_zero hof hL oJ hc S F O hD hz, zero_add]) hz 0
    rw [cl]
    by_cases hf : f = 0
    · subst hf; simp only [zero_mul]; exact (HasD.const 0).v
    · have o0 : o = 0 := (mul_eq_zero.1 hof).resolve_right hf
      have t0 : ∀ i j, D 0 (fun z => tied f k0 G z i j) z = 0 := fun i j => by rw [tied_t hof hL oJ hc S F O hz, o0]; ring
      have cth : ∀ j i, ContDiffAt ℝ ∞ (fun z => thrust (v j) (drag f v G j z) i) z := fun j i => by
        have dg : ∀ n, ContDiffAt ℝ ∞ (fun z => drag f v G j z n) z := fun n => (D_cd' (cX S hz j n) 0 (by simp)).sub ((contDiffAt_const.mul (S.a z hz)).mul contDiffAt_const)
        simp only [thrust_i]
        exact contDiffAt_const.mul ((contDiffAt_const.mul (dg i)).add ((ContDiffAt.sum fun n _ => contDiffAt_const.mul (dg n)).mul contDiffAt_const))
      have e1 : (fun z => f * (2 * bar k0 (tied f k0 G z) + 16 * Real.pi * c.G * ∑ j, m j * ⟪v j, thrust (v j) (drag f v G j z)⟫))
          = fun z => f * (2 * (∑ i, ∑ j, k0 i j * tied f k0 G z i j - (∑ i, k0 i i) * ∑ i, tied f k0 G z i i) + 16 * Real.pi * c.G * ∑ j, m j * ∑ i, v j i * thrust (v j) (drag f v G j z) i) := by
        funext z; simp only [bar, dot3]
      have k := (((((HasD.sum Finset.univ fun i => HasD.sum Finset.univ fun j => (HasD.of (c := 0) (ct (f := f) (k0 := k0) S hz i j)).cmul (k0 i j)).sub ((HasD.sum Finset.univ fun i => HasD.of (c := 0) (ct (f := f) (k0 := k0) S hz i i)).cmul (∑ i, k0 i i))).cmul 2).add
        ((HasD.sum Finset.univ fun j => (HasD.sum Finset.univ fun i => (HasD.of (c := 0) (cth j i)).cmul (v j i)).cmul (m j)).cmul (16 * Real.pi * c.G))).cmul f).v
      rw [e1, k]
      have mt : ∑ j, m j * ∑ i, v j i * D 0 (fun z => thrust (v j) (drag f v G j z) i) z = 0 := Finset.sum_eq_zero fun j _ => by
        rw [Finset.mul_sum]; exact Finset.sum_eq_zero fun i _ => by linear_combination (exp := 1) v j i * O.matter z hz j i
      rw [mt]; simp [t0]
  have b1 : ∀ z : Event, z 0 ∈ J → D 0 (bent G) z = -(4 * lap (spread G.l) z) := fun z hz => by
    have q := near' oJ (F := bent G) (F' := fun z => ∑ i, ricci G z i i) (fun z hz => (tr_ricci S hz).symm) hz 0
    have cri : ∀ i, ContDiffAt ℝ ∞ (fun z => ricci G z i i) z := fun i => (ContDiffAt.sum fun n _ => (((D_cd' (D_cd' (cS S hz i n) _ (by simp)) _ (by simp)).add (D_cd' (D_cd' (cS S hz i n) _ (by simp)) _ (by simp))).sub (D_cd' (D_cd' (cS S hz i i) _ (by simp)) _ (by simp))).sub (D_cd' (D_cd' (cS S hz n n) _ (by simp)) _ (by simp))).div_const 2
    rw [q, (HasD.sum Finset.univ fun i => HasD.of (cri i)).v]
    simp only [ricci_t oJ S hz]
    have d1 : ∀ i : Fin 3, ∑ n : Fin 3, D n.succ (D i.succ fun z => rate G z i n) z = D i.succ (D i.succ (spread G.l)) z := fun i => by
      rw [← near' oJ (fun z hz => dr z hz i) hz, (HasD.sum Finset.univ fun n : Fin 3 => HasD.of (D_cd' (cr S hz n i) n.succ (by simp))).v]
      refine Finset.sum_congr rfl fun n _ => ?_
      rw [D_comm (cr S hz i n) n.succ i.succ, show (fun z => rate G z i n) = fun z => rate G z n i from funext fun z => rate_sym S z i n]
    have d2 : ∀ i : Fin 3, ∑ n, D i.succ (D i.succ fun z => rate G z n n) z = 3 * D i.succ (D i.succ (spread G.l)) z := fun i => by
      have k := near' oJ (fun z hz => ev z hz i) hz i.succ
      rw [(HasD.sum Finset.univ fun n => HasD.of (D_cd' (cr S hz n n) i.succ (by simp))).v, ((HasD.of (D_cd' (sp z hz) i.succ (by simp))).cmul 3).v] at k; exact k
    have la : lap (spread G.l) z = ∑ i : Fin 3, D i.succ (D i.succ (spread G.l)) z := rfl
    rw [la]
    have a0 := d1 0; have a1 := d1 1; have a2 := d1 2; have c0 := d2 0; have c1 := d2 1; have c2 := d2 2
    simp only [Fin.sum_univ_three] at a0 a1 a2 c0 c1 c2 ⊢
    linear_combination (exp := 1) 2 * a0 + 2 * a1 + 2 * a2 - 2 * c0 - 2 * c1 - 2 * c2
  exact flat_zero hL oJ hc (fSp S.l) (gSp F.l) he (γ := 0) (fun z hz => by have hz : z 0 ∈ J := by rw [hz]; exact he
                                                                           have := b1 z hz; rw [b0 z hz] at this; linarith)
    (cube_div hL oJ hc (F := fun i z => G.l z i) (fun i z hz => cL S hz i) (fun i z l => by simp only [F.l z l]) he) e rfl
/-- what is left -/
lemma tied_rate (hD : c.D0 < 1) (he : e 0 ∈ J) (i j : Fin 3) : tied f k0 G e i j = rate G e i j := by
  simp only [tied, a_zero hof hL oJ hc S F O e he, l_zero hof hL oJ hc S F O hD e he, one]; split_ifs <;> ring
lemma rate_t (hD : c.D0 < 1) (he : e 0 ∈ J) (i j : Fin 3) : D 0 (fun z => rate G z i j) e = -(o ^ 2 * ricci G e i j) := by
  rw [← tied_t hof hL oJ hc S F O he i j]; exact near' oJ (fun z hz => (tied_rate hof hL oJ hc S F O hD hz i j).symm) he 0
lemma rate_tr (hD : c.D0 < 1) (he : e 0 ∈ J) (n : Fin 4) : D n (fun z => ∑ i, rate G z i i) e = 0 := by
  rw [near' oJ (F' := fun z => ∑ i, tied f k0 G z i i) (fun z hz => Finset.sum_congr rfl fun i _ => (tied_rate hof hL oJ hc S F O hD hz i i).symm) he]
  refine Fin.cases ?_ (fun i => ?_) n
  · rw [swell_t hof S O he, lap_a hof hL oJ hc S F O he]
  · exact O.even e he i
lemma rate_div (hD : c.D0 < 1) (he : e 0 ∈ J) (j : Fin 3) : ∑ i : Fin 3, D i.succ (fun z => rate G z i j) e = 0 := by
  have k := O.drift e he j
  simp only [firm_D S he, O.even e he, show ∀ i, one i j (0 : ℝ) = 0 from fun i => by unfold one; split_ifs <;> rfl, sub_zero] at k
  rw [← k]; exact Finset.sum_congr rfl fun i _ => near' oJ (fun z hz => (tied_rate hof hL oJ hc S F O hD hz i j).symm) he _
/-- it passes as light does -/
lemma rate_wave (hD : c.D0 < 1) (he : e 0 ∈ J) (i j : Fin 3) : D 0 (D 0 fun z => rate G z i j) e = o ^ 2 * lap (fun z => rate G z i j) e := by
  have cri : ContDiffAt ℝ ∞ (fun z => ricci G z i j) e := (ContDiffAt.sum fun n _ => (((D_cd' (D_cd' (cS S he j n) _ (by simp)) _ (by simp)).add (D_cd' (D_cd' (cS S he i n) _ (by simp)) _ (by simp))).sub (D_cd' (D_cd' (cS S he i j) _ (by simp)) _ (by simp))).sub (D_cd' (D_cd' (cS S he n n) _ (by simp)) _ (by simp))).div_const 2
  rw [near' oJ (F' := fun z => -(o ^ 2 * ricci G z i j)) (fun z hz => rate_t hof hL oJ hc S F O hD hz i j) he, ((HasD.of cri).cmul (o ^ 2)).neg.v, ricci_t oJ S he]
  have d1 : ∀ i j : Fin 3, ∑ n : Fin 3, D n.succ (D i.succ fun z => rate G z j n) e = 0 := fun i j => by
    have k := near' oJ (F' := fun _ => 0) (fun z hz => rate_div hof hL oJ hc S F O hD hz j) he i.succ
    rw [(HasD.sum Finset.univ fun n : Fin 3 => HasD.of (D_cd' (cr S he n j) n.succ (by simp))).v, (HasD.const 0).v] at k
    rw [← k]; refine Finset.sum_congr rfl fun n _ => ?_
    rw [D_comm (cr S he j n) n.succ i.succ, show (fun z => rate G z j n) = fun z => rate G z n j from funext fun z => rate_sym S z j n]
  have d2 : ∑ n, D i.succ (D j.succ fun z => rate G z n n) e = 0 := by
    have k := near' oJ (F' := fun _ => 0) (fun z hz => rate_tr hof hL oJ hc S F O hD hz j.succ) he i.succ
    rw [(HasD.const 0).v] at k
    rw [near' oJ (F' := fun z => ∑ n, D j.succ (fun z => rate G z n n) z) (fun z hz => (HasD.sum Finset.univ fun n => HasD.of (cr S hz n n)).v) he, (HasD.sum Finset.univ fun n => HasD.of (D_cd' (cr S he n n) j.succ (by simp))).v] at k
    exact k
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, Finset.sum_add_distrib, d1 i j, d1 j i, d2]
  have la : lap (fun z => rate G z i j) e = ∑ n : Fin 3, D n.succ (D n.succ fun z => rate G z i j) e := rfl
  rw [la]; ring
include hv in
lemma matter_free (he : e 0 ∈ J) {j : Fin k} (hm : m j ≠ 0) (i : Fin 3) : D 0 (D 0 fun z => G.x j z i) e = 0 := by
  have dg : ∀ n, ContDiffAt ℝ ∞ (fun z => drag f v G j z n) e := fun n => (D_cd' (cX S he j n) 0 (by simp)).sub ((contDiffAt_const.mul (S.a e he)).mul contDiffAt_const)
  have t : thrust (v j) (WithLp.toLp 2 fun i => D 0 (D 0 fun z => G.x j z i) e) = 0 := by
    ext i
    have k := (mul_eq_zero.1 (O.matter e he j i)).resolve_left hm
    rw [show (fun z => thrust (v j) (drag f v G j z) i) = fun z => (√(1 - ‖v j‖ ^ 2) ^ 3)⁻¹ * ((1 - ‖v j‖ ^ 2) * drag f v G j z i + (∑ n, v j n * drag f v G j z n) * v j i) from funext fun z => thrust_i _ _ _,
      ((((HasD.of (c := 0) (dg i)).cmul _).add (hmul (HasD.sum Finset.univ fun n => (HasD.of (c := 0) (dg n)).cmul (v j n)) (HasD.const (v j i)))).cmul _).v] at k
    simp only [drag_t hof hL oJ hc S F O he, mul_zero, zero_add] at k
    rw [thrust_i]; exact k
  have := congrArg (fun z : Space => z i) (thrust_zero (hv j) t); simpa using this
end inbox

theorem s4 : S4 := fun k c o f L b k0 m v J G hD _ _ hof hL hv oJ hc S F O e he =>
  ⟨⟨a_zero hof hL oJ hc S F O e he, l_zero hof hL oJ hc S F O hD e he, u_zero hof hL oJ hc S F O hD he, fun hb => p_zero hof hL oJ hc S F O hD hb e he⟩,
    ⟨fun j => rate_div hof hL oJ hc S F O hD he j, fun n => rate_tr hof hL oJ hc S F O hD he n⟩, fun j hm i => matter_free hof hL hv oJ hc S F O he hm i⟩

/-! ### a part of the bending, kept and fixed by its start -/
section one
variable {w : Event → ℝ}
lemma sum_kept (hL : 0 < L) (oJ : IsOpen J) (hc : J.OrdConnected) (hw : Fine J w) (gw : Glued L w) (H : ∀ e, e 0 ∈ J → D 0 (D 0 w) e = o ^ 2 * lap w e) :
    ∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, (D 0 w (Fin.cons t x) ^ 2 + o ^ 2 * ‖grad w (Fin.cons t x)‖ ^ 2) = ∫ x in cube L, (D 0 w (Fin.cons t' x) ^ 2 + o ^ 2 * ‖grad w (Fin.cons t' x)‖ ^ 2) := by
  have g2 : ∀ e, ‖grad w e‖ ^ 2 = ∑ i : Fin 3, D i.succ w e ^ 2 := fun e => (vec_sum _).symm
  simp only [g2]
  refine conserve (f := fun e => D 0 w e ^ 2 + o ^ 2 * ∑ i : Fin 3, D i.succ w e ^ 2) (F := fun i e => 2 * o ^ 2 * (D 0 w e * D i.succ w e)) hL oJ hc
    (fun e he => ((fD hw 0 e he).pow 2).add (contDiffAt_const.mul (ContDiffAt.sum fun i _ => (fD hw _ e he).pow 2))) (fun e l => by simp only [gw.D _ e l])
    (fun i e he => contDiffAt_const.mul ((fD hw 0 e he).mul (fD hw _ e he))) (fun i e l => by simp only [gw.D _ e l]) fun e he => ?_
  have h := H e he
  have la : lap w e = ∑ n : Fin 3, D n.succ (D n.succ w) e := rfl
  have q := fun (a c : Fin 4) => HasD.of (c := a) (fD hw c e he)
  have e1 : (fun e => D 0 w e ^ 2 + o ^ 2 * ∑ i : Fin 3, D i.succ w e ^ 2) = fun e => D 0 w e * D 0 w e + o ^ 2 * ∑ i : Fin 3, D i.succ w e * D i.succ w e := by funext z; simp only [sq]
  rw [e1, ((hmul (q 0 0) (q 0 0)).add ((HasD.sum Finset.univ fun i : Fin 3 => hmul (q 0 i.succ) (q 0 i.succ)).cmul (o ^ 2))).v]
  simp only [fun i : Fin 3 => ((hmul (q i.succ 0) (q i.succ i.succ)).cmul (2 * o ^ 2)).v, fun i : Fin 3 => D_comm (hw e he) 0 i.succ]
  rw [la] at h; simp only [Fin.sum_univ_three] at h ⊢
  linear_combination (exp := 1) 2 * D 0 w e * h
/-- zero along the slice: no slopes along it -/
lemma slope_zero {t : ℝ} (hw : Fine J w) (ht : t ∈ J) (z : ∀ e, e 0 = t → w e = 0) (he : e 0 = t) (i : Fin 3) : D i.succ w e = 0 := by
  have d := (hw e (by rw [he]; exact ht)).differentiableAt (by simp)
  have l : HasDerivAt (fun s : ℝ => e + s • (Pi.single i.succ 1 : Event)) (Pi.single i.succ 1) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single i.succ 1 : Event)).const_add e
  have k := HasFDerivAt.comp_hasDerivAt (0 : ℝ) (f := fun s : ℝ => e + s • (Pi.single i.succ 1 : Event)) (by simpa using d.hasFDerivAt) l
  have c : (w ∘ fun s : ℝ => e + s • (Pi.single i.succ 1 : Event)) = fun _ => 0 := funext fun s => z _ (by simp [he, (Fin.succ_ne_zero i).symm])
  rw [c] at k; exact k.unique (hasDerivAt_const _ _)
lemma fixed (hL : 0 < L) (oJ : IsOpen J) (hc : J.OrdConnected) (hw : Fine J w) (gw : Glued L w) (H : ∀ e, e 0 ∈ J → D 0 (D 0 w) e = o ^ 2 * lap w e) {t : ℝ} (ht : t ∈ J)
    (z : ∀ e, e 0 = t → w e = 0 ∧ D 0 w e = 0) : ∀ e, e 0 ∈ J → w e = 0 := by
  have E : ∀ t' ∈ J, ∀ e, e 0 = t' → D 0 w e = 0 := fun t' ht' => by
    have k := sum_kept hL oJ hc hw gw H t' ht' t ht
    have r : ∫ x in cube L, (D 0 w (Fin.cons t x) ^ 2 + o ^ 2 * ‖grad w (Fin.cons t x)‖ ^ 2) = 0 := by
      refine (setIntegral_congr_fun (g := fun _ => 0) (cube_compact L).measurableSet fun x _ => ?_).trans (by simp)
      have g : grad w (Fin.cons t x) = 0 := by ext i; exact slope_zero hw ht (fun e he => (z e he).1) rfl i
      simp only [(z (Fin.cons t x) rfl).2, g]; simp
    rw [r] at k
    have q := all_zero (f := fun e => D 0 w e ^ 2 + o ^ 2 * ‖grad w e‖ ^ 2) hL (fun e he => ((fD hw 0 e he).pow 2).add (contDiffAt_const.mul (by
        have : (fun e => ‖grad w e‖ ^ 2) = fun e => ∑ i : Fin 3, D i.succ w e ^ 2 := funext fun e => (vec_sum _).symm
        rw [this]; exact ContDiffAt.sum fun i _ => (fD hw _ e he).pow 2))) (fun e l => by simp only [gw.D 0 e l, gGrad gw e l]) (fun e => by positivity) ht' k
    intro e he
    have := q e he
    have p1 : 0 ≤ o ^ 2 * ‖grad w e‖ ^ 2 := by positivity
    exact pow_eq_zero_iff two_ne_zero |>.1 (le_antisymm (by have q0 : D 0 w e ^ 2 + o ^ 2 * ‖grad w e‖ ^ 2 = 0 := this; linarith) (sq_nonneg _))
  intro e he
  have := time_const oJ hc hw (fun e he => E _ he e rfl) he ht fun i => e i.succ
  rw [tails] at this; rw [this]; exact (z _ rfl).1
end one

theorem s5 : S5 := fun k c o f L b k0 m v J G hD _ _ hof hL hv oJ hc S F O => by
  have cc : ∀ i j, Fine J fun z => rate G z i j := fun i j e he => cr S he i j
  refine ⟨fun e he i j => rate_wave hof hL oJ hc S F O hD he i j, fun e he i j => by rw [rate_t hof hL oJ hc S F O hD he]; ring,
    fun t ht t' ht' i j => sum_kept hL oJ hc (cc i j) (gl_rate F i j) (fun e he => rate_wave hof hL oJ hc S F O hD he i j) t ht t' ht', fun G' S' F' O' t ht h e he i j => ?_⟩
  have cc' : ∀ i j, Fine J fun z => rate G' z i j := fun i j e he => cr S' he i j
  have d1 : ∀ z, z 0 ∈ J → ∀ c, D c (fun z => rate G' z i j - rate G z i j) z = D c (fun z => rate G' z i j) z - D c (fun z => rate G z i j) z := fun z hz c => ((HasD.of (cc' i j z hz)).sub (HasD.of (cc i j z hz))).v
  have d2 : ∀ z, z 0 ∈ J → ∀ c, D c (D c fun z => rate G' z i j - rate G z i j) z = D c (D c fun z => rate G' z i j) z - D c (D c fun z => rate G z i j) z := fun z hz c => by
    rw [near' oJ (fun z hz => d1 z hz c) hz]; exact ((HasD.of (fD (cc' i j) c z hz)).sub (HasD.of (fD (cc i j) c z hz))).v
  have q := fixed (o := o) (w := fun z => rate G' z i j - rate G z i j) hL oJ hc (fun z hz => (cc' i j z hz).sub (cc i j z hz)) (fun z l => congrArg₂ (· - ·) (gl_rate F' i j z l) (gl_rate F i j z l)) (fun z hz => by
    have la : ∀ w : Event → ℝ, lap w z = ∑ n : Fin 3, D n.succ (D n.succ w) z := fun _ => rfl
    rw [d2 z hz, rate_wave hof hL oJ hc S' F' O' hD hz, rate_wave hof hL oJ hc S F O hD hz, la, la, la]; simp only [d2 z hz, Finset.sum_sub_distrib]; ring) ht (fun z hz => by
    obtain ⟨a, b⟩ := h z hz i j
    exact ⟨sub_eq_zero.2 a, by rw [d1 z (by rw [hz]; exact ht), b, sub_self]⟩) e he
  exact sub_eq_zero.1 q
end LCC11
