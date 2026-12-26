import LCC10_S3
import LCC9_Keep
import LCC9_Wave
/-! S4: in a box, small and short ripples of any shape keep their energy and stay bounded. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube slab Fit keep pars carry_pos nb stiff_pos ratio inner_b)
variable {k : ℕ} {c : Par} {lam L : ℝ} {b : Space} {m : Fin k → ℝ} {G : Rip k} {J : Set ℝ} {e : Event}

/-! ### what the equations say of the swelling -/
lemma D3 (oJ : IsOpen J) {f : Event → ℝ} (h : ∀ e, e 0 ∈ J → ContDiffAt ℝ ∞ f e) (he : e 0 ∈ J) (a d g : Fin 4) : D a (D d (D g f)) e = D a (D g (D d f)) e ∧ D a (D d (D g f)) e = D d (D a (D g f)) e :=
  ⟨D_near ((slab oJ).mem_nhds he |> fun n => by filter_upwards [n] with z hz using D_comm (h z hz) d g) a, D_comm (D_cd' (h e he) g (by simp)) a d⟩
lemma near' (oJ : IsOpen J) {F F' : Event → ℝ} (h : ∀ e, e 0 ∈ J → F e = F' e) (he : e 0 ∈ J) (c : Fin 4) : D c F e = D c F' e := LCC9.near oJ h he c

section swelling
variable (oJ : IsOpen J) (S : Smooth J G) (O : Obeys c lam b m J G) (he : e 0 ∈ J)
lemma one_D {f : Event → ℝ} (h : ContDiffAt ℝ ∞ f e) (d : Fin 4) (i j : Fin 3) : HasD d (fun z => one i j (f z)) (one i j (D d f e)) e := by unfold one; split_ifs; exacts [HasD.of h, HasD.const 0]
include S O he in
lemma drift' (j : Fin 3) : ∑ i : Fin 3, D i.succ (fun z => rate G z i j) e = (1 + lam) * D j.succ (swell G) e := by
  have k := O.drift e he j
  have h : ∀ i : Fin 3, D i.succ (fun z => rate G z i j - one i j ((1 + lam) * swell G z)) e = D i.succ (fun z => rate G z i j) e - one i j ((1 + lam) * D i.succ (swell G) e) := fun i => by
    have q := (HasD.of (c := i.succ) (cr S he i j)).sub (one_D (f := fun z => (1 + lam) * swell G z) (contDiffAt_const.mul (csw S he)) i.succ i j)
    rw [q.v, ((HasD.of (c := i.succ) (csw S he)).cmul (1 + lam)).v]
  simp only [h, Finset.sum_sub_distrib] at k
  rw [sub_eq_zero.1 k]; simp [one]
include S O he in
lemma shape' (i j : Fin 3) : D 0 (fun z => rate G z i j) e = D i.succ (D j.succ G.a) e - one i j (lap G.a e) + one i j ((1 + lam) * D 0 (swell G) e) := by
  have k := O.shape e he i j
  have q := (HasD.of (c := 0) (cr S he i j)).sub (one_D (f := fun z => (1 + lam) * swell G z) (contDiffAt_const.mul (csw S he)) 0 i j)
  rw [q.v, ((HasD.of (c := 0) (csw S he)).cmul (1 + lam)).v] at k
  linarith
include S O he in
lemma swell_t : D 0 (swell G) e * (1 + 3 * lam / 2) = lap G.a e := by
  have t : D 0 (swell G) e = ∑ i, D 0 (fun z => rate G z i i) e := (HasD.sum Finset.univ fun i => HasD.of (cr S he i i)).v
  simp only [shape' S O he, one, ite_true] at t
  have l : lap G.a e = ∑ i : Fin 3, D i.succ (D i.succ G.a) e := rfl
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← l] at t
  simp at t; linarith
include oJ S he in
lemma lap_swell : lap (swell G) e = ∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D i.succ fun z => rate G z j j) e := by
  unfold LCC9.lap; refine Finset.sum_congr rfl fun i _ => ?_
  have q := near' oJ (F := D i.succ (swell G)) (F' := fun z => ∑ j, D i.succ (fun z => rate G z j j) z) (fun z hz => (HasD.sum Finset.univ fun j => HasD.of (cr S hz j j)).v) he i.succ
  refine q.trans ?_
  exact (HasD.sum Finset.univ fun j => HasD.of (D_cd' (cr S he j j) i.succ (by simp))).v
include oJ S O he in
lemma bent_t : D 0 (bent G) e = 2 * lam * lap (swell G) e := by
  have s := fun i j => fun (z : Event) (hz : z 0 ∈ J) => cS S hz i j
  have bb := fun i => fun (z : Event) (hz : z 0 ∈ J) => cB S hz i
  have rr := fun i j => fun (z : Event) (hz : z 0 ∈ J) => cr S hz i j
  -- the shape's own rate
  have T : ∀ i j, ∀ z : Event, z 0 ∈ J → D 0 (fun z => G.s z i j) z = 2 * rate G z i j + (D i.succ (fun z => G.b z j) z + D j.succ (fun z => G.b z i) z) := fun i j z _ => by unfold rate; ring
  have turn : ∀ i j a d, D 0 (D a (D d fun z => G.s z i j)) e = 2 * D a (D d fun z => rate G z i j) e + (D a (D d (D i.succ fun z => G.b z j)) e + D a (D d (D j.succ fun z => G.b z i)) e) := fun i j a d => by
    rw [(D3 oJ (s i j) he 0 a d).2, (D3 oJ (s i j) he a 0 d).1]
    rw [near' oJ (F' := fun z => 2 * D d (fun z => rate G z i j) z + (D d (D i.succ fun z => G.b z j) z + D d (D j.succ fun z => G.b z i) z)) (fun z hz => ?_) he a]
    · exact (((HasD.of (D_cd' (rr i j e he) d (by simp))).cmul 2).add ((HasD.of (D_cd' (D_cd' (bb j e he) i.succ (n := ∞) (by simp)) d (by simp))).add (HasD.of (D_cd' (D_cd' (bb i e he) j.succ (n := ∞) (by simp)) d (by simp))))).v
    · rw [near' oJ (T i j) hz d]
      exact (((HasD.of (rr i j z hz)).cmul 2).add ((HasD.of (D_cd' (bb j z hz) i.succ (by simp))).add (HasD.of (D_cd' (bb i z hz) j.succ (by simp))))).v
  have h0 : D 0 (bent G) e = ∑ i : Fin 3, ∑ j : Fin 3, (D 0 (D i.succ (D j.succ fun z => G.s z i j)) e - D 0 (D i.succ (D i.succ fun z => G.s z j j)) e) :=
    (HasD.sum Finset.univ fun i => HasD.sum Finset.univ fun j => (HasD.of (D_cd' (D_cd' (s i j e he) j.succ (n := ∞) (by simp)) i.succ (by simp))).sub (HasD.of (D_cd' (D_cd' (s j j e he) i.succ (n := ∞) (by simp)) i.succ (by simp)))).v
  simp only [turn] at h0
  -- the drift drops out
  have b1 : ∀ i j : Fin 3, D i.succ (D j.succ (D i.succ fun z => G.b z j)) e = D i.succ (D i.succ (D j.succ fun z => G.b z j)) e := fun i j => (D3 oJ (bb j) he _ _ _).1
  have b2 : ∀ i j : Fin 3, D i.succ (D j.succ (D j.succ fun z => G.b z i)) e = D j.succ (D j.succ (D i.succ fun z => G.b z i)) e := fun i j => by rw [(D3 oJ (bb i) he _ _ _).2, (D3 oJ (bb i) he _ _ _).1]
  -- the drift's equation
  have dr : ∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D j.succ fun z => rate G z i j) e = (1 + lam) * lap (swell G) e := by
    rw [Finset.sum_comm]
    unfold LCC9.lap; rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun j _ => ?_
    have q := near' oJ (F := fun z => ∑ i : Fin 3, D i.succ (fun z => rate G z i j) z) (F' := fun z => (1 + lam) * D j.succ (swell G) z) (fun z hz => drift' S O hz j) he j.succ
    rw [(HasD.sum Finset.univ fun i => HasD.of (D_cd' (rr i j e he) i.succ (by simp))).v, ((HasD.of (D_cd' (csw S he) j.succ (by simp))).cmul (1 + lam)).v] at q
    rw [← q]; exact Finset.sum_congr rfl fun i _ => D_comm (rr i j e he) _ _
  have ls := lap_swell oJ S he
  have s1 : ∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D j.succ (D i.succ fun z => G.b z j)) e = ∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D i.succ (D j.succ fun z => G.b z j)) e := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => b1 i j
  have s2 : ∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D j.succ (D j.succ fun z => G.b z i)) e = ∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D i.succ (D j.succ fun z => G.b z j)) e :=
    (Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => b2 i j).trans Finset.sum_comm
  have split : ∑ i : Fin 3, ∑ j : Fin 3, (2 * D i.succ (D j.succ fun z => rate G z i j) e + (D i.succ (D j.succ (D i.succ fun z => G.b z j)) e + D i.succ (D j.succ (D j.succ fun z => G.b z i)) e) - (2 * D i.succ (D i.succ fun z => rate G z j j) e + (D i.succ (D i.succ (D j.succ fun z => G.b z j)) e + D i.succ (D i.succ (D j.succ fun z => G.b z j)) e)))
      = 2 * (∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D j.succ fun z => rate G z i j) e) - 2 * (∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D i.succ fun z => rate G z j j) e) + (∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D j.succ (D i.succ fun z => G.b z j)) e + ∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D j.succ (D j.succ fun z => G.b z i)) e - 2 * ∑ i : Fin 3, ∑ j : Fin 3, D i.succ (D i.succ (D j.succ fun z => G.b z j)) e) := by
    simp only [Fin.sum_univ_three]; ring
  rw [h0, split, dr, ← ls, s1, s2]; ring
end swelling

/-! ### what is kept -/
/-- what changes only by slopes in space keeps its sum over the box -/
lemma conserve (hL : 0 < L) (hJ : IsOpen J) (hc : J.OrdConnected) {f : Event → ℝ} {F : Fin 3 → Event → ℝ} (hf : Fine J f) (gf : Glued L f) (hF : ∀ i, Fine J (F i)) (gF : ∀ i, Glued L (F i)) (h : ∀ e, e 0 ∈ J → D 0 f e = ∑ i : Fin 3, D i.succ (F i) e) :
    ∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, f (Fin.cons t x) = ∫ x in cube L, f (Fin.cons t' x) := by
  refine keep hL hJ hc (fun e he => (hf e he).of_le (by simp)) gf fun φ hφ => ?_
  have T : LCC9.Try J L fun e : Event => φ (e 0) := by simpa using hφ.cut (f := fun _ : Event => (1 : ℝ)) (fun _ _ => contDiffAt_const) fun _ _ => rfl
  have s0 := T.same hL hf gf 0
  have s1 := LCC9.Same.sum fun i : Fin 3 => T.same hL (hF i) (gF i) i.succ
  have d0 : ∀ e : Event, D 0 (fun e : Event => φ (e 0)) e = deriv φ (e 0) := fun e => LCC3.timeD ((hφ.1.differentiable (by simp) (e 0)).hasDerivAt)
  simp only [d0] at s0
  rw [s0.eq]
  have e1 : ∀ e : Event, φ (e 0) * -D 0 f e = ∑ i : Fin 3, φ (e 0) * -D i.succ (F i) e := fun e => by
    by_cases he : e 0 ∈ J
    · rw [h e he]; simp only [Fin.sum_univ_three]; ring
    · obtain ⟨_, a, b, hab, z⟩ := hφ
      simp [z _ fun k => he (hab k)]
  simp only [e1]
  rw [← s1.eq]; simp [timeline]

lemma gl_rate {G : Rip k} (F : Fits L G) (i j : Fin 3) : Glued L fun e => rate G e i j := fun e l => by
  have h1 := ((F.s.map fun v => v i j).D 0) e l
  have h2 := ((F.b.map fun v => v j).D i.succ) e l
  have h3 := ((F.b.map fun v => v i).D j.succ) e l
  show (_ - _ - _) / 2 = _; rw [h1, h2, h3]; rfl
lemma gl_swell {G : Rip k} (F : Fits L G) : Glued L (swell G) := fun e l => Finset.sum_congr rfl fun i _ => gl_rate F i i e l

/-- the flux's cost, by its parts -/
lemma toll_t (S : Smooth J G) (he : e 0 ∈ J) : D 0 (fun z => toll c b (G.p z)) e = ⟪(WithLp.toLp 2 fun i => D 0 (fun z => G.p z i) e : Space), pull c b (G.p e)⟫ := by
  have p := fun i => HasD.of (c := 0) (cP S he i)
  have e1 : (fun z => toll c b (G.p z)) = fun z => stiff c ‖b‖ / 2 * ((∑ i, dir b i * G.p z i) * ∑ i, dir b i * G.p z i) + ‖b‖ / carry c ‖b‖ / 2 * (∑ i, G.p z i * G.p z i - (∑ i, dir b i * G.p z i) * ∑ i, dir b i * G.p z i) := by
    funext z; unfold toll; rw [← vec_sum, dot3]; simp only [Fin.sum_univ_three]; ring
  have n := HasD.sum Finset.univ fun i => (p i).cmul (dir b i)
  rw [e1, (((hmul n n).cmul _).add (((HasD.sum Finset.univ fun i => hmul (p i) (p i)).sub (hmul n n)).cmul _)).v]
  unfold pull; simp only [inner_add_right, real_inner_smul_right, inner_sub_right]
  simp only [dot3, Fin.sum_univ_three]; ring

lemma store_kept (hL : 0 < L) (hJ : IsOpen J) (hc : J.OrdConnected) (S : Smooth J G) (F : Fits L G) (O : Obeys c lam b m J G) :
    ∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, store c lam b G (Fin.cons t x) = ∫ x in cube L, store c lam b G (Fin.cons t' x) := by
  set g := 2 * lam / (16 * Real.pi * c.G) with hg
  have pg : 16 * Real.pi * c.G ≠ 0 := by have := c.hG; have := Real.pi_pos; positivity
  have inn : ∀ v : Space, ∀ e, e 0 ∈ J → ContDiffAt ℝ ∞ (fun e => ⟪G.p e, v⟫) e := fun v e he => (S.p e he).inner ℝ contDiffAt_const
  have tl : Fine J fun e => toll c b (G.p e) := fun e he => (contDiffAt_const.mul ((inn (dir b) e he).pow 2)).add (contDiffAt_const.mul (((S.p e he).norm_sq ℝ).sub ((inn (dir b) e he).pow 2)))
  have sw := fun (e : Event) (he : e 0 ∈ J) => csw S he
  refine conserve (F := fun i e => D 0 (fun z => G.p z i) e * G.u e - g * (G.a e * D i.succ (swell G) e - swell G e * D i.succ G.a e)) hL hJ hc
    (fun e he => (tl e he).add (contDiffAt_const.mul ((sw e he).pow 2))) (fun e l => by unfold store; rw [F.p e l, gl_swell F e l])
    (fun i e he => ((D_cd' (cP S he i) 0 (by simp)).mul (S.u e he)).sub (contDiffAt_const.mul (((S.a e he).mul (D_cd' (sw e he) _ (by simp))).sub ((sw e he).mul (D_cd' (S.a e he) _ (by simp))))))
    (fun i e l => by simp only [((F.p.map fun v => v i).D 0) e l, F.u e l, F.a e l, (gl_swell F).D i.succ e l, gl_swell F e l, F.a.D i.succ e l]) fun e he => ?_
  -- left
  have l1 : D 0 (store c lam b G) e = ⟪(WithLp.toLp 2 fun i => D 0 (fun z => G.p z i) e : Space), pull c b (G.p e)⟫ + lam * (1 + 3 * lam / 2) / (16 * Real.pi * c.G) * (swell G e * D 0 (swell G) e + D 0 (swell G) e * swell G e) := by
    have q := (HasD.of (c := 0) (tl e he)).add ((hmul (HasD.of (c := 0) (sw e he)) (HasD.of (c := 0) (sw e he))).cmul (lam * (1 + 3 * lam / 2) / (16 * Real.pi * c.G)))
    have e1 : store c lam b G = fun z => toll c b (G.p z) + lam * (1 + 3 * lam / 2) / (16 * Real.pi * c.G) * (swell G z * swell G z) := by funext z; unfold store; rw [sq]
    rw [e1, q.v, toll_t S he]
  -- the push
  have pu : pull c b (G.p e) = grad G.u e - G.a e • b := by rw [O.push e he, pull]; abel
  -- the clock's equation in time
  have cl : ⟪(WithLp.toLp 2 fun i => D 0 (fun z => G.p z i) e : Space), b⟫ = g * lap (swell G) e := by
    have q := near' hJ (F := bent G) (F' := fun z => 16 * Real.pi * c.G * ∑ i, b i * G.p z i) (fun z hz => by rw [O.clock z hz, dot3]; congr 1; exact Finset.sum_congr rfl fun i _ => mul_comm _ _) he 0
    rw [bent_t hJ S O he, ((HasD.sum Finset.univ fun i => (HasD.of (c := 0) (cP S he i)).cmul (b i)).cmul _).v] at q
    rw [dot3, hg, div_mul_eq_mul_div, eq_div_iff pg]; simp only [Fin.sum_univ_three] at q ⊢; linear_combination (exp := 1) (-1) * q
  -- no charge moves
  have ch : ∑ i : Fin 3, D i.succ (D 0 fun z => G.p z i) e = 0 := by
    have q := near' hJ (F := spread G.p) (F' := fun _ => 0) (fun z hz => O.charge z hz) he 0
    rw [(HasD.const 0).v, show D 0 (spread G.p) e = _ from (HasD.sum Finset.univ fun i : Fin 3 => HasD.of (D_cd' (cP S he i) i.succ (by simp))).v] at q
    rw [← q]; exact Finset.sum_congr rfl fun i _ => D_comm (cP S he i) _ _
  have r : ∀ i : Fin 3, D i.succ (fun e => D 0 (fun z => G.p z i) e * G.u e - g * (G.a e * D i.succ (swell G) e - swell G e * D i.succ G.a e)) e
      = (D 0 (fun z => G.p z i) e * D i.succ G.u e + D i.succ (D 0 fun z => G.p z i) e * G.u e) - g * ((G.a e * D i.succ (D i.succ (swell G)) e + D i.succ G.a e * D i.succ (swell G) e) - (swell G e * D i.succ (D i.succ G.a) e + D i.succ (swell G) e * D i.succ G.a e)) := fun i =>
    ((hmul (HasD.of (D_cd' (cP S he i) 0 (by simp))) (HasD.of (S.u e he))).sub (((hmul (HasD.of (S.a e he)) (HasD.of (D_cd' (sw e he) i.succ (by simp)))).sub (hmul (HasD.of (sw e he)) (HasD.of (D_cd' (S.a e he) i.succ (by simp))))).cmul g)).v
  rw [l1, pu, inner_sub_right, real_inner_smul_right, cl]
  simp only [r]
  have gu : ⟪(WithLp.toLp 2 fun i => D 0 (fun z => G.p z i) e : Space), grad G.u e⟫ = ∑ i : Fin 3, D 0 (fun z => G.p z i) e * D i.succ G.u e := dot3 _ _
  rw [gu]
  have st := swell_t S O he
  have la : lap G.a e = ∑ i : Fin 3, D i.succ (D i.succ G.a) e := rfl
  have ls : lap (swell G) e = ∑ i : Fin 3, D i.succ (D i.succ (swell G)) e := rfl
  rw [la] at st; rw [ls]
  have gg : lam * (1 + 3 * lam / 2) / (16 * Real.pi * c.G) = g * (1 + 3 * lam / 2) / 2 := by rw [hg]; ring
  rw [gg]
  simp only [Fin.sum_univ_three] at st ch ⊢
  linear_combination (exp := 1) g * swell G e * st - G.u e * ch

/-! ### all six parts together -/
/-- the same place at the time t -/
def frz (t : ℝ) (e : Event) : Event := Fin.cons t fun i => e i.succ
lemma frz_cd (t : ℝ) : ContDiff ℝ ∞ (frz t) := contDiff_pi.2 fun c => by
  refine Fin.cases ?_ (fun i => ?_) c
  · simp only [frz, Fin.cons_zero]; fun_prop
  · simp only [frz, Fin.cons_succ]; fun_prop
lemma frz_0 (t : ℝ) (f : Event → ℝ) (e : Event) : D 0 (fun z => f (frz t z)) e = 0 := dD_const _ (fun z s => by congr 1; funext c; refine Fin.cases ?_ (fun i => ?_) c <;> simp [frz, Fin.succ_ne_zero]) e
lemma frz_i {t : ℝ} {f : Event → ℝ} (h : DifferentiableAt ℝ f (frz t e)) (i : Fin 3) : HasD i.succ (fun z => f (frz t z)) (D i.succ f (frz t e)) e := by
  have l : HasFDerivAt (frz t) (ContinuousLinearMap.pi (Fin.cons (0 : Event →L[ℝ] ℝ) fun i : Fin 3 => ContinuousLinearMap.proj i.succ)) e := hasFDerivAt_pi'' fun c => by
    refine Fin.cases ?_ (fun j => ?_) c
    · exact (hasFDerivAt_const t e).congr_fderiv (by ext v; simp)
    · exact ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) j.succ).hasFDerivAt (x := e)).congr_fderiv (by ext v; simp)
  have k := h.hasFDerivAt.comp e l
  refine ⟨k.differentiableAt, ?_⟩
  change fderiv ℝ (f ∘ frz t) e _ = _
  rw [k.fderiv, ContinuousLinearMap.comp_apply]; unfold D; congr 1
  funext c; refine Fin.cases ?_ (fun j => ?_) c
  · simp [Fin.succ_ne_zero]
  · simp
lemma frz_glue {t : ℝ} {E : Type*} {f : Event → E} (h : Glued L f) : Glued L fun z => f (frz t z) := fun e i => by
  have : frz t (e + L • Pi.single i.succ 1) = frz t e + L • Pi.single i.succ 1 := by funext c; refine Fin.cases ?_ (fun j => ?_) c <;> simp [frz]
  simp only [this, h _ i]

lemma six_kept (hL : 0 < L) (hJ : IsOpen J) (hc : J.OrdConnected) (S : Smooth J G) (F : Fits L G) (O : Obeys c lam b m J G) :
    ∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, ∑ i, ∑ j, (rate G (Fin.cons t x) i j - rate G (Fin.cons t' x) i j) ^ 2 = (1 + 2 * lam + 3 * lam ^ 2 / 2) * ∫ x in cube L, (swell G (Fin.cons t x) - swell G (Fin.cons t' x)) ^ 2 := fun t ht t' ht' => by
  set C := 1 + 2 * lam + 3 * lam ^ 2 / 2 with hC
  let K : Fin 3 → Fin 3 → Event → ℝ := fun i j e => rate G e i j - rate G (frz t' e) i j
  let θ : Event → ℝ := fun e => swell G e - swell G (frz t' e)
  have inJ : ∀ e, (frz t' e) 0 ∈ J := fun _ => ht'
  have cf : ∀ {f : Event → ℝ}, Fine J f → ∀ e, ContDiffAt ℝ ∞ (fun z => f (frz t' z)) e := fun {f} h e => ContDiffAt.comp (g := f) (f := frz t') e (h _ (inJ e)) (frz_cd t').contDiffAt
  have fr := fun i j (e : Event) (he : e 0 ∈ J) => cr S he i j
  have fs := fun (e : Event) (he : e 0 ∈ J) => csw S he
  have cK : ∀ i j, Fine J (K i j) := fun i j e he => (fr i j e he).sub (cf (fr i j) e)
  have cθ : Fine J θ := fun e he => (fs e he).sub (cf fs e)
  have gK : ∀ i j, Glued L (K i j) := fun i j e l => congrArg₂ (· - ·) (gl_rate F i j e l) (frz_glue (gl_rate F i j) e l)
  have gθ : Glued L θ := fun e l => congrArg₂ (· - ·) (gl_swell F e l) (frz_glue (gl_swell F) e l)
  have K0 : ∀ i j e, e 0 ∈ J → D 0 (K i j) e = D 0 (fun z => rate G z i j) e := fun i j e he => by
    have := ((HasD.of (c := 0) (fr i j e he)).sub (HasD.of (c := 0) (cf (fr i j) e))).v; rw [frz_0 t' (fun z => rate G z i j) e, sub_zero] at this; exact this
  have θ0 : ∀ e, e 0 ∈ J → D 0 θ e = D 0 (swell G) e := fun e he => by
    have := ((HasD.of (c := 0) (fs e he)).sub (HasD.of (c := 0) (cf fs e))).v; rw [frz_0 t' (swell G) e, sub_zero] at this; exact this
  have Ks : ∀ j e, e 0 ∈ J → ∑ i : Fin 3, D i.succ (K i j) e = (1 + lam) * D j.succ θ e := fun j e he => by
    have k1 : ∀ i : Fin 3, D i.succ (K i j) e = D i.succ (fun z => rate G z i j) e - D i.succ (fun z => rate G z i j) (frz t' e) := fun i => ((HasD.of (fr i j e he)).sub (frz_i ((fr i j _ (inJ e)).differentiableAt (by simp)) i)).v
    have k2 : D j.succ θ e = D j.succ (swell G) e - D j.succ (swell G) (frz t' e) := ((HasD.of (fs e he)).sub (frz_i ((fs _ (inJ e)).differentiableAt (by simp)) j)).v
    simp only [k1, Finset.sum_sub_distrib]; rw [drift' S O he j, drift' S O (inJ e) j, k2]; ring
  have tr : ∀ e, ∑ i, K i i e = θ e := fun e => by simp only [K, θ, Finset.sum_sub_distrib]; rfl
  have cn := conserve (f := fun e => ∑ i, ∑ j, K i j e ^ 2 - C * θ e ^ 2) (F := fun i e => 2 * ∑ j : Fin 3, K i j e * D j.succ G.a e - 2 * (1 + lam) * (θ e * D i.succ G.a e)) hL hJ hc
    (fun e he => (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (cK i j e he).pow 2).sub (contDiffAt_const.mul ((cθ e he).pow 2))) (fun e l => by simp only [gK _ _ e l, gθ e l])
    (fun i e he => (contDiffAt_const.mul (ContDiffAt.sum fun j _ => (cK i j e he).mul (D_cd' (S.a e he) _ (by simp)))).sub (contDiffAt_const.mul ((cθ e he).mul (D_cd' (S.a e he) _ (by simp)))))
    (fun i e l => by simp only [gK _ _ e l, gθ e l, (F.a.D _) e l]) (fun e he => by
      have e1 : (fun e => ∑ i, ∑ j, K i j e ^ 2 - C * θ e ^ 2) = fun e => ∑ i, ∑ j, K i j e * K i j e - C * (θ e * θ e) := by funext z; simp only [sq]
      have l1 := ((HasD.sum Finset.univ fun i => HasD.sum Finset.univ fun j => hmul (HasD.of (c := 0) (cK i j e he)) (HasD.of (c := 0) (cK i j e he))).sub ((hmul (HasD.of (c := 0) (cθ e he)) (HasD.of (c := 0) (cθ e he))).cmul C)).v
      have r : ∀ i : Fin 3, D i.succ (fun e => 2 * ∑ j : Fin 3, K i j e * D j.succ G.a e - 2 * (1 + lam) * (θ e * D i.succ G.a e)) e
          = 2 * ∑ j : Fin 3, (K i j e * D i.succ (D j.succ G.a) e + D i.succ (K i j) e * D j.succ G.a e) - 2 * (1 + lam) * (θ e * D i.succ (D i.succ G.a) e + D i.succ θ e * D i.succ G.a e) := fun i =>
        (((HasD.sum Finset.univ fun j => hmul (HasD.of (cK i j e he)) (HasD.of (D_cd' (S.a e he) j.succ (by simp)))).cmul 2).sub ((hmul (HasD.of (cθ e he)) (HasD.of (D_cd' (S.a e he) i.succ (by simp)))).cmul (2 * (1 + lam)))).v
      rw [e1, l1]; simp only [r, K0 _ _ e he, θ0 e he, shape' S O he]
      have st := swell_t S O he
      have la : lap G.a e = ∑ i : Fin 3, D i.succ (D i.succ G.a) e := rfl
      have k0 := Ks 0 e he; have k1 := Ks 1 e he; have k2 := Ks 2 e he
      have t := tr e
      rw [la] at st ⊢
      set τ := D 0 (swell G) e
      simp [Fin.sum_univ_three, one] at st k0 k1 k2 t ⊢
      rw [← t, hC]
      clear l1 r e1 cK cθ gK gθ K0 θ0 Ks tr
      clear_value K θ τ
      linear_combination (exp := 1) (-2 * D 1 G.a e) * k0 - 2 * D 2 G.a e * k1 - 2 * D 3 G.a e * k2 - (K 0 0 e + K 1 1 e + K 2 2 e) * (2 * lam) * st) t ht t' ht'
  have fz : ∀ x : Fin 3 → ℝ, ∀ s, frz t' (Fin.cons s x) = Fin.cons t' x := fun x s => by funext c; refine Fin.cases ?_ (fun j => ?_) c <;> simp [frz]
  simp only [K, θ, fz, sub_self] at cn
  simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, Finset.sum_const_zero, mul_zero, sub_zero, integral_zero] at cn
  have co : ∀ {f : Event → ℝ}, Fine J f → ∀ s ∈ J, ContinuousOn (fun x => f (Fin.cons s x)) (cube L) := fun {f} h s hs => LCC9.cube_cont (fun e he => (h e he).continuousAt) hs
  have i1 : IntegrableOn (fun x : Fin 3 → ℝ => ∑ i, ∑ j, (rate G (Fin.cons t x) i j - rate G (Fin.cons t' x) i j) ^ 2) (cube L) :=
    (continuousOn_finset_sum _ fun i _ => continuousOn_finset_sum _ fun j _ => ((co (fr i j) t ht).sub (co (fr i j) t' ht')).pow 2).integrableOn_compact (LCC9.cube_compact L)
  have i2 : IntegrableOn (fun x : Fin 3 → ℝ => (swell G (Fin.cons t x) - swell G (Fin.cons t' x)) ^ 2) (cube L) := (((co fs t ht).sub (co fs t' ht')).pow 2).integrableOn_compact (LCC9.cube_compact L)
  rw [integral_sub i1 (i2.const_mul C), integral_const_mul] at cn
  exact sub_eq_zero.1 cn

lemma toll_low (hb : b ≠ 0) (p : Space) : ‖b‖ / carry c ‖b‖ / 2 * ‖p‖ ^ 2 ≤ toll c b p := by
  have := ratio c (nb hb); unfold toll; nlinarith [sq_nonneg ⟪p, dir b⟫]

theorem s4 : S4 := fun k c lam L b m J G _ hl hL hb hJ hc S F O => by
  have a := store_kept hL hJ hc S F O
  have r0 : 0 < ‖b‖ / carry c ‖b‖ := div_pos (nb hb) (carry_pos c (nb hb))
  refine ⟨a, ⟨r0, fun e => toll_low hb _⟩, fun t ht t' ht' => ?_, six_kept hL hJ hc S F O⟩
  rw [← a t ht t' ht']
  have co : ∀ {f : Event → ℝ}, (∀ e, e 0 ∈ J → ContinuousAt f e) → ContinuousOn (fun x => f (Fin.cons t x)) (cube L) := fun {f} h => LCC9.cube_cont h ht
  have cp : ∀ e, e 0 ∈ J → ContinuousAt G.p e := fun e he => (S.p e he).continuousAt
  have cs : ∀ e, e 0 ∈ J → ContinuousAt (swell G) e := fun e he => (csw S he).continuousAt
  have i1 := ((co (f := fun e => ‖G.p e‖ ^ 2) fun e he => (cp e he).norm.pow 2).integrableOn_compact (μ := volume) (LCC9.cube_compact L)).const_mul (‖b‖ / carry c ‖b‖ / 2)
  have i2 := ((co (f := fun e => swell G e ^ 2) fun e he => (cs e he).pow 2).integrableOn_compact (μ := volume) (LCC9.cube_compact L)).const_mul (lam * (1 + 3 * lam / 2) / (16 * Real.pi * c.G))
  have i3 := (co (f := store c lam b G) fun e he => by
    have n : ContinuousAt (fun e => ⟪G.p e, dir b⟫) e := (cp e he).inner continuousAt_const
    exact ((continuousAt_const.mul (n.pow 2)).add (continuousAt_const.mul (((cp e he).norm.pow 2).sub (n.pow 2)))).add (continuousAt_const.mul ((cs e he).pow 2))).integrableOn_compact (μ := volume) (LCC9.cube_compact L)
  rw [← integral_const_mul, ← integral_const_mul, ← integral_add i1 i2]
  exact setIntegral_mono_on (i1.add i2) i3 (LCC9.cube_compact L).measurableSet fun x _ => add_le_add (toll_low hb _) le_rfl
end LCC10
