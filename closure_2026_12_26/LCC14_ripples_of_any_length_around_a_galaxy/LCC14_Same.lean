import LCC14_Grow
/-! S4: two ripples around one weak galaxy that agree at one moment in the shape and its pace, and in where matter is and how fast it moves, agree always. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G G' H H' X : Rip k} {h : Space → ℝ} {ep lam t : ℝ} {x : Space} {e : Event}

/-! ### the difference of two ripples obeys the same laws -/
lemma two_off {C : Set Event} (cC : IsCompact C) (z : ∀ e, e ∉ C → X.a e = 0 ∧ X.d e = 0 ∧ X.s e = 0 ∧ X.b e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0) (he : e ∉ C) : two c K S G X e = 0 := by
  have o : ∀ᶠ z in 𝓝 e, z ∉ C := cC.isClosed.isOpen_compl.mem_nhds he
  have D0 : ∀ {F : Event → ℝ}, (∀ e ∉ C, F e = 0) → ∀ c, D c F e = 0 := fun h c => by rw [D_near (F := fun _ => 0) (o.mono h) c]; exact (HasD.const 0).v
  obtain ⟨a, d, s, b, l, u, p, x⟩ := z e he
  have j0 : jt X e = 0 := by
    refine Prod.ext (Prod.ext a (Prod.ext d (Prod.ext s (Prod.ext b (Prod.ext p (funext x)))))) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
    · funext i; exact D0 (fun e he => (z e he).1) _
    · funext i; exact D0 (fun e he => (z e he).2.1) _
    · funext i; exact D0 (fun e he => (z e he).2.2.2.2.2.1) _
    · funext i j; exact D0 (F := fun z => X.s z i j) (fun e he => by rw [(z e he).2.2.1]; rfl) _
    · funext m i j; exact D0 (F := fun z => X.s z i j) (fun e he => by rw [(z e he).2.2.1]; rfl) _
    · funext i j; exact D0 (F := fun z => X.b z j) (fun e he => by rw [(z e he).2.2.2.1]; rfl) _
    · funext j; ext i; exact D0 (F := fun z => X.x j z i) (fun e he => by rw [(z e he).2.2.2.2.2.2.2 j]; rfl) _
  have sw : swell S X e = 0 := by
    unfold swell LCC9.spread
    rw [D0 (fun e he => (z e he).2.1), b, Finset.sum_eq_zero fun i _ => D0 (F := fun z => X.b z i) (fun e he => by rw [(z e he).2.2.2.1]; rfl) i.succ, Finset.sum_eq_zero fun i _ => D0 (F := fun z => X.l z i) (fun e he => by rw [(z e he).2.2.2.2.1]; rfl) i.succ]; simp
  unfold two; rw [j0, sw]; unfold pol; rw [add_zero]
  have q0 : QQ c K S (place e) (0 : Jt k) = 0 := by
    unfold QQ q1 q2 q3 q4 q5 q6 q7 q8 q9 q10 q11
    have z1 : ∀ (F : Space → ℝ) y, twice F y 0 = 0 := fun F y => by unfold twice; simp
    simp [jtw, jga, dv, sa, pz, py, bt, dbt, Ja, Jd, Js, Jb, Jp, Jx, Jda, Jdd, Jdu, Jst, Jds, Jdb, Jv, z1, LCC10.one]
  rw [q0]; ring
lemma Fad.congr {j j' : Event → Jt k} (h : Fad Z J j) (e : ∀ e, e 0 ∈ J → place e ∉ Z → j' e = j e) : Fad Z J j' where
  a := h.a.congr fun z a b => by rw [e z a b]
  d := h.d.congr fun z a b => by rw [e z a b]
  s i l := (h.s i l).congr fun z a b => by rw [e z a b]
  b i := (h.b i).congr fun z a b => by rw [e z a b]
  p i := (h.p i).congr fun z a b => by rw [e z a b]
  x R m g i := (h.x R m g i).congr fun z a b => by rw [e z a b]
  da i := (h.da i).congr fun z a b => by rw [e z a b]
  dd i := (h.dd i).congr fun z a b => by rw [e z a b]
  du i := (h.du i).congr fun z a b => by rw [e z a b]
  st i l := (h.st i l).congr fun z a b => by rw [e z a b]
  ds m i l := (h.ds m i l).congr fun z a b => by rw [e z a b]
  db i l := (h.db i l).congr fun z a b => by rw [e z a b]
  v R m g i := (h.v R m g i).congr fun z a b => by rw [e z a b]
lemma Fad.smul {j : Event → Jt k} (h : Fad Z J j) (r : ℝ) : Fad Z J fun e => r • j e where
  a := h.a.cmul r
  d := h.d.cmul r
  s i l := (h.s i l).cmul r
  b i := (h.b i).cmul r
  p i := (h.p i).cmul r
  x R m g i := ((h.x R m g i).cmul r).congr fun z _ _ => by change bx R _ * (r * Jx (j z) g i) = r * (bx R _ * Jx (j z) g i); ring
  da i := (h.da i).cmul r
  dd i := (h.dd i).cmul r
  du i := (h.du i).cmul r
  st i l := (h.st i l).cmul r
  ds m i l := (h.ds m i l).cmul r
  db i l := (h.db i l).cmul r
  v R m g i := ((h.v R m g i).cmul r).congr fun z _ _ => by change bx R _ * (r * Jv (j z) g i) = r * (bx R _ * Jv (j z) g i); ring
lemma Fd.plus (hS : Home c K S Z) (oJ : IsOpen J) (fG : Fair Z J G) (fX : Fair Z J X) (h : Fd Z J G) (h' : Fd Z J X) (r : ℝ) : Fd Z J (plus G X r) where
  j := (h.j.add (h'.j.smul r)).congr fun e he hz => jt_plus hS oJ fG fX he hz r
  u := h.u.add (h'.u.cmul r)
theorem Mo.plus (E : Env c K S Z) (oJ : IsOpen J) (A : Mo c K S Z J G G') (B : Mo c K S Z J H H') (r : ℝ) : Mo c K S Z J (plus G H r) (plus G' H' r) := by
  have hS := E.home
  have L : ∀ {F F' : Event → ℝ} {e : Event} (c : Fin 4), ContDiffAt ℝ ∞ F e → ContDiffAt ℝ ∞ F' e → D c (fun z => F z + r * F' z) e = D c F e + r * D c F' e := fun c h h' => ((HasD.of h).add ((HasD.of h').cmul r)).v
  have sG := fun e he hz => sm_all (e := e) hS oJ A.fair he hz; have sH := fun e he hz => sm_all (e := e) hS oJ B.fair he hz
  have xG : ∀ {G : Rip k}, Fair Z J G → ∀ e, e 0 ∈ J → place e ∉ Z → ∀ j i, ContDiffAt ℝ ∞ (fun z => G.x j z i) e := fun f e he hz j i => (at3 i).contDiff.contDiffAt.comp e ((f.x j).1 e he hz)
  have pG : ∀ {G : Rip k}, Fair Z J G → ∀ e, e 0 ∈ J → place e ∉ Z → ∀ i, ContDiffAt ℝ ∞ (fun z => G.p z i) e := fun f e he hz i => (at3 i).contDiff.contDiffAt.comp e (f.p.1 e he hz)
  exact {
    law := fun X bX => by
      obtain ⟨fX, C, cC, hC, z⟩ := id bX
      have null : ∀ᵐ e : Event, place e ∉ Z := by have := place_null (Z := Z) hS.thin; rw [ae_iff]; simpa using this
      have eq : two c K S (LCC14.plus G H r) X =ᵐ[volume] fun e => two c K S G X e + r * two c K S H X e := null.mono fun e hz => by
        by_cases he : e ∈ C
        · have hJ := hC he
          have q := quad_at (c := c) (K := K) hS oJ A.fair hJ hz
          obtain ⟨B', _, k⟩ := q.bi
          unfold two; beta_reduce; rw [jt_plus hS oJ A.fair B.fair hJ hz, swell_plus hS oJ A.fair B.fair hJ hz, k, k, k, map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul]; ring
        · simp only [two_off cC z he]; ring
      have a := A.law X bX; have b := B.law X bX
      exact ⟨(a.1.add (b.1.const_mul r)).congr eq.symm, by rw [integral_congr_ae eq]; exact (integral_add a.1 (b.1.const_mul r)).trans (by rw [integral_const_mul, a.2, b.2]; ring)⟩
    fair := A.fair.plus hS.thin oJ B.fair r
    fair' := A.fair'.plus hS.thin oJ B.fair' r
    fd := A.fd.plus hS oJ A.fair B.fair B.fd r
    fd' := A.fd'.plus hS oJ A.fair' B.fair' B.fd' r
    grow := fun e he hz => by rw [swell_plus hS oJ A.fair B.fair he hz, A.grow e he hz, B.grow e he hz]; ring
    across := fun e he hz l => by
      have : ∀ i : Fin 3, D i.succ (fun z => (LCC14.plus G H r).s z i l) e = D i.succ (fun z => G.s z i l) e + r * D i.succ (fun z => H.s z i l) e := fun i => L _ ((sG e he hz).2.2.1 i l) ((sH e he hz).2.2.1 i l)
      rw [Finset.sum_congr rfl fun i _ => this i, Finset.sum_add_distrib, ← Finset.mul_sum, A.across e he hz l, B.across e he hz l]; ring
    ra := fun e he hz => by
      have a := A.ra e he hz; have b := B.ra e he hz; have s := sG e he hz; have s' := sH e he hz
      exact ⟨by change G'.a e + r * H'.a e = _; rw [a.1, b.1]; exact (L 0 s.1 s'.1).symm, by change G'.d e + r * H'.d e = _; rw [a.2.1, b.2.1]; exact (L 0 s.2.1 s'.2.1).symm, by change G'.u e + r * H'.u e = _; rw [a.2.2, b.2.2]; exact (L 0 s.2.2.2.2.2.1 s'.2.2.2.2.2.1).symm⟩
    rs := fun e he hz i l => by change G'.s e i l + r * H'.s e i l = _; rw [A.rs e he hz, B.rs e he hz]; exact (L 0 ((sG e he hz).2.2.1 i l) ((sH e he hz).2.2.1 i l)).symm
    rb := fun e he hz i => ⟨by change G'.b e i + r * H'.b e i = _; rw [(A.rb e he hz i).1, (B.rb e he hz i).1]; exact (L 0 ((sG e he hz).2.2.2.1 i) ((sH e he hz).2.2.2.1 i)).symm,
      by change G'.p e i + r * H'.p e i = _; rw [(A.rb e he hz i).2, (B.rb e he hz i).2]; exact (L 0 (pG A.fair e he hz i) (pG B.fair e he hz i)).symm⟩
    rx := fun e he hz j i => by change G'.x j e i + r * H'.x j e i = _; rw [A.rx e he hz, B.rx e he hz]; exact (L 0 (xG A.fair e he hz j i) (xG B.fair e he hz j i)).symm }

/-! ### a ripple with no shape, no pace and no matter moved has an empty store -/
/-- matter's places and speeds left out -/
noncomputable def cl (j : Jt k) : Jt k := ((j.1.1, j.1.2.1, j.1.2.2.1, j.1.2.2.2.1, j.1.2.2.2.2.1, 0), j.2.1, j.2.2.1, 0)
lemma QQ_cl {j : Jt k} (hx : ∀ g, ((K g).M x = 0 ∧ (K g).m x * (K g).f = 0) ∨ (Jx j g = 0 ∧ Jv j g = 0)) : QQ c K S x j = QQ c K S x (cl j) ∧ q2 K S x j = q2 K S x (cl j) := by
  have e2 : q2 K S x j = q2 K S x (cl j) := by
    unfold q2; refine Finset.sum_congr rfl fun g _ => ?_
    rcases hx g with h | h
    · rw [h.1]; ring
    · congr 1; refine Finset.sum_congr rfl fun i _ => ?_
      have : jga j g i = jga (cl j) g i := by unfold jga; rw [h.2]; rfl
      rw [this]
  have e11 : q11 K S x j = q11 K S x (cl j) := by
    unfold q11; refine Finset.sum_congr rfl fun g _ => ?_
    rcases hx g with h | h
    · rw [h.1, h.2]; ring
    · have : Jx (cl j) g = 0 := rfl
      rw [h.1, this]; rfl
  refine ⟨?_, e2⟩
  unfold QQ; rw [e2, e11]; rfl
section
variable (E : Env c K S Z) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Mo c K S Z J G G')
include E oJ oc A
theorem empty_store (hf : ∀ x g, (K g).M x = 0 → (K g).m x * (K g).f = 0) (ht : t ∈ J) (s0 : ∀ x : Space, G.s (pt t x) = 0) (s1 : ∀ x : Space, x ∉ Z → ∀ i l, D 0 (fun z => G.s z i l) (pt t x) = 0)
    (x0 : ∀ x : Space, x ∉ Z → ∀ g, (K g).M x ≠ 0 → G.x g (pt t x) = 0 ∧ ∀ i, D 0 (fun z => G.x g z i) (pt t x) = 0) : su G t (fun x j => stock c K S x j) = 0 := by
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using E.home.thin
  have f := A.fd.j
  have ia := law_slice (Φ := Pa G.a) E oJ oc A (fPa oJ A.fair.a) (dPa f.a f.da) (fun _ => rfl) (fun _ _ => rfl) ht
  have id' := law_slice (Φ := Pd G.d) E oJ oc A (fPd oJ A.fair.d) (dPd f.d f.dd) (fun _ => rfl) (fun _ _ => rfl) ht
  have iu := law_slice (Φ := Pu G.u) E oJ oc A (fPu oJ A.fair.u) (dPu A.fd.u f.du) (fun _ => rfl) (fun _ _ => rfl) ht
  have ib := law_slice (Φ := Pb G.b) E oJ oc A (fPb oJ A.fair.b) (dPb f.b f.db) (fun _ => rfl) (fun _ _ => rfl) ht
  have ip := law_slice (Φ := Pp G.p) E oJ oc A (fPp oJ A.fair.p) (dPp f.p) (fun _ => rfl) (fun _ _ => rfl) ht
  have I : ∀ {Φ : Rip k}, Fd Z J Φ → Integrable fun x : Space => pol (QQ c K S x) (jt G (pt t x)) (jt Φ (pt t x)) := fun h => by have := (E.pol_De f h.j).int E.home.closed oJ E.home.thin le_rfl ht; simpa only [place_pt] using this
  have sum := (((Su.cmul (1 / 2) ⟨I (Φ := Pb G.b) (dPb f.b f.db), ib⟩).sub (Su.cmul (1 / 2) ⟨I (Φ := Pa G.a) (dPa f.a f.da), ia⟩)).sub (Su.cmul (1 / 2) ⟨I (Φ := Pd G.d) (dPd f.d f.dd), id'⟩)).sub ((Su.cmul (1 / 2) ⟨I (Φ := Pu G.u) (dPu A.fd.u f.du), iu⟩).add (Su.cmul (1 / 2) ⟨I (Φ := Pp G.p) (dPp f.p), ip⟩))
  refine (integral_congr_ae (nz.mono fun x hx => ?_)).trans (sum.2.trans (by ring))
  have hz : place (pt t x) ∉ Z := by rwa [place_pt]
  have q := quad_at (c := c) (K := K) E.home oJ A.fair (e := pt t x) ht hz
  rw [place_pt] at q
  have hs : ∀ m i l, Jds (jt G (pt t x)) m i l = 0 := fun m i l => by
    have d := ((A.fair.s.ij oJ i l).1 (pt t x) ht hz).differentiableAt (by simp)
    have := D_slice' x d m
    have z : (fun x : Space => G.s (pt t x) i l) = fun _ => 0 := funext fun x => by rw [s0]; rfl
    change D (Fin.succ m) (fun z => G.s z i l) (pt t x) = 0; rw [← this, z]; simp
  have hx : ∀ g, ((K g).M x = 0 ∧ (K g).m x * (K g).f = 0) ∨ (Jx (jt G (pt t x)) g = 0 ∧ Jv (jt G (pt t x)) g = 0) := fun g => by
    by_cases m : (K g).M x = 0
    · exact .inl ⟨m, hf x g m⟩
    · have := x0 x hx g m; exact .inr ⟨this.1, by ext i; exact this.2 i⟩
  -- the parts make up the whole
  have whole : cl (jt G (pt t x)) = jt (Pa G.a) (pt t x) + jt (Pd G.d) (pt t x) + jt (Pu G.u) (pt t x) + jt (Pb G.b) (pt t x) + jt (Pp G.p) (pt t x) := by
    rw [jt_a, jt_d, jt_u, jt_b, jt_p]
    refine Prod.ext (Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_))))) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
    · change G.a (pt t x) = G.a (pt t x) + 0 + 0 + 0 + 0; ring
    · change G.d (pt t x) = 0 + G.d (pt t x) + 0 + 0 + 0; ring
    · change G.s (pt t x) = 0 + 0 + 0 + 0 + 0; rw [s0]; simp
    · change G.b (pt t x) = 0 + 0 + 0 + G.b (pt t x) + 0; simp
    · change G.p (pt t x) = 0 + 0 + 0 + 0 + G.p (pt t x); simp
    · change (0 : Fin k → Space) = 0 + 0 + 0 + 0 + 0; simp
    · funext i; change D i.succ G.a (pt t x) = D i.succ G.a (pt t x) + 0 + 0 + 0 + 0; ring
    · funext i; change D i.succ G.d (pt t x) = 0 + D i.succ G.d (pt t x) + 0 + 0 + 0; ring
    · funext i; change D i.succ G.u (pt t x) = 0 + 0 + D i.succ G.u (pt t x) + 0 + 0; ring
    · funext i l; change D 0 (fun z => G.s z i l) (pt t x) = 0 + 0 + 0 + 0 + 0; rw [s1 x (by rwa [place_pt] at hz)]; ring
    · funext m i l; change D (Fin.succ m) (fun z => G.s z i l) (pt t x) = 0 + 0 + 0 + 0 + 0; rw [show D (Fin.succ m) (fun z => G.s z i l) (pt t x) = 0 from hs m i l]; ring
    · funext i l; change D i.succ (fun z => G.b z l) (pt t x) = 0 + 0 + 0 + D i.succ (fun z => G.b z l) (pt t x) + 0; ring
    · change (0 : Fin k → Space) = 0 + 0 + 0 + 0 + 0; simp
  set j := jt G (pt t x) with hj
  -- one-sided forms do not see matter's places
  have side : ∀ y : Jt k, (∀ g, Jx y g = 0 ∧ Jv y g = 0) → pol (QQ c K S x) j y = pol (QQ c K S x) (cl j) y := fun y hy => by
    unfold pol
    have a : cl (j + y) = cl j + y := by
      refine Prod.ext (Prod.ext rfl (Prod.ext rfl (Prod.ext rfl (Prod.ext rfl (Prod.ext rfl ?_))))) (Prod.ext rfl (Prod.ext rfl ?_))
      · funext g; exact ((zero_add _).trans (hy g).1).symm
      · funext g; exact ((zero_add _).trans (hy g).2).symm
    rw [(QQ_cl (c := c) (K := K) (S := S) (x := x) (j := j + y) fun g => (hx g).imp id fun h => ⟨by rw [aJx, h.1, (hy g).1, add_zero], by change Jv j g + Jv y g = 0; rw [h.2, (hy g).2, add_zero]⟩).1, (QQ_cl hx).1, a]
  have full := q.pol_self (cl j)
  have mo : pol (QQ c K S x) (cl j) (jt (Pb G.b) (pt t x)) = 2 * (q1 c S x (cl j) + q2 K S x (cl j)) := by
    rw [jt_b]
    refine pol_motion x _ _ rfl rfl (fun _ _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ _ _ => rfl) (fun i l => ?_) fun g i => rfl
    have o : ∀ i l, Jst (cl j) i l = 0 := fun i l => s1 x (by rwa [place_pt] at hz) i l
    unfold jtw; simp only [o]; rfl
  have xs : ∀ y : Jt k, y ∈ ({jt (Pa G.a) (pt t x), jt (Pd G.d) (pt t x), jt (Pu G.u) (pt t x), jt (Pb G.b) (pt t x), jt (Pp G.p) (pt t x)} : Set (Jt k)) → ∀ g, Jx y g = 0 ∧ Jv y g = 0 := by
    rintro y (rfl | rfl | rfl | rfl | rfl) g
    · rw [jt_a]; exact ⟨rfl, rfl⟩
    · rw [jt_d]; exact ⟨rfl, rfl⟩
    · rw [jt_u]; exact ⟨rfl, rfl⟩
    · rw [jt_b]; exact ⟨rfl, rfl⟩
    · rw [jt_p]; exact ⟨rfl, rfl⟩
  simp only []
  rw [side _ (xs _ (by simp)), side _ (xs _ (by simp)), side _ (xs _ (by simp)), side _ (xs _ (by simp)), side _ (xs _ (by simp))]
  unfold stock; rw [(QQ_cl hx).1, (QQ_cl (c := c) hx).2]
  have q1e : q1 c S x j = q1 c S x (cl j) := rfl
  rw [q1e, ← mo]
  rw [whole, q.pol_add, q.pol_add, q.pol_add, q.pol_add, ← whole] at full
  linarith
end

/-! ### where all squares sum to nothing, nothing is left -/
lemma Jump.rest_cont {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {V : Space → F} (h : Jump Z univ fun e => V (place e)) : ContinuousOn V Zᶜ := fun x hx => by
  have a := (h.1 (emb x) trivial (by rwa [place_emb])).continuousAt
  have b : ContinuousAt (fun x : Space => (emb x : Event)) x := (emb : Space →L[ℝ] Event).continuous.continuousAt
  have c := a.comp (f := fun x : Space => (emb x : Event)) b
  have e : ((fun e => V (place e)) ∘ fun x : Space => (emb x : Event)) = V := funext fun x => congrArg V (place_emb x)
  rw [e] at c; exact c.continuousWithinAt
lemma ae0 {f : Space → ℝ} {v : ℝ} (h : Su f v) (p : ∀ᵐ x, 0 ≤ f x) (l : v ≤ 0) : ∀ᵐ x, f x = 0 := by
  have v0 := h.pos p
  have : ∫ x, f x = 0 := h.2.trans (le_antisymm l v0)
  exact (integral_eq_zero_iff_of_nonneg_ae p h.1).1 this
lemma all0 {f : Space → ℝ} (cf : Continuous f) (h : ∀ᵐ x, f x = 0) (x : Space) : f x = 0 := congrFun ((cf.ae_eq_iff_eq volume continuous_const).1 h) x
lemma on0 {f : Space → ℝ} {U : Set Space} (oU : IsOpen U) (cf : ContinuousOn f U) (h : ∀ᵐ x, x ∈ U → f x = 0) : ∀ x ∈ U, f x = 0 := fun x hx =>
  Measure.eqOn_open_of_ae_eq (μ := volume) (f := f) (g := fun _ => 0) ((ae_restrict_iff' oU.measurableSet).2 h) oU cf continuousOn_const hx
section
variable (W : Weak c K S Z h ep lam) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Mo c K S Z J G G')
include W oJ oc A
theorem none (B : ∀ t ∈ J, (su G t fun x => big lam c K S x) ≤ 0) : (∀ e, e 0 ∈ J → G.a e = 0 ∧ G.d e = 0 ∧ G.s e = 0 ∧ G.b e = 0 ∧ spread G.l e = 0)
    ∧ ∀ e, e 0 ∈ J → place e ∉ Z → grad G.u e = 0 ∧ (∀ g, (K g).M (place e) ≠ 0 → G.x g e = 0) ∧ (c.slope (load S (place e)) ≠ 0 → G.p e = 0) := by
  have E := W.env; have f := A.fd.j
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using E.home.thin
  have oZ : IsOpen (Zᶜ : Set Space) := E.home.closed.isOpen_compl
  -- slice by slice
  have sl' : ∀ t ∈ J, (∀ x : Space, G.a (pt t x) = 0 ∧ G.d (pt t x) = 0 ∧ G.s (pt t x) = 0 ∧ G.b (pt t x) = 0) ∧ (∀ᵐ x : Space, mZ c S x (jt G (pt t x)) = 0) ∧ (∀ᵐ x : Space, mY c S x (jt G (pt t x)) = 0) ∧ ∀ᵐ x : Space, mX c K x lam (jt G (pt t x)) = 0 := fun t ht => by
    obtain ⟨IT, IS, Ig, IZ, IY, IX, ID, IA, IB, ⟨iT, iS, ig, iZ, iY, iX⟩, ⟨iD, iA, iB⟩, ⟨T0, S0, g0, Z0, Y0, X0, D0, A0, B0⟩, b1, b2, b3, lo, hi⟩ := sums W oJ oc A ht
    have eb : (su G t fun x => big lam c K S x) = IT + IS + (Ig + IZ + IY) + IX := (((iT.add iS).add ((ig.add iZ).add iY)).add iX).2
    have b := B t ht; rw [eb] at b
    have P := fun x : Space => sq_pos W oJ A x (jt G (pt t x))
    have ha := ma_sum W oJ A ht; have hd := md_sum W oJ A ht; have hs := ms_sum W oJ A ht; have hb := mb_sum W oJ A ht
    have eA : (su G t fun _ => mA) = IA := iA.2
    have eD : (su G t fun _ => mD) = ID := iD.2
    have eS : (su G t fun _ => mS) = IS := iS.2
    have eB : (su G t fun _ => mB) = IB := iB.2
    rw [eA] at ha; rw [eD] at hd; rw [eS] at hs; rw [eB] at hb
    have w0 := W.weight.2.1
    have cs := fun {F : Event → ℝ} (kF : Kink Z J F) => (kF.slice oJ ht).continuous
    have za := ae0 (f := fun x => ma x h (jt G (pt t x))) ⟨ha.1, rfl⟩ (.of_forall fun x => mul_nonneg (sq_nonneg _) (mul_self_nonneg _)) (ha.2.trans (by linarith))
    have zd := ae0 (f := fun x => md x h (jt G (pt t x))) ⟨hd.1, rfl⟩ (.of_forall fun x => mul_nonneg (sq_nonneg _) (mul_self_nonneg _)) (hd.2.trans (by linarith))
    have zs := ae0 (f := fun x => ms x h (jt G (pt t x))) ⟨hs.1, rfl⟩ (.of_forall fun x => mul_nonneg (sq_nonneg _) (ss00 _)) (hs.2.trans (by linarith))
    have zb := ae0 (f := fun x => mb x h (jt G (pt t x))) ⟨hb.1, rfl⟩ (.of_forall fun x => mul_nonneg (sq_nonneg _) (Finset.sum_nonneg fun i _ => mul_self_nonneg _)) (hb.2.trans (by linarith))
    have nw : ∀ {x y}, h x ^ 2 * y = 0 → y = 0 := fun {x y} q => (mul_eq_zero.1 q).resolve_left (pow_pos (w0 x) 2).ne'
    have a0 := all0 (cs A.fair.a) (za.mono fun x q => mul_self_eq_zero.1 (nw q))
    have d0 := all0 (cs A.fair.d) (zd.mono fun x q => mul_self_eq_zero.1 (nw q))
    have s0 := fun i l => all0 (cs ((A.fair.s.ij oJ i l).kink oJ)) (zs.mono fun x q => by
      have a := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => Finset.sum_nonneg fun l _ => mul_self_nonneg (Js (jt G (pt t x)) i l)).1 (nw q) i (Finset.mem_univ i)
      exact mul_self_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun l _ => mul_self_nonneg (Js (jt G (pt t x)) i l)).1 a l (Finset.mem_univ l)))
    have b0 := fun i => all0 (cs ((A.fair.b.i oJ i).kink oJ)) (zb.mono fun x q => mul_self_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun l _ => mul_self_nonneg (Jb (jt G (pt t x)) l)).1 (nw q) i (Finset.mem_univ i)))
    exact ⟨fun x => ⟨a0 x, d0 x, funext fun i => funext fun l => s0 i l x, by ext i; exact b0 i x⟩, ae0 iZ (.of_forall fun x => (P x).2.1.1) (by linarith), ae0 iY (.of_forall fun x => (P x).2.1.2.1) (by linarith), ae0 iX (.of_forall fun x => (P x).2.1.2.2) (by linarith)⟩
  have pe : ∀ e : Event, pt (e 0) (place e) = e := pt_place
  have all : ∀ e, e 0 ∈ J → G.a e = 0 ∧ G.d e = 0 ∧ G.s e = 0 ∧ G.b e = 0 := fun e he => by have := (sl' (e 0) he).1 (place e); rwa [pe] at this
  have o : ∀ {F : Event → ℝ}, (∀ e, e 0 ∈ J → F e = 0) → ∀ e, e 0 ∈ J → ∀ c, D c F e = 0 := fun {F} h e he c => by
    rw [D_near (F := fun _ => 0) (show ∀ᶠ z in 𝓝 e, F z = 0 by filter_upwards [(isOpen_time oJ).mem_nhds he] with z hz; exact h z hz) c]; exact (HasD.const 0).v
  -- the helper
  have l0 : ∀ e, e 0 ∈ J → place e ∉ Z → spread G.l e = 0 := fun e he hz => by
    have g := A.grow e he hz
    have n0 := E.n0 (place e); have f0 := E.f0 (place e)
    have sb : spread G.b e = 0 := Finset.sum_eq_zero fun i _ => o (F := fun z => G.b z i) (fun e he => by rw [(all e he).2.2.2]; rfl) e he _
    unfold swell at g; rw [o (fun e he => (all e he).2.1) e he, sb, (all e he).2.2.2, inner_zero_left] at g
    have c0 := (div_pos f0 n0).ne'
    have := (mul_eq_zero.1 g).resolve_left c0
    have f6 := (pow_pos f0 6).ne'
    field_simp at this; linarith
  refine ⟨fun e he => ⟨(all e he).1, (all e he).2.1, (all e he).2.2.1, (all e he).2.2.2, ?_⟩, fun e he hz => ?_⟩
  · have cl : Continuous fun x : Space => spread G.l (pt (e 0) x) := continuous_finsetSum _ fun i _ => (((A.fair.l.i oJ i).D oJ i.succ).slice oJ he).continuous
    have := all0 cl (nz.mono fun x hx => l0 (pt (e 0) x) he (by rwa [place_pt])) (place e); rwa [pe] at this
  · obtain ⟨z0, zZ, zY, zX⟩ := sl' (e 0) he
    set t := e 0 with ht
    have cM : ∀ g, ContinuousOn (fun x : Space => (K g).M x) Zᶜ := fun g => (E.home.M g).rest_cont
    have cP : ContinuousOn S.P Zᶜ := E.home.P.rest_cont
    have cL : ContinuousOn (fun x => c.slope (load S x)) Zᶜ := c.slope_cont.comp_continuousOn (cP.norm.div (E.cf.pow 4).continuousOn fun x _ => (pow_pos (E.f0 x) 4).ne')
    have cp : ∀ i, ContinuousOn (fun x : Space => G.p (pt t x) i) Zᶜ := fun i x hx => by
      have a := ((A.fair.p.i i).1 (pt t x) he (by rwa [place_pt])).continuousAt
      exact (a.comp (f := fun x : Space => pt t x) (by have := (pt_lip t x).cont; exact this)).continuousWithinAt
    have cx : ∀ g i, ContinuousOn (fun x : Space => G.x g (pt t x) i) Zᶜ := fun g i x hx => by
      have a := (((A.fair.x g).i i).1 (pt t x) he (by rwa [place_pt])).continuousAt
      exact (a.comp (f := fun x : Space => pt t x) (by have := (pt_lip t x).cont; exact this)).continuousWithinAt
    have cu : ∀ i : Fin 3, ContinuousOn (fun x : Space => D i.succ G.u (pt t x)) Zᶜ := fun i x hx => by
      have a := (LCC10.D_cd' (n := 0) (A.fair.u.1 (pt t x) he (by rwa [place_pt])) i.succ (by simp)).continuousAt
      exact (a.comp (f := fun x : Space => pt t x) (by have := (pt_lip t x).cont; exact this)).continuousWithinAt
    have k0 := kpi_pos c
    -- where there is a push: its flux
    have pp : ∀ᵐ x : Space, c.slope (load S x) ≠ 0 → G.p (pt t x) = 0 := by
      filter_upwards [zZ, zY] with x a b q
      have r0 : 0 < rise c S x := by unfold rise; rw [ite_eq_right q]; exact (E.stiff_le _).1
      have L0 : load S x ≠ 0 := fun h => q (by rw [h]; exact c.slope_zero)
      have p0 : pz S x (jt G (pt t x)) = 0 := mul_self_eq_zero.1 ((mul_eq_zero.1 ((mul_eq_zero.1 a).resolve_left k0.ne')).resolve_left r0.ne')
      have y0 : ∀ i, py S x (jt G (pt t x)) i = 0 := fun i => mul_self_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun l _ => mul_self_nonneg (py S x (jt G (pt t x)) l)).1 ((mul_eq_zero.1 ((mul_eq_zero.1 b).resolve_left k0.ne')).resolve_left (div_ne_zero q L0)) i (Finset.mem_univ i))
      have f4 := (inv_pos.2 (pow_pos (E.f0 x) 4)).ne'
      have s0 : sa S x (jt G (pt t x)) = 0 := by
        have : Js (jt G (pt t x)) = 0 := (z0 x).2.2.1
        unfold sa; rw [this]; simp
      have d0 : Jd (jt G (pt t x)) = 0 := (z0 x).2.1
      unfold pz at p0; rw [s0, d0, mul_zero, mul_zero, add_zero, sub_zero] at p0
      have v0 := (mul_eq_zero.1 p0).resolve_left f4
      ext i
      have := (mul_eq_zero.1 (y0 i)).resolve_left f4
      rw [v0, mul_zero, sub_zero] at this; exact this
    -- the potential's slope: the law of the flux, tested with that slope itself
    have uu : ∀ᵐ x : Space, ∀ i : Fin 3, D i.succ G.u (pt t x) = 0 := by
      have jg : Jump Z J (grad G.u) := Jump.toLp fun i => D_jump A.fair.u oJ _
      have dg : ∀ i, De Z J 2 fun e => grad G.u e i := fun i => f.du i
      have L := law_slice (Φ := Pp (grad G.u)) E oJ oc A (fPp oJ jg) (dPp dg) (fun _ => rfl) (fun _ _ => rfl) he
      have I := sint E oJ (q := fun _ j => ∑ i, Jdu j i * Jdu j i) (De.sum (m := 4) Finset.univ fun i => (f.du i).mul (f.du i)) he
      have e : ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (jt (Pp (grad G.u)) (pt t x)) = ∫ x : Space, ∑ i, Jdu (jt G (pt t x)) i * Jdu (jt G (pt t x)) i := by
        refine integral_congr_ae ?_
        filter_upwards [zZ, zY] with x a b
        rw [jt_p, pol_p]
        have s0 : Js (jt G (pt t x)) = 0 := (z0 x).2.2.1
        have d0 : Jd (jt G (pt t x)) = 0 := (z0 x).2.1
        have a0 : Ja (jt G (pt t x)) = 0 := (z0 x).1
        have rz : ∀ y, rise c S x * (pz S x (jt G (pt t x)) * y) = 0 := fun y => by
          rcases mul_eq_zero.1 ((mul_eq_zero.1 a).resolve_left k0.ne') with r | r
          · rw [r, zero_mul]
          · rw [mul_self_eq_zero.1 r]; ring
        have ry : ∀ y : Fin 3 → ℝ, c.slope (load S x) / load S x * ∑ i, py S x (jt G (pt t x)) i * y i = 0 := fun y => by
          rcases mul_eq_zero.1 ((mul_eq_zero.1 b).resolve_left k0.ne') with r | r
          · rw [r, zero_mul]
          · have : ∀ i, py S x (jt G (pt t x)) i = 0 := fun i => mul_self_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun l _ => mul_self_nonneg (py S x (jt G (pt t x)) l)).1 r i (Finset.mem_univ i))
            simp only [this, zero_mul, Finset.sum_const_zero, mul_zero]
        have sz : sa S x (jt G (pt t x)) = 0 := by unfold sa; rw [s0]; simp
        unfold Lp; simp only [rz, ry, sz, s0, d0, a0]; simp only [Pi.zero_apply, zero_mul, mul_zero, Finset.sum_const_zero, add_zero, sub_zero]; rfl
      have z := ae0 ⟨I, rfl⟩ (.of_forall fun x => Finset.sum_nonneg fun i _ => mul_self_nonneg _) (le_of_eq (e.symm.trans L))
      exact z.mono fun x q i => mul_self_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun l _ => mul_self_nonneg (Jdu (jt G (pt t x)) l)).1 q i (Finset.mem_univ i))
    refine ⟨?_, fun g hg => ?_, fun hs => ?_⟩
    · ext i; have := on0 oZ (cu i) (uu.mono fun x q _ => q i) (place e) hz; rw [pe] at this; exact this
    · have oU : IsOpen (Zᶜ ∩ (fun x : Space => (K g).M x) ⁻¹' {0}ᶜ) := (cM g).isOpen_inter_preimage oZ isOpen_compl_singleton
      ext i
      have := on0 oU ((cx g i).mono inter_subset_left) (zX.mono fun x q hx => by
        have m0 : (K g).M x ≠ 0 := hx.2
        have mp : 0 < (K g).M x := lt_of_le_of_ne (W.M g x) (Ne.symm m0)
        have l2 : 0 < lam ^ 2 := lt_of_lt_of_le (mul_pos (by have := c.hG; have := Real.pi_pos; positivity : 0 < 4 * Real.pi * c.G) (lt_of_lt_of_le mp (Finset.single_le_sum (f := fun g => (K g).M x) (fun g _ => W.M g x) (Finset.mem_univ g)))) (W.M1 x).2
        have a := (Finset.sum_eq_zero_iff_of_nonneg fun g _ => mul_nonneg (W.M g x) (mul_nonneg l2.le (Finset.sum_nonneg fun i _ => mul_self_nonneg (Jx (jt G (pt t x)) g i)))).1 ((mul_eq_zero.1 q).resolve_left k0.ne') g (Finset.mem_univ g)
        have b := (mul_eq_zero.1 ((mul_eq_zero.1 a).resolve_left m0)).resolve_left l2.ne'
        exact mul_self_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun l _ => mul_self_nonneg (Jx (jt G (pt t x)) g l)).1 b i (Finset.mem_univ i))) (place e) ⟨hz, hg⟩
      rw [pe] at this; exact this
    · have oU : IsOpen (Zᶜ ∩ (fun x : Space => c.slope (load S x)) ⁻¹' {0}ᶜ) := cL.isOpen_inter_preimage oZ isOpen_compl_singleton
      ext i
      have := on0 oU ((cp i).mono inter_subset_left) (pp.mono fun x q hx => by rw [q hx.2]; rfl) (place e) ⟨hz, hs⟩
      rw [pe] at this; exact this
end
theorem s4 : S4 := by
  intro k w K S Z h ep la J G G' hL W oJ oc A A' t ht same e he
  have E := W.env
  have M := (A'.mo hL E oJ oc).plus E oJ (A.mo hL E oJ oc) (-1)
  obtain ⟨Bm, bm⟩ := W.m
  -- at t the difference is empty
  have s0 : ∀ x : Space, (plus G' G (-1)).s (pt t x) = 0 := fun x => by
    change G'.s (pt t x) + (-1 : ℝ) • G.s (pt t x) = 0; rw [(same (pt t x) rfl).1]; module
  have s1 : ∀ x : Space, x ∉ Z → ∀ i l, D 0 (fun z => (plus G' G (-1)).s z i l) (pt t x) = 0 := fun x hx i l => by
    have hz : place (pt t x) ∉ Z := by rwa [place_pt]
    rw [← M.rs (pt t x) ht hz i l]
    change (rate G').s (pt t x) i l + (-1) * (rate G).s (pt t x) i l = 0; rw [(same (pt t x) rfl).2.1]; ring
  have x0 : ∀ x : Space, x ∉ Z → ∀ g, (K g).M x ≠ 0 → (plus G' G (-1)).x g (pt t x) = 0 ∧ ∀ i, D 0 (fun z => (plus G' G (-1)).x g z i) (pt t x) = 0 := fun x hx g hg => by
    have hz : place (pt t x) ∉ Z := by rwa [place_pt]
    have q := (same (pt t x) rfl).2.2 hz g (by rwa [place_pt])
    refine ⟨by change G'.x g (pt t x) + (-1 : ℝ) • G.x g (pt t x) = 0; rw [q.1]; module, fun i => ?_⟩
    rw [← M.rx (pt t x) ht hz g i]
    change (rate G').x g (pt t x) i + (-1) * (rate G).x g (pt t x) i = 0; rw [q.2]; ring
  have St := empty_store E oJ oc M (fun x g h0 => abs_nonpos_iff.1 ((bm g x).trans (by rw [h0, mul_zero]))) ht s0 s1 x0
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using E.home.thin
  have Xt : su (plus G' G (-1)) t (fun x => mX (w.par S.mu) K x la) = 0 := (integral_congr_ae (nz.mono fun x hx => by
    change mX (w.par S.mu) K x la (jt (plus G' G (-1)) (pt t x)) = 0
    unfold mX; rw [Finset.sum_eq_zero fun g _ => ?_, mul_zero]
    by_cases q : (K g).M x = 0
    · rw [q, zero_mul]
    · have : Jx (jt (plus G' G (-1)) (pt t x)) g = 0 := (x0 x hx g q).1
      rw [this]; simp)).trans (integral_zero _ _)
  have B := (tame W oJ oc M).2.2 t ht (by rw [St, Xt]; simp)
  obtain ⟨n1, n2⟩ := none W oJ oc M B
  have back : ∀ {E : Type} [AddCommGroup E] [Module ℝ E] {u v : E}, u + (-1 : ℝ) • v = 0 → u = v := fun {E _ _ u v} q => by
    have : u = u + (-1 : ℝ) • v + v := by module
    rw [this, q, zero_add]
  have L : ∀ {F F' : Event → ℝ} (c : Fin 4), DifferentiableAt ℝ F e → DifferentiableAt ℝ F' e → D c (fun z => F z + (-1) * F' z) e = D c F e + (-1) * D c F' e := fun c h h' => (HasD.add ⟨h, rfl⟩ (HasD.cmul (-1) ⟨h', rfl⟩)).v
  obtain ⟨a, d, s, b, l⟩ := n1 e he
  refine ⟨⟨back a, back d, back s, back b, ?_⟩, fun hz => ?_⟩
  · have q : spread (plus G' G (-1)).l e = spread G'.l e + (-1) * spread G.l e := by
      unfold LCC9.spread; rw [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => L _ ((A'.fair.l.i oJ i).2.1 e he) ((A.fair.l.i oJ i).2.1 e he)
    rw [q] at l; linarith
  · obtain ⟨u, x, p⟩ := n2 e he hz
    refine ⟨?_, fun g hg => back (x g hg), fun hs => back (p hs)⟩
    ext i
    have q : D i.succ (plus G' G (-1)).u e = D i.succ G'.u e + (-1) * D i.succ G.u e := L _ ((A'.fair.u.1 e he hz).differentiableAt (by simp)) ((A.fair.u.1 e he hz).differentiableAt (by simp))
    have z : D i.succ (plus G' G (-1)).u e = 0 := congrArg (fun v : Space => v i) u
    change D i.succ G'.u e = D i.succ G.u e; rw [q] at z; linarith
end LCC14
