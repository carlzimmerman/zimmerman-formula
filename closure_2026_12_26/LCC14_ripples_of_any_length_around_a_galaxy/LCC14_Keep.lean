import LCC14_Test
/-! S3: a ripple around a weak galaxy has a store that is kept. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb)
open LCC9 (dir stiff door spread grad lap)
open LCC4 (D_comm)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G G' : Rip k} {e : Event} {t : ℝ} {m : ℕ} {F F' : Event → ℝ}

/-- a sum over slices changes as what is summed changes -/
theorem De.ddt (h : De Z J m F) (h' : De Z J m F') (h4 : 4 ≤ m) (cZ : IsClosed Z) (oJ : IsOpen J) (nZ : volume Z = 0) (d : ∀ x ∉ Z, ∀ t ∈ J, HasDerivAt (fun t => F (pt t x)) (F' (pt t x)) t) (ht : t ∈ J) :
    HasDerivAt (fun t => ∫ x : Space, F (pt t x)) (∫ x : Space, F' (pt t x)) t := by
  obtain ⟨δ, d0, hδ⟩ := Metric.isOpen_iff.1 oJ t ht
  have sub : Icc (t - δ / 2) (t + δ / 2) ⊆ J := fun s hs => hδ (by rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [hs.1, hs.2])
  obtain ⟨B, _, b⟩ := (h'.mono h4).bd _ _ sub
  have nb : Icc (t - δ / 2) (t + δ / 2) ∈ 𝓝 t := Icc_mem_nhds (by linarith) (by linarith)
  have nz := h.off cZ oJ nZ
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (F := fun t (x : Space) => F (pt t x)) (F' := fun t (x : Space) => F' (pt t x)) (bound := fun x => B * (1 + ‖x‖) ^ (-(4 : ℝ))) nb ?_ (h.int cZ oJ nZ h4 ht) (h'.slice_meas cZ oJ nZ ht) ?_ ((integrable_one_add_norm (by simp; norm_num)).const_mul B) ?_).2
  · filter_upwards [nb] with s hs; exact h.slice_meas cZ oJ nZ (sub hs)
  · refine nz.mono fun x hx s hs => ?_
    have := b (pt s x) hs (by rwa [place_pt]); rw [place_pt] at this
    rw [Real.norm_eq_abs, Real.rpow_neg (one_far x).le, show (4 : ℝ) = ((4 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]; exact this
  · exact nz.mono fun x hx s hs => d x hx s (sub hs)

/-- parts in time -/
lemma parts (oJ : IsOpen J) {g g' : ℝ → ℝ} (h : ∀ t ∈ J, HasDerivAt g (g' t) t) (cg : ContinuousOn g' J) {T : ℝ → ℝ} (cT : ContDiff ℝ ∞ T) (kT : HasCompactSupport T) (sT : tsupport T ⊆ J) : ∫ t, T t * g' t = -∫ t, deriv T t * g t := by
  have gi : ∀ {ψ q : ℝ → ℝ}, ContinuousOn q J → Continuous ψ → HasCompactSupport ψ → tsupport ψ ⊆ J → Integrable fun t => ψ t * q t := fun {ψ q} cq c s j => by
    have : Continuous fun t => ψ t * q t := by
      refine continuous_iff_continuousAt.2 fun t => ?_
      by_cases ht : t ∈ J
      · exact c.continuousAt.mul (cq.continuousAt (oJ.mem_nhds ht))
      · have : ψ =ᶠ[𝓝 t] 0 := notMem_tsupport_iff_eventuallyEq.1 fun k => ht (j k)
        exact (continuousAt_const (y := (0 : ℝ))).congr (this.mono fun y hy => by simp [hy])
    exact this.integrable_of_hasCompactSupport s.mul_right
  have cT' : Continuous (deriv T) := (contDiff_infty_iff_deriv.1 cT).2.continuous
  have c0 : ContinuousOn g J := fun t ht => (h t ht).continuousAt.continuousWithinAt
  have i1 := gi cg cT.continuous kT sT; have i2 := gi c0 cT' kT.deriv ((tsupport_deriv_subset (f := T)).trans sT)
  have z := integral_eq_zero_of_hasDerivAt_of_integrable (f := fun t => T t * g t) (f' := fun t => deriv T t * g t + T t * g' t) (fun t => ?_) (i2.add i1) (gi c0 cT.continuous kT sT)
  · rw [integral_add i2 i1] at z; linarith
  · have dT := (cT.differentiable (by simp) t).hasDerivAt
    by_cases ht : t ∈ J
    · exact dT.mul (h t ht)
    · have o : T =ᶠ[𝓝 t] 0 := notMem_tsupport_iff_eventuallyEq.1 fun k => ht (sT k)
      have a : T t = 0 := o.self_of_nhds
      have b : deriv T t = 0 := by rw [o.deriv_eq]; simp
      rw [a, b]; simp only [zero_mul, add_zero]
      exact (hasDerivAt_const t (0 : ℝ)).congr_of_eventuallyEq (o.mono fun y hy => by simp [hy])

lemma pt_d (x : Space) (t : ℝ) : HasDerivAt (fun t => pt t x) (Pi.single 0 1) t := by
  have : (fun t => pt t x) = fun t => t • (Pi.single 0 1 : Event) + emb x := by funext t; rw [pt_eq]; congr 1; ext c; refine Fin.cases ?_ (fun i => ?_) c <;> simp
  rw [this]; simpa using ((hasDerivAt_id t).smul_const (Pi.single 0 1 : Event)).add_const (emb x)
lemma along (x : Space) (h : DifferentiableAt ℝ F (pt t x)) : HasDerivAt (fun t => F (pt t x)) (D 0 F (pt t x)) t := h.hasFDerivAt.comp_hasDerivAt t (pt_d x t)
lemma toLp_d {f : ℝ → Fin 3 → ℝ} {f' : Fin 3 → ℝ} (h : ∀ i, HasDerivAt (fun t => f t i) (f' i) t) : HasDerivAt (fun t => (WithLp.toLp 2 (f t) : Space)) (WithLp.toLp 2 f') t := by
  have L := ((PiLp.continuousLinearEquiv 2 ℝ (fun _ : Fin 3 => ℝ)).symm : (Fin 3 → ℝ) →L[ℝ] Space).hasFDerivAt.comp_hasDerivAt t (hasDerivAt_pi.2 h)
  exact L

section
variable (E : Env c K S Z) (oJ : IsOpen J) (A : Mo c K S Z J G G')
include E oJ A
lemma Mo.near (he : e 0 ∈ J) (hz : place e ∉ Z) : ∀ᶠ z in 𝓝 e, z 0 ∈ J ∧ place z ∉ Z :=
  (show ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J from (isOpen_time oJ).mem_nhds he).and (place_cd.continuous.continuousAt.eventually (E.home.closed.isOpen_compl.mem_nhds hz))
set_option synthInstance.maxHeartbeats 400000 in
set_option synthInstance.maxSize 1024 in
/-- all that is read of G changes as is read of G' -/
theorem jt_ddt {x : Space} (hx : x ∉ Z) (ht : t ∈ J) : HasDerivAt (fun t => jt G (pt t x)) (jt G' (pt t x)) t := by
  have hz : place (pt t x) ∉ Z := by rwa [place_pt]
  have hJ : pt t x 0 ∈ J := ht
  obtain ⟨a, d, s, b, l, u, p, y⟩ := sm_all E.home oJ A.fair hJ hz
  have o := A.near E oJ hJ hz
  have v : ∀ {F F' : Event → ℝ}, ContDiffAt ℝ ∞ F (pt t x) → F' (pt t x) = D 0 F (pt t x) → HasDerivAt (fun t => F (pt t x)) (F' (pt t x)) t := fun h h' => by rw [h']; exact along x (h.differentiableAt (by simp))
  have w : ∀ {F F' : Event → ℝ} (c : Fin 4), ContDiffAt ℝ ∞ F (pt t x) → (∀ e, e 0 ∈ J → place e ∉ Z → F' e = D 0 F e) → HasDerivAt (fun t => D c F (pt t x)) (D c F' (pt t x)) t := fun {F F'} c h h' => by
    have q : D c F' (pt t x) = D 0 (D c F) (pt t x) := by rw [D_near (o.mono fun z hz => h' z hz.1 hz.2) c, D_comm h c 0]
    rw [q]; exact along x ((LCC10.D_cd' (n := 1) h c (by simp)).differentiableAt (by simp))
  have pi : ∀ i, ContDiffAt ℝ ∞ (fun z => G.p z i) (pt t x) := fun i => (at3 i).contDiff.contDiffAt.comp _ p
  have yi : ∀ j i, ContDiffAt ℝ ∞ (fun z => G.x j z i) (pt t x) := fun j i => (at3 i).contDiff.contDiffAt.comp _ (y j)
  have sp : ∀ {V V' : Event → Space}, (∀ i, HasDerivAt (fun t => V (pt t x) i) (V' (pt t x) i) t) → HasDerivAt (fun t => V (pt t x)) (V' (pt t x)) t := fun h => toLp_d h
  refine HasDerivAt.prodMk (.prodMk (v a (A.ra _ hJ hz).1) (.prodMk (v d (A.ra _ hJ hz).2.1) (.prodMk (hasDerivAt_pi.2 fun i => hasDerivAt_pi.2 fun l => v (F' := fun e => G'.s e i l) (s i l) (A.rs _ hJ hz i l)) (.prodMk (sp fun i => v (F' := fun e => G'.b e i) (b i) (A.rb _ hJ hz i).1) (.prodMk (sp fun i => v (F' := fun e => G'.p e i) (pi i) (A.rb _ hJ hz i).2) (hasDerivAt_pi.2 fun j => sp fun i => v (F' := fun e => G'.x j e i) (yi j i) (A.rx _ hJ hz j i))))))) ?_
  refine .prodMk (.prodMk ?_ (.prodMk ?_ ?_)) (.prodMk (.prodMk ?_ (.prodMk ?_ ?_)) ?_)
  · exact hasDerivAt_pi.2 fun i => w i.succ a fun e he hz => (A.ra e he hz).1
  · exact hasDerivAt_pi.2 fun i => w i.succ d fun e he hz => (A.ra e he hz).2.1
  · exact hasDerivAt_pi.2 fun i => w i.succ u fun e he hz => (A.ra e he hz).2.2
  · exact hasDerivAt_pi.2 fun i => hasDerivAt_pi.2 fun l => w (F' := fun e => G'.s e i l) 0 (s i l) fun e he hz => A.rs e he hz i l
  · exact hasDerivAt_pi.2 fun m => hasDerivAt_pi.2 fun i => hasDerivAt_pi.2 fun l => w (F' := fun e => G'.s e i l) (Fin.succ m) (s i l) fun e he hz => A.rs e he hz i l
  · exact hasDerivAt_pi.2 fun i => hasDerivAt_pi.2 fun l => w (F' := fun e => G'.b e l) (Fin.succ i) (b l) fun e he hz => (A.rb e he hz l).1
  · exact hasDerivAt_pi.2 fun j => toLp_d fun i => w (F' := fun e => G'.x j e i) 0 (yi j i) fun e he hz => A.rx e he hz j i
lemma dsG' (i l) : De Z J 2 fun e => G'.s e i l := (A.fd.j.st i l).congr fun e he hz => A.rs e he hz i l
/-- the store, off Z -/
noncomputable def _root_.LCC14.stock (c : Par) (K : Fin k → Kind) (S : Rest) (x : Space) (j : Jt k) : ℝ := 2 * (q1 c S x j + q2 K S x j) - QQ c K S x j
lemma stock_De : De Z J 4 fun e => stock c K S (place e) (jt G e) := (((E.q1_De A.fd.j).add (E.mat_De A.fd.j).1).cmul 2).sub (E.QQ_De A.fd.j)
lemma stock_read (he : e 0 ∈ J) (hz : place e ∉ Z) : moving c K S G e + holding c K S G e = stock c K S (place e) (jt G e) := by
  have r := read (c := c) (K := K) E.home oJ A.fair he hz
  have g := A.grow e he hz
  have mo : moving c K S G e = q1 c S (place e) (jt G e) + q2 K S (place e) (jt G e) := by
    have t1 : ∑ i, ∑ l, twist G e i l ^ 2 = ∑ i, ∑ l, jtw (jt G e) i l * jtw (jt G e) i l := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => sq _
    have t2 : ∀ j, ‖gait G j e‖ ^ 2 = ∑ i, jga (jt G e) j i * jga (jt G e) j i := fun j => by rw [nsq3]; rfl
    unfold moving q1 q2 kpi; simp only [t1, t2, g]; ring
  rw [g] at r; unfold stock; rw [← mo]; have z : 2 / 3 * (S.n (place e) * S.f (place e) ^ 5) * (0 : ℝ) ^ 2 / kpi c = 0 := by simp
  rw [z] at r; linarith
theorem keep (oc : J.OrdConnected) : ∀ t ∈ J, ∀ t' ∈ J, ∫ x : Space, stock c K S x (jt G (pt t x)) = ∫ x : Space, stock c K S x (jt G (pt t' x)) := by
  have hS := E.home
  have Q := E.QQ_De A.fd.j; have P := E.pol_De A.fd.j A.fd'.j; have P0 := E.pol_De A.fd.j (sl0_Fad hS oJ A.fair' A.fd' (dsG' E oJ A))
  have cQ := Q.cont hS.closed oJ hS.thin le_rfl; have cP := P.cont hS.closed oJ hS.thin le_rfl; have c0 := P0.cont hS.closed oJ hS.thin le_rfl
  have dQ : ∀ t ∈ J, HasDerivAt (fun t => ∫ x : Space, QQ c K S x (jt G (pt t x))) (∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (jt G' (pt t x))) t := fun t ht => by
    have := Q.ddt P le_rfl hS.closed oJ hS.thin (fun x hx t ht => ?_) ht
    · simpa only [place_pt] using this
    · simp only [place_pt]; have t := two_diff hS hx; exact (QQ_quad c K S t.1 t.2).deriv (jt_ddt E oJ A hx ht)
  simp only [place_pt] at cQ cP c0
  -- the change of the drift alone
  have sB : Soft Z J G.b := A.fair.b
  have fB : Fair Z J (Pb (k := k) G.b) := fPb oJ sB
  have dB : Fd Z J (Pb (k := k) G.b) := dPb A.fd.j.b A.fd.j.db
  have b0 := fun t (ht : t ∈ J) => law_slice E oJ oc A fB dB (fun _ => rfl) (fun _ _ => rfl) ht
  have PB := E.pol_De A.fd.j dB.j
  have key := still1 oJ oc (c0.sub cQ) fun T cT kT sT => by
    have l := law E oJ oc A A.fair' A.fd' (dsG' E oJ A) cT kT sT
    have p := parts oJ dQ cP cT kT sT
    rw [l] at p
    have cT' : Continuous (deriv T) := (contDiff_infty_iff_deriv.1 cT).2.continuous
    have sT' := (tsupport_deriv_subset (f := T)).trans sT
    have gi : ∀ {q : ℝ → ℝ}, ContinuousOn q J → Integrable fun t => deriv T t * q t := fun {q} cq => by
      have : Continuous fun t => deriv T t * q t := by
        refine continuous_iff_continuousAt.2 fun t => ?_
        by_cases ht : t ∈ J
        · exact cT'.continuousAt.mul (cq.continuousAt (oJ.mem_nhds ht))
        · have : deriv T =ᶠ[𝓝 t] 0 := notMem_tsupport_iff_eventuallyEq.1 fun k => ht (sT' k)
          exact (continuousAt_const (y := (0 : ℝ))).congr (this.mono fun y hy => by simp [hy])
      exact this.integrable_of_hasCompactSupport kT.deriv.mul_right
    have e : (fun t => deriv T t * (((fun t => ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (sl0 G' (pt t x))) - fun t => ∫ x : Space, QQ c K S x (jt G (pt t x))) t)) = fun t => deriv T t * (∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (sl0 G' (pt t x))) - deriv T t * ∫ x : Space, QQ c K S x (jt G (pt t x)) := by funext t; simp only [Pi.sub_apply]; ring
    refine Eq.trans ?_ (sub_eq_zero.2 (neg_injective p))
    rw [← integral_sub (gi c0) (gi cQ)]
    exact integral_congr_ae (.of_forall fun t => by simp only [Pi.sub_apply]; ring)
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using hS.thin
  have S0 : ∀ t ∈ J, ∫ x : Space, stock c K S x (jt G (pt t x)) = (∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (sl0 G' (pt t x))) - ∫ x : Space, QQ c K S x (jt G (pt t x)) := fun t ht => by
    have i0 := P0.int hS.closed oJ hS.thin le_rfl ht; have iB := PB.int hS.closed oJ hS.thin le_rfl ht; have iQ := Q.int hS.closed oJ hS.thin le_rfl ht
    simp only [place_pt] at i0 iB iQ
    rw [← add_zero (∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (sl0 G' (pt t x))), ← b0 t ht, ← integral_add i0 iB]
    refine Eq.trans ?_ (integral_sub (i0.add iB) iQ)
    refine integral_congr_ae (nz.mono fun x hx => ?_)
    have hz : place (pt t x) ∉ Z := by rwa [place_pt]
    have q := quad_at (c := c) (K := K) hS oJ A.fair (e := pt t x) ht hz
    rw [place_pt] at q
    simp only [Pi.add_apply]; rw [← q.pol_add]; unfold stock; congr 1
    have st : ∀ i l, Jst (sl0 G' (pt t x)) i l = Jst (jt G (pt t x)) i l := fun i l => A.rs _ ht hz i l
    have sv : ∀ h i, Jv (sl0 G' (pt t x)) h i = Jv (jt G (pt t x)) h i := fun h i => A.rx _ ht hz h i
    refine (pol_motion x _ _ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_).symm
    · change (0 : ℝ) + 0 = 0; ring
    · change (0 : ℝ) + 0 = 0; ring
    · intro i l; change (0 : ℝ) + 0 = 0; ring
    · intro i; change (0 : ℝ) + 0 = 0; ring
    · intro h; change (0 : Space) + 0 = 0; rw [add_zero]
    · intro i; change (0 : ℝ) + D i.succ (fun _ => 0) _ = 0; rw [D00]; ring
    · intro i; change (0 : ℝ) + D i.succ (fun _ => 0) _ = 0; rw [D00]; ring
    · intro i; change (0 : ℝ) + D i.succ (fun _ => 0) _ = 0; rw [D00]; ring
    · intro m i l; change (0 : ℝ) + D (Fin.succ m) (fun _ => 0) _ = 0; rw [D00]; ring
    · intro i l
      have o : ∀ i l, Jst (sl0 G' (pt t x) + jt (Pb G.b) (pt t x)) i l = Jst (jt G (pt t x)) i l := fun i l => by rw [aJst, st]; change _ + D 0 (fun _ => 0) _ = _; rw [D00, add_zero]
      have o' : ∀ i l, Jdb (sl0 G' (pt t x) + jt (Pb G.b) (pt t x)) i l = Jdb (jt G (pt t x)) i l := fun i l => zero_add _
      unfold jtw; simp only [o, o']
    · intro h i; unfold jga; rw [aJv, aJb, sv]; change _ + D 0 (fun _ => 0) _ + (0 + G.b _ i) = _; rw [D00]; change _ = _ + G.b _ i; ring
  intro t ht t' ht'
  rw [S0 t ht, S0 t' ht']; exact key t ht t' ht'
end
theorem s3 : S3 := by
  intro k w K S Z h ep la J G hL W oJ oc A t ht t' ht'
  have E := W.env
  have M := A.mo hL E oJ oc
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using E.home.thin
  have R : ∀ t ∈ J, total (fun e => moving (w.par S.mu) K S G e + holding (w.par S.mu) K S G e) t = ∫ x : Space, stock (w.par S.mu) K S x (jt G (pt t x)) := fun t ht => integral_congr_ae (nz.mono fun x hx => by
    have := stock_read E oJ M (e := pt t x) ht (by rwa [place_pt]); rw [place_pt] at this; exact this)
  rw [R t ht, R t' ht']; exact keep E oJ M oc t ht t' ht'
end LCC14
