import LCC20_Pairs
import LCC20_Zero
import LCC19_ShutG1
import LCC19_ShutG2
/-! WORLDS ALIKE EVERYWHERE, made of two pieces that meet at one moment z: tools for the examples (F1 to F5). Every field is a function of time that has a value from each side of z. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube door)
open LCC10 (Shape Real3)
open LCC15 (Within)
open LCC19 (Apart Inside)

/-- a function of time has a value from before z and one from after -/
def Two (z : ℝ) (φ : ℝ → ℝ) : Prop := (∃ a, Tendsto φ (𝓝[<] z) (𝓝 a)) ∧ ∃ a, Tendsto φ (𝓝[>] z) (𝓝 a)
lemma Two.of {z : ℝ} {φ : ℝ → ℝ} (h : ContinuousAt φ z) : Two z φ := ⟨⟨_, h.tendsto.mono_left nhdsWithin_le_nhds⟩, _, h.tendsto.mono_left nhdsWithin_le_nhds⟩
lemma Two.mul {z : ℝ} {φ ψ : ℝ → ℝ} (h : Two z φ) (h' : Two z ψ) : Two z fun t => φ t * ψ t := by
  obtain ⟨⟨a, ha⟩, b, hb⟩ := h; obtain ⟨⟨a', ha'⟩, b', hb'⟩ := h'
  exact ⟨⟨_, ha.mul ha'⟩, _, hb.mul hb'⟩
/-- two functions, one before and one from z on -/
lemma Two.parts {z : ℝ} {φ a b : ℝ → ℝ} (ca : ContinuousAt a z) (cb : ContinuousAt b z) (ha : ∀ t < z, φ t = a t) (hb : ∀ t > z, φ t = b t) : Two z φ :=
  ⟨⟨a z, (ca.tendsto.mono_left nhdsWithin_le_nhds).congr' (by filter_upwards [self_mem_nhdsWithin] with t h using (ha t h).symm)⟩, b z, (cb.tendsto.mono_left nhdsWithin_le_nhds).congr' (by filter_upwards [self_mem_nhdsWithin] with t h using (hb t h).symm)⟩

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A z : ℝ} {S S' : Story k}

lemma one_apart (J : Set ℝ) (z : ℝ) : Apart J {z} := fun s _ => by
  by_cases h : s = z
  · subst h; exact self_mem_nhdsWithin
  · exact nhdsWithin_le_nhds (isOpen_compl_singleton.mem_nhds h)
lemma sides_ev (oJ : IsOpen J) {f : Event → ℝ} {φ : ℝ → ℝ} (h : ∀ e : Event, e 0 ∈ J \ {z} → f e = φ (e 0)) (t : Two z φ) : Sides J {z} f := fun e he => by
  have ez : e 0 = z := he.2
  have nr : ∀ᶠ u : Event in 𝓝 e, u 0 ∈ J := time_cont.continuousAt.eventually (oJ.mem_nhds he.1)
  obtain ⟨⟨a, ha⟩, b, hb⟩ := t
  rw [← ez] at ha hb
  refine ⟨⟨a, (ha.comp (At_time (O := Iio (e 0)))).congr' ?_⟩, b, (hb.comp (At_time (O := Ioi (e 0)))).congr' ?_⟩
  · filter_upwards [nhdsWithin_le_nhds nr, self_mem_nhdsWithin] with u h1 h2
    exact (h u ⟨h1, fun q => (ne_of_lt h2) (q.trans ez.symm)⟩).symm
  · filter_upwards [nhdsWithin_le_nhds nr, self_mem_nhdsWithin] with u h1 h2
    exact (h u ⟨h1, fun q => (ne_of_gt h2) (q.trans ez.symm)⟩).symm
lemma sides_zero {Z : Set ℝ} {f : Event → ℝ} (h : ∀ e, f e = 0) : Sides J Z f := fun e _ => by
  rw [show f = fun _ => 0 from funext h]; exact ⟨⟨0, tendsto_const_nhds⟩, 0, tendsto_const_nhds⟩
/-- the slope in space of what is, near by, a function of time -/
lemma flat_slope (oU : IsOpen J) {f : Event → ℝ} {φ : ℝ → ℝ} (h : ∀ e : Event, e 0 ∈ J → f e = φ (e 0)) (c : Fin 3) {e : Event} (he : e 0 ∈ J) : D c.succ f e = 0 := by
  have q : f =ᶠ[𝓝 e] fun u => φ (u 0) := (time_cont.continuousAt.eventually (oU.mem_nhds he)).mono fun u hu => h u hu
  unfold LCC2.D; rw [q.fderiv_eq]; exact timeline φ c e

/-- ITS FIELDS ARE FUNCTIONS OF TIME: clock's rate n, shape x, k_ij b, flux p, even numbers nu and mu, places r (n', x', r' their slopes); no potential, no kap, none of the vectors that keep them even -/
structure Alone (J : Set ℝ) (z : ℝ) (S : Story k) (n n' nu mu : ℝ → ℝ) (x x' b : Fin 3 → Fin 3 → ℝ → ℝ) (p : Fin 3 → ℝ → ℝ) (r r' : Fin k → Fin 3 → ℝ → ℝ) : Prop where
  N : ∀ e, S.N e = n (e 0)
  h : ∀ e i j, S.h e i j = x i j (e 0)
  y : ∀ e, S.F.y e = 0
  P : ∀ e i, S.F.P e i = p i (e 0)
  nu : ∀ e, S.F.nu e = nu (e 0)
  kap : ∀ e, S.F.kap e = 0
  mu : ∀ e, S.F.mu e = mu (e 0)
  keep : ∀ e, S.F.Q e = 0 ∧ S.F.Z e = 0 ∧ S.F.Xi e = 0
  v : ∀ j e i, S.F.v j e i = r j i (e 0)
  dn : ∀ t ∈ J \ {z}, HasDerivAt n (n' t) t
  dx : ∀ i j, ∀ t ∈ J \ {z}, HasDerivAt (x i j) (x' i j t) t
  bend : ∀ e, e 0 ∈ J \ {z} → ∀ i j, S.bend e i j = b i j (e 0)
  dv : ∀ j i, ∀ t ∈ J \ {z}, HasDerivAt (r j i) (r' j i t) t

section alone
variable {n n' nu mu : ℝ → ℝ} {x x' b : Fin 3 → Fin 3 → ℝ → ℝ} {p : Fin 3 → ℝ → ℝ} {r r' : Fin k → Fin 3 → ℝ → ℝ} (oJ : IsOpen J) (a : Alone J z S n n' nu mu x x' b p r r')
include oJ a
/-- such a world is made of pieces -/
theorem Alone.halves (M : LCC19.Motion w K (J \ {z}) A S) (tn : Two z n) (tn' : Two z n') (cx : ∀ i j, ContinuousAt (x i j) z) (rx : ∀ e : Event, e 0 = z → Real3 (S.h e)) (tx' : ∀ i j, Two z (x' i j)) (tb : ∀ i j, Two z (b i j)) (tp : ∀ i, Two z (p i))
    (tnu : Two z nu) (tmu : Two z mu) (cv : ∀ j i, ContinuousAt (r j i) z) (tv' : ∀ j i, Two z (r' j i)) (low : ∃ c > 0, ∀ᶠ s in 𝓝[≠] z, c ≤ n s)
    (slow : ∃ c < 1, ∀ᶠ s in 𝓝[≠] z, ∀ j, ∑ i, ∑ l, x i l s * r' j i s * r' j l s ≤ c * n s ^ 2) (hz : z ∈ J) (thr : ContDiff ℝ 1 w.thr) : Halves w K J {z} A S := by
  have oU : IsOpen (J \ {z}) := oJ.sdiff isClosed_singleton
  have eN : S.N = fun e => n (e 0) := funext a.N
  have eh : ∀ i j, (fun u => S.h u i j) = fun e => x i j (e 0) := fun i j => funext fun e => a.h e i j
  have ev : ∀ j i, (fun u => S.F.v j u i) = fun e => r j i (e 0) := fun j i => funext fun e => a.v j e i
  have nil : ∀ (c : Fin 4) (e : Event), D c (fun _ : Event => (0 : ℝ)) e = 0 := fun c e => dD_const c (fun _ _ => rfl) e
  have at0 : ∀ {φ : ℝ → ℝ} {e : Event}, ContinuousAt φ (e 0) → ContinuousAt (fun u : Event => φ (u 0)) e := fun h => ContinuousAt.comp (f := fun u : Event => u 0) h time_cont.continuousAt
  have nJ : ∀ᶠ s in 𝓝[≠] z, s ∈ J \ {z} := by filter_upwards [nhdsWithin_le_nhds (oJ.mem_nhds hz), self_mem_nhdsWithin] with s h h' using ⟨h, h'⟩
  exact
  { between := M
    shape := fun e he => ⟨continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => by rw [eh]; exact at0 (by rw [show e 0 = z from he.2]; exact cx i j), rx e he.2⟩
    places := fun j e he => by
      have t : ContinuousAt (fun u => fun i : Fin 3 => S.F.v j u i) e := continuousAt_pi.2 fun i => by rw [ev]; exact at0 (by rw [show e 0 = z from he.2]; exact cv j i)
      exact ContinuousAt.comp (g := fun x : Fin 3 → ℝ => (WithLp.toLp 2 x : Space)) (f := fun u => fun i : Fin 3 => S.F.v j u i) (PiLp.continuous_toLp 2 fun _ : Fin 3 => ℝ).continuousAt t
    clock := ⟨sides_ev oJ (fun e _ => a.N e) tn, Fin.cases (sides_ev oJ (fun e he => by rw [eN]; exact timeD (a.dn _ he)) tn') fun c => sides_zero fun e => by rw [eN]; exact timeline n c e⟩
    lengths := fun i j => ⟨Fin.cases (sides_ev oJ (fun e he => by rw [eh]; exact timeD (a.dx i j _ he)) (tx' i j)) fun c => sides_zero fun e => by rw [eh]; exact timeline _ c e,
      fun c d => sides_zero fun e => by rw [eh, show D d.succ (fun e : Event => x i j (e 0)) = fun _ => 0 from funext fun e => timeline _ d e]; exact nil _ e⟩
    bend := fun i j => ⟨sides_ev oJ (fun e he => a.bend e he i j) (tb i j), fun c => sides_ev oJ (φ := fun _ => 0) (fun e he => flat_slope oU (fun u hu => a.bend u hu i j) c he) (.of continuousAt_const)⟩
    push := ⟨⟨sides_zero a.y, fun c => sides_zero fun e => by rw [show S.F.y = fun _ => 0 from funext a.y]; exact nil _ e⟩, fun i => sides_ev oJ (fun e _ => a.P e i) (tp i)⟩
    even := ⟨sides_ev oJ (fun e _ => a.nu e) tnu, sides_zero a.kap, sides_ev oJ (fun e _ => a.mu e) tmu⟩
    keep := fun i => ⟨sides_zero fun e => by rw [(a.keep e).1]; rfl, sides_zero fun e => by rw [(a.keep e).2.1]; rfl, sides_zero fun e => by rw [(a.keep e).2.2]; rfl⟩
    speeds := fun j i => Fin.cases (sides_ev oJ (fun e he => by rw [ev]; exact timeD (a.dv j i _ he)) (tv' j i)) fun c => sides_zero fun e => by rw [ev]; exact timeline _ c e
    rate := fun t ht => by
      obtain ⟨c, c0, h⟩ := low
      rw [show t = z from ht.2]
      exact ⟨c, c0, h.mono fun s hs e he => by rw [a.N, he]; exact hs⟩
    slow := fun t ht => by
      obtain ⟨c, c1, h⟩ := slow
      rw [show t = z from ht.2]
      refine ⟨c, c1, (h.and nJ).mono fun s hs j e he => ?_⟩
      have d : ∀ i, D 0 (fun u => S.F.v j u i) e = r' j i s := fun i => by rw [ev, timeD (a.dv j i _ (by rw [he]; exact hs.2)), he]
      have t : (spot (S.F.v j) e) 0 = s := (spot_time _ e).trans he
      simp only [d, a.h, a.N, t]; exact hs.1 j
    thr := fun _ _ _ _ => thr.contDiffAt }
omit oJ in
/-- the names, one by one -/
theorem Alone.now (cn : Tendsto n (𝓝[<] z) (𝓝 (n z))) (cp : ∀ i, Tendsto (p i) (𝓝[<] z) (𝓝 (p i z))) (cnu : ContinuousAt nu z) (cmu : ContinuousAt mu z) : Now J {z} S := fun e he => by
  have ez : e 0 = z := he.2
  have at0 : ∀ {φ : ℝ → ℝ} {f : Event → ℝ}, (∀ e, f e = φ (e 0)) → Tendsto φ (𝓝[<] z) (𝓝 (φ z)) → Before f e (f e) := fun {φ f} q h => by
    rw [← ez] at h
    unfold Before; rw [q e, show f = fun e => φ (e 0) from funext q]; exact h.comp (At_time (O := Iio (e 0)))
  exact ⟨at0 a.N cn, at0 (φ := fun _ => 0) a.y tendsto_const_nhds, fun i => at0 (fun e => a.P e i) (cp i), at0 a.nu (cnu.tendsto.mono_left nhdsWithin_le_nhds), at0 (φ := fun _ => 0) a.kap tendsto_const_nhds, at0 a.mu (cmu.tendsto.mono_left nhdsWithin_le_nhds)⟩
omit oJ in
theorem Alone.paced (cn : ContinuousAt n z) (cx : ∀ i j, ContinuousAt (x i j) z) : Paced J {z} A S := fun t ht => by
  rw [show t = z from ht.2]
  have q : ∀ (s : ℝ) (y : Fin 3 → ℝ), S.root (Fin.cons s y) * S.N (Fin.cons s y) = √(Matrix.of fun i j => x i j s).det * n s := fun s y => by
    unfold Story.root; rw [a.N, show S.h (Fin.cons s y) = fun i j => x i j s from funext fun i => funext fun j => a.h _ i j]; rfl
  simp only [q, setIntegral_const, smul_eq_mul]
  have cd : ContinuousAt (fun s => (Matrix.of fun i j => x i j s).det) z := by
    have q : (fun s => (Matrix.of fun i j => x i j s).det) = fun s => (fun h : Shape => (Matrix.of h).det) (fun i j => x i j s) := rfl
    rw [q]
    refine ContinuousAt.comp (g := fun h : Shape => (Matrix.of h).det) (f := fun s => (fun i j => x i j s : Shape)) ?_ (continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => cx i j)
    have : Continuous fun h : Shape => (Matrix.of h : Matrix (Fin 3) (Fin 3) ℝ) := continuous_id
    exact this.matrix_det.continuousAt
  exact continuousAt_const.mul (cd.sqrt.mul cn)
omit oJ in
theorem Alone.still (cp : ∀ i, ContinuousAt (p i) z) : Still w J {z} S := fun e he q hq _ _ => by
  have ez : e 0 = z := he.2
  have nb : (𝓝[{u : Event | e 0 < u 0}] e).NeBot := At_ne (O := Ioi (e 0)) inferInstance
  ext i
  have c : ContinuousAt (fun u => S.F.P u i) e := by
    rw [show (fun u => S.F.P u i) = fun u : Event => p i (u 0) from funext fun u => a.P u i]
    exact ContinuousAt.comp (f := fun u : Event => u 0) (g := p i) (by rw [ez]; exact cp i) time_cont.continuousAt
  exact tendsto_nhds_unique (hq i) (c.tendsto.mono_left nhdsWithin_le_nhds)
theorem Alone.idle (hv : ∀ j i, ∀ t ∈ J \ {z}, r' j i t = 0) : Idle K J {z} S := fun j e he _ i => by
  have ev : (fun u => S.F.v j u i) = fun e => r j i (e 0) := funext fun e => a.v j e i
  obtain ⟨⟨u, hu⟩, u', hu'⟩ := sides_ev (z := z) oJ (f := D 0 fun u => S.F.v j u i) (φ := fun _ => 0) (fun e he => by rw [ev, timeD (a.dv j i _ he), hv j i _ he]) (.of continuousAt_const) e he
  have n1 : (𝓝[{u : Event | u 0 < e 0}] e).NeBot := At_ne (O := Iio (e 0)) inferInstance
  have n2 : (𝓝[{u : Event | e 0 < u 0}] e).NeBot := At_ne (O := Ioi (e 0)) inferInstance
  have nr : ∀ᶠ y : Event in 𝓝 e, y 0 ∈ J := time_cont.continuousAt.eventually (oJ.mem_nhds he.1)
  have z0 : ∀ y : Event, y 0 ∈ J → y 0 ≠ e 0 → D 0 (fun u => S.F.v j u i) y = 0 := fun y h h' => by
    have hy : y 0 ∈ J \ {z} := ⟨h, fun q => h' (q.trans (show e 0 = z from he.2).symm)⟩
    rw [ev, timeD (a.dv j i _ hy), hv j i _ hy]
  refine ⟨0, tendsto_const_nhds.congr' ?_, tendsto_const_nhds.congr' ?_⟩
  · filter_upwards [nhdsWithin_le_nhds nr, self_mem_nhdsWithin] with y h h' using (z0 y h (ne_of_lt h')).symm
  · filter_upwards [nhdsWithin_le_nhds nr, self_mem_nhdsWithin] with y h h' using (z0 y h (ne_of_gt h')).symm
/-- if k_ij does not jump, and no matter with rest mass moves, the action allows such a world at all times, whatever else may jump -/
theorem Alone.steady (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J {z} A S) (cb : ∀ i j, ∃ c, Tendsto (b i j) (𝓝[≠] z) (𝓝 c)) (hv : ∀ j, (∀ q, (K j).M q = 0) ∨ ∀ i, ∀ t ∈ J \ {z}, r' j i t = 0) : LCC12.Steady w K J S.F S.l := by
  have ap := one_apart J z
  have oU : IsOpen (J \ {z}) := oJ.sdiff isClosed_singleton
  have M := W.between
  choose B hB using cb
  refine accept oJ ap hA hK W ⟨fun t ht X sX e he => ?_, fun t ht j i e he => ?_⟩
  · have tz : t = z := ht.2
    subst tz
    have H1 := half_of oJ ap hA hK W ht.1 (O := Iio t) (Or.inr ⟨rfl, Or.inl rfl⟩)
    have H2 := half_of oJ ap hA hK W ht.1 (O := Ioi t) (Or.inr ⟨rfl, Or.inr rfl⟩)
    have s := W.shape e (by rw [he]; exact ht)
    have key : ∀ {O : Set ℝ}, Half w (J \ {t}) O t S → O ⊆ {t}ᶜ → val O (cov w S X) e = cv w (S.h e) (fun i j => B i j) 0 X := fun {O} H sO => by
      have nr := At_ev (e := e) (p := fun s => s ∈ J \ {t}) (by rw [he]; exact H.near)
      refine val_eq H.ne he (cov_lim oU M nr s.2 (s.1.tendsto.mono_left At_le) (fun i j => ?_) (fun c => ?_) X sX)
      · have c : Tendsto (fun u : Event => b i j (u 0)) (At O e) (𝓝 (B i j)) := ((hB i j).mono_left (nhdsWithin_mono _ sO)).comp (by have := At_time (O := O) (e := e); rwa [he] at this)
        exact c.congr' (nr.mono fun u hu => (a.bend u hu i j).symm)
      · refine tendsto_const_nhds.congr' (nr.mono fun u hu => (flat_slope oU (φ := fun s => √(Matrix.of fun i j => x i j s).det / n s) (fun u _ => ?_) c hu).symm)
        unfold LCC15.Drift.fo Story.root; rw [a.N, show S.h u = fun i j => x i j (u 0) from funext fun i => funext fun j => a.h _ i j]
    rw [key H1 fun s hs => (ne_of_lt hs), key H2 fun s hs => (ne_of_gt hs)]
  · have tz : t = z := ht.2
    subst tz
    have z0 : ∀ u : Event, u 0 ∈ J \ {t} → mo K S j i u = 0 := fun u hu => by
      unfold mo
      rcases hv j with h | h
      · rw [h, zero_mul]
      · have d : LCC13.dash (S.F.v j) u = 0 := by
          ext i
          show D 0 (fun y => S.F.v j y i) u = 0
          rw [show (fun u => S.F.v j u i) = fun e => r j i (e 0) from funext fun e => a.v j e i, timeD (a.dv j i _ hu), h i _ hu]
        unfold Story.mom; rw [d]; simp
    have key : ∀ {O : Set ℝ}, Sid {t} t O → val O (mo K S j i) e = 0 := fun {O} hO => by
      have nr := At_ev (e := e) (p := fun s => s ∈ J \ {t}) (by rw [he]; exact sid_near oJ ap ht.1 hO)
      exact val_eq (sid_ne hO) he (tendsto_const_nhds.congr' (nr.mono fun u hu => (z0 u hu).symm))
    rw [key (Or.inr ⟨rfl, Or.inl rfl⟩), key (Or.inr ⟨rfl, Or.inr rfl⟩)]
end alone

/-- worlds of one shape and one k_ij grow alike -/
lemma grow_same {e : Event} (h : S'.h e = S.h e) (b : S'.bend e = S.bend e) : S'.grow e = S.grow e := by
  have m : S'.mb e = S.mb e := by unfold Story.mb Story.q; rw [h, b]
  rw [grow_tr, grow_tr, m]
/-- the limits read a slice's clock, potential, shape and rate of growth, and nothing else -/
lemma within_same {t : ℝ} (h : ∀ e : Event, e 0 = t → S'.N e = S.N e ∧ S'.F.y e = S.F.y e ∧ S'.h e = S.h e) (g : ∀ e : Event, e 0 = t → 3 * w.Lam ≤ S'.grow e ^ 2) (W : Within w K A t S) : Within w K A t S' := by
  obtain ⟨lo, hi, d, C, R, T⟩ := W
  have r : ∀ e, e 0 = t → S'.root e = S.root e := fun e he => by unfold Story.root; rw [(h e he).2.2]
  have bk : bulk A t S' = bulk A t S := Sum_congr fun e he => r e he
  have c1 : calm K A t S' = calm K A t S := by unfold calm; rw [bk]
  have c2 : mass K A t S' = mass K A t S := by unfold mass; rw [bk]
  have c3 : charge K A t S' = charge K A t S := by unfold charge; rw [bk]
  refine ⟨lo, hi, d, C, ⟨⟨R.rate.1, fun e he => by rw [(h e he).1]; exact R.rate.2 e he⟩, fun e e' he he' => ?_, g, fun f cf gf z0 => ?_, by rw [c1, c2]; exact R.thin⟩, ⟨T.eps, T.rate, T.depth, by rw [c1, c2, c3]; exact T.thin⟩⟩
  · unfold Story.Y; rw [(h e he).1, (h e he).2.1, (h e' he').1, (h e' he').2.1]; exact R.depth e e' he he'
  · have e1 : ∀ q : Event → ℝ, (∫ x in cube A, S'.root (Fin.cons t x) * q (Fin.cons t x)) = ∫ x in cube A, S.root (Fin.cons t x) * q (Fin.cons t x) := fun q =>
      Sum_congr (A := A) (t := t) (f := fun e => S'.root e * q e) (g := fun e => S.root e * q e) fun e he => by rw [r e he]
    have e2 : (∫ x in cube A, S'.root (Fin.cons t x) * ∑ i : Fin 3, ∑ j : Fin 3, (Matrix.of (S'.h (Fin.cons t x)))⁻¹ i j * D i.succ f (Fin.cons t x) * D j.succ f (Fin.cons t x)) = ∫ x in cube A, S.root (Fin.cons t x) * ∑ i : Fin 3, ∑ j : Fin 3, (Matrix.of (S.h (Fin.cons t x)))⁻¹ i j * D i.succ f (Fin.cons t x) * D j.succ f (Fin.cons t x) :=
      Sum_congr (A := A) (t := t) (f := fun e => S'.root e * ∑ i : Fin 3, ∑ j : Fin 3, (Matrix.of (S'.h e))⁻¹ i j * D i.succ f e * D j.succ f e) (g := fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, (Matrix.of (S.h e))⁻¹ i j * D i.succ f e * D j.succ f e) fun e he => by rw [r e he, (h e he).2.2]
    have L := R.long f cf gf (by rw [← e1 f]; exact z0)
    rw [e2, e1 fun e => f e ^ 2]; exact L
/-- at a moment nothing is asked of the rate of growth -/
lemma inside_same {t : ℝ} (h : ∀ e : Event, e 0 = t → S'.N e = S.N e ∧ S'.F.y e = S.F.y e ∧ S'.h e = S.h e) (W : Within w K A t S) : Inside w K A t S' :=
  within_same (w := { w with Lam := 0 }) h (fun e _ => by show 3 * (0 : ℝ) ≤ S'.grow e ^ 2; rw [mul_zero]; exact sq_nonneg _) (LCC19.Shut.within_inside W)
end LCC20
