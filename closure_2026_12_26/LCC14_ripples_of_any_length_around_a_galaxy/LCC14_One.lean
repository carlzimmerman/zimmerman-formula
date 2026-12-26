import LCC14_S1
/-! S1: the sum over space and time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread grad)
open LCC10
open LCC11 (fat fat_compact fat_sub fat_time fat_spot)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G G' : Rip k} {C D' : Set Event} {r : ℝ} {e : Event}

/-! ### the leftover sum of slopes -/
lemma flat_int {H : Event → ℝ} (h : LocallyLipschitz H) (hc : HasCompactSupport H) (v : Event) : Integrable fun x => fderiv ℝ H x v := by
  obtain ⟨K, hK⟩ := lips h hc
  have cs : HasCompactSupport fun x => fderiv ℝ H x v := (hc.fderiv ℝ).comp_left (g := fun l : Event →L[ℝ] ℝ => l v) rfl
  have i : IntegrableOn (fun x => fderiv ℝ H x v) (tsupport fun x => fderiv ℝ H x v) := Measure.integrableOn_of_bounded (M := K * ‖v‖) (cs.isCompact.measure_lt_top (μ := volume)).ne (measurable_fderiv_apply_const ℝ H v).aestronglyMeasurable
    (Eventually.of_forall fun x => ((fderiv ℝ H x).le_opNorm v).trans (mul_le_mul_of_nonneg_right (norm_fderiv_le_of_lipschitz ℝ hK) (norm_nonneg _)))
  exact (integrableOn_iff_integrable_of_support_subset (subset_tsupport _)).1 i
lemma net1 {F F' : Fin 4 → Event → ℝ} (hC : IsCompact C) (h : ∀ c, ∀ e ∈ C, Lat (F c) e) (h' : ∀ c, ∀ e ∈ C, Lat (F' c) e) (off : ∀ c, ∀ e ∉ C, F' c e = F c e)
    (hd : ∀ᵐ e, e ∈ C → ∀ c, DifferentiableAt ℝ (F c) e ∧ DifferentiableAt ℝ (F' c) e) :
    Integrable (fun e => ∑ c, D c (F' c) e - ∑ c, D c (F c) e) ∧ ∫ e, (∑ c, D c (F' c) e - ∑ c, D c (F c) e) = 0 := by
  have l : ∀ c, LocallyLipschitz fun e => F' c e - F c e := fun c e => by
    by_cases he : e ∈ C
    · exact (h' c e he).sub (h c e he)
    · exact (Lat.const (0 : ℝ)).congr (by filter_upwards [hC.isClosed.isOpen_compl.mem_nhds he] with z hz; rw [off c z hz, sub_self])
  have s : ∀ c, HasCompactSupport fun e => F' c e - F c e := fun c => HasCompactSupport.intro hC fun e he => by rw [off c e he, sub_self]
  have e : (fun e => ∑ c, D c (F' c) e - ∑ c, D c (F c) e) =ᵐ[volume] fun e => ∑ c : Fin 4, fderiv ℝ (fun e => F' c e - F c e) e (Pi.single c 1) := by
    filter_upwards [hd] with e hde
    rw [← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun c _ => ?_
    by_cases he : e ∈ C
    · obtain ⟨a, b⟩ := hde he c
      rw [fderiv_fun_sub b a]; rfl
    · have o : ∀ᶠ z in 𝓝 e, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds he
      have z : fderiv ℝ (fun e => F' c e - F c e) e = 0 := by
        rw [(show (fun e => F' c e - F c e) =ᶠ[𝓝 e] fun _ => 0 from o.mono fun z hz => by simp only [off c z hz, sub_self]).fderiv_eq]; simp
      rw [z, D_near (o.mono fun z hz => off c z hz) c]; simp
  have i := fun c => flat_int (l c) (s c) (Pi.single c 1)
  refine ⟨(integrable_finsetSum _ fun c _ => i c).congr e.symm, ?_⟩
  rw [integral_congr_ae e, integral_finsetSum _ fun c _ => i c]
  exact Finset.sum_eq_zero fun c _ => flat volume (l c) (s c) _

section
variable (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (hG : Fair Z J G)
include hS oJ hG
lemma lat_curl (he : e 0 ∈ J) (h : Fit S G r e) (c : Fin 4) : Lat (curlF (tick S G r) (fun z => r • G.b z) (shape S G r) c) e := by
  have n := hS.n.lat isOpen_univ (e := e) trivial; have f := hS.f.lat isOpen_univ (e := e) trivial
  have x : Lat (size S G r) e := f.add ((Lat.const r).mul (hG.d.lat oJ he))
  have t : Lat (tick S G r) e := (n.add ((Lat.const r).mul (hG.a.lat oJ he))).div x h.x.ne'
  have s : ∀ i j, Lat (fun z => shape S G r z i j) e := fun i j => (x.pow 4).mul ((Lat.const _).add ((Lat.const r).mul ((hG.s.ij oJ i j).lat oJ he)))
  have d : Lat (fun z => (Matrix.of (shape S G r z)).det) e := by
    simp only [Matrix.det_fin_three, Matrix.of_apply]
    exact (((((((s 0 0).mul (s 1 1)).mul (s 2 2)).sub (((s 0 0).mul (s 1 2)).mul (s 2 1))).sub (((s 0 1).mul (s 1 0)).mul (s 2 2))).add (((s 0 1).mul (s 1 2)).mul (s 2 0))).add (((s 0 2).mul (s 1 0)).mul (s 2 1))).sub (((s 0 2).mul (s 1 1)).mul (s 2 0))
  have F : Lat (Fo (tick S G r) (shape S G r)) e := (d.post (φ := fun y : ℝ => √y) (Real.contDiffAt_sqrt h.det.ne')).div t h.tick.ne'
  have b : ∀ i, Lat (fun z => (r • G.b z) i) e := fun i => (Lat.const r).mul ((hG.b.i oJ i).lat oJ he)
  have v : ∀ c i, Lat (fun z => vD (fun z => r • G.b z) z c i) e := fun c i => by
    refine ((Lat.const r).mul (((hG.b.i oJ i).D oJ c).lat oJ he)).congr ?_
    filter_upwards [(isOpen_time oJ).mem_nhds he] with y hy
    unfold vD LCC2.D
    rw [show (fun z => (r • G.b z) i) = fun z => r * G.b z i from rfl, fderiv_const_mul ((hG.b.i oJ i).2.1 y hy)]; rfl
  refine Fin.cases ?_ (fun i => ?_) c
  · exact (F.mul (Lat.sum _ fun i => v _ i)).neg
  · exact F.mul (((v 0 i).add ((b i).mul (Lat.sum _ fun j => v _ j))).sub (Lat.sum _ fun j => (b j).mul (v _ i)))
lemma curl_cd1 (he : e 0 ∈ J) (hz : place e ∉ Z) (h : Fit S G r e) (c : Fin 4) : ContDiffAt ℝ 1 (curlF (tick S G r) (fun z => r • G.b z) (shape S G r) c) e :=
  curlF_cd (tick_cd hS oJ hG he hz h.x) (fun i => contDiffAt_const.mul ((smooth_at hS oJ hG he hz).2.2.2.2.1 i)) (shape_cd hS oJ hG he hz) h.tick h.det c
end

/-! ### off the piece -/
section
variable (s : Same C G G') (hC : IsCompact C)
include s hC
lemma off_near (he : e ∉ C) (r : ℝ) : ∀ᶠ z in 𝓝 e, size S G' r z = size S G r z ∧ tick S G' r z = tick S G r z ∧ shape S G' r z = shape S G r z ∧ G'.b z = G.b z ∧ G'.l z = G.l z ∧ G'.u z = G.u z ∧ G'.p z = G.p z ∧ ∀ j, G'.x j z = G.x j z := by
  filter_upwards [hC.isClosed.isOpen_compl.mem_nhds he] with z hz
  obtain ⟨a, d, s, b, l, u, p, x⟩ := s z hz
  have h : shape S G' r z = shape S G r z := by funext i j; simp only [shape, size, d, s]
  refine ⟨?_, ?_, h, b, l, u, p, x⟩ <;> simp only [size, tick, a, d]
lemma curl_off (he : e ∉ C) (r : ℝ) (c : Fin 4) : curlF (tick S G' r) (fun z => r • G'.b z) (shape S G' r) c e = curlF (tick S G r) (fun z => r • G.b z) (shape S G r) c e := by
  have o := off_near s hC (S := S) he r
  have v : ∀ c i, vD (fun z => r • G'.b z) e c i = vD (fun z => r • G.b z) e c i := fun c i => D_near (o.mono fun z hz => by simp only [hz.2.2.2.1]) c
  obtain ⟨_, a, b, d, _⟩ := o.self_of_nhds
  refine Fin.cases ?_ (fun i => ?_) c
  · simp only [curlF, Fin.cons_zero, Fo, v, a, b]
  · simp only [curlF, Fin.cons_succ, Fo, v, a, b, d]
/-- the action does not change where the ripple does not, near e and where the bits of e stand -/
lemma dens_off (he : e ∉ C) (hs : ∀ j, (K j).M (place e) = 0 ∧ (K j).m (place e) = 0 ∨ spot (fun z => r • G.x j z) e ∉ C) :
    LCC11.dens w K (world S G' r) (fun z => r • G'.l z) e = LCC11.dens w K (world S G r) (fun z => r • G.l z) e := by
  have o := off_near s hC (S := S) he r
  have hg : (world S G' r).g =ᶠ[𝓝 e] (world S G r).g := by filter_upwards [o] with z hz; simp only [world, hz.2.1, hz.2.2.1, hz.2.2.2.1]
  have hy : (world S G' r).y =ᶠ[𝓝 e] (world S G r).y := by filter_upwards [o] with z hz; simp only [world, hz.2.1, hz.2.2.2.2.2.1]
  have hP : (world S G' r).P e = (world S G r).P e := by simp only [world, o.self_of_nhds.2.2.1, o.self_of_nhds.2.2.2.2.2.2.1]
  have hv : ∀ j, (world S G' r).v j =ᶠ[𝓝 e] (world S G r).v j := fun j => by filter_upwards [o] with z hz; simp only [world, hz.2.2.2.2.2.2.2 j]
  have sl : slopes (world S G' r).g e = slopes (world S G r).g e := by funext c i j; exact D_near (hg.mono fun z hz => by simp only [hz]) c
  have sp : spread (fun z => r • G'.l z) e = spread (fun z => r • G.l z) e := Finset.sum_congr rfl fun i _ => D_near (o.mono fun z hz => by simp only [hz.2.2.2.2.1]) _
  have al : ∀ {φ φ' : Event → ℝ} (V : Space), φ' =ᶠ[𝓝 e] φ → along V φ' e = along V φ e := fun V h => by unfold along; simp only [D_near h]
  have L : ∀ V, LCC9.lift (world S G' r).g V e = LCC9.lift (world S G r).g V e := fun V => by
    unfold LCC9.lift along; rw [hg.self_of_nhds]; congr 1
    exact Finset.sum_congr rfl fun i _ => by rw [D_near (F := fun z => lapse ((world S G r).g z)) (F' := fun z => lapse ((world S G' r).g z)) (hg.mono fun z hz => by simp only [hz])]
  have b : ∑ j, bit ((K j).M (place e)) ((K j).m (place e)) (K j).f ((world S G' r).g (spot ((world S G' r).v j) e)) ((world S G' r).y (spot ((world S G' r).v j) e)) ((world S G' r).kap (spot ((world S G' r).v j) e)) (pace ((world S G' r).v j) e)
      = ∑ j, bit ((K j).M (place e)) ((K j).m (place e)) (K j).f ((world S G r).g (spot ((world S G r).v j) e)) ((world S G r).y (spot ((world S G r).v j) e)) ((world S G r).kap (spot ((world S G r).v j) e)) (pace ((world S G r).v j) e) := by
    refine Finset.sum_congr rfl fun j _ => ?_
    rcases hs j with ⟨a, b⟩ | h
    · unfold bit; rw [a, b]; ring
    · have p : spot ((world S G' r).v j) e = spot ((world S G r).v j) e := by rw [spot_emb, spot_emb, (hv j).self_of_nhds]
      have q : pace ((world S G' r).v j) e = pace ((world S G r).v j) e := by unfold pace; congr 1; funext i; exact D_near ((hv j).mono fun z hz => by simp only [hz]) 0
      rw [p, q]
      obtain ⟨_, a, b, d, _, u, _⟩ := (off_near s hC (S := S) h r).self_of_nhds
      simp only [world, a, b, d, u]
  unfold LCC11.dens LCC11.lift LCC9.dens LCC3.dens
  rw [b, sl, sp, L, L, al _ hy, hg.self_of_nhds, hy.self_of_nhds, hP]
  rfl
end

lemma mv_off (s : Same C G G') (hC : IsCompact C) (he : e ∉ C) : moving (w.par S.mu) K S G' e - holding (w.par S.mu) K S G' e = moving (w.par S.mu) K S G e - holding (w.par S.mu) K S G e := by
  have o : ∀ᶠ z in 𝓝 e, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds he
  obtain ⟨a, d, s1, b, l, u, p, x⟩ := s e he
  have Da : ∀ c, D c G'.a e = D c G.a e := fun c => D_near (o.mono fun z hz => (s z hz).1) c
  have Dd : ∀ c, D c G'.d e = D c G.d e := fun c => D_near (o.mono fun z hz => (s z hz).2.1) c
  have Du : ∀ c, D c G'.u e = D c G.u e := fun c => D_near (o.mono fun z hz => (s z hz).2.2.2.2.2.1) c
  have Ds : ∀ c i j, D c (fun z => G'.s z i j) e = D c (fun z => G.s z i j) e := fun c i j => D_near (o.mono fun z hz => by simp only [(s z hz).2.2.1]) c
  have Db : ∀ c i, D c (fun z => G'.b z i) e = D c (fun z => G.b z i) e := fun c i => D_near (o.mono fun z hz => by simp only [(s z hz).2.2.2.1]) c
  have Dl : ∀ c i, D c (fun z => G'.l z i) e = D c (fun z => G.l z i) e := fun c i => D_near (o.mono fun z hz => by simp only [(s z hz).2.2.2.2.1]) c
  have Dx : ∀ j c i, D c (fun z => G'.x j z i) e = D c (fun z => G.x j z i) e := fun j c i => D_near (o.mono fun z hz => by simp only [(s z hz).2.2.2.2.2.2.2 j]) c
  have Dc : ∀ c, D c (beat S G') e = D c (beat S G) e := fun c => D_near (o.mono fun z hz => by simp only [beat, (s z hz).1, (s z hz).2.1]) c
  unfold moving holding twist swell gait bent strain pull veer LCC9.spread LCC9.grad
  simp only [Da, Dd, Du, Ds, Db, Dl, Dx, Dc, a, d, s1, b, u, p, x]
  simp only [beat, a, d]

/-- the change of the action, summed over one bounded piece -/
lemma shift_eq (hL : w.Lam = 0) (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (hG' : Fair Z J G') (cC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (s : Same C G G') :
    ∃ D' δ, IsCompact D' ∧ D' ⊆ {e | e 0 ∈ J} ∧ C ⊆ D' ∧ 0 < δ ∧ ∀ r, |r| ≤ δ → IntegrableOn (fun e => core w K S G' r e - core w K S G r e) {e ∈ D' | place e ∉ Z} ∧ shift w K S G G' r = ∫ e in {e ∈ D' | place e ∉ Z}, (core w K S G' r e - core w K S G r e) := by
  obtain ⟨R, hR⟩ := hS.ends
  -- the times of C, and all places with matter at these times
  set T := (fun e : Event => e 0) '' C with hT
  have cT : IsCompact T := cC.image (continuous_apply 0)
  set Q := (fun q : ℝ × Space => pt q.1 q.2) '' (T ×ˢ Metric.closedBall (0 : Space) R) with hQ
  have cQ : IsCompact Q := (cT.prod (isCompact_closedBall _ _)).image pt_cd.continuous
  have QJ : Q ⊆ {e | e 0 ∈ J} := by rintro _ ⟨⟨t, x⟩, ⟨⟨e, he, rfl⟩, _⟩, rfl⟩; exact (hCJ he : e 0 ∈ J)
  choose Bx hx using fun j => (hG.x j).2 Q QJ cQ
  set ρ := ∑ j, |Bx j| with hρ
  have r0 : 0 ≤ ρ := Finset.sum_nonneg fun j _ => abs_nonneg _
  have xρ : ∀ j, ∀ e ∈ Q, ‖G.x j e‖ ≤ ρ := fun j e he => ((hx j e he).trans (le_abs_self _)).trans (Finset.single_le_sum (f := fun j => |Bx j|) (fun j _ => abs_nonneg _) (Finset.mem_univ j))
  set D' := fat ρ C with hD'
  have cD : IsCompact D' := fat_compact cC
  have hD : D' ⊆ {e | e 0 ∈ J} := fat_time hCJ
  have CD : C ⊆ D' := fat_sub r0
  -- where the bits of D' can stand
  choose B1 h1 using fun j => (hG.x j).2 D' hD cD
  choose B2 h2 using fun j => (hG'.x j).2 D' hD cD
  set σ := ∑ j, (|B1 j| + |B2 j|) with hσ
  have s0 : 0 ≤ σ := Finset.sum_nonneg fun j _ => by positivity
  have sj : ∀ j, |B1 j| + |B2 j| ≤ σ := fun j => Finset.single_le_sum (f := fun j => |B1 j| + |B2 j|) (fun j _ => by positivity) (Finset.mem_univ j)
  have cE : IsCompact (fat σ D') := fat_compact cD
  have hE : fat σ D' ⊆ {e | e 0 ∈ J} := fat_time hD
  obtain ⟨δ1, _, d1, _, f1⟩ := fit_all hS oJ hG cE hE
  obtain ⟨δ2, _, d2, _, f2⟩ := fit_all hS oJ hG' cE hE
  obtain ⟨a1, b1, t1⟩ := two_core hS oJ hG cD hD
  obtain ⟨a2, b2, t2⟩ := two_core hS oJ hG' cD hD
  obtain ⟨K1, δ3, _, d3, _, n1⟩ := t1.near
  obtain ⟨K2, δ4, _, d4, _, n2⟩ := t2.near
  refine ⟨D', min 1 (min (min δ1 δ2) (min δ3 δ4)), cD, hD, CD, lt_min one_pos (lt_min (lt_min d1 d2) (lt_min d3 d4)), fun r hr => ?_⟩
  have r1 : |r| ≤ 1 := hr.trans (min_le_left _ _)
  have q := hr.trans (min_le_right _ _)
  have q1 := q.trans ((min_le_left _ _).trans (min_le_left _ _)); have q2 := q.trans ((min_le_left _ _).trans (min_le_right _ _))
  have q3 := q.trans ((min_le_right _ _).trans (min_le_left _ _)); have q4 := q.trans ((min_le_right _ _).trans (min_le_right _ _))
  set A := {e ∈ D' | place e ∉ Z} with hA
  have mA : MeasurableSet A := cD.measurableSet.inter ((hS.closed.preimage place_cd.continuous).measurableSet.compl)
  have vA : volume A < ⊤ := (measure_mono (sep_subset _ _)).trans_lt cD.measure_lt_top
  have ci : IntegrableOn (fun e => core w K S G' r e - core w K S G r e) A := by
    refine IntegrableOn.of_bound vA ((core_meas hS oJ hG' cD hD r).sub (core_meas hS oJ hG cD hD r)).aestronglyMeasurable (K2 + K1) ?_
    filter_upwards [ae_restrict_mem mA] with e he
    exact (abs_sub _ _).trans (add_le_add ((n2 e he).2.2 r q4).2.2 ((n1 e he).2.2 r q3).2.2)
  refine ⟨ci, ?_⟩
  have fitD : ∀ e ∈ D', Fit S G r e ∧ Fit S G' r e := fun e he => ⟨(f1 e (fat_sub s0 he) r q1).1, (f2 e (fat_sub s0 he) r q2).1⟩
  have fitS : ∀ e ∈ D', ∀ j, Fit S G r (spot (fun z => r • G.x j z) e) ∧ Fit S G' r (spot (fun z => r • G'.x j z) e) := fun e he j => by
    have p : ∀ v : Space, ‖v‖ ≤ |B1 j| + |B2 j| → e + emb (r • v) ∈ fat σ D' := fun v hv => ⟨(e, r • v), ⟨he, by
      rw [mem_closedBall_zero_iff, norm_smul, Real.norm_eq_abs]
      calc _ ≤ 1 * σ := mul_le_mul r1 (hv.trans (sj j)) (norm_nonneg _) zero_le_one
        _ = σ := one_mul _⟩, rfl⟩
    constructor
    · rw [spot_emb]; exact (f1 _ (p _ (((h1 j e he).trans (le_abs_self _)).trans (by linarith [abs_nonneg (B2 j)]))) r q1).1
    · rw [spot_emb]; exact (f2 _ (p _ (((h2 j e he).trans (le_abs_self _)).trans (by linarith [abs_nonneg (B1 j)]))) r q2).1
  -- the leftover
  have null : ∀ᵐ e : Event, place e ∉ Z := by have := place_null (Z := Z) hS.thin; rw [ae_iff]; simpa using this
  obtain ⟨i3, z3⟩ := net1 (F := curlF (tick S G r) (fun z => r • G.b z) (shape S G r)) (F' := curlF (tick S G' r) (fun z => r • G'.b z) (shape S G' r)) cC
    (fun c e he => lat_curl hS oJ hG (hCJ he) (fitD e (CD he)).1 c) (fun c e he => lat_curl hS oJ hG' (hCJ he) (fitD e (CD he)).2 c) (fun c e he => curl_off s cC he r c)
    (null.mono fun e hz he c => ⟨(curl_cd1 hS oJ hG (hCJ he) hz (fitD e (CD he)).1 c).differentiableAt (by simp), (curl_cd1 hS oJ hG' (hCJ he) hz (fitD e (CD he)).2 c).differentiableAt (by simp)⟩)
  set κ : Event → ℝ := fun e => ∑ c, D c (curlF (tick S G' r) (fun z => r • G'.b z) (shape S G' r) c) e - ∑ c, D c (curlF (tick S G r) (fun z => r • G.b z) (shape S G r) c) e with hκ
  have pt : (fun e => LCC11.dens w K (world S G' r) (fun z => r • G'.l z) e - LCC11.dens w K (world S G r) (fun z => r • G.l z) e) =ᵐ[volume] fun e => A.indicator (fun e => core w K S G' r e - core w K S G r e) e + κ e / (16 * Real.pi * w.c.G) := by
    filter_upwards [null] with e hz
    by_cases he : e ∈ D'
    · rw [indicator_of_mem (show e ∈ A from ⟨he, hz⟩), dens_form hS oJ hG (hD he) hz hL (fitD e he).1 fun j => (fitS e he j).1, dens_form hS oJ hG' (hD he) hz hL (fitD e he).2 fun j => (fitS e he j).2]
      simp only [hκ, curlF_eq]; ring
    · have hC : e ∉ C := fun h => he (CD h)
      rw [indicator_of_notMem fun h : e ∈ A => he h.1, dens_off s cC hC fun j => ?_]
      · have : κ e = 0 := by
          simp only [hκ]; rw [sub_eq_zero]
          exact Finset.sum_congr rfl fun c _ => D_near (by filter_upwards [cC.isClosed.isOpen_compl.mem_nhds hC] with z hz; exact curl_off s cC hz r c) c
        rw [this]; simp
      · by_cases far : R ≤ ‖place e‖
        · exact .inl (hR j _ far)
        refine .inr ?_
        by_cases tm : e 0 ∈ T
        · have : e ∈ Q := ⟨(e 0, place e), ⟨tm, by rw [mem_closedBall_zero_iff]; exact (not_le.1 far).le⟩, pt_place e⟩
          rw [spot_emb]
          refine fat_spot he ?_
          rw [norm_smul, Real.norm_eq_abs]
          calc _ ≤ 1 * ρ := mul_le_mul r1 (xρ j e this) (norm_nonneg _) zero_le_one
            _ = ρ := one_mul _
        · exact fun h => tm ⟨_, h, rfl⟩
  unfold shift
  rw [integral_congr_ae pt, integral_add ((integrable_indicator_iff mA).2 ci) (i3.div_const _), integral_indicator mA, integral_div, z3]; simp

/-- S1 -/
theorem s1 : S1 := by
  intro k w K S Z J G G' C hL hS oJ hG hG' cC hCJ s
  obtain ⟨D', δ, cD, hD, CD, δ0, H⟩ := shift_eq hL hS oJ hG hG' cC hCJ s
  set A := {e ∈ D' | place e ∉ Z} with hA
  have mA : MeasurableSet A := cD.measurableSet.inter ((hS.closed.preimage place_cd.continuous).measurableSet.compl)
  have vA : volume A < ⊤ := (measure_mono (sep_subset _ _)).trans_lt cD.measure_lt_top
  have null : ∀ᵐ e : Event, place e ∉ Z := by have := place_null (Z := Z) hS.thin; rw [ae_iff]; simpa using this
  obtain ⟨a1, b1, t1⟩ := two_core hS oJ hG cD hD
  obtain ⟨a2, b2, t2⟩ := two_core hS oJ hG' cD hD
  obtain ⟨K1, δ1, _, d1, k1⟩ := t1.even_le
  obtain ⟨K2, δ2, _, d2, k2⟩ := t2.even_le
  have a12 : ∀ e ∈ A, a2 e = a1 e := fun e he => by rw [t1.at0 he, t2.at0 he]; exact core_zero e
  set F : ℝ → Event → ℝ := fun r e => ((core w K S G' r e - core w K S G r e) + (core w K S G' (-r) e - core w K S G (-r) e)) / (2 * r ^ 2) with hF
  have split : ∀ r, ∀ e ∈ A, F r e = ((core w K S G' r e - a2 e) + (core w K S G' (-r) e - a2 e)) / (2 * r ^ 2) - ((core w K S G r e - a1 e) + (core w K S G (-r) e - a1 e)) / (2 * r ^ 2) := fun r e he => by
    rw [hF, a12 e he, ← sub_div]; ring
  have eq : ∀ᶠ r in 𝓝[≠] (0 : ℝ), (shift w K S G G' r + shift w K S G G' (-r)) / (2 * r ^ 2) = ∫ e in A, F r e := by
    filter_upwards [mem_nhdsWithin_of_mem_nhds (Metric.closedBall_mem_nhds (0 : ℝ) δ0)] with r hr
    rw [mem_closedBall_zero_iff, Real.norm_eq_abs] at hr
    obtain ⟨i1, e1⟩ := H r hr; obtain ⟨i2, e2⟩ := H (-r) (by rwa [abs_neg])
    rw [e1, e2, ← integral_add i1 i2, ← integral_div]
  have lim : Tendsto (fun r => ∫ e in A, F r e) (𝓝[≠] 0) (𝓝 (∫ e in A, ((moving (w.par S.mu) K S G' e - holding (w.par S.mu) K S G' e) - (moving (w.par S.mu) K S G e - holding (w.par S.mu) K S G e)))) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun _ => K2 + K1) (Eventually.of_forall fun r => ?_) ?_ (integrableOn_const vA.ne) ?_
    · have m := fun r => (core_meas hS oJ hG' cD hD r).sub (core_meas hS oJ hG cD hD r)
      exact (((m r).add (m (-r))).div_const _).aestronglyMeasurable
    · filter_upwards [mem_nhdsWithin_of_mem_nhds (Metric.closedBall_mem_nhds (0 : ℝ) (lt_min d1 d2))] with r hr
      rw [mem_closedBall_zero_iff, Real.norm_eq_abs] at hr
      filter_upwards [ae_restrict_mem mA] with e he
      rw [split r e he]
      exact (abs_sub _ _).trans (add_le_add (k2 e he r (hr.trans (min_le_right _ _))) (k1 e he r (hr.trans (min_le_left _ _))))
    · filter_upwards [ae_restrict_mem mA] with e he
      exact ((t2.even he).sub (t1.even he)).congr fun r => (split r e he).symm
  rw [setIntegral_eq_integral_of_ae_compl_eq_zero (null.mono fun e hz he => by
    have : e ∉ C := fun h => he ⟨CD h, hz⟩
    rw [mv_off s cC this, sub_self])] at lim
  exact lim.congr' (eq.mono fun r h => h.symm)
end LCC14
