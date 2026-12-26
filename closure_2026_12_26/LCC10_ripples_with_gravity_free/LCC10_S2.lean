import LCC10_Limit
/-! S2, put together. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb spot_emb dens_local)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {H : Home} {x0 : Space} {R : ℝ} {b : Space} {G G' : Rip k} {J : Set ℝ} {C : Set Event} {l r : ℝ} {ξ : Event}

/-- G' - G -/
def mn (G' G : Rip k) : Rip k := ⟨fun e => G'.a e - G.a e, fun e => G'.b e - G.b e, fun e => G'.s e - G.s e, fun e => G'.u e - G.u e, fun e => G'.p e - G.p e, fun j e => G'.x j e - G.x j e⟩
lemma mn_smooth (S : Smooth J G) (S' : Smooth J G') : Smooth J (mn G' G) where
  a e h := (S'.a e h).sub (S.a e h)
  b e h := (S'.b e h).sub (S.b e h)
  s e h := (S'.s e h).sub (S.s e h)
  u e h := (S'.u e h).sub (S.u e h)
  p e h := (S'.p e h).sub (S.p e h)
  x j e h := (S'.x j e h).sub (S.x j e h)
  sym e i j := by simp only [mn, Pi.sub_apply, S'.sym e i j, S.sym e i j]
  near j t t' h := by
    obtain ⟨B, hB⟩ := S.near j t t' h; obtain ⟨B', hB'⟩ := S'.near j t t' h
    exact ⟨B' + B, fun e he => (norm_sub_le _ _).trans (add_le_add (hB' e he) (hB e he))⟩
lemma still_smooth : Smooth J (still : Rip k) where
  a e _ := contDiffAt_const
  b e _ := contDiffAt_const
  s e _ := contDiffAt_const
  u e _ := contDiffAt_const
  p e _ := contDiffAt_const
  x j e _ := contDiffAt_const
  sym e i j := rfl
  near j t t' h := ⟨0, fun e _ => by simp [still]⟩
lemma mn_still : mn (still : Rip k) still = still := by simp [mn, still]; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
lemma short_still : short x0 l (still : Rip k) = still := by simp [short, still]; exact ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩

lemma jv_mn (S : Smooth J G) (S' : Smooth J G') (hJ : ξ 0 ∈ J) : jv (mn G' G) ξ = jv G' ξ - jv G ξ := by
  have d := fun {f g : Event → ℝ} (hf : ContDiffAt ℝ ∞ f ξ) (hg : ContDiffAt ℝ ∞ g ξ) (c : Fin 4) => (((HasD.of hf).sub (HasD.of hg)).v (c := c))
  have ss := fun {G : Rip k} (S : Smooth J G) i j => contDiffAt_pi.1 (contDiffAt_pi.1 (S.s ξ hJ) i) j
  have bb := fun {G : Rip k} (S : Smooth J G) i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.b ξ hJ) i
  simp only [jv, Prod.mk_sub_mk, Prod.mk.injEq]
  refine ⟨rfl, funext fun i => d (S'.a ξ hJ) (S.a ξ hJ) i.succ, rfl, funext fun i => funext fun j => d (bb S' j) (bb S j) i.succ, rfl, funext fun i => funext fun j => d (ss S' i j) (ss S i j) 0,
    funext fun m => funext fun i => funext fun j => d (ss S' i j) (ss S i j) m.succ, rfl, funext fun i => d (S'.u ξ hJ) (S.u ξ hJ) i.succ, rfl⟩

/-- the first order is linear in the ripple -/
lemma lnr_mn (A : Pre w K H x0 R b) (S : Smooth J G) (S' : Smooth J G') (o : x0 + l • place ξ ∈ Metric.ball x0 R) (g : Gd w H (x0 + l • place ξ)) (hJ : ξ 0 ∈ J) :
    lnr w K H x0 (mn G' G) l ξ = lnr w K H x0 G' l ξ - lnr w K H x0 G l ξ := by
  have S'' := mn_smooth S S'
  unfold lnr pv
  simp only [jv_mn S S' hJ, lin1_sub g, Phi2_sub, lA_lin _ A S o hJ, lA_lin _ A S' o hJ, lA_lin _ A S'' o hJ, lB_lin _ _ A S o hJ, lB_lin _ _ A S' o hJ, lB_lin _ _ A S'' o hJ]
  have sm : ∑ j, ((K j).M (x0 + l • place ξ) * (fderiv ℝ H.N (x0 + l • place ξ) (l ^ 2 • (mn G' G).x j ξ) + (mn G' G).a ξ) + (K j).m (x0 + l • place ξ) * ((K j).f * (fderiv ℝ H.Y (x0 + l • place ξ) (l ^ 2 • (mn G' G).x j ξ) + l * (mn G' G).u ξ)))
      = ∑ j, ((K j).M (x0 + l • place ξ) * (fderiv ℝ H.N (x0 + l • place ξ) (l ^ 2 • G'.x j ξ) + G'.a ξ) + (K j).m (x0 + l • place ξ) * ((K j).f * (fderiv ℝ H.Y (x0 + l • place ξ) (l ^ 2 • G'.x j ξ) + l * G'.u ξ)))
        - ∑ j, ((K j).M (x0 + l • place ξ) * (fderiv ℝ H.N (x0 + l • place ξ) (l ^ 2 • G.x j ξ) + G.a ξ) + (K j).m (x0 + l • place ξ) * ((K j).f * (fderiv ℝ H.Y (x0 + l • place ξ) (l ^ 2 • G.x j ξ) + l * G.u ξ))) := by
    rw [← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    simp only [mn, smul_sub, map_sub]; ring
  rw [sm]; ring
lemma lnr_still (A : Pre w K H x0 R b) (o : x0 + l • place ξ ∈ Metric.ball x0 R) (g : Gd w H (x0 + l • place ξ)) : lnr w K H x0 (still : Rip k) l ξ = 0 := by
  have := lnr_mn (J := univ) A still_smooth still_smooth o g (mem_univ _); rw [mn_still] at this; linarith

/-- a ripple that is nothing off a bounded piece is a change allowed near x0, once small enough -/
lemma short_bump {X : Rip k} (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (S : Smooth J X) (s : Same C still X) (hl : 0 < l) (o : ∀ ξ ∈ C, x0 + l • place ξ ∈ Metric.ball x0 R) : Bump {e | place e ∈ Metric.ball x0 R} (short x0 l X) := by
  have l0 := hl.ne'
  have gl := glass_cd x0 l
  have go : ∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Event → E}, Fine J f → (∀ e ∉ C, f e = 0) → ContDiff ℝ ∞ fun e => f (glass x0 l e) := fun {E} _ _ {f} h h0 =>
    (glue (n := ∞) hC hCJ h h0).1.comp gl
  have z := s
  refine ⟨go S.a fun e he => (z e he).1, (by have q := (contDiff_const (c := l)).smul (go S.b fun e he => (z e he).2.1); exact q), (by have q := (contDiff_const (c := l ^ 2)).smul (go S.s fun e he => (z e he).2.2.1); exact q), contDiff_const.mul (go S.u fun e he => (z e he).2.2.2.1), go S.p fun e he => (z e he).2.2.2.2.1,
    fun j => by have q := (contDiff_const (c := l ^ 2)).smul (go (S.x j) fun e he => (z e he).2.2.2.2.2 j); exact q, fun e i j => by simp only [short, Pi.smul_apply, S.sym _ i j],
    back x0 l '' C, hC.image ((back_cont x0).comp (continuous_const.prodMk continuous_id)), ?_, fun e he => ?_⟩
  · rintro _ ⟨ξ, h, rfl⟩; simp only [mem_setOf_eq, place_back]; exact o ξ h
  · have g : glass x0 l e ∉ C := fun h => he ⟨_, h, back_glass x0 l0 e⟩
    obtain ⟨a, b, c, d, e', f⟩ := z _ g
    simp only [short, a, b, c, d, e', f]; simp [still]

/-- the first order, summed, is nothing: the fields at rest solve the action -/
lemma lnr_sum (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (oJ : IsOpen J) (A : AtRest w K H x0 R b) (S : Smooth J G) (S' : Smooth J G') (s : Same C G G') :
    ∃ ε > 0, ∀ l, 0 < l → l < ε → ContinuousOn (lnr w K H x0 G l) (fat C) ∧ ContinuousOn (lnr w K H x0 G' l) (fat C) ∧ ∫ ξ in fat C, (lnr w K H x0 G' l ξ - lnr w K H x0 G l ξ) = 0 := by
  have fC := fat_compact hC
  have fJ := fat_time hCJ
  set X := mn G' G with hX
  have SX : Smooth J X := mn_smooth S S'
  have S0 : Smooth J (still : Rip k) := still_smooth
  have sX : Same C still X := fun e he => by
    obtain ⟨a, b, c, d, e', f⟩ := s e he
    refine ⟨?_, ?_, ?_, ?_, ?_, fun j => ?_⟩ <;> simp [hX, mn, still, a, b, c, d, e', f]
  obtain ⟨ε1, p1, h1⟩ := start (w := w) (K := K) fC fJ oJ A.pre S0
  obtain ⟨ε2, p2, h2⟩ := start (w := w) (K := K) fC fJ oJ A.pre SX
  refine ⟨min ε1 ε2, lt_min p1 p2, fun l hl hε => ?_⟩
  have la : |l| < ε1 := by rw [abs_of_pos hl]; exact hε.trans_le (min_le_left _ _)
  have lb : |l| < ε2 := by rw [abs_of_pos hl]; exact hε.trans_le (min_le_right _ _)
  have at0 := fun ξ hξ => h1 l 0 la (by simpa using p1) ξ hξ
  have F := fun {G : Rip k} (S : Smooth J G) ξ (hξ : ξ ∈ fat C) => (first A.pre S hl (at0 ξ hξ).1.ball (at0 ξ hξ).2.1 (fJ hξ)).mono_left (prod_mono_right (𝓝[≠] (0 : ℝ)) (nhdsWithin_le_nhds (s := fat C)))
  have cc := fun {G : Rip k} (S : Smooth J G) => lim_cont (R := fun r ξ => (dn w K H x0 G l r ξ - zer w K H x0 l ξ) / r) (F S)
  refine ⟨cc S, cc S', ?_⟩
  -- the first order of X
  have rs := A.rests (short x0 l X) (short_bump hC hCJ SX sX hl fun ξ h => (at0 ξ (fat_sub h)).1.ball)
  have small : ∀ᶠ r in 𝓝 (0 : ℝ), |r| < ε1 ∧ |r| < ε2 := by
    have c : ContinuousAt (fun r : ℝ => |r|) 0 := continuous_abs.continuousAt
    exact (c.eventually_lt continuousAt_const (by simpa using p1)).and (c.eventually_lt continuousAt_const (by simpa using p2))
  have ci : ∀ r, |r| < ε1 → |r| < ε2 → IntegrableOn (fun ξ => dn w K H x0 X l r ξ - dn w K H x0 still l r ξ) (fat C) := fun r a b =>
    ContinuousOn.integrableOn_compact fC fun ξ hξ => ((h2 l r lb b ξ hξ).2.2.sub (h1 l r la a ξ hξ).2.2).continuousWithinAt
  have sh : ∀ r, |r| < ε1 → |r| < ε2 → shift w K H still (short x0 l X) r = l ^ 5 * ∫ ξ in fat C, (dn w K H x0 X l r ξ - dn w K H x0 still l r ξ) := fun r a b => by
    have := shift_eq (w := w) (K := K) hC hCJ A.pre S0 SX sX hl (fun j e _ => by simp [still]) (fun ξ h => ⟨(h1 l r la a ξ h).1, (h2 l r lb b ξ h).1⟩) (ci r a b)
    rw [short_still] at this; exact this
  have dz : ∀ (G : Rip k) ξ, dn w K H x0 G l 0 ξ = zer w K H x0 l ξ := fun G ξ => by rw [zer_eq (G := G)]; simp [dn, pv]
  have s0 : shift w K H still (short x0 l X) 0 = 0 := by rw [sh 0 (by simpa using p1) (by simpa using p2)]; simp [dz]
  have t1 := hasDerivAt_iff_tendsto_slope_zero.1 rs
  have t2 : Tendsto (fun r => ∫ ξ in fat C, ((dn w K H x0 X l r ξ - zer w K H x0 l ξ) / r - (dn w K H x0 still l r ξ - zer w K H x0 l ξ) / r)) (𝓝[≠] 0) (𝓝 (∫ ξ in fat C, (lnr w K H x0 X l ξ - lnr w K H x0 still l ξ))) := by
    refine sums_come (F := 𝓝[≠] (0 : ℝ)) (R := fun r ξ => (dn w K H x0 X l r ξ - zer w K H x0 l ξ) / r - (dn w K H x0 still l r ξ - zer w K H x0 l ξ) / r) fC ((cc SX).sub (cc S0)) (fun ξ hξ => (F SX ξ hξ).sub (F S0 ξ hξ)) ?_
    filter_upwards [small.filter_mono nhdsWithin_le_nhds] with r hr
    refine ((ci r hr.1 hr.2).div_const r).congr (ae_of_all _ fun ξ => ?_); ring
  have t3 : Tendsto (fun r => ∫ ξ in fat C, ((dn w K H x0 X l r ξ - zer w K H x0 l ξ) / r - (dn w K H x0 still l r ξ - zer w K H x0 l ξ) / r)) (𝓝[≠] 0) (𝓝 0) := by
    have := t1.const_mul (l ^ 5)⁻¹
    rw [mul_zero] at this
    refine this.congr' ?_
    filter_upwards [small.filter_mono nhdsWithin_le_nhds] with r hr
    have l5 := (pow_pos hl 5).ne'
    rw [zero_add, s0, sub_zero, sh r hr.1 hr.2, smul_eq_mul, ← mul_assoc, mul_comm (l ^ 5)⁻¹, mul_assoc, ← mul_assoc (l ^ 5)⁻¹, inv_mul_cancel₀ l5, one_mul, ← integral_const_mul]
    exact integral_congr_ae (ae_of_all _ fun ξ => by ring)
  rw [← tendsto_nhds_unique t2 t3]
  refine setIntegral_congr_fun fC.measurableSet fun ξ hξ => ?_
  simp only [lnr_still A.pre (at0 ξ hξ).1.ball (at0 ξ hξ).2.1, sub_zero, hX, lnr_mn A.pre S S' (at0 ξ hξ).1.ball (at0 ξ hξ).2.1 (fJ hξ)]

/-- the slopes that `soft` holds besides the second order -/
noncomputable def slp (G : Rip k) : Fin 4 → Event → ℝ := Fin.cons 0 fun m e => G.a e * ∑ i : Fin 3, (D i.succ (fun z => G.s z m i) e - D m.succ (fun z => G.s z i i) e)
lemma slp_cd (S : Smooth J G) (hJ : ξ 0 ∈ J) (c : Fin 4) : ContDiffAt ℝ 1 (slp G c) ξ := by
  have ss := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (S.s ξ hJ) i) j
  refine ContDiffAt.of_le (n := ∞) ?_ (by simp)
  refine Fin.cases ?_ (fun m => ?_) c
  · exact contDiffAt_const
  · exact (S.a ξ hJ).mul (ContDiffAt.sum fun i _ => (D_cd' (ss m i) i.succ (by simp)).sub (D_cd' (ss i i) m.succ (by simp)))
lemma slp_eq (S : Smooth J G) (hJ : ξ 0 ∈ J) : ∑ c, D c (slp G c) ξ = G.a ξ * bent G ξ + ∑ m : Fin 3, D m.succ G.a ξ * ∑ i : Fin 3, (D i.succ (fun z => G.s z m i) ξ - D m.succ (fun z => G.s z i i) ξ) := by
  have ss := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (S.s ξ hJ) i) j
  have z0 : D 0 (slp G 0) ξ = 0 := (HasD.const 0).v
  have h : ∀ m : Fin 3, D m.succ (slp G m.succ) ξ = G.a ξ * ∑ i : Fin 3, (D m.succ (D i.succ fun z => G.s z m i) ξ - D m.succ (D m.succ fun z => G.s z i i) ξ) + D m.succ G.a ξ * ∑ i : Fin 3, (D i.succ (fun z => G.s z m i) ξ - D m.succ (fun z => G.s z i i) ξ) := fun m =>
    (hmul (HasD.of (S.a ξ hJ)) (HasD.sum Finset.univ fun i => (HasD.of (D_cd' (ss m i) i.succ (by simp))).sub (HasD.of (D_cd' (ss i i) m.succ (by simp))))).v
  rw [Fin.sum_univ_succ, z0, zero_add]
  simp only [h, Finset.sum_add_distrib, ← Finset.mul_sum]; rfl

lemma soft_off (c : Par) (lam : ℝ) (b : Space) (m : Fin k → ℝ) (hC : IsCompact C) (s : Same C G G') (h : ξ ∉ C) : soft c lam b m G' ξ = soft c lam b m G ξ := by
  have o : ∀ᶠ z in 𝓝 ξ, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds h
  have n := o.mono fun z hz => s z hz
  have ra : ∀ᶠ z in 𝓝 ξ, ∀ i j, D i.succ (fun z => G'.s z i j) z = D i.succ (fun z => G.s z i j) z ∧ D j.succ (fun z => G'.s z i j) z = D j.succ (fun z => G.s z i j) z ∧ D i.succ (fun z => G'.s z j j) z = D i.succ (fun z => G.s z j j) z := by
    filter_upwards [o.eventually_nhds] with z hz i j
    have q := hz.mono fun y hy => (s y hy).2.2.1
    exact ⟨D_near (q.mono fun y hy => by simp only [hy]) _, D_near (q.mono fun y hy => by simp only [hy]) _, D_near (q.mono fun y hy => by simp only [hy]) _⟩
  have rt : ∀ i j, rate G' ξ i j = rate G ξ i j := fun i j => by
    unfold rate
    rw [D_near (F := fun z => G.s z i j) (n.mono fun z hz => by simp only [hz.2.2.1]) 0, D_near (F := fun z => G.b z j) (n.mono fun z hz => by simp only [hz.2.1]) i.succ, D_near (F := fun z => G.b z i) (n.mono fun z hz => by simp only [hz.2.1]) j.succ]
  have bt : bent G' ξ = bent G ξ := by
    unfold bent; refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [D_near (ra.mono fun z hz => (hz i j).2.1) i.succ, D_near (ra.mono fun z hz => (hz i j).2.2) i.succ]
  have gu : grad G'.u ξ = grad G.u ξ := by unfold LCC9.grad; congr 1; funext i; exact D_near (n.mono fun z hz => hz.2.2.2.1) _
  have dx : ∀ j i, D 0 (fun z => G'.x j z i) ξ = D 0 (fun z => G.x j z i) ξ := fun j i => D_near (n.mono fun z hz => by simp only [hz.2.2.2.2.2 j]) _
  have q := s ξ h
  simp only [soft, swell, rt, bt, gu, dx, q.1, q.2.2.2.2.1]

/-- how small l and r have to be -/
lemma smalls {ε0 ε1 ε2 B : ℝ} (p0 : 0 < ε0) (p1 : 0 < ε1) (p2 : 0 < ε2) (B0 : 0 ≤ B) : ∀ᶠ q : ℝ × ℝ in 𝓝[>] 0 ×ˢ 𝓝[≠] 0, 0 < q.1 ∧ q.2 ≠ 0 ∧ q.1 < ε0 ∧ |q.1| < ε1 ∧ |q.1| < ε2 ∧ |q.2| < ε1 ∧ |q.2| < ε2 ∧ |q.2 * q.1| * B ≤ 1 := by
  have c : ContinuousAt (fun r : ℝ => |r|) 0 := continuous_abs.continuousAt
  have lt : ∀ ε, 0 < ε → ∀ᶠ r in 𝓝 (0 : ℝ), |r| < ε := fun ε h => c.eventually_lt continuousAt_const (by simpa using h)
  have e1 : ∀ᶠ l in 𝓝[>] (0 : ℝ), 0 < l ∧ l < ε0 ∧ |l| < ε1 ∧ |l| < ε2 ∧ |l| < 1 :=
    Filter.Eventually.and (self_mem_nhdsWithin : Ioi (0 : ℝ) ∈ 𝓝[>] (0 : ℝ)) (((gt_mem_nhds p0).and ((lt _ p1).and ((lt _ p2).and (lt _ one_pos)))).filter_mono nhdsWithin_le_nhds)
  have e2 : ∀ᶠ r in 𝓝[≠] (0 : ℝ), r ≠ 0 ∧ |r| < ε1 ∧ |r| < ε2 ∧ |r| < 1 / (B + 1) :=
    Filter.Eventually.and (self_mem_nhdsWithin : {(0 : ℝ)}ᶜ ∈ 𝓝[≠] (0 : ℝ)) (((lt _ p1).and ((lt _ p2).and (lt _ (by positivity)))).filter_mono nhdsWithin_le_nhds)
  filter_upwards [e1.prod_mk e2] with q ⟨⟨a, b, c, d, e⟩, f, g, h, i⟩
  refine ⟨a, f, b, c, d, g, h, ?_⟩
  rw [abs_mul]
  rw [lt_div_iff₀ (by positivity)] at i
  have r0 := abs_nonneg q.2
  calc |q.2| * |q.1| * B ≤ |q.2| * 1 * B := by gcongr
    _ ≤ |q.2| * (B + 1) := by rw [mul_one]; gcongr; linarith
    _ ≤ 1 := i.le

/-- `soft` in place of the second order -/
lemma soft_sum (A : Pre w K H x0 R b) (S : Smooth J G) (S' : Smooth J G') (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (s : Same C G G') (ic : IntegrableOn (fun ξ => scd w K H x0 G' ξ - scd w K H x0 G ξ) (fat C)) :
    ∫ ξ in fat C, (scd w K H x0 G' ξ - scd w K H x0 G ξ) = ∫ e, (soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G' e - soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G e) := by
  have fC := fat_compact hC
  have fJ := fat_time hCJ
  have sl : ∀ e ∉ C, ∀ c, slp G' c e = slp G c e := fun e he c => by
    have o : ∀ᶠ z in 𝓝 e, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds he
    have d : ∀ c i j, D c (fun z => G'.s z i j) e = D c (fun z => G.s z i j) e := fun c i j => D_near (F := fun z => G.s z i j) (o.mono fun z hz => by simp only [(s z hz).2.2.1]) c
    refine Fin.cases rfl (fun m => ?_) c
    simp only [slp, Fin.cons_succ, d, (s e he).1]
  have nt := net0 (F := slp G) (F' := slp G') hC (fun c e he => slp_cd S (hCJ he) c) (fun c e he => slp_cd S' (hCJ he) c) (fun c e he => sl e he c)
  have z : ∀ ξ ∉ fat C, soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G' ξ - soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G ξ = 0 := fun ξ h => by rw [soft_off _ _ _ _ hC s fun k => h (fat_sub k), sub_self]
  have z' : ∀ ξ ∉ fat C, ∑ c, D c (slp G' c) ξ - ∑ c, D c (slp G c) ξ = 0 := fun ξ h => by
    have o : ∀ᶠ z in 𝓝 ξ, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds fun k => h (fat_sub k)
    rw [sub_eq_zero]; exact Finset.sum_congr rfl fun c _ => D_near (o.mono fun e he => sl e he c) c
  rw [← setIntegral_eq_integral_of_forall_compl_eq_zero z]
  have n1 : ∫ ξ in fat C, (∑ c, D c (slp G' c) ξ - ∑ c, D c (slp G c) ξ) = 0 := by rw [setIntegral_eq_integral_of_forall_compl_eq_zero z']; exact nt.2
  have e : ∀ ξ ∈ fat C, soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G' ξ - soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G ξ = (scd w K H x0 G' ξ - scd w K H x0 G ξ) + (∑ c, D c (slp G' c) ξ - ∑ c, D c (slp G c) ξ) / (16 * Real.pi * w.c.G) := fun ξ hξ => by
    rw [scd_eq A S (fJ hξ), scd_eq A S' (fJ hξ), slp_eq S (fJ hξ), slp_eq S' (fJ hξ)]; ring
  rw [setIntegral_congr_fun fC.measurableSet e, integral_add ic (nt.1.integrableOn.div_const _), integral_div, n1]; simp

/-- the remainder over r^2 -/
noncomputable def rem (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (G : Rip k) (q : ℝ × ℝ) (ξ : Event) : ℝ := (dn w K H x0 G q.1 q.2 ξ - zer w K H x0 q.1 ξ - q.2 * lnr w K H x0 G q.1 ξ) / q.2 ^ 2

/-- THE LIMIT -/
theorem s2_at (A : AtRest w K H x0 R b) (oJ : IsOpen J) (S : Smooth J G) (S' : Smooth J G') (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (s : Same C G G') :
    Comes w K H x0 G G' (∫ e, (soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G' e - soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G e)) := by
  have fC := fat_compact hC
  have fJ := fat_time hCJ
  obtain ⟨ε0, p0, h0⟩ := lnr_sum hC hCJ oJ A S S' s
  obtain ⟨ε1, p1, h1⟩ := start (w := w) (K := K) fC fJ oJ A.pre S
  obtain ⟨ε2, p2, h2⟩ := start (w := w) (K := K) fC fJ oJ A.pre S'
  obtain ⟨B, B0, hB⟩ := bound hC hCJ oJ S
  have F : ∀ {G : Rip k}, Smooth J G → ∀ ξ ∈ fat C, Tendsto (fun q : (ℝ × ℝ) × Event => rem w K H x0 G q.1 q.2) ((𝓝[>] (0 : ℝ) ×ˢ 𝓝[≠] (0 : ℝ)) ×ˢ 𝓝[fat C] ξ) (𝓝 (scd w K H x0 G ξ)) := fun {G} S ξ hξ =>
    (second A.pre S (fJ hξ)).mono_left (prod_mono_right (𝓝[>] (0 : ℝ) ×ˢ 𝓝[≠] (0 : ℝ)) (nhdsWithin_le_nhds (s := fat C)))
  have cc : ∀ {G : Rip k}, Smooth J G → ContinuousOn (scd w K H x0 G) (fat C) := fun S => lim_cont (F S)
  have ev := smalls p0 p1 p2 B0
  have ci : ∀ q : ℝ × ℝ, |q.1| < ε1 → |q.1| < ε2 → |q.2| < ε1 → |q.2| < ε2 → ContinuousOn (fun ξ => dn w K H x0 G' q.1 q.2 ξ - dn w K H x0 G q.1 q.2 ξ) (fat C) := fun q a b c d ξ hξ => ((h2 _ _ b d ξ hξ).2.2.sub (h1 _ _ a c ξ hξ).2.2).continuousWithinAt
  have re : ∀ q : ℝ × ℝ, q.2 ≠ 0 → ∀ ξ, rem w K H x0 G' q ξ - rem w K H x0 G q ξ = (dn w K H x0 G' q.1 q.2 ξ - dn w K H x0 G q.1 q.2 ξ) / q.2 ^ 2 - (lnr w K H x0 G' q.1 ξ - lnr w K H x0 G q.1 ξ) / q.2 := fun q b ξ => by unfold rem; field_simp; ring
  have lim := sums_come (μ := volume) (F := 𝓝[>] (0 : ℝ) ×ˢ 𝓝[≠] (0 : ℝ)) (R := fun q ξ => rem w K H x0 G' q ξ - rem w K H x0 G q ξ) fC ((cc S').sub (cc S)) (fun ξ hξ => (F S' ξ hξ).sub (F S ξ hξ)) (by
    filter_upwards [ev] with q ⟨a, b, c, d, e, f, g, h⟩
    obtain ⟨u, u', _⟩ := h0 q.1 a c
    simp only [re q b]
    exact (((ci q d e f g).div_const (q.2 ^ 2)).sub ((u'.sub u).div_const q.2)).integrableOn_compact fC)
  rw [← soft_sum A.pre S S' hC hCJ s (((cc S').sub (cc S)).integrableOn_compact fC)]
  refine lim.congr' ?_
  filter_upwards [ev] with q ⟨a, b, c, d, e, f, g, h⟩
  obtain ⟨u, u', v⟩ := h0 q.1 a c
  have sh := shift_eq (w := w) (K := K) (r := q.2) hC hCJ A.pre S S' s a (fun j e he => by rw [norm_smul, Real.norm_eq_abs]; exact (mul_le_mul_of_nonneg_left (hB j e he) (abs_nonneg _)).trans h) (fun ξ hξ => ⟨(h1 _ _ d f ξ hξ).1, (h2 _ _ e g ξ hξ).1⟩) ((ci q d e f g).integrableOn_compact fC)
  have r2 : q.2 ^ 2 ≠ 0 := pow_ne_zero 2 b
  have l5 := (pow_pos a 5).ne'
  simp only [re q b]
  rw [sh, integral_sub (((ci q d e f g).div_const _).integrableOn_compact fC) (((show ContinuousOn (fun ξ => lnr w K H x0 G' q.1 ξ - lnr w K H x0 G q.1 ξ) (fat C) from u'.sub u).div_const _).integrableOn_compact fC), integral_div, integral_div, v]
  field_simp; ring

theorem s2 : S2 := fun k w K H x0 R b J G G' C A oJ S S' hC hCJ s => s2_at A oJ S S' hC hCJ s
end LCC10
