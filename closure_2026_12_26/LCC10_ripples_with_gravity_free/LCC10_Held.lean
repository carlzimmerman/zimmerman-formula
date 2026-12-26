import LCC10_S7
import LCC10_StatementB
/-! S8, S9 and F6: matter that is held up by something. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine)
section
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {H : Home} {x0 : Space} {R : ℝ} {b : Space} {G G' : Rip k} {J : Set ℝ} {C : Set Event}

lemma Placed.pre (A : Placed w K H x0 R b) : Pre w K H x0 R b := ⟨A.R0, A.N, A.h, A.Y, A.P, A.M, A.here, A.low, A.push⟩

/-- the first order, summed over the glass -/
noncomputable def fst (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (G G' : Rip k) (C : Set Event) (l : ℝ) : ℝ := ∫ ξ in fat C, (lnr w K H x0 G' l ξ - lnr w K H x0 G l ξ)

lemma lnr_cont (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (oJ : IsOpen J) (A : Pre w K H x0 R b) (S : Smooth J G) (S' : Smooth J G') :
    ∃ ε > 0, ∀ l, 0 < l → l < ε → ContinuousOn (lnr w K H x0 G l) (fat C) ∧ ContinuousOn (lnr w K H x0 G' l) (fat C) := by
  have fC := fat_compact hC
  have fJ := fat_time hCJ
  obtain ⟨ε1, p1, h1⟩ := start (w := w) (K := K) fC fJ oJ A S
  refine ⟨ε1, p1, fun l hl hε => ?_⟩
  have la : |l| < ε1 := by rw [abs_of_pos hl]; exact hε
  have at0 := fun ξ hξ => h1 l 0 la (by simpa using p1) ξ hξ
  have F := fun {G : Rip k} (S : Smooth J G) ξ (hξ : ξ ∈ fat C) => (first A S hl (at0 ξ hξ).1.ball (at0 ξ hξ).2.1 (fJ hξ)).mono_left (prod_mono_right (𝓝[≠] (0 : ℝ)) (nhdsWithin_le_nhds (s := fat C)))
  exact ⟨lim_cont (R := fun r ξ => (dn w K H x0 G l r ξ - zer w K H x0 l ξ) / r) (F S), lim_cont (R := fun r ξ => (dn w K H x0 G' l r ξ - zer w K H x0 l ξ) / r) (F S')⟩

/-- THE LIMIT, on any smooth fields at rest, with the first order taken off -/
theorem core8 (A : Pre w K H x0 R b) (oJ : IsOpen J) (S : Smooth J G) (S' : Smooth J G') (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (s : Same C G G') :
    Tendsto (fun q : ℝ × ℝ => (shift w K H (short x0 q.1 G) (short x0 q.1 G') q.2 - q.2 * (q.1 ^ 5 * fst w K H x0 G G' C q.1)) / (q.2 ^ 2 * q.1 ^ 5)) (𝓝[>] 0 ×ˢ 𝓝[≠] 0)
      (𝓝 (∫ e, (soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G' e - soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G e))) := by
  have fC := fat_compact hC
  have fJ := fat_time hCJ
  obtain ⟨ε0, p0, h0⟩ := lnr_cont (w := w) (K := K) hC hCJ oJ A S S'
  obtain ⟨ε1, p1, h1⟩ := start (w := w) (K := K) fC fJ oJ A S
  obtain ⟨ε2, p2, h2⟩ := start (w := w) (K := K) fC fJ oJ A S'
  obtain ⟨B, B0, hB⟩ := bound hC hCJ oJ S
  have F : ∀ {G : Rip k}, Smooth J G → ∀ ξ ∈ fat C, Tendsto (fun q : (ℝ × ℝ) × Event => rem w K H x0 G q.1 q.2) ((𝓝[>] (0 : ℝ) ×ˢ 𝓝[≠] (0 : ℝ)) ×ˢ 𝓝[fat C] ξ) (𝓝 (scd w K H x0 G ξ)) := fun {G} S ξ hξ =>
    (second A S (fJ hξ)).mono_left (prod_mono_right (𝓝[>] (0 : ℝ) ×ˢ 𝓝[≠] (0 : ℝ)) (nhdsWithin_le_nhds (s := fat C)))
  have cc : ∀ {G : Rip k}, Smooth J G → ContinuousOn (scd w K H x0 G) (fat C) := fun S => lim_cont (F S)
  have ev := smalls p0 p1 p2 B0
  have ci : ∀ q : ℝ × ℝ, |q.1| < ε1 → |q.1| < ε2 → |q.2| < ε1 → |q.2| < ε2 → ContinuousOn (fun ξ => dn w K H x0 G' q.1 q.2 ξ - dn w K H x0 G q.1 q.2 ξ) (fat C) := fun q a b c d ξ hξ => ((h2 _ _ b d ξ hξ).2.2.sub (h1 _ _ a c ξ hξ).2.2).continuousWithinAt
  have re : ∀ q : ℝ × ℝ, q.2 ≠ 0 → ∀ ξ, rem w K H x0 G' q ξ - rem w K H x0 G q ξ = (dn w K H x0 G' q.1 q.2 ξ - dn w K H x0 G q.1 q.2 ξ) / q.2 ^ 2 - (lnr w K H x0 G' q.1 ξ - lnr w K H x0 G q.1 ξ) / q.2 := fun q b ξ => by unfold rem; field_simp; ring
  have lim := sums_come (μ := volume) (F := 𝓝[>] (0 : ℝ) ×ˢ 𝓝[≠] (0 : ℝ)) (R := fun q ξ => rem w K H x0 G' q ξ - rem w K H x0 G q ξ) fC ((cc S').sub (cc S)) (fun ξ hξ => (F S' ξ hξ).sub (F S ξ hξ)) (by
    filter_upwards [ev] with q ⟨a, b, c, d, e, f, g, h⟩
    obtain ⟨u, u'⟩ := h0 q.1 a c
    simp only [re q b]
    exact (((ci q d e f g).div_const (q.2 ^ 2)).sub ((u'.sub u).div_const q.2)).integrableOn_compact fC)
  rw [← soft_sum A S S' hC hCJ s (((cc S').sub (cc S)).integrableOn_compact fC)]
  refine lim.congr' ?_
  filter_upwards [ev] with q ⟨a, b, c, d, e, f, g, h⟩
  obtain ⟨u, u'⟩ := h0 q.1 a c
  have sh := shift_eq (w := w) (K := K) (r := q.2) hC hCJ A S S' s a (fun j e he => by rw [norm_smul, Real.norm_eq_abs]; exact (mul_le_mul_of_nonneg_left (hB j e he) (abs_nonneg _)).trans h) (fun ξ hξ => ⟨(h1 _ _ d f ξ hξ).1, (h2 _ _ e g ξ hξ).1⟩) ((ci q d e f g).integrableOn_compact fC)
  have l0 := a.ne'
  simp only [re q b]
  rw [sh, integral_sub (((ci q d e f g).div_const _).integrableOn_compact fC) (((show ContinuousOn (fun ξ => lnr w K H x0 G' q.1 ξ - lnr w K H x0 G q.1 ξ) (fat C) from u'.sub u).div_const _).integrableOn_compact fC), integral_div, integral_div]
  unfold fst
  generalize ∫ ξ in fat C, (lnr w K H x0 G' q.1 ξ - lnr w K H x0 G q.1 ξ) = I1
  generalize ∫ ξ in fat C, (dn w K H x0 G' q.1 q.2 ξ - dn w K H x0 G q.1 q.2 ξ) = I2
  field_simp

/-- r to -r -/
lemma turn : Tendsto (fun q : ℝ × ℝ => (q.1, -q.2)) (𝓝[>] 0 ×ˢ 𝓝[≠] 0) (𝓝[>] 0 ×ˢ 𝓝[≠] 0) := by
  have n : Tendsto (fun r : ℝ => -r) (𝓝[≠] 0) (𝓝[≠] 0) := tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _ ((continuous_neg.tendsto' 0 0 neg_zero).mono_left nhdsWithin_le_nhds) (by
    filter_upwards [self_mem_nhdsWithin] with r hr
    have : (r : ℝ) ≠ 0 := hr
    exact neg_ne_zero.2 this)
  exact tendsto_fst.prodMk (n.comp tendsto_snd)

theorem s8_at (A : Pre w K H x0 R b) (oJ : IsOpen J) (S : Smooth J G) (S' : Smooth J G') (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (s : Same C G G') :
    Evens w K H x0 G G' (∫ e, (soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G' e - soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G e)) := by
  have t := core8 A oJ S S' hC hCJ s
  have u := (t.add (t.comp turn)).div_const 2
  rw [add_self_div_two] at u
  refine u.congr fun q => ?_
  simp only [Function.comp, neg_sq]
  rw [← add_div, div_div]; congr 1 <;> ring
theorem s8 : S8 := fun k w K H x0 R b J G G' C A oJ S S' hC hCJ s => s8_at A.pre oJ S S' hC hCJ s

theorem s9 : S9 := by
  intro k w K H x0 R b J G A oJ S
  set c := w.par H.mu
  set m : Fin k → ℝ := fun j => (K j).M x0
  have lim : ∀ X : Rip k, Bump {e | e 0 ∈ J} X → ∀ t, Evens w K H x0 G (plus G X t) (∫ e, (soft c w.lam b m (plus G X t) e - soft c w.lam b m G e)) := fun X B t => by
    obtain ⟨C, hC, hCJ, h0⟩ := B.ends
    exact s8_at A.pre oJ S (plus_smooth S B.smooth t) hC hCJ fun e he => by
      obtain ⟨a, b, c, d, f, g⟩ := h0 e he
      refine ⟨?_, ?_, ?_, ?_, ?_, fun j => ?_⟩ <;> simp [plus, a, b, c, d, f, g]
  rw [← soft_obeys oJ S]
  refine ⟨fun h X B => ?_, fun h X B => ⟨_, lim X B, h X B⟩⟩
  obtain ⟨L, hL, d⟩ := h X B
  have : L = fun t => ∫ e, (soft c w.lam b m (plus G X t) e - soft c w.lam b m G e) := funext fun t => tendsto_nhds_unique (hL t) (lim X B t)
  rw [← this]; exact d
end

/-! ### F6: where the fields at rest are not allowed, the first order wins -/
section
/-- an even flux on flat space, clock even; Lambda such that the clock's rate has a first order of 1 -/
noncomputable def ce : Par := ⟨1, 1, 1 / 2, 1, one_pos, one_pos, by norm_num, one_pos⟩
noncomputable def se : ℝ := |(ce).edge| + 1
noncomputable def we : Law := ⟨ce, fun _ => 1 / 2, fun _ => by norm_num, 1, -(8 * Real.pi * ce.G * (ce.W (carry ce se) + 1))⟩
noncomputable def He : Home := ⟨fun _ => 1, fun _ => id3, fun _ => 0, fun _ => carry ce se • ax, 0, 0, 0, fun _ => 0, fun _ => 0, fun _ => 0⟩
lemma we_par : we.par 0 = ce := rfl
lemma se_pos : 0 < se := by unfold se; positivity
lemma se_ne : se ≠ ce.edge := by unfold se; have := le_abs_self ce.edge; exact (by linarith : ce.edge < _).ne'

lemma He_placed : Placed we (noth 0) He 0 1 (se • ax) where
  R0 := one_pos
  N _ _ := ⟨contDiffAt_const, one_pos⟩
  h _ _ := ⟨contDiffAt_const, by show (Matrix.of id3).PosDef; rw [id3_of]; exact Matrix.PosDef.one⟩
  Y _ _ := contDiffAt_const
  P _ _ := contDiffAt_const
  M j := j.elim0
  here := ⟨rfl, rfl⟩
  low := by show (1 / 2 : ℝ) < 1; norm_num
  push := ⟨smul_ne_zero se_pos.ne' (norm_pos_iff.1 (by rw [ax_norm]; exact one_pos)), by rw [b_norm se_pos]; exact se_ne, (b_calm (w := we) (mu := 0) se_pos).symm⟩

/-- a ripple in the clock's rate alone -/
def only (f : Event → ℝ) : Rip 0 := ⟨f, 0, 0, 0, 0, fun j => j.elim0⟩
lemma He_first (f : Event → ℝ) (l : ℝ) (ξ : Event) : lnr we (noth 0) He 0 (only f) l ξ = f ξ := by
  have pp : √(∑ i, ∑ j, id3 i j * (carry ce se • ax) i * (carry ce se • ax) j) = carry ce se := by
    have : ∑ i, ∑ j, id3 i j * (carry ce se • ax) i * (carry ce se • ax) j = carry ce se ^ 2 := by simp [id3, ax, PiLp.single_apply]; ring
    rw [this, Real.sqrt_sq (LCC9.carry_pos _ se_pos).le]
  have h1 : hv He (0 + l • place ξ) = (1, fun _ => 0, id3, fun _ _ _ => 0, 0, fun _ => 0, fun i => (carry ce se • ax) i) := by simp [hv, ds, He]
  have z0 : ∀ d (e : Event), D d (fun _ : Event => (0 : ℝ)) e = 0 := fun d e => (HasD.const 0).v
  have h2 : jv (only f) ξ = (f ξ, fun i => D i.succ f ξ, fun _ => 0, fun _ _ => 0, 0, fun _ _ => 0, fun _ _ _ => 0, 0, fun _ => 0, fun _ => 0) := by
    have z1 : ∀ d (e : Event), D d (0 : Event → ℝ) e = 0 := z0
    simp only [jv, only, Pi.zero_apply, PiLp.zero_apply, z0, z1]
  have p2 : Phi2 ((l, hv He (0 + l • place ξ), jv (only f) ξ), 0) = 0 := by
    rw [h1, h2]; simp [Phi2, FF, Fl, ga]
  have p1 : (fun r => Phi1 we 0 0 0 ((l, hv He (0 + l • place ξ), jv (only f) ξ), r)) = fun r => 1 + r * f ξ := by
    funext r; rw [h1, h2]
    have g0 : ce.G ≠ 0 := ce.hG.ne'
    have L : we.Lam = -(8 * Real.pi * ce.G * (ce.W (carry ce se) + 1)) := rfl
    simp only [Phi1, xi, body, we_par, Pi.zero_apply, mul_zero, add_zero, zero_mul, Finset.sum_const_zero, sub_zero, pp, id3_det, id3_qi, L3, ga, up, Real.sqrt_one, Fin.cons_succ, show we.c = ce from rfl, ne_eq, two_ne_zero, not_false_eq_true, zero_pow]
    rw [L]; field_simp; ring
  unfold lnr pv
  rw [show He.nu = 0 from rfl, show He.kap = 0 from rfl, show He.mu = 0 from rfl, p2]
  show deriv (fun r => Phi1 we 0 0 0 ((l, hv He (0 + l • place ξ), jv (only f) ξ), r)) 0 - _ - _ = _
  rw [p1]
  have d : HasDerivAt (fun r : ℝ => 1 + r * f ξ) (f ξ) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const (f ξ)).const_add 1
  rw [d.deriv]; simp

theorem f6 : ¬ F6 := fun h => by
  let φ : ContDiffBump (0 : Event) := ⟨1, 2, one_pos, one_lt_two⟩
  have cφ : ContDiff ℝ ∞ (φ : Event → ℝ) := φ.contDiff
  have S0 : Smooth univ (still : Rip 0) := still_smooth
  have S1 : Smooth univ (only φ) := ⟨fun e _ => cφ.contDiffAt, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun j => j.elim0, fun _ _ _ => rfl, fun j => j.elim0⟩
  have hC : IsCompact (tsupport (φ : Event → ℝ)) := φ.hasCompactSupport
  have s : Same (tsupport (φ : Event → ℝ)) (still : Rip 0) (only φ) := fun e he => ⟨image_eq_zero_of_notMem_tsupport he, rfl, rfl, rfl, rfl, fun j => j.elim0⟩
  have a := h 0 we (noth 0) He 0 1 (se • ax) univ still (only φ) _ He_placed isOpen_univ S0 S1 hC (fun _ _ => mem_univ _) s
  have b := core8 He_placed.pre isOpen_univ S0 S1 hC (fun _ _ => mem_univ _) s
  have I : ∀ l, fst we (noth 0) He 0 (still : Rip 0) (only φ) (tsupport (φ : Event → ℝ)) l = ∫ e, φ e := fun l => by
    have z : (still : Rip 0) = only fun _ => 0 := by unfold still only; congr 1; funext j; exact j.elim0
    unfold fst; simp only [z, He_first, sub_zero]
    exact setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => image_eq_zero_of_notMem_tsupport fun k => he (fat_sub k)
  have pos : 0 < ∫ e, φ e := φ.integral_pos
  -- the first order over r would have to go to zero
  have d := (a.sub b).mul (tendsto_nhds_of_tendsto_nhdsWithin (tendsto_snd (f := 𝓝[>] (0 : ℝ)) (g := 𝓝[≠] (0 : ℝ))))
  rw [sub_self, zero_mul] at d
  have c : Tendsto (fun _ : ℝ × ℝ => ∫ e, φ e) (𝓝[>] (0 : ℝ) ×ˢ 𝓝[≠] (0 : ℝ)) (𝓝 0) := d.congr' (by
    filter_upwards [prod_mem_prod self_mem_nhdsWithin self_mem_nhdsWithin] with q hq
    have q1 : q.1 ≠ 0 := ne_of_gt hq.1
    have q2 : q.2 ≠ 0 := hq.2
    simp only [I]; field_simp; ring)
  exact pos.ne' (tendsto_nhds_unique tendsto_const_nhds c)
end
end LCC10
