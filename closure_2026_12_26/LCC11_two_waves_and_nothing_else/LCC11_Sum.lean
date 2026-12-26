import LCC11_S2
/-! S2: the sum over space and time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread dir stiff carry calm door grad lap Fine)
open LCC10
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {S : Scene k} {z : Event} {R : ℝ} {b : Space} {v : Fin k → Space} {G G' : Rip k} {J : Set ℝ} {C : Set Event} {o f r ρ : ℝ} {ξ e : Event}

/-! ### a piece of space-time, and all places within ρ of it at the same time -/
noncomputable def fat (ρ : ℝ) (C : Set Event) : Set Event := (fun q : Event × Space => q.1 + emb q.2) '' (C ×ˢ Metric.closedBall 0 ρ)
lemma fat_compact (hC : IsCompact C) : IsCompact (fat ρ C) := (hC.prod (isCompact_closedBall _ _)).image (continuous_fst.add (emb.continuous.comp continuous_snd))
lemma fat_sub (h : 0 ≤ ρ) : C ⊆ fat ρ C := fun e he => ⟨(e, 0), ⟨he, by simpa using h⟩, by simp⟩
lemma fat_time {J : Set ℝ} (h : C ⊆ {e | e 0 ∈ J}) : fat ρ C ⊆ {e | e 0 ∈ J} := by
  rintro _ ⟨⟨e, u⟩, ⟨he, _⟩, rfl⟩; show (e + emb u) 0 ∈ J; rw [Pi.add_apply, LCC4.emb_zero, add_zero]; exact h he
lemma fat_spot {u : Space} (h : ξ ∉ fat ρ C) (hu : ‖u‖ ≤ ρ) : ξ + emb u ∉ C := fun hc => h ⟨(ξ + emb u, -u), ⟨hc, by simpa using hu⟩, by simp⟩

/-! ### where a bit stands, in the glass -/
lemma spot_glass (ho : 0 < o) (hf : 0 < f) (S : Scene k) (z : Event) (G : Rip k) (r : ℝ) (j : Fin k) (ξ : Event) :
    glass z o f (spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ)) = ξ + emb ((o * f)⁻¹ • S.v j (back z o f ξ) + (r * o) • G.x j ξ) := by
  have o0 := ho.ne'; have f0 := hf.ne'
  rw [spot_emb, glass_move ho hf]
  simp only [short, glass_back ho hf, smul_add, smul_smul]
  congr 4; field_simp

/-! ### the leftover sum of slopes -/
lemma same_near (hC : IsCompact C) (h : glass z o f e ∉ C) : ∀ᶠ y in 𝓝 e, glass z o f y ∉ C := (glass_cd z o f).continuous.continuousAt.eventually (hC.isClosed.isOpen_compl.mem_nhds h)
lemma parts_near (hC : IsCompact C) (s : Same C G G') (h : glass z o f e ∉ C) (r : ℝ) : ∀ᶠ y in 𝓝 e, tN S z G' o f r y = tN S z G o f r y ∧ tV z G' o f r y = tV z G o f r y ∧ th S z G' o f r y = th S z G o f r y :=
  (same_near hC h).mono fun y hy => by obtain ⟨a, b, c, _⟩ := s _ hy; simp only [tN, tV, th, short, a, b, c, and_self]
lemma curl_near (hC : IsCompact C) (s : Same C G G') (h : glass z o f e ∉ C) (r : ℝ) (c : Fin 4) : curlF (tN S z G' o f r) (tV z G' o f r) (th S z G' o f r) c e = curlF (tN S z G o f r) (tV z G o f r) (th S z G o f r) c e := by
  have n := parts_near (S := S) hC s h r
  have v : ∀ c i, vD (tV z G' o f r) e c i = vD (tV z G o f r) e c i := fun c i => D_near (n.mono fun y hy => by simp only [hy.2.1]) c
  obtain ⟨n1, n2, n3⟩ := n.self_of_nhds
  refine Fin.cases ?_ (fun i => ?_) c
  · simp only [curlF, Fin.cons_zero, Fo, v, n1, n3]
  · simp only [curlF, Fin.cons_succ, Fo, v, n1, n2, n3]
section
variable (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (A : Near w K S z R b v) (Sm : Smooth J G) (Sm' : Smooth J G') (s : Same C G G') (ho : 0 < o) (hf : 0 < f)
include hC hCJ A Sm Sm' s ho hf
/-- the leftover gives nothing -/
lemma curl_net (O : ∀ ξ ∈ C, Ok S z R G o f r ξ ∧ Ok S z R G' o f r ξ) :
    (Integrable fun e => curl (tN S z G' o f r) (tV z G' o f r) (th S z G' o f r) e - curl (tN S z G o f r) (tV z G o f r) (th S z G o f r) e) ∧
    ∫ e, (curl (tN S z G' o f r) (tV z G' o f r) (th S z G' o f r) e - curl (tN S z G o f r) (tV z G o f r) (th S z G o f r) e) = 0 := by
  simp only [curlF_eq]
  have cdd : ∀ {G : Rip k}, Smooth J G → (∀ ξ ∈ C, Ok S z R G o f r ξ) → ∀ c, ∀ e ∈ back z o f '' C, ContDiffAt ℝ 1 (curlF (tN S z G o f r) (tV z G o f r) (th S z G o f r) c) e := by
    rintro G Sm O c _ ⟨ξ, hξ, rfl⟩
    obtain ⟨a, b, d⟩ := t_cd (r := r) A Sm ho hf (O ξ hξ).ball (hCJ hξ)
    refine curlF_cd a b d ?_ ?_ c
    · have := (O ξ hξ).n; simpa only [tN, short, glass_back ho hf] using this
    · have := (O ξ hξ).d
      have e : th S z G o f r (back z o f ξ) = fun i m => S.h (back z o f ξ) i m + r * (o ^ 2 * f) * G.s ξ i m := by funext i m; simp only [th, short, glass_back ho hf, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
      rw [e]; exact this
  have ic : IsCompact (back z o f '' C) := hC.image (continuous_iff_continuousAt.2 fun ξ => (back_d z o f ξ).continuousAt)
  refine net0 ic (cdd Sm fun ξ h => (O ξ h).1) (cdd Sm' fun ξ h => (O ξ h).2) fun c e he => ?_
  exact curl_near hC s (fun h => he ⟨_, h, back_glass ho hf z e⟩) r c

omit hCJ A Sm Sm' in
/-- off the fat piece the action does not change -/
lemma off_fat (rp : 0 ≤ ρ) (hd : ∀ j ξ, ξ 0 ∈ (fun e : Event => e 0) '' C → ‖(o * f)⁻¹ • S.v j (back z o f ξ) + (r * o) • G.x j ξ‖ ≤ ρ) (hξ : ξ ∉ fat ρ C) :
    dens w K (world S (short z o f G') r) (fun y => S.L y + r • (short z o f G').l y) (back z o f ξ) = dens w K (world S (short z o f G) r) (fun y => S.L y + r • (short z o f G).l y) (back z o f ξ) := by
  have g : glass z o f (back z o f ξ) ∉ C := by rw [glass_back ho hf]; exact fun h => hξ (fat_sub rp h)
  have N : ∀ᶠ y in 𝓝 (back z o f ξ), (short z o f G').a y = (short z o f G).a y ∧ (short z o f G').b y = (short z o f G).b y ∧ (short z o f G').s y = (short z o f G).s y ∧ (short z o f G').l y = (short z o f G).l y ∧ (short z o f G').u y = (short z o f G).u y ∧ (short z o f G').p y = (short z o f G).p y ∧ ∀ j, (short z o f G').x j y = (short z o f G).x j y :=
    (same_near hC g).mono fun y hy => by obtain ⟨a, b, c, d, e, f, g⟩ := s _ hy; simp only [short, a, b, c, d, e, f, g, and_self, implies_true]
  have sp : ∀ j, glass z o f (spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ)) ∉ C := fun j => by
    by_cases t : ξ 0 ∈ (fun e : Event => e 0) '' C
    · rw [spot_glass ho hf]; exact fat_spot hξ (hd j ξ t)
    · refine fun h => t ⟨_, h, ?_⟩
      rw [spot_glass ho hf]; simp [LCC4.emb_zero]
  have hg : (world S (short z o f G') r).g =ᶠ[𝓝 (back z o f ξ)] (world S (short z o f G) r).g := by filter_upwards [N] with y hy; simp only [world, hy.1, hy.2.1, hy.2.2.1]
  have sl : slopes (world S (short z o f G') r).g (back z o f ξ) = slopes (world S (short z o f G) r).g (back z o f ξ) := by funext c i j; exact D_near (hg.mono fun y hy => by simp only [hy]) c
  have L : spread (fun y => S.L y + r • (short z o f G').l y) (back z o f ξ) = spread (fun y => S.L y + r • (short z o f G).l y) (back z o f ξ) := by
    unfold LCC9.spread; exact Finset.sum_congr rfl fun i _ => D_near (N.mono fun y hy => by simp only [hy.2.2.2.1]) _
  have D9 : LCC9.dens { w with lam := 0 } K (world S (short z o f G') r) (back z o f ξ) = LCC9.dens { w with lam := 0 } K (world S (short z o f G) r) (back z o f ξ) := by
    refine dens9_local hg ?_ (Eventually.of_forall fun _ => rfl) ?_ (Eventually.of_forall fun _ => rfl) ?_ rfl rfl rfl (fun j => ?_) (fun j => ?_)
    · filter_upwards [N] with y hy; simp only [world, hy.1, hy.2.2.2.2.1]
    · filter_upwards [N] with y hy; simp only [world, hy.1]
    · simp only [world, N.self_of_nhds.2.2.2.2.2.1]
    · filter_upwards [N] with y hy; simp only [world, hy.2.2.2.2.2.2 j]
    · have h := sp j
      have q : (world S (short z o f G) r).v j = fun y => S.v j y + r • (short z o f G).x j y := rfl
      rw [q]
      generalize spot (fun y => S.v j y + r • (short z o f G).x j y) (back z o f ξ) = E at h ⊢
      obtain ⟨a, b, c, _, d, _⟩ := s _ h
      simp only [world, short, a, b, c, d, and_self]
  unfold dens lift
  rw [D9, sl, L, hg.self_of_nhds]

/-- THE CHANGE OF THE WHOLE ACTION, SEEN IN THE GLASS -/
lemma shift_eq (rp : 0 ≤ ρ) (hd : ∀ j ξ, ξ 0 ∈ (fun e : Event => e 0) '' C → ‖(o * f)⁻¹ • S.v j (back z o f ξ) + (r * o) • G.x j ξ‖ ≤ ρ)
    (O : ∀ ξ ∈ fat ρ C, Ok S z R G o f r ξ ∧ Ok S z R G' o f r ξ) (ci : IntegrableOn (fun ξ => dn w K S z G' (o, f) r ξ - dn w K S z G (o, f) r ξ) (fat ρ C)) :
    shift w K S (short z o f G) (short z o f G') r = o ^ 5 * f ^ 4 * ∫ ξ in fat ρ C, (dn w K S z G' (o, f) r ξ - dn w K S z G (o, f) r ξ) := by
  have fC : IsCompact (fat ρ C) := fat_compact hC
  have pz : 0 < o ^ 5 * f ^ 4 := by positivity
  obtain ⟨i1, z1⟩ := curl_net hC hCJ A Sm Sm' s ho hf fun ξ h => O ξ (fat_sub rp h)
  set κ : Event → ℝ := fun e => curl (tN S z G' o f r) (tV z G' o f r) (th S z G' o f r) e - curl (tN S z G o f r) (tV z G o f r) (th S z G o f r) e with hκ
  have z2 : ∫ ξ, κ (back z o f ξ) = 0 := by
    have := sum_back ho hf z κ; rw [z1] at this; exact (mul_eq_zero.1 this.symm).resolve_left pz.ne'
  have i2 := int_back ho hf z i1
  have pt : ∀ ξ, dens w K (world S (short z o f G') r) (fun y => S.L y + r • (short z o f G').l y) (back z o f ξ) - dens w K (world S (short z o f G) r) (fun y => S.L y + r • (short z o f G).l y) (back z o f ξ)
      = (fat ρ C).indicator (fun ξ => dn w K S z G' (o, f) r ξ - dn w K S z G (o, f) r ξ) ξ + κ (back z o f ξ) / (16 * Real.pi * w.c.G) := fun ξ => by
    by_cases h : ξ ∈ fat ρ C
    · rw [indicator_of_mem h, dens_form A Sm ho hf (fat_time hCJ h) (O ξ h).1, dens_form A Sm' ho hf (fat_time hCJ h) (O ξ h).2]; simp only [hκ]; ring
    · rw [indicator_of_notMem h, off_fat hC s ho hf rp hd h]
      have g : glass z o f (back z o f ξ) ∉ C := by rw [glass_back ho hf]; exact fun k => h (fat_sub rp k)
      have cz : κ (back z o f ξ) = 0 := by
        simp only [hκ, curlF_eq]
        rw [sub_eq_zero]
        exact Finset.sum_congr rfl fun c _ => D_near ((same_near hC g).mono fun y hy => curl_near hC s hy r c) c
      rw [cz]; simp
  unfold shift
  rw [sum_back ho hf z]; congr 1
  simp only [pt]
  rw [integral_add ((integrable_indicator_iff fC.measurableSet).2 ci) (i2.div_const _), integral_indicator fC.measurableSet, integral_div, z2]; simp
end

/-! ### how far the bits can be from their places in the glass -/
lemma bound (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (oJ : IsOpen J) (Sm : Smooth J G) : ∃ B, 0 ≤ B ∧ ∀ j e, e 0 ∈ (fun e : Event => e 0) '' C → ‖G.x j e‖ ≤ B := by
  have T : IsCompact ((fun e : Event => e 0) '' C) := hC.image (continuous_apply 0)
  refine T.induction_on (p := fun s => ∃ B, 0 ≤ B ∧ ∀ j e, e 0 ∈ s → ‖G.x j e‖ ≤ B) ⟨0, le_rfl, by simp⟩ (fun s t st ⟨B, b0, h⟩ => ⟨B, b0, fun j e he => h j e (st he)⟩) (fun s t ⟨B, b0, h⟩ ⟨B', b0', h'⟩ => ⟨max B B', le_max_of_le_left b0, fun j e he => ?_⟩) fun t ht => ?_
  · rcases he with he | he
    · exact (h j e he).trans (le_max_left _ _)
    · exact (h' j e he).trans (le_max_right _ _)
  · obtain ⟨e, he, rfl⟩ := ht
    obtain ⟨δ, d0, hδ⟩ := Metric.nhds_basis_closedBall.mem_iff.1 (oJ.mem_nhds (hCJ he))
    have I : Icc (e 0 - δ) (e 0 + δ) ⊆ J := by rw [← Real.closedBall_eq_Icc]; exact hδ
    choose B hB using fun j => Sm.near j _ _ I
    refine ⟨Icc (e 0 - δ) (e 0 + δ), mem_nhdsWithin_of_mem_nhds (by rw [← Real.closedBall_eq_Icc]; exact Metric.closedBall_mem_nhds _ d0), ∑ j, |B j|, Finset.sum_nonneg fun j _ => abs_nonneg _, fun j z hz => ?_⟩
    exact ((hB j z hz).trans (le_abs_self _)).trans (Finset.single_le_sum (f := fun j => |B j|) (fun j _ => abs_nonneg _) (Finset.mem_univ j))
lemma room (A : Near w K S z R b v) (Sm : Smooth J G) (of0 : o * f = 0) (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (oJ : IsOpen J) :
    ∃ ρ, 0 ≤ ρ ∧ ∀ᶠ q in Fq o f, ∀ j ξ, ξ 0 ∈ (fun e : Event => e 0) '' C → ‖(q.1.1 * q.1.2)⁻¹ • S.v j (back z q.1.1 q.1.2 ξ) + (q.2 * q.1.1) • G.x j ξ‖ ≤ ρ := by
  obtain ⟨Bx, bx0, hx⟩ := bound hC hCJ oJ Sm
  choose Bj hB using A.from_z
  set Bv := ∑ j, |Bj j| with hBv
  have bv0 : 0 ≤ Bv := Finset.sum_nonneg fun j _ => abs_nonneg _
  obtain ⟨T, hT⟩ := (hC.image (f := fun e : Event => e 0) (continuous_apply 0)).isBounded.exists_norm_le
  set T' := |T| with hT'
  have t0 : 0 ≤ T' := abs_nonneg _
  refine ⟨Bv * ((|o| + 1) * T') + 1, by positivity, ?_⟩
  have O1 : Tendsto (fun q : (ℝ × ℝ) × ℝ => q.1.1) (Fq o f) (𝓝 o) := ((continuous_fst.tendsto (o, f)).mono_left nhdsWithin_le_nhds).comp tendsto_fst
  have F1 : Tendsto (fun q : (ℝ × ℝ) × ℝ => q.1.2) (Fq o f) (𝓝 f) := ((continuous_snd.tendsto (o, f)).mono_left nhdsWithin_le_nhds).comp tendsto_fst
  have R1 : Tendsto (fun q : (ℝ × ℝ) × ℝ => q.2) (Fq o f) (𝓝 0) := (tendsto_id.mono_left nhdsWithin_le_nhds).comp tendsto_snd
  have e1 : ∀ᶠ q : (ℝ × ℝ) × ℝ in Fq o f, 0 < q.1.1 ∧ 0 < q.1.2 := tendsto_fst.eventually (Fp_pos o f)
  have e2 : ∀ᶠ q : (ℝ × ℝ) × ℝ in Fq o f, |q.1.1| < |o| + 1 := O1.abs.eventually (gt_mem_nhds (by linarith))
  have e3 : ∀ᶠ q : (ℝ × ℝ) × ℝ in Fq o f, |q.2 * q.1.1| * Bx < 1 := by
    have := ((R1.mul O1).abs).mul_const Bx
    rw [zero_mul, abs_zero, zero_mul] at this; exact this.eventually (gt_mem_nhds one_pos)
  have e4 : ∀ᶠ q : (ℝ × ℝ) × ℝ in Fq o f, |q.1.1 ^ 2 * q.1.2| * T' < R := by
    have := (((O1.pow 2).mul F1).abs).mul_const T'
    rw [show o ^ 2 * f = 0 by rw [sq, mul_assoc, of0, mul_zero], abs_zero, zero_mul] at this; exact this.eventually (gt_mem_nhds A.R0)
  filter_upwards [e1, e2, e3, e4] with q ⟨p1, p2⟩ h2 h3 h4 j ξ hξ
  have pq := mul_pos p1 p2
  have x1 : |ξ 0| ≤ T' := by have := hT _ hξ; rw [Real.norm_eq_abs] at this; exact this.trans (le_abs_self _)
  have d0 : back z q.1.1 q.1.2 ξ 0 - z 0 = (q.1.1 ^ 2 * q.1.2) * ξ 0 := by simp [back]
  have inb : back z q.1.1 q.1.2 ξ 0 ∈ Metric.ball (z 0) R := by
    rw [mem_ball_iff_norm, d0, Real.norm_eq_abs, abs_mul]; exact (mul_le_mul_of_nonneg_left x1 (abs_nonneg _)).trans_lt h4
  have v1 := hB j _ inb
  rw [d0] at v1
  have v2 : ‖S.v j (back z q.1.1 q.1.2 ξ)‖ ≤ Bv * |(q.1.1 ^ 2 * q.1.2) * ξ 0| := v1.trans (mul_le_mul_of_nonneg_right ((le_abs_self _).trans (Finset.single_le_sum (f := fun j => |Bj j|) (fun j _ => abs_nonneg _) (Finset.mem_univ j))) (abs_nonneg _))
  have e5 : |(q.1.1 ^ 2 * q.1.2) * ξ 0| = (q.1.1 * q.1.2) * (|q.1.1| * |ξ 0|) := by rw [show (q.1.1 ^ 2 * q.1.2) * ξ 0 = (q.1.1 * q.1.2) * (q.1.1 * ξ 0) by ring, abs_mul, abs_of_pos pq, abs_mul]
  rw [e5] at v2
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · rw [norm_smul, norm_inv, Real.norm_eq_abs, abs_of_pos pq]
    calc (q.1.1 * q.1.2)⁻¹ * ‖S.v j (back z q.1.1 q.1.2 ξ)‖ ≤ (q.1.1 * q.1.2)⁻¹ * (Bv * ((q.1.1 * q.1.2) * (|q.1.1| * |ξ 0|))) := by gcongr
      _ = Bv * (|q.1.1| * |ξ 0|) := by field_simp
      _ ≤ Bv * ((|o| + 1) * T') := by gcongr
  · rw [norm_smul, Real.norm_eq_abs]; exact (mul_le_mul_of_nonneg_left (hx j ξ hξ) (abs_nonneg _)).trans h3.le

/-! ### `soft` reads the ripple near one event -/
lemma D_two {F F' : Event → ℝ} (h : F' =ᶠ[𝓝 e] F) (c : Fin 4) : D c F' e = D c F e := D_near h c
lemma soft_off (c : Par) (o f : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (hC : IsCompact C) (s : Same C G G') (h : ξ ∉ C) : soft c o f b k0 m v G' ξ = soft c o f b k0 m v G ξ := by
  have n : ∀ᶠ y in 𝓝 ξ, _ := (show ∀ᶠ y in 𝓝 ξ, y ∉ C from hC.isClosed.isOpen_compl.mem_nhds h).mono fun y hy => s y hy
  have ds : ∀ c i j, D c (fun y => G'.s y i j) ξ = D c (fun y => G.s y i j) ξ := fun c i j => D_near (n.mono fun y hy => by simp only [hy.2.2.1]) c
  have dt : ∀ c, D c (fun y => ∑ i, G'.s y i i) ξ = D c (fun y => ∑ i, G.s y i i) ξ := fun c => D_near (n.mono fun y hy => by simp only [hy.2.2.1]) c
  have db : ∀ c i, D c (fun y => G'.b y i) ξ = D c (fun y => G.b y i) ξ := fun c i => D_near (n.mono fun y hy => by simp only [hy.2.1]) c
  have da : ∀ c, D c G'.a ξ = D c G.a ξ := fun c => D_near (n.mono fun y hy => hy.1) c
  have dl : spread G'.l ξ = spread G.l ξ := by unfold LCC9.spread; exact Finset.sum_congr rfl fun i _ => D_near (n.mono fun y hy => by simp only [hy.2.2.2.1]) _
  have gu : grad G'.u ξ = grad G.u ξ := by unfold LCC9.grad; congr 1; funext i; exact D_near (n.mono fun y hy => hy.2.2.2.2.1) _
  have dx : ∀ j i, D 0 (fun y => G'.x j y i) ξ = D 0 (fun y => G.x j y i) ξ := fun j i => D_near (n.mono fun y hy => by simp only [hy.2.2.2.2.2.2 j]) _
  obtain ⟨a, _, _, _, _, p, _⟩ := n.self_of_nhds
  have ti : tied f k0 G' ξ = tied f k0 G ξ := by funext i j; simp only [tied, rate, ds, db, dl, a]
  have dg : ∀ j, drag f v G' j ξ = drag f v G j ξ := fun j => by simp only [drag, dx, a]
  simp only [soft, ti, tilt, warp, ds, dt, da, gu, p, a, dg]

/-- S2 IS TRUE -/
theorem s2_at (A : Near w K S z R b v) (o1 : 0 ≤ o) (f1 : 0 ≤ f) (of0 : o * f = 0) (oJ : IsOpen J) (Sm : Smooth J G) (Sm' : Smooth J G') (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (s : Same C G G') :
    Comes w K S z o f G G' (∫ e, (soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G' e - soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G e)) := by
  obtain ⟨ρ, rp, hr⟩ := room A Sm of0 hC hCJ oJ
  have fC : IsCompact (fat ρ C) := fat_compact hC
  have fJ : fat ρ C ⊆ {e | e 0 ∈ J} := fat_time hCJ
  have st := start A Sm of0 oJ fC fJ
  have st' := start A Sm' of0 oJ fC fJ
  have flip : Tendsto (fun q : (ℝ × ℝ) × ℝ => (q.1, -q.2)) (Fq o f) (Fq o f) := by
    refine tendsto_fst.prodMk ((tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩ : Tendsto (fun r : ℝ => -r) (𝓝[≠] 0) (𝓝[≠] 0)).comp tendsto_snd)
    · have : Tendsto (fun r : ℝ => -r) (𝓝 0) (𝓝 (-0)) := continuous_neg.tendsto 0
      rw [neg_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with r (hr : r ≠ 0); exact neg_ne_zero.2 hr
  have F : ∀ {G : Rip k}, Smooth J G → ∀ ξ ∈ fat ρ C, Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => evd w K S z G q.1 q.2) (Fq o f ×ˢ 𝓝[fat ρ C] ξ) (𝓝 (soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G ξ)) := fun {G} Sm ξ hξ =>
    (second A Sm of0 (fJ hξ)).mono_left (prod_mono_right (Fq o f) (nhdsWithin_le_nhds (s := fat ρ C)))
  have : (Fp o f).NeBot := mem_closure_iff_nhdsWithin_neBot.1 (by rw [closure_prod_eq, closure_Ioi]; exact ⟨o1, f1⟩)
  have cc : ∀ {G : Rip k}, Smooth J G → ContinuousOn (soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G) (fat ρ C) := fun Sm => lim_cont (F Sm)
  have pos : ∀ᶠ q in Fq o f, 0 < q.1.1 ∧ 0 < q.1.2 ∧ q.2 ≠ 0 := by
    have p1 : ∀ᶠ q : (ℝ × ℝ) × ℝ in Fq o f, 0 < q.1.1 ∧ 0 < q.1.2 := tendsto_fst.eventually (Fp_pos o f)
    have p2 : ∀ᶠ q : (ℝ × ℝ) × ℝ in Fq o f, q.2 ≠ 0 := tendsto_snd.eventually self_mem_nhdsWithin
    filter_upwards [p1, p2] with q a b; exact ⟨a.1, a.2, b⟩
  have ev : ∀ᶠ q in Fq o f, (0 < q.1.1 ∧ 0 < q.1.2 ∧ q.2 ≠ 0) ∧ (∀ r, r = q.2 ∨ r = -q.2 → (∀ j ξ, ξ 0 ∈ (fun e : Event => e 0) '' C → ‖(q.1.1 * q.1.2)⁻¹ • S.v j (back z q.1.1 q.1.2 ξ) + (r * q.1.1) • G.x j ξ‖ ≤ ρ) ∧
      (∀ ξ ∈ fat ρ C, Ok S z R G q.1.1 q.1.2 r ξ ∧ ContinuousAt (dn w K S z G q.1 r) ξ) ∧ ∀ ξ ∈ fat ρ C, Ok S z R G' q.1.1 q.1.2 r ξ ∧ ContinuousAt (dn w K S z G' q.1 r) ξ) := by
    filter_upwards [pos, hr, st, st', flip.eventually hr, flip.eventually st, flip.eventually st'] with q p a b c a' b' c'
    refine ⟨p, ?_⟩
    rintro r (rfl | rfl)
    · exact ⟨a, b, c⟩
    · exact ⟨a', b', c'⟩
  -- the change at height r
  have ci : ∀ (c : ℝ × ℝ) (r : ℝ), (∀ ξ ∈ fat ρ C, Ok S z R G c.1 c.2 r ξ ∧ ContinuousAt (dn w K S z G c r) ξ) → (∀ ξ ∈ fat ρ C, Ok S z R G' c.1 c.2 r ξ ∧ ContinuousAt (dn w K S z G' c r) ξ) → IntegrableOn (fun ξ => dn w K S z G' c r ξ - dn w K S z G c r ξ) (fat ρ C) := fun c r a a' =>
    ContinuousOn.integrableOn_compact fC fun ξ hξ => ((a' ξ hξ).2.sub (a ξ hξ).2).continuousWithinAt
  have re : ∀ (q : (ℝ × ℝ) × ℝ) ξ, evd w K S z G' q ξ - evd w K S z G q ξ = ((dn w K S z G' q.1 q.2 ξ - dn w K S z G q.1 q.2 ξ) + (dn w K S z G' q.1 (-q.2) ξ - dn w K S z G q.1 (-q.2) ξ)) / (2 * q.2 ^ 2) := fun q ξ => by
    unfold evd; rw [dn_zero G' G]; ring
  have lim := sums_come (μ := volume) (F := Fq o f) (R := fun q ξ => evd w K S z G' q ξ - evd w K S z G q ξ) fC ((cc Sm').sub (cc Sm)) (fun ξ hξ => (F Sm' ξ hξ).sub (F Sm ξ hξ)) (by
    filter_upwards [ev] with q ⟨_, h⟩
    obtain ⟨_, a, a'⟩ := h q.2 (Or.inl rfl)
    obtain ⟨_, b, b'⟩ := h (-q.2) (Or.inr rfl)
    simp only [re]
    exact ((ci q.1 q.2 a a').add (ci q.1 (-q.2) b b')).div_const _)
  have zz : ∀ ξ ∉ fat ρ C, soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G' ξ - soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G ξ = 0 := fun ξ h => by
    rw [soft_off _ _ _ _ _ _ _ hC s fun k => h (fat_sub rp k), sub_self]
  simp only [Pi.sub_apply] at lim
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero zz] at lim
  unfold Comes
  refine lim.congr' ?_
  filter_upwards [ev] with q ⟨⟨p1, p2, p3⟩, h⟩
  obtain ⟨m, a, a'⟩ := h q.2 (Or.inl rfl)
  obtain ⟨m', c, c'⟩ := h (-q.2) (Or.inr rfl)
  have s1 := shift_eq (w := w) (K := K) hC hCJ A Sm Sm' s p1 p2 rp m (fun ξ h => ⟨(a ξ h).1, (a' ξ h).1⟩) (ci q.1 q.2 a a')
  have t2 := shift_eq (w := w) (K := K) hC hCJ A Sm Sm' s p1 p2 rp m' (fun ξ h => ⟨(c ξ h).1, (c' ξ h).1⟩) (ci q.1 (-q.2) c c')
  simp only [re]
  rw [integral_div, integral_add (ci q.1 q.2 a a') (ci q.1 (-q.2) c c'), s1, t2]
  field_simp

theorem s2 : S2 := fun k w K S z R b v o f J G G' C A o1 f1 of0 oJ Sm Sm' hC hCJ s => s2_at A o1 f1 of0 oJ Sm Sm' hC hCJ s
end LCC11
