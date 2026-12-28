import LCC20_First
/-! THE FIRST CHANGE OF THE ACTION FOR A WORLD MADE OF PIECES, the places of one kind of matter changed. A bit of matter reads clock's rate, shape and push where it stands; moved along the slice it reads their slopes in space, which come to a value from each side. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC19.Whole
open LCC4 (HasD D_near spot_emb emb emb_zero emb_succ)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix qi up sD hof hmul)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-- what a bit of matter reads where it stands -/
noncomputable def fld (S : Story k) (u : Event) : ℝ × Shape × ℝ × ℝ := (S.N u, S.h u, S.F.y u, S.F.kap u)
/-- slope in the slice, in the direction V -/
noncomputable def al3 (f : Event → ℝ) (V : Space) (u : Event) : ℝ := ∑ i : Fin 3, V i * D i.succ f u
noncomputable def dfld (S : Story k) (V : Space) (u : Event) : ℝ × Shape × ℝ × ℝ := (al3 S.N V u, fun a b => al3 (fun z => S.h z a b) V u, al3 S.F.y V u, al3 S.F.kap V u)
/-- its part of the action, from what it reads -/
noncomputable def Gam (f : ℝ) (q : (ℝ × ℝ × Space) × (ℝ × Shape × ℝ × ℝ)) : ℝ := Lump q.1.1 q.1.2.1 f q.2.1 q.2.2.1 (q.2.1 * q.2.2.2.1) (q.2.1 * q.2.2.2.2) q.1.2.2
lemma Gam_Bit (f : ℝ) (q : (ℝ × ℝ × Space) × Event) : Bit S f q = Gam f (q.1, fld S q.2) := rfl
lemma Gam_cd (f : ℝ) {q : (ℝ × ℝ × Space) × (ℝ × Shape × ℝ × ℝ)} (s : LCC13.sq q.2.2.1 q.1.2.2 < q.2.1 ^ 2) : ContDiffAt ℝ 1 (Gam f) q := by
  have cu : ∀ i : Fin 3, ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × (ℝ × Shape × ℝ × ℝ) => q.1.2.2 i) q := fun i =>
    (((EuclideanSpace.proj i : Space →L[ℝ] ℝ) ∘L ContinuousLinearMap.snd ℝ ℝ Space ∘L ContinuousLinearMap.snd ℝ ℝ (ℝ × Space) ∘L ContinuousLinearMap.fst ℝ (ℝ × ℝ × Space) (ℝ × Shape × ℝ × ℝ)).contDiff).contDiffAt
  have ch : ∀ i j, ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × (ℝ × Shape × ℝ × ℝ) => q.2.2.1 i j) q := fun i j => by fun_prop
  have cs : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × (ℝ × Shape × ℝ × ℝ) => q.2.1 ^ 2 - LCC13.sq q.2.2.1 q.1.2.2) q := by
    unfold LCC13.sq; exact ContDiffAt.sub (by fun_prop) (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => ((ch i j).mul (cu i)).mul (cu j))
  unfold Gam Lump
  exact (ContDiffAt.mul (by fun_prop) (cs.sqrt (sub_pos.2 s).ne')).add (by fun_prop)

/-- how a field changes where one looks along the slice -/
lemma al3_line {f : Event → ℝ} {a : Event} {V : Space} {s : ℝ} (h : DifferentiableAt ℝ f (a + s • emb V)) : HasDerivAt (fun s : ℝ => f (a + s • emb V)) (al3 f V (a + s • emb V)) s := by
  have l : HasDerivAt (fun s : ℝ => a + s • emb V) (emb V) s := by simpa using ((hasDerivAt_id s).smul_const (emb V)).const_add a
  refine (h.hasFDerivAt.comp_hasDerivAt s l).congr_deriv ?_
  have e : emb V = ∑ i : Fin 3, V i • (Pi.single i.succ 1 : Event) := by
    funext c; refine Fin.cases ?_ (fun i => ?_) c
    · simp [emb_zero]
    · rw [emb_succ]; simp only [Finset.sum_apply, Pi.smul_apply, Pi.single_apply, Fin.succ_inj, smul_eq_mul, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  rw [e, map_sum]; unfold al3; exact Finset.sum_congr rfl fun i _ => by rw [map_smul]; rfl
lemma emb_time (a : Event) (V : Space) (s : ℝ) : (a + s • emb V) 0 = a 0 := by simp [emb_zero]
lemma fld_line {a : Event} {V : Space} {s : ℝ} (M : LCC19.Motion w K J A S) (h : a 0 ∈ J) : HasDerivAt (fun s : ℝ => fld S (a + s • emb V)) (dfld S V (a + s • emb V)) s := by
  have h' : (a + s • emb V) 0 ∈ J := by rwa [emb_time]
  have hh : HasDerivAt (fun s : ℝ => S.h (a + s • emb V)) (fun i j => al3 (fun z => S.h z i j) V (a + s • emb V)) s :=
    hasDerivAt_pi.2 fun i => hasDerivAt_pi.2 fun j => al3_line ((M.h2 h' i j).differentiableAt (by simp))
  exact (al3_line ((M.N.1 _ h').differentiableAt (by simp))).prodMk (hh.prodMk ((al3_line ((M.y _ h').differentiableAt (by simp))).prodMk (al3_line ((M.even.2.1 _ h').differentiableAt (by simp)))))
lemma fld_ca {a : Event} (M : LCC19.Motion w K J A S) (h : a 0 ∈ J) : ContinuousAt (fld S) a := (M.N.1 _ h).continuousAt.prodMk ((M.h.1 _ h).continuousAt.prodMk ((M.y _ h).continuousAt.prodMk (M.even.2.1 _ h).continuousAt))
lemma al3_ca {f : Event → ℝ} {V : Event → Space} {φ : Event → Event} {e : Event} (cV : ContinuousAt V e) (cφ : ContinuousAt φ e) (h : ContDiffAt ℝ 1 f (φ e)) : ContinuousAt (fun u => al3 f (V u) (φ u)) e := by
  unfold al3
  exact tendsto_finsetSum _ fun i _ => ((PiLp.continuous_apply 2 _ i).continuousAt.comp cV).mul (ContinuousAt.comp (g := D i.succ f) (f := φ) (D_ca h i.succ) cφ)
lemma dfld_ca {V : Event → Space} {φ : Event → Event} {e : Event} (M : LCC19.Motion w K J A S) (h : (φ e) 0 ∈ J) (cV : ContinuousAt V e) (cφ : ContinuousAt φ e) : ContinuousAt (fun u => dfld S (V u) (φ u)) e :=
  (al3_ca cV cφ (M.N.1 _ h)).prodMk ((continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => al3_ca cV cφ ((M.h2 h i j).of_le (by norm_num))).prodMk ((al3_ca cV cφ (M.y _ h)).prodMk (al3_ca cV cφ (M.even.2.1 _ h))))

/-- slower than light at the values too -/
lemma Half.slower (H : Half w J O z S) (j : Fin k) {e : Event} (he : e 0 = z) {a : ℝ} {h : Shape} {u : Space} (a0 : 0 < a) (hN : Tendsto S.N (At O (spot (S.F.v j) e)) (𝓝 a)) (hh : Tendsto S.h (At O (spot (S.F.v j) e)) (𝓝 h))
    (hu : Tendsto (LCC13.dash (S.F.v j)) (At O e) (𝓝 u)) : LCC13.sq h u < a ^ 2 := by
  have nb : (At O e).NeBot := At_ne (by rw [he]; exact H.ne)
  have sp := spot_at (O := O) (H.v j e he)
  obtain ⟨c, c1, hc⟩ := H.slow j e he
  have hs : Tendsto (fun u => LCC13.sq (S.h (spot (S.F.v j) u)) (LCC13.dash (S.F.v j) u)) (At O e) (𝓝 (LCC13.sq h u)) := by
    unfold LCC13.sq
    refine tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun l _ => ?_
    exact ((((by fun_prop : Continuous fun h : Shape => h i l).tendsto h).comp (hh.comp sp)).mul (((PiLp.continuous_apply 2 _ i).tendsto u).comp hu)).mul (((PiLp.continuous_apply 2 _ l).tendsto u).comp hu)
  have le := le_of_tendsto_of_tendsto hs (((hN.comp sp).pow 2).const_mul c) hc
  have a2 := pow_pos a0 2
  nlinarith

section places
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include oJ ap hA hK W
/-- THE FIRST CHANGE OF THE ACTION, the places of one kind of matter changed -/
theorem first_v' {V : Event → Space} (hV : LCC3.Bump J V) (j : Fin k) :
    Integrable (Iv K S j V) ∧ HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l) (-∫ e, Iv K S j V e) 0 := by
  have M := W.between
  have F := M.toFits
  let C := tsupport V
  have cC : IsCompact C := hV.2.1.isCompact
  have CJ : ∀ e ∈ C, e 0 ∈ J := hV.2.2
  let I : Set ℝ := (fun e : Event => e 0) '' C
  have cI : IsCompact I := cC.image (continuous_apply 0)
  have IJ : I ⊆ J := by rintro _ ⟨e, h, rfl⟩; exact CJ e h
  have fZ := apart_fin ap cI IJ
  have oO := LCC19.Shut.open_off oJ ap
  have off : ∀ e ∈ C, e 0 ∉ Z ∩ I → e 0 ∈ J \ Z := fun e he h => ⟨CJ e he, fun q => h ⟨q, e, he, rfl⟩⟩
  have hal : ∀ a ∈ C, ∀ O, Sid (Z ∩ I) (a 0) O → Half w (J \ Z) O (a 0) S := fun a ha O hO => half_of oJ ap hA hK W (CJ a ha) (sid_cut (I := I) (show a 0 ∈ I from ⟨a, ha, rfl⟩) hO)
  have dV : ∀ e, DifferentiableAt ℝ V e := fun e => (hV.1.differentiable (by simp)) e
  have cV := hV.1.continuous; have cd := dash_cont hV.1
  have cv : ∀ e ∈ C, ContinuousAt (spot (S.F.v j)) e := fun e he => by
    have : spot (S.F.v j) = fun e => e + emb (S.F.v j e) := funext fun e => spot_emb _ _
    rw [this]; exact continuousAt_id.add (emb.continuous.continuousAt.comp (W.vc (CJ e he) j))
  let φ : ℝ → Event → Event := fun s e => spot (S.F.v j) e + s • emb (V e)
  have φ0 : ∀ s e, (φ s e) 0 = e 0 := fun s e => (emb_time _ _ s).trans (spot_time _ e)
  have cφ : ∀ s, ∀ e ∈ C, ContinuousAt (φ s) e := fun s e he => (cv e he).add ((emb.continuous.comp cV).continuousAt.const_smul s)
  let X : ℝ → Event → (ℝ × ℝ × Space) × (ℝ × Shape × ℝ × ℝ) := fun s e => (((K j).M (place e), (K j).m (place e), dash (S.F.v j) e + s • dash V e), fld S (φ s e))
  let X' : ℝ → Event → (ℝ × ℝ × Space) × (ℝ × Shape × ℝ × ℝ) := fun s e => ((0, 0, dash V e), dfld S (V e) (φ s e))
  have dX : ∀ e ∈ C, e 0 ∉ Z ∩ I → ∀ s, HasDerivAt (fun s => X s e) (X' s e) s := fun e he hz s => by
    refine HasDerivAt.prodMk ((hasDerivAt_const s _).prodMk ((hasDerivAt_const s _).prodMk ?_)) (fld_line M (a := spot (S.F.v j) e) (by rw [spot_time]; exact off e he hz))
    simpa using ((hasDerivAt_id s).smul_const (dash V e)).const_add (dash (S.F.v j) e)
  have mM : Continuous fun e : Event => (K j).M (place e) := (hK.smooth j).1.comp place_cont
  have mm : Continuous fun e : Event => (K j).m (place e) := (hK.smooth j).2.comp place_cont
  have cX : ∀ s, ∀ e ∈ C, e 0 ∉ Z ∩ I → ContinuousAt (X s) e := fun s e he hz =>
    (mM.continuousAt.prodMk (mm.continuousAt.prodMk ((dash_ca F (off e he hz) j).add (cd.continuousAt.const_smul s)))).prodMk
      (ContinuousAt.comp (g := fld S) (f := φ s) (fld_ca M (by rw [φ0]; exact off e he hz)) (cφ s e he))
  have cX' : ∀ e ∈ C, e 0 ∉ Z ∩ I → ContinuousAt (X' 0) e := fun e he hz =>
    (continuousAt_const.prodMk (continuousAt_const.prodMk cd.continuousAt)).prodMk (dfld_ca M (by rw [φ0]; exact off e he hz) cV.continuousAt (cφ 0 e he))
  -- the values along each side
  have lim : ∀ a ∈ C, ∀ O, Sid (Z ∩ I) (a 0) O → ∃ x x', ContDiffAt ℝ 1 (Gam (K j).f) x ∧ Tendsto (fun p : ℝ × Event => (X p.1 p.2, X' p.1 p.2)) (𝓝 0 ×ˢ At O a) (𝓝 (x, x')) := fun a ha O hO => by
    have H := hal a ha O hO
    have es : (spot (S.F.v j) a) 0 = a 0 := spot_time _ a
    have s0 : Tendsto (fun p : ℝ × Event => p.1) (𝓝 0 ×ˢ At O a) (𝓝 0) := tendsto_fst
    have s1 : Tendsto (fun p : ℝ × Event => p.2) (𝓝 (0 : ℝ) ×ˢ At O a) (At O a) := tendsto_snd
    have tV : Tendsto (fun p : ℝ × Event => V p.2) (𝓝 0 ×ˢ At O a) (𝓝 (V a)) := ((cV.tendsto a).mono_left At_le).comp s1
    have tφ : Tendsto (fun p : ℝ × Event => φ p.1 p.2) (𝓝 0 ×ˢ At O a) (At O (spot (S.F.v j) a)) := by
      refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
      · have := (((cv a ha).tendsto.mono_left At_le).comp s1).add (s0.smul (((emb.continuous.comp cV).tendsto a |>.mono_left At_le).comp s1))
        rwa [zero_smul, add_zero] at this
      · have m : ∀ᶠ u in At O a, u 0 ∈ O := by unfold At; exact self_mem_nhdsWithin
        filter_upwards [s1.eventually m] with p hp; show (φ p.1 p.2) 0 ∈ O; rw [φ0]; exact hp
    obtain ⟨n, n0, hn⟩ := H.N _ es; obtain ⟨h, -, hh⟩ := H.h _ es
    obtain ⟨y, hy⟩ := H.y.1 _ es; obtain ⟨κ, hκ⟩ := H.kap _ es
    obtain ⟨u, hu⟩ := H.dash j a rfl
    have sl : ∀ {f : Event → ℝ}, (∀ i : Fin 3, Has O (a 0) (D i.succ f)) → ∃ b, Tendsto (fun p : ℝ × Event => al3 f (V p.2) (φ p.1 p.2)) (𝓝 0 ×ˢ At O a) (𝓝 b) := fun {f} h => by
      choose b hb using fun i => h i _ es
      exact ⟨∑ i, V a i * b i, tendsto_finsetSum _ fun i _ => (((PiLp.continuous_apply 2 _ i).tendsto (V a)).comp tV).mul ((hb i).comp tφ)⟩
    obtain ⟨b1, h1⟩ := sl (fun i => H.dN i.succ); obtain ⟨b3, h3⟩ := sl H.y.2; obtain ⟨b4, h4⟩ := sl (H.dkap oO hA hK M)
    choose b2 h2 using fun i j => sl (fun c => H.dh c.succ i j)
    refine ⟨(((K j).M (place a), (K j).m (place a), u), (n, h, y, κ)), ((0, 0, dash V a), (b1, b2, b3, b4)), Gam_cd _ (H.slower j rfl n0 hn hh hu), ?_⟩
    refine Tendsto.prodMk_nhds (Tendsto.prodMk_nhds (Tendsto.prodMk_nhds (((mM.tendsto a).mono_left At_le).comp s1) (Tendsto.prodMk_nhds (((mm.tendsto a).mono_left At_le).comp s1) ?_)) ?_) (Tendsto.prodMk_nhds (Tendsto.prodMk_nhds tendsto_const_nhds (Tendsto.prodMk_nhds tendsto_const_nhds (((cd.tendsto a).mono_left At_le).comp s1))) ?_)
    · have := (hu.comp s1).add (s0.smul (((cd.tendsto a).mono_left At_le).comp s1))
      rwa [zero_smul, add_zero] at this
    · exact (hn.comp tφ).prodMk_nhds ((hh.comp tφ).prodMk_nhds ((hy.comp tφ).prodMk_nhds (hκ.comp tφ)))
    · exact h1.prodMk_nhds ((tendsto_pi_nhds.2 fun i => tendsto_pi_nhds.2 fun j => h2 i j).prodMk_nhds (h3.prodMk_nhds h4))
  have v := varyS cC fZ dX cX cX' lim
  -- the action's change is the change of this part of it
  have ch : (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l) = fun s => -∫ e in C, (Gam (K j).f (X s e) - Gam (K j).f (X 0 e)) := by
    funext s
    unfold LCC12.change
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := C) fun e he => ?_, ← integral_neg]
    · refine setIntegral_congr_ae cC.measurableSet ?_
      filter_upwards [ae_off fZ] with e hz he
      have eJ := off e he hz
      rw [densF_v F oO eJ j, dash_add ((M.v j).1 e eJ |>.differentiableAt (by simp)) (dV e)]
      refine congrArg Neg.neg (congrArg₂ _ ?_ ?_)
      · rw [Gam_Bit]; refine congrArg (Gam (K j).f) (Prod.ext rfl ?_)
        show fld S (spot (fun z => S.F.v j z + s • V z) e) = fld S (spot (S.F.v j) e + s • emb (V e))
        rw [spot_emb, spot_emb, map_add, map_smul, add_assoc]
      · rw [Gam_Bit]; refine congrArg (Gam (K j).f) (Prod.ext (Prod.ext rfl (Prod.ext rfl ?_)) ?_)
        · show dash (S.F.v j) e = dash (S.F.v j) e + (0 : ℝ) • dash V e; rw [zero_smul, add_zero]
        · show fld S (spot (S.F.v j) e) = fld S (spot (S.F.v j) e + (0 : ℝ) • emb (V e)); rw [zero_smul, add_zero]
    · rw [dens_far w K S.F S.l j, sub_self]
      exact (near0 he).mono fun z hz => by simp only [hz, smul_zero, add_zero]
  have z0 : ∀ e, e ∉ C → Iv K S j V e = 0 := fun e he => by
    have z := near0 he
    have z1 : dash V e = 0 := by rw [dash_eq (dV e), z.fderiv_eq]; simp
    unfold Iv; rw [z1, z.self_of_nhds, map_zero]; exact map_zero _
  have same : ∀ᵐ e ∂(volume.restrict C : Measure Event), fderiv ℝ (Gam (K j).f) (X 0 e) (X' 0 e) = Iv K S j V e := by
    filter_upwards [ae_restrict_mem cC.measurableSet, ae_restrict_of_ae (ae_off fZ)] with e he hz
    have eJ := off e he hz
    have q0 : (qv K S j e).1 = (X 0 e).1 := Prod.ext rfl (Prod.ext rfl (by show dash (S.F.v j) e = dash (S.F.v j) e + (0 : ℝ) • dash V e; rw [zero_smul, add_zero]))
    have q1 : spot (S.F.v j) e = φ 0 e := by show _ = spot (S.F.v j) e + (0 : ℝ) • emb (V e); rw [zero_smul, add_zero]
    have g0 : ContDiffAt ℝ 1 (Gam (K j).f) (X 0 e) := Gam_cd _ (by
      show LCC13.sq (S.h (φ 0 e)) (X 0 e).1.2.2 < S.N (φ 0 e) ^ 2
      rw [← q0, ← q1]; exact F.slow j e eJ)
    have a := (g0.differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt (0 : ℝ) (dX e he hz 0)
    have b := LCC19.Bit_line (K := K) M eJ j ((0, 0, dash V e), emb (V e))
    refine a.unique (b.congr_of_eventuallyEq (Eventually.of_forall fun s => ?_))
    show Gam (K j).f (X s e) = Bit S (K j).f (qv K S j e + s • ((0, 0, dash V e), emb (V e)))
    rw [Gam_Bit]
    refine congrArg (Gam (K j).f) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ rfl)) rfl)
    · show (K j).M (place e) = (K j).M (place e) + s * 0; ring
    · show (K j).m (place e) = (K j).m (place e) + s * 0; ring
  have i1 : IntegrableOn (Iv K S j V) C := v.1.congr same
  refine ⟨(integrableOn_iff_integrable_of_support_subset fun e he => by by_contra h; exact he (z0 e h)).1 i1, ?_⟩
  rw [ch]
  refine v.2.neg.congr_deriv (congrArg Neg.neg ?_)
  rw [integral_congr_ae same]
  exact setIntegral_eq_integral_of_forall_compl_eq_zero z0
end places
end LCC20
