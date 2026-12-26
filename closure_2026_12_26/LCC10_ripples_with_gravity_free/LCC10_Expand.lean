import LCC10_Form
/-! First and second order, in the ripple's height, of the action in the glass; evenly in place, time and length. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {H : Home} {x0 : Space} {R : ℝ} {b : Space} {G : Rip k} {J : Set ℝ} {l : ℝ} {ξ : Event}

/-! ### the fields read -/
lemma D_cd' {n : WithTop ℕ∞} {f : Event → ℝ} (h : ContDiffAt ℝ ∞ f ξ) (c : Fin 4) (hn : n + 1 ≤ ∞) : ContDiffAt ℝ n (D c f) ξ := (h.fderiv_right (m := n) hn).clm_apply contDiffAt_const
lemma ds_ca {f : Space → ℝ} {x : Space} (h : ContDiffAt ℝ ∞ f x) (i : Fin 3) : ContinuousAt (ds i f) x := ((h.fderiv_right (m := 0) (by simp)).continuousAt).clm_apply continuousAt_const
lemma hv_ca (A : Pre w K H x0 R b) {x : Space} (o : x ∈ Metric.ball x0 R) : ContinuousAt (hv H) x := by
  have hh := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (A.h _ o).1 i) j
  refine (A.N _ o).1.continuousAt.prodMk (ContinuousAt.prodMk (continuousAt_pi.2 fun i => ds_ca (A.N _ o).1 i) ((A.h _ o).1.continuousAt.prodMk (ContinuousAt.prodMk
    (continuousAt_pi.2 fun m => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => ds_ca (hh i j) m) ((A.Y _ o).continuousAt.prodMk (ContinuousAt.prodMk (continuousAt_pi.2 fun i => ds_ca (A.Y _ o) i) ?_)))))
  exact continuousAt_pi.2 fun i => ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (A.P _ o) i).continuousAt
lemma jv_ca (S : Smooth J G) (hJ : ξ 0 ∈ J) : ContinuousAt (jv G) ξ := by
  have c := fun {f : Event → ℝ} (h : ContDiffAt ℝ ∞ f ξ) (c : Fin 4) => (D_cd' (n := 0) h c (by simp)).continuousAt
  have ss := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (S.s ξ hJ) i) j
  have bb := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.b ξ hJ) i
  have pp := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.p ξ hJ) i
  exact (S.a ξ hJ).continuousAt.prodMk ((continuousAt_pi.2 fun i : Fin 3 => c (S.a ξ hJ) i.succ).prodMk ((continuousAt_pi.2 fun i => (bb i).continuousAt).prodMk
    ((continuousAt_pi.2 fun i : Fin 3 => continuousAt_pi.2 fun j => c (bb j) i.succ).prodMk ((S.s ξ hJ).continuousAt.prodMk ((continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => c (ss i j) 0).prodMk
    ((continuousAt_pi.2 fun m : Fin 3 => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => c (ss i j) m.succ).prodMk ((S.u ξ hJ).continuousAt.prodMk ((continuousAt_pi.2 fun i : Fin 3 => c (S.u ξ hJ) i.succ).prodMk (continuousAt_pi.2 fun i => (pp i).continuousAt)))))))))
/-- what `Phi1` and `Phi2` read -/
noncomputable def pv (H : Home) (x0 : Space) (G : Rip k) (q : ℝ × Event) : PV := (q.1, hv H (x0 + q.1 • place q.2), jv G q.2)
lemma at_ca (x0 : Space) : Continuous fun q : ℝ × Event => x0 + q.1 • place q.2 := by have := place_cont; fun_prop
lemma pv_ca (A : Pre w K H x0 R b) (S : Smooth J G) (o : x0 + l • place ξ ∈ Metric.ball x0 R) (hJ : ξ 0 ∈ J) : ContinuousAt (pv H x0 G) (l, ξ) := by
  refine continuousAt_fst.prodMk (ContinuousAt.prodMk ?_ ?_)
  · exact ContinuousAt.comp (g := hv H) (f := fun q : ℝ × Event => x0 + q.1 • place q.2) (hv_ca A o) (at_ca x0).continuousAt
  · exact ContinuousAt.comp (g := jv G) (f := fun q : ℝ × Event => q.2) (jv_ca S hJ) continuousAt_snd

/-- Good, for the fields at rest -/
def Gd (w : Law) (H : Home) (x : Space) : Prop := Good w H.mu (hv H x).1 (hv H x).2.2.1 (hv H x).2.2.2.2.2.2
lemma good_x0 (A : Pre w K H x0 R b) : Gd w H x0 := by
  have k := nice (w := w) A.low A.push.1 A.push.2.1
  unfold Gd hv; simp only [A.here.1, A.push.2.2]
  rw [show H.h x0 = id3 from A.here.2]; exact k
lemma good_near (A : Pre w K H x0 R b) {y : Space} (o : y ∈ Metric.ball x0 R) (g : Gd w H y) : ∀ᶠ x in 𝓝 y, x ∈ Metric.ball x0 R ∧ Gd w H x := by
  have hh := fun i j => (contDiffAt_pi.1 (contDiffAt_pi.1 (A.h _ o).1 i) j).continuousAt
  have PP := fun i => ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (A.P _ o) i).continuousAt
  have qc : ContinuousAt (fun x => ∑ i, ∑ j, H.h x i j * H.P x i * H.P x j) y := tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => ((hh i j).mul (PP i)).mul (PP j)
  have w2 : ∀ᶠ s in 𝓝 √(∑ i, ∑ j, H.h y i j * H.P y i * H.P y j), ContDiffAt ℝ 2 (w.par H.mu).W s := g.w2.eventually (by simp)
  filter_upwards [Metric.isOpen_ball.mem_nhds o, det_near (h := H.h) hh g.d0, continuousAt_const.eventually_lt qc g.p0, qc.sqrt.eventually w2] with x a b c d
  exact ⟨a, (A.N _ a).2, b, c, d⟩

/-! ### the bits of matter -/
lemma root_d {n s : ℝ → ℝ} {n' : ℝ} (n0 : 0 < n 0) (hn : HasDerivAt n n' 0) (hs : DifferentiableAt ℝ s 0) : HasDerivAt (fun r => √(n r ^ 2 - r ^ 2 * s r)) n' 0 := by
  have i : HasDerivAt (fun r : ℝ => r) 1 0 := hasDerivAt_id 0
  have q := (((hn.fun_pow 2).fun_sub ((i.fun_pow 2).fun_mul hs.hasDerivAt)).sqrt (by simp [n0.ne']))
  refine q.congr_deriv ?_
  have : √(n 0 ^ 2 - 0 ^ 2 * s 0) = n 0 := by rw [zero_pow two_ne_zero, zero_mul, sub_zero, Real.sqrt_sq n0.le]
  rw [this]
  have := n0.ne'
  field_simp; simp; ring
section bits
variable (j : Fin k) (f : ℝ)
lemma sig_zero (q : ℝ × Event) : sig G j (q, 0) = q.2 := by unfold sig; rw [spot_emb]; simp
lemma sig_cd (S : Smooth J G) (hJ : ξ 0 ∈ J) (r : ℝ) : ContDiffAt ℝ ∞ (sig G j) ((l, ξ), r) := by
  have e : sig G j = fun q => q.1.2 + emb ((q.2 * q.1.1) • G.x j q.1.2) := by funext q; unfold sig; rw [spot_emb]
  rw [e]
  have x : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => G.x j q.1.2) ((l, ξ), r) := ContDiffAt.comp (g := G.x j) (f := fun q : (ℝ × Event) × ℝ => q.1.2) _ (S.x j ξ hJ) (by fun_prop)
  have c : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => q.2 * q.1.1) ((l, ξ), r) := by fun_prop
  exact (by fun_prop : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => q.1.2) ((l, ξ), r)).add (emb.contDiff.contDiffAt.comp _ (c.fun_smul x))
lemma sig_time (q : (ℝ × Event) × ℝ) : sig G j q 0 = q.1.2 0 := rfl
lemma sig_place (q : (ℝ × Event) × ℝ) : place (sig G j q) = place q.1.2 + (q.2 * q.1.1) • G.x j q.1.2 := by ext i; simp [place, sig, spot]
lemma of_sig {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : Event → E} (S : Smooth J G) (hJ : ξ 0 ∈ J) (h : ContDiffAt ℝ ∞ F ξ) : ContDiffAt ℝ ∞ (fun q => F (sig G j q)) ((l, ξ), 0) :=
  ContDiffAt.comp (g := F) (f := sig G j) _ (by rw [sig_zero]; exact h) (sig_cd j S hJ 0)
lemma of_at {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : Space → E} (S : Smooth J G) (hJ : ξ 0 ∈ J) (h : ContDiffAt ℝ ∞ F (x0 + l • place ξ)) : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => F (x0 + q.1.1 • place (sig G j q))) ((l, ξ), 0) := by
  have p : ContDiffAt ℝ ∞ (fun q => place (sig G j q)) ((l, ξ), 0) := of_sig j S hJ placeL.contDiff.contDiffAt
  exact ContDiffAt.comp (g := F) (f := fun q : (ℝ × Event) × ℝ => x0 + q.1.1 • place (sig G j q)) _ (by simp only [sig_zero]; exact h) (contDiffAt_const.add ((by fun_prop : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => q.1.1) ((l, ξ), 0)).fun_smul p))
variable (A : Pre w K H x0 R b) (S : Smooth J G) (o : x0 + l • place ξ ∈ Metric.ball x0 R) (hJ : ξ 0 ∈ J)
include A S o hJ
lemma rN_cd : ContDiffAt ℝ ∞ (rN H x0 G j) ((l, ξ), 0) := (of_at j S hJ (A.N _ o).1).add ((by fun_prop : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => q.2) ((l, ξ), 0)).mul (of_sig j S hJ (S.a ξ hJ)))
lemma rh_cd (i m : Fin 3) : ContDiffAt ℝ ∞ (fun q => rh H x0 G j q i m) ((l, ξ), 0) :=
  (of_at (F := fun x => H.h x i m) j S hJ (contDiffAt_pi.1 (contDiffAt_pi.1 (A.h _ o).1 i) m)).add ((by fun_prop : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => q.2 * q.1.1 ^ 2) ((l, ξ), 0)).mul (of_sig (F := fun z => G.s z i m) j S hJ (contDiffAt_pi.1 (contDiffAt_pi.1 (S.s ξ hJ) i) m)))
omit A o in
lemma rW_cd (i : Fin 3) : ContDiffAt ℝ ∞ (fun q => rW G j q i) ((l, ξ), 0) := by
  have d : ContDiffAt ℝ ∞ (D 0 fun z => G.x j z i) ξ := D_cd' ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.x j ξ hJ) i) 0 (by simp)
  exact (ContDiffAt.comp (g := D 0 fun z => G.x j z i) (f := fun q : (ℝ × Event) × ℝ => q.1.2) _ d (by fun_prop)).add
    ((by fun_prop : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => q.1.1) ((l, ξ), 0)).mul (of_sig (F := fun z => G.b z i) j S hJ ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (S.b ξ hJ) i)))
lemma rS_cd : ContDiffAt ℝ ∞ (fun q => ∑ i, ∑ m, rh H x0 G j q i m * rW G j q i * rW G j q m) ((l, ξ), 0) :=
  ContDiffAt.sum fun i _ => ContDiffAt.sum fun m _ => ((rh_cd j A S o hJ i m).mul (rW_cd j S hJ i)).mul (rW_cd j S hJ m)
omit A S o hJ in
lemma rN_zero : rN H x0 G j ((l, ξ), 0) = H.N (x0 + l • place ξ) := by simp [rN, sig_zero]
lemma lA_cd : ContDiffAt ℝ 2 (lA H x0 G j) ((l, ξ), 0) := by
  have n0 : 0 < rN H x0 G j ((l, ξ), 0) := by rw [rN_zero j]; exact (A.N _ o).2
  have r : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => q.2) ((l, ξ), 0) := by fun_prop
  exact ((((rN_cd j A S o hJ).pow 2).sub ((r.pow 2).mul (rS_cd j A S o hJ))).sqrt (by simp only [zero_pow two_ne_zero, zero_mul, sub_zero]; positivity)).of_le (by simp)
lemma lB_cd : ContDiffAt ℝ 2 (lB f H x0 G j) ((l, ξ), 0) :=
  ((contDiffAt_const.mul ((of_at j S hJ (A.Y _ o)).add ((by fun_prop : ContDiffAt ℝ ∞ (fun q : (ℝ × Event) × ℝ => q.2 * q.1.1) ((l, ξ), 0)).mul (of_sig j S hJ (S.u ξ hJ))))).add contDiffAt_const).of_le (by simp)

/-- first order of the bits -/
lemma lA_lin : lin (lA H x0 G j) (l, ξ) = fderiv ℝ H.N (x0 + l • place ξ) (l ^ 2 • G.x j ξ) + G.a ξ := by
  have n0 := (A.N _ o).2
  have line : HasDerivAt (fun r : ℝ => (((l, ξ), r) : (ℝ × Event) × ℝ)) (0, 1) 0 := (hasDerivAt_const _ _).prodMk (hasDerivAt_id _)
  have a1 : HasDerivAt (fun r : ℝ => H.N (x0 + l • place (sig G j ((l, ξ), r)))) (fderiv ℝ H.N (x0 + l • place ξ) (l ^ 2 • G.x j ξ)) 0 := by
    have m : HasDerivAt (fun r : ℝ => x0 + l • place (sig G j ((l, ξ), r))) (l ^ 2 • G.x j ξ) 0 := by
      have e : (fun r : ℝ => x0 + l • place (sig G j ((l, ξ), r))) = fun r => (x0 + l • place ξ) + r • (l ^ 2 • G.x j ξ) := by
        funext r; rw [sig_place]; simp only [smul_add, smul_smul]; rw [← add_assoc]; congr 2; ring
      rw [e]; simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (l ^ 2 • G.x j ξ)).const_add (x0 + l • place ξ)
    have h : HasFDerivAt H.N (fderiv ℝ H.N (x0 + l • place ξ)) (x0 + l • place (sig G j ((l, ξ), 0))) := by simp only [sig_zero]; exact ((A.N _ o).1.differentiableAt (by simp)).hasFDerivAt
    exact h.comp_hasDerivAt (0 : ℝ) m
  have a2 : DifferentiableAt ℝ (fun r : ℝ => G.a (sig G j ((l, ξ), r))) 0 := ((of_sig j S hJ (S.a ξ hJ)).differentiableAt (by simp)).comp (0 : ℝ) line.differentiableAt
  have a3 : DifferentiableAt ℝ (fun r : ℝ => ∑ i, ∑ m, rh H x0 G j ((l, ξ), r) i m * rW G j ((l, ξ), r) i * rW G j ((l, ξ), r) m) 0 := ((rS_cd j A S o hJ).differentiableAt (by simp)).comp (0 : ℝ) line.differentiableAt
  have i : HasDerivAt (fun r : ℝ => r) 1 0 := hasDerivAt_id 0
  have n : HasDerivAt (fun r : ℝ => rN H x0 G j ((l, ξ), r)) (fderiv ℝ H.N (x0 + l • place ξ) (l ^ 2 • G.x j ξ) + G.a ξ) 0 := (a1.add (i.mul a2.hasDerivAt)).congr_deriv (by simp [sig_zero])
  exact (root_d (by rw [rN_zero j]; exact n0) n a3).deriv
lemma lB_lin : lin (lB f H x0 G j) (l, ξ) = f * (fderiv ℝ H.Y (x0 + l • place ξ) (l ^ 2 • G.x j ξ) + l * G.u ξ) := by
  have line : HasDerivAt (fun r : ℝ => (((l, ξ), r) : (ℝ × Event) × ℝ)) (0, 1) 0 := (hasDerivAt_const _ _).prodMk (hasDerivAt_id _)
  have a1 : HasDerivAt (fun r : ℝ => H.Y (x0 + l • place (sig G j ((l, ξ), r)))) (fderiv ℝ H.Y (x0 + l • place ξ) (l ^ 2 • G.x j ξ)) 0 := by
    have m : HasDerivAt (fun r : ℝ => x0 + l • place (sig G j ((l, ξ), r))) (l ^ 2 • G.x j ξ) 0 := by
      have e : (fun r : ℝ => x0 + l • place (sig G j ((l, ξ), r))) = fun r => (x0 + l • place ξ) + r • (l ^ 2 • G.x j ξ) := by
        funext r; rw [sig_place]; simp only [smul_add, smul_smul]; rw [← add_assoc]; congr 2; ring
      rw [e]; simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (l ^ 2 • G.x j ξ)).const_add (x0 + l • place ξ)
    have h : HasFDerivAt H.Y (fderiv ℝ H.Y (x0 + l • place ξ)) (x0 + l • place (sig G j ((l, ξ), 0))) := by simp only [sig_zero]; exact ((A.Y _ o).differentiableAt (by simp)).hasFDerivAt
    exact h.comp_hasDerivAt (0 : ℝ) m
  have a2 : DifferentiableAt ℝ (fun r : ℝ => G.u (sig G j ((l, ξ), r))) 0 := ((of_sig j S hJ (S.u ξ hJ)).differentiableAt (by simp)).comp (0 : ℝ) line.differentiableAt
  have i : HasDerivAt (fun r : ℝ => r) 1 0 := hasDerivAt_id 0
  exact ((((a1.add ((i.mul_const l).mul a2.hasDerivAt)).const_mul f).add_const H.kap).congr_deriv (by simp [sig_zero])).deriv
end bits

/-- second order of the bits, at x0 -/
lemma bits_sec (A : Pre w K H x0 R b) (S : Smooth J G) (hJ : ξ 0 ∈ J) (j : Fin k) (f : ℝ) :
    sec (lA H x0 G j) (0, ξ) = -(1 / 2 * ∑ i : Fin 3, D 0 (fun z => G.x j z i) ξ ^ 2) ∧ sec (lB f H x0 G j) (0, ξ) = 0 := by
  have o : x0 + (0 : ℝ) • place ξ ∈ Metric.ball x0 R := by simpa using A.R0
  have z : ∀ r : ℝ, sig G j ((0, ξ), r) = ξ := fun r => by unfold sig; rw [spot_emb]; simp
  set V := ∑ i : Fin 3, D 0 (fun z => G.x j z i) ξ ^ 2 with hV
  constructor
  · refine (sec_eq (lA_cd j A S o hJ) (f := fun r => -(V / ((1 + r * G.a ξ) + √((1 + r * G.a ξ) ^ 2 - r ^ 2 * V)))) (d := G.a ξ) ?_ ?_ ?_).1
    · refine (continuousAt_const.div (by fun_prop) ?_).neg
      simp
    · simp; ring
    · have p : ∀ᶠ r in 𝓝 (0 : ℝ), 0 < 1 + r * G.a ξ ∧ 0 < (1 + r * G.a ξ) ^ 2 - r ^ 2 * V := by
        have c1 : ContinuousAt (fun r : ℝ => 1 + r * G.a ξ) 0 := by fun_prop
        have c2 : ContinuousAt (fun r : ℝ => (1 + r * G.a ξ) ^ 2 - r ^ 2 * V) 0 := by fun_prop
        exact (continuousAt_const.eventually_lt c1 (by simp)).and (continuousAt_const.eventually_lt c2 (by simp))
      filter_upwards [p.filter_mono nhdsWithin_le_nhds] with r ⟨p1, p2⟩
      have e : ∀ r, lA H x0 G j ((0, ξ), r) = √((1 + r * G.a ξ) ^ 2 - r ^ 2 * V) := fun r => by
        have s : ∑ i, ∑ m, rh H x0 G j ((0, ξ), r) i m * rW G j ((0, ξ), r) i * rW G j ((0, ξ), r) m = V := by
          simp only [rh, rW, z, zero_smul, add_zero, A.here.2, zero_mul]
          rw [hV]; simp [sq]
        unfold lA; rw [s]; simp only [rN, z, zero_smul, add_zero, A.here.1]
      rw [e, e]
      have q := Real.sq_sqrt p2.le
      have q0 := Real.sqrt_pos.2 p2
      set t := √((1 + r * G.a ξ) ^ 2 - r ^ 2 * V)
      simp only [zero_mul, add_zero, one_pow, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, sub_zero, Real.sqrt_one]
      have pt : (1 + r * G.a ξ) + t ≠ 0 := by positivity
      field_simp
      linear_combination q
  · refine (sec_eq (lB_cd j f A S o hJ) (f := fun _ => 0) (d := 0) continuousAt_const rfl (Eventually.of_forall fun r => ?_)).1
    simp [lB, z]

/-! ### the expansion -/
/-- no ripple -/
noncomputable def zer (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (l : ℝ) (ξ : Event) : ℝ :=
  Phi1 w H.nu H.kap H.mu ((l, hv H (x0 + l • place ξ), 0), 0) - ∑ j, ((K j).M (x0 + l • place ξ) * √(H.N (x0 + l • place ξ) ^ 2) + (K j).m (x0 + l • place ξ) * ((K j).f * H.Y (x0 + l • place ξ) + H.kap))
/-- first order -/
noncomputable def lnr (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (G : Rip k) (l : ℝ) (ξ : Event) : ℝ :=
  lin (Phi1 w H.nu H.kap H.mu) (pv H x0 G (l, ξ)) - Phi2 (pv H x0 G (l, ξ), 0) / l / (16 * Real.pi * w.c.G) - ∑ j, ((K j).M (x0 + l • place ξ) * lin (lA H x0 G j) (l, ξ) + (K j).m (x0 + l • place ξ) * lin (lB (K j).f H x0 G j) (l, ξ))
/-- second order, at x0 -/
noncomputable def scd (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (G : Rip k) (ξ : Event) : ℝ :=
  sec (Phi1 w H.nu H.kap H.mu) (pv H x0 G (0, ξ)) - lin Phi2 (pv H x0 G (0, ξ)) / (16 * Real.pi * w.c.G) - ∑ j, ((K j).M x0 * sec (lA H x0 G j) (0, ξ) + (K j).m x0 * sec (lB (K j).f H x0 G j) (0, ξ))

lemma zer_eq (l : ℝ) (ξ : Event) : zer w K H x0 l ξ = Phi1 w H.nu H.kap H.mu (pv H x0 G (l, ξ), 0) - ∑ j, ((K j).M (x0 + l • place ξ) * lA H x0 G j ((l, ξ), 0) + (K j).m (x0 + l • place ξ) * lB (K j).f H x0 G j ((l, ξ), 0)) := by
  have a : Phi1 w H.nu H.kap H.mu ((l, hv H (x0 + l • place ξ), 0), 0) = Phi1 w H.nu H.kap H.mu (pv H x0 G (l, ξ), 0) := by unfold Phi1 pv hv; rw [xi_zero, xi_zero]
  unfold zer; rw [a]; simp [lA, lB, rN, sig_zero]

lemma M_ca (A : Pre w K H x0 R b) (o : x0 + l • place ξ ∈ Metric.ball x0 R) (j : Fin k) :
    ContinuousAt (fun q : ℝ × Event => (K j).M (x0 + q.1 • place q.2)) (l, ξ) ∧ ContinuousAt (fun q : ℝ × Event => (K j).m (x0 + q.1 • place q.2)) (l, ξ) :=
  ⟨ContinuousAt.comp (g := (K j).M) (f := fun q : ℝ × Event => x0 + q.1 • place q.2) ((A.M j).1.continuousAt (Metric.isOpen_ball.mem_nhds o)) (at_ca x0).continuousAt,
   ContinuousAt.comp (g := (K j).m) (f := fun q : ℝ × Event => x0 + q.1 • place q.2) ((A.M j).2.continuousAt (Metric.isOpen_ball.mem_nhds o)) (at_ca x0).continuousAt⟩

/-- the action in the glass to first order, at a fixed length l -/
lemma first (A : Pre w K H x0 R b) (S : Smooth J G) (hl : 0 < l) (o : x0 + l • place ξ ∈ Metric.ball x0 R) (g : Gd w H (x0 + l • place ξ)) (hJ : ξ 0 ∈ J) :
    Tendsto (fun q : ℝ × Event => (dn w K H x0 G l q.1 q.2 - zer w K H x0 l q.2) / q.1) (𝓝[≠] 0 ×ˢ 𝓝 ξ) (𝓝 (lnr w K H x0 G l ξ)) := by
  have sr : Tendsto (fun q : ℝ × Event => q.1) (𝓝[≠] 0 ×ˢ 𝓝 ξ) (𝓝[≠] 0) := tendsto_fst
  have sl : Tendsto (fun q : ℝ × Event => (l, q.2)) (𝓝[≠] 0 ×ˢ 𝓝 ξ) (𝓝 (l, ξ)) := tendsto_const_nhds.prodMk_nhds tendsto_snd
  have sp : Tendsto (fun q : ℝ × Event => pv H x0 G (l, q.2)) (𝓝[≠] 0 ×ˢ 𝓝 ξ) (𝓝 (pv H x0 G (l, ξ))) := (pv_ca A S o hJ).tendsto.comp sl
  have t1 := (tay1 (Phi1_cd (nu := H.nu) (k := H.kap) (l := l) g (jv G ξ))).comp (sp.prodMk sr)
  have r0 : Tendsto (fun q : ℝ × Event => q.1 * l) (𝓝[≠] 0 ×ˢ 𝓝 ξ) (𝓝 0) := by simpa using (sr.mono_right nhdsWithin_le_nhds).mul_const l
  have t2 : Tendsto (fun q : ℝ × Event => Phi2 (pv H x0 G (l, q.2), q.1 * l)) (𝓝[≠] 0 ×ˢ 𝓝 ξ) (𝓝 (Phi2 (pv H x0 G (l, ξ), 0))) := (Phi2_cd (l := l) g.d0 (jv G ξ)).continuousAt.tendsto.comp (sp.prodMk_nhds r0)
  have t3 := fun j => (tay1 (lA_cd j A S o hJ)).comp (sl.prodMk sr)
  have t4 := fun j => (tay1 (lB_cd j (K j).f A S o hJ)).comp (sl.prodMk sr)
  have m1 := fun j => (M_ca A o j).1.tendsto.comp sl
  have m2 := fun j => (M_ca A o j).2.tendsto.comp sl
  have k := (t1.sub ((t2.div_const l).div_const (16 * Real.pi * w.c.G))).sub (tendsto_finsetSum Finset.univ fun j _ => ((m1 j).mul (t3 j)).add ((m2 j).mul (t4 j)))
  refine k.congr' ?_
  have n0 : ∀ᶠ q : ℝ × Event in 𝓝[≠] 0 ×ˢ 𝓝 ξ, q.1 ≠ 0 := tendsto_fst.eventually self_mem_nhdsWithin
  filter_upwards [n0] with q hq
  have l0 := hl.ne'
  rw [zer_eq (G := G)]
  simp only [Function.comp_apply, dn, pv]
  have pg : 16 * Real.pi * w.c.G ≠ 0 := by have := w.c.hG; have := Real.pi_pos; positivity
  have sm : ∑ j, ((K j).M (x0 + l • place q.2) * ((lA H x0 G j ((l, q.2), q.1) - lA H x0 G j ((l, q.2), 0)) / q.1) + (K j).m (x0 + l • place q.2) * ((lB (K j).f H x0 G j ((l, q.2), q.1) - lB (K j).f H x0 G j ((l, q.2), 0)) / q.1))
      = (∑ j, ((K j).M (x0 + l • place q.2) * lA H x0 G j ((l, q.2), q.1) + (K j).m (x0 + l • place q.2) * lB (K j).f H x0 G j ((l, q.2), q.1)) - ∑ j, ((K j).M (x0 + l • place q.2) * lA H x0 G j ((l, q.2), 0) + (K j).m (x0 + l • place q.2) * lB (K j).f H x0 G j ((l, q.2), 0))) / q.1 := by
    rw [← Finset.sum_sub_distrib, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by ring
  rw [sm]; field_simp; ring

/-- the action in the glass to second order, for lengths as small as you like -/
lemma second (A : Pre w K H x0 R b) (S : Smooth J G) (hJ : ξ 0 ∈ J) :
    Tendsto (fun q : (ℝ × ℝ) × Event => (dn w K H x0 G q.1.1 q.1.2 q.2 - zer w K H x0 q.1.1 q.2 - q.1.2 * lnr w K H x0 G q.1.1 q.2) / q.1.2 ^ 2) ((𝓝[>] 0 ×ˢ 𝓝[≠] 0) ×ˢ 𝓝 ξ) (𝓝 (scd w K H x0 G ξ)) := by
  have o : x0 + (0 : ℝ) • place ξ ∈ Metric.ball x0 R := by simpa using A.R0
  have x1 : x0 + (0 : ℝ) • place ξ = x0 := by simp
  have g : Gd w H (x0 + (0 : ℝ) • place ξ) := by rw [x1]; exact good_x0 A
  set F : Filter ((ℝ × ℝ) × Event) := (𝓝[>] 0 ×ˢ 𝓝[≠] 0) ×ˢ 𝓝 ξ
  have ll : Tendsto (fun q : (ℝ × ℝ) × Event => q.1.1) F (𝓝[>] 0) := tendsto_fst.comp tendsto_fst
  have sr : Tendsto (fun q : (ℝ × ℝ) × Event => q.1.2) F (𝓝[≠] 0) := tendsto_snd.comp tendsto_fst
  have sl : Tendsto (fun q : (ℝ × ℝ) × Event => (q.1.1, q.2)) F (𝓝 (0, ξ)) := (ll.mono_right nhdsWithin_le_nhds).prodMk_nhds tendsto_snd
  have sp : Tendsto (fun q : (ℝ × ℝ) × Event => pv H x0 G (q.1.1, q.2)) F (𝓝 (pv H x0 G (0, ξ))) := (pv_ca A S o hJ).tendsto.comp sl
  have l0 : ∀ᶠ q : (ℝ × ℝ) × Event in F, 0 < q.1.1 := ll.eventually self_mem_nhdsWithin
  have n0 : ∀ᶠ q : (ℝ × ℝ) × Event in F, q.1.2 ≠ 0 := sr.eventually self_mem_nhdsWithin
  have rl : Tendsto (fun q : (ℝ × ℝ) × Event => q.1.2 * q.1.1) F (𝓝[≠] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨by simpa using (sr.mono_right nhdsWithin_le_nhds).mul (ll.mono_right nhdsWithin_le_nhds), ?_⟩
    filter_upwards [l0, n0] with q a b; exact mul_ne_zero b a.ne'
  have t1 := (tayp (Phi1_cd (nu := H.nu) (k := H.kap) (l := 0) g (jv G ξ))).comp (sp.prodMk sr)
  have t2 := (tay1 (Phi2_cd (l := 0) g.d0 (jv G ξ))).comp (sp.prodMk rl)
  have t3 := fun j => (tayp (lA_cd j A S o hJ)).comp (sl.prodMk sr)
  have t4 := fun j => (tayp (lB_cd j (K j).f A S o hJ)).comp (sl.prodMk sr)
  have m1 := fun j => (M_ca A o j).1.tendsto.comp sl
  have m2 := fun j => (M_ca A o j).2.tendsto.comp sl
  have k := (t1.sub (t2.div_const (16 * Real.pi * w.c.G))).sub (tendsto_finsetSum Finset.univ fun j _ => ((m1 j).mul (t3 j)).add ((m2 j).mul (t4 j)))
  have lim : scd w K H x0 G ξ = sec (Phi1 w H.nu H.kap H.mu) (0, hv H (x0 + (0 : ℝ) • place ξ), jv G ξ) - lin Phi2 (0, hv H (x0 + (0 : ℝ) • place ξ), jv G ξ) / (16 * Real.pi * w.c.G)
      - ∑ j, ((K j).M (x0 + (0 : ℝ) • place ξ) * sec (lA H x0 G j) (0, ξ) + (K j).m (x0 + (0 : ℝ) • place ξ) * sec (lB (K j).f H x0 G j) (0, ξ)) := by unfold scd pv; rw [x1]
  rw [lim]
  refine k.congr' ?_
  filter_upwards [l0, n0] with q hl hq
  have hl := hl.ne'
  rw [zer_eq (G := G)]
  simp only [Function.comp_apply, dn, lnr, pv]
  have pg : 16 * Real.pi * w.c.G ≠ 0 := by have := w.c.hG; have := Real.pi_pos; positivity
  obtain ⟨⟨l, r⟩, ξ'⟩ := q
  simp only at hl hq ⊢
  have sm : ∑ j, ((K j).M (x0 + l • place ξ') * ((lA H x0 G j ((l, ξ'), r) - lA H x0 G j ((l, ξ'), 0) - r * lin (lA H x0 G j) (l, ξ')) / r ^ 2) + (K j).m (x0 + l • place ξ') * ((lB (K j).f H x0 G j ((l, ξ'), r) - lB (K j).f H x0 G j ((l, ξ'), 0) - r * lin (lB (K j).f H x0 G j) (l, ξ')) / r ^ 2))
      = (∑ j, ((K j).M (x0 + l • place ξ') * lA H x0 G j ((l, ξ'), r) + (K j).m (x0 + l • place ξ') * lB (K j).f H x0 G j ((l, ξ'), r)) - ∑ j, ((K j).M (x0 + l • place ξ') * lA H x0 G j ((l, ξ'), 0) + (K j).m (x0 + l • place ξ') * lB (K j).f H x0 G j ((l, ξ'), 0))
        - r * ∑ j, ((K j).M (x0 + l • place ξ') * lin (lA H x0 G j) (l, ξ') + (K j).m (x0 + l • place ξ') * lin (lB (K j).f H x0 G j) (l, ξ'))) / r ^ 2 := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by ring
  rw [sm]; field_simp; ring

/-- the second order is that of `soft`, but for a sum of slopes -/
lemma scd_eq (A : Pre w K H x0 R b) (S : Smooth J G) (hJ : ξ 0 ∈ J) :
    scd w K H x0 G ξ = soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G ξ - (G.a ξ * bent G ξ + ∑ k : Fin 3, D k.succ G.a ξ * ∑ i : Fin 3, (D i.succ (fun z => G.s z k i) ξ - D k.succ (fun z => G.s z i i) ξ)) / (16 * Real.pi * w.c.G) := by
  have x1 : x0 + (0 : ℝ) • place ξ = x0 := by simp
  have h3 : hv H x0 = (1, fun i => ds i H.N x0, id3, fun m i j => ds m (fun z => H.h z i j) x0, H.Y x0, fun i => ds i H.Y x0, fun i => calm (w.par H.mu) b i) := by
    unfold hv; simp only [A.here.1, A.push.2.2]; rw [show H.h x0 = id3 from A.here.2]
  have sd : ∀ c i j, D c (fun z => G.s z i j) ξ = D c (fun z => G.s z j i) ξ := fun c i j => by congr 1; funext z; exact S.sym z i j
  have e1 := sec1 (w := w) (nu := H.nu) (k := H.kap) A.low A.push.1 A.push.2.1 (fun i => ds i H.N x0) (fun i => ds i H.Y x0) (fun m i j => ds m (fun z => H.h z i j) x0) (H.Y x0) (G.a ξ) (fun i => D i.succ G.a ξ) (fun i => G.b ξ i)
    (bb := fun i j => D i.succ (fun z => G.b z j) ξ) (s := G.s ξ) (st := fun i j => D 0 (fun z => G.s z i j) ξ) (sd 0) (fun m i j => D m.succ (fun z => G.s z i j) ξ) (G.u ξ) (grad G.u ξ) (G.p ξ)
  have e2 := sec2 (fun i => ds i H.N x0) (fun i => ds i H.Y x0) (fun i => calm (w.par H.mu) b i) 1 (h' := fun m i j => ds m (fun z => H.h z i j) x0) (s' := fun m i j => D m.succ (fun z => G.s z i j) ξ) (H.Y x0) (G.a ξ) (fun i => D i.succ G.a ξ) (fun i => G.b ξ i)
    (fun i j => D i.succ (fun z => G.b z j) ξ) (G.s ξ) (fun i j => D 0 (fun z => G.s z i j) ξ) (fun m => sd m.succ) (G.u ξ) (fun i => D i.succ G.u ξ) (fun i => G.p ξ i)
  have bs := fun j => bits_sec A S hJ j (K j).f
  unfold scd pv
  rw [x1, h3]
  have e1' : sec (Phi1 w H.nu H.kap H.mu) (0, (1, fun i => ds i H.N x0, id3, fun m i j => ds m (fun z => H.h z i j) x0, H.Y x0, fun i => ds i H.Y x0, fun i => calm (w.par H.mu) b i), jv G ξ) = _ := e1
  have e2' : lin Phi2 (0, (1, fun i => ds i H.N x0, id3, fun m i j => ds m (fun z => H.h z i j) x0, H.Y x0, fun i => ds i H.Y x0, fun i => calm (w.par H.mu) b i), jv G ξ) = _ := e2
  rw [e1', e2']
  have Gp : (w.par H.mu).G = w.c.G := rfl
  have er : ∀ i j, Er (fun i j => D i.succ (fun z => G.b z j) ξ) (fun i j => D 0 (fun z => G.s z i j) ξ) i j = rate G ξ i j := fun i j => rfl
  have ms : ∑ j, ((K j).M x0 * sec (lA H x0 G j) (0, ξ) + (K j).m x0 * sec (lB (K j).f H x0 G j) (0, ξ)) = -∑ j, (K j).M x0 / 2 * ∑ i : Fin 3, D 0 (fun z => G.x j z i) ξ ^ 2 := by
    rw [← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun j _ => by rw [(bs j).1, (bs j).2]; ring
  rw [ms]
  simp only [er, soft, swell, Gp]
  ring
end LCC10
